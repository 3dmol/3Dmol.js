#!/usr/bin/env python3
"""Build immutable documentation snapshots from automatically discovered Git tags.

The controller uses only Python's standard library. Node.js runs the packaging
adapter; Docker supplies the historical build environment unless --engine local
is explicitly selected. No checkout, install, or build occurs in the source repo.
"""

import argparse
import base64
import contextlib
import datetime
import hashlib
import html
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import asdict, dataclass


TOOLS = Path(__file__).resolve().parent
ROOT = TOOLS.parent
TAG_PATTERN = re.compile(
    r"^v?(?P<version>(?P<number>\d+(?:\.\d+){1,2})"
    r"(?:-(?P<pre>[0-9A-Za-z]+(?:[.-][0-9A-Za-z]+)*))?"
    r"(?:\+[0-9A-Za-z]+(?:[.-][0-9A-Za-z]+)*)?)$"
)
SCHEMA_VERSION = 1


@dataclass
class Release:
    version: str
    tag: str
    commit: str
    aliases: list
    prerelease: bool
    package_version: str | None = None


def run(args, *, cwd=None, capture=False, env=None):
    result = subprocess.run(
        [str(arg) for arg in args], cwd=cwd, env=env, check=True,
        text=True, stdout=subprocess.PIPE if capture else None,
        stderr=subprocess.PIPE if capture else None,
    )
    return result.stdout.strip() if capture else None


def git(repo, *args):
    return run(["git", "-C", repo, *args], capture=True)


def version_key(version):
    match = TAG_PATTERN.fullmatch(version)
    if not match:
        raise ValueError(f"Not a release version: {version}")
    numbers = tuple(int(part) for part in match["number"].split("."))
    numbers += (0,) * (3 - len(numbers))
    pre = match["pre"]
    identifiers = tuple((0, int(p)) if p.isdigit() else (1, p) for p in (pre or "").split("."))
    return numbers, pre is None, identifiers, version


def package_version(repo, commit):
    for filename in ("packages/3Dmol/package.json", "package.json"):
        try:
            value = json.loads(git(repo, "show", f"{commit}:{filename}")).get("version")
            if value:
                return value
        except (subprocess.CalledProcessError, ValueError):
            continue
    return None


def discover_releases(repo, include_prereleases=False):
    """Tags are authoritative: several real releases have stale package versions."""
    releases = {}
    for tag in git(repo, "tag", "--list").splitlines():
        match = TAG_PATTERN.fullmatch(tag)
        if not match or (match["pre"] and not include_prereleases):
            continue
        version = match["version"]
        commit = git(repo, "rev-parse", "--verify", f"refs/tags/{tag}^{{commit}}")
        if version in releases:
            previous = releases[version]
            if previous.commit != commit:
                raise ValueError(f"Tags {previous.tag} and {tag} both name {version} but have different commits")
            previous.aliases.append(tag)
            # Prefer an unprefixed tag when both names identify the same commit.
            if tag == version:
                previous.tag = tag
            continue
        releases[version] = Release(version, tag, commit, [tag], bool(match["pre"]),
                                    package_version(repo, commit))
    return sorted(releases.values(), key=lambda release: version_key(release.version), reverse=True)


def refresh_tags(repo, cache, remote):
    """Fetch into a separate bare repository, never changing the caller's refs."""
    remote_url = git(repo, "remote", "get-url", remote)
    identity = hashlib.sha256(remote_url.encode()).hexdigest()[:16]
    mirror = cache / f"git-{identity}.git"
    if not mirror.exists():
        run(["git", "init", "--bare", mirror])
    run(["git", "-C", mirror, "fetch", "--force", "--prune", remote_url,
         "+refs/tags/*:refs/tags/*"])
    return mirror


def safe_extract(archive, destination, exclude=()):
    """Extract Git/npm archives, rejecting paths or links outside the workspace."""
    destination = Path(destination).resolve()
    destination.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive) as tar:
        members = [member for member in tar.getmembers() if member.name not in exclude]
        for member in members:
            name = PurePosixPath(member.name)
            if name.is_absolute() or ".." in name.parts or member.isdev() or member.isfifo():
                raise ValueError(f"Unsafe archive entry: {member.name}")
            target = (destination / member.name).resolve()
            if not target.is_relative_to(destination):
                raise ValueError(f"Archive entry escapes destination: {member.name}")
            if member.issym() or member.islnk():
                link = Path(member.linkname)
                base = target.parent if member.issym() else destination
                if link.is_absolute() or not (base / link).resolve().is_relative_to(destination):
                    raise ValueError(f"Unsafe archive link: {member.name}")
            # Validate against the tree produced by earlier entries, including
            # symlinks. A preflight-only check is insufficient on Python 3.10.
            if getattr(tarfile, "data_filter", None):
                tar.extract(member, destination, filter="data")
            else:
                tar.extract(member, destination)


def export_source(repo, commit, destination):
    with tempfile.TemporaryFile() as archive:
        subprocess.run(["git", "-C", str(repo), "archive", "--format=tar", commit],
                       stdout=archive, check=True)
        archive.seek(0)
        temporary = destination.parent / "source.tar"
        with temporary.open("wb") as out:
            shutil.copyfileobj(archive, out)
        # This deployment symlink points outside some historical checkouts. It
        # is not a documentation asset; all other archive paths remain checked.
        safe_extract(temporary, destination, exclude=("learning-environment/static",))
        temporary.unlink()


def read_url(url):
    request = urllib.request.Request(url, headers={"User-Agent": "3Dmol-versioned-docs/1"})
    with urllib.request.urlopen(request, timeout=60) as response:
        return response.read()


def verify_npm_archive(data, metadata):
    dist = metadata["dist"]
    integrity = dist.get("integrity")
    if integrity:
        for entry in integrity.split():
            algorithm, _, expected = entry.partition("-")
            if algorithm in ("sha512", "sha256", "sha1"):
                actual = base64.b64encode(hashlib.new(algorithm, data).digest()).decode()
                if actual != expected:
                    raise ValueError("npm archive integrity check failed")
                return
        raise ValueError("npm archive has no supported integrity digest")
    if dist.get("shasum") and hashlib.sha1(data).hexdigest() == dist["shasum"]:
        return
    raise ValueError("npm archive has no valid integrity digest")


def npm_bundles(version, cache, offline=False):
    """Use the exact release's distributed JS rather than today's development build."""
    if not re.fullmatch(r"\d+\.\d+\.\d+(?:-[0-9A-Za-z.-]+)?(?:\+[0-9A-Za-z.-]+)?", version):
        # The registry interprets 1.0 as a range; that would substitute a newer
        # library for the distinct historical v1.0/v1.01 tags.
        return None, "Legacy tag has no exact npm version; using the release's own bundle/build recipe"
    location = cache / "bundles" / version
    metadata_file = location / "metadata.json"
    archive = location / "package.tgz"
    if not (metadata_file.exists() and archive.exists()):
        if offline:
            return None, "No cached npm bundle; using the release's own bundle/build recipe"
        try:
            metadata = json.loads(read_url("https://registry.npmjs.org/3dmol/" + urllib.parse.quote(version)))
        except urllib.error.HTTPError as error:
            if error.code == 404:
                return None, "No npm package for this tag; using the release's own bundle/build recipe"
            raise
        if metadata.get("version") != version:
            raise ValueError(f"Registry returned a different version for {version}")
        data = read_url(metadata["dist"]["tarball"])
        verify_npm_archive(data, metadata)
        location.mkdir(parents=True, exist_ok=True)
        archive.write_bytes(data)
        write_json(metadata_file, metadata)
    metadata = json.loads(metadata_file.read_text())
    if metadata.get("version") != version:
        raise ValueError(f"Cached npm metadata belongs to a different version than {version}")
    verify_npm_archive(archive.read_bytes(), metadata)
    unpacked = location / "unpacked"
    if unpacked.exists():
        shutil.rmtree(unpacked)
    safe_extract(archive, unpacked)
    package = unpacked / "package"
    for candidate in (package / "build", package):
        if (candidate / "3Dmol-min.js").is_file():
            return candidate, None
    return None, "The npm package lacks a viewer bundle; using the release's own build recipe"


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n")
    temporary.replace(path)


def file_hashes(directory):
    return {str(path.relative_to(directory).as_posix()): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in sorted(directory.rglob("*"))
            if path.is_file() and path != directory / "manifest.json"}


def recipe_hash():
    digest = hashlib.sha256()
    for name in ("generate_versions.py", "build_version_docs.cjs", "doc_versions.json", "package_version_docs.cjs"):
        digest.update(name.encode())
        digest.update((TOOLS / name).read_bytes())
    return digest.hexdigest()


def packaging_recipe_hash():
    return hashlib.sha256((TOOLS / "package_version_docs.cjs").read_bytes()).hexdigest()


def existing_snapshot(destination, release, base_path, site_url):
    if not destination.exists():
        return None
    manifest_file = destination / "manifest.json"
    if not manifest_file.is_file():
        raise ValueError(f"Refusing to overwrite incomplete/unmanaged directory {destination}")
    manifest = json.loads(manifest_file.read_text())
    if manifest.get("sourceCommit") != release.commit or manifest.get("version") != release.version:
        raise ValueError(f"Immutable snapshot conflict for {release.version}: source identity changed")
    if manifest.get("basePath") != base_path or manifest.get("siteUrl") != site_url:
        raise ValueError(f"Snapshot {release.version} was built for a different hosting URL")
    if not (destination / "doc/index.html").is_file() or manifest.get("files") != file_hashes(destination):
        raise ValueError(f"Snapshot {release.version} failed its file integrity check")
    return manifest


def archive_snapshot(snapshot, archive, version):
    archive.parent.mkdir(parents=True, exist_ok=True)
    temporary = archive.with_name(archive.name + ".tmp")
    with tarfile.open(temporary, "w:gz") as tar:
        tar.add(snapshot, arcname=f"versions/{version}", recursive=True)
    temporary.replace(archive)


def run_builder(source, bundles, profile, args):
    command = ["node", TOOLS / "build_version_docs.cjs", "--source", source]
    if bundles:
        command += ["--bundle-dir", bundles]
    image_id = None
    if args.engine == "docker":
        if not shutil.which("docker"):
            raise ValueError("Docker is required for isolated historical builds; install Docker or explicitly use --engine local")
        image = profile["image"]
        command = ["docker", "run", "--rm", "--user", f"{os.getuid()}:{os.getgid()}",
                   "--mount", f"type=bind,source={source},target=/work/source",
                   "--mount", f"type=bind,source={TOOLS},target=/tools,readonly",
                   "--mount", f"type=bind,source={args.cache / 'npm-install'},target=/work/cache",
                   "--env", "npm_config_cache=/work/cache", "--workdir", "/work/source"]
        if args.offline:
            command += ["--env", "npm_config_offline=true", "--network", "none", "--pull=never"]
        if bundles:
            command += ["--mount", f"type=bind,source={bundles},target=/work/bundles,readonly"]
        command += [image, "node", "/tools/build_version_docs.cjs", "--source", "/work/source"]
        if bundles:
            command += ["--bundle-dir", "/work/bundles"]
        run(command)
        image_id = run(["docker", "image", "inspect", image, "--format", "{{.Id}}"], capture=True)
    else:
        environment = {**os.environ, "npm_config_cache": str(args.cache / "npm-install")}
        if args.offline:
            environment["npm_config_offline"] = "true"
        run(command, env=environment)
    return image_id


def build_release(repo, release, args):
    versions = args.output / "versions"
    destination = versions / release.version
    archive = args.output / "archives" / f"3dmol-docs-{release.version}.tar.gz"
    previous = existing_snapshot(destination, release, args.base_path, args.site_url)
    if previous:
        print(f"Reusing {release.version} ({release.commit[:12]})", flush=True)
        if not archive.exists():
            archive_snapshot(destination, archive, release.version)
        return previous
    print(f"Building {release.version} from {release.tag} ({release.commit[:12]})", flush=True)
    with tempfile.TemporaryDirectory(prefix="build-", dir=args.cache) as work:
        source = Path(work) / "source"
        export_source(repo, release.commit, source)
        profile = json.loads(run(["node", TOOLS / "build_version_docs.cjs", "--source", source, "--inspect"], capture=True))
        bundles, bundle_warning = npm_bundles(release.version, args.cache, args.offline)
        image_id = run_builder(source, bundles, profile, args)
        build_metadata = json.loads((source / "doc-build-manifest.json").read_text())
        package_root = (source / profile["packageRoot"]).resolve()
        if not package_root.is_relative_to(source):
            raise ValueError("Build profile packageRoot escapes the extracted source")
        with tempfile.TemporaryDirectory(prefix=f".staging-{release.version}-", dir=versions) as staging:
            snapshot = Path(staging) / release.version
            run(["node", TOOLS / "package_version_docs.cjs", "--source", package_root,
                 "--destination", snapshot, "--version", release.version,
                 "--base-path", args.base_path, "--site-url", args.site_url])
            report = json.loads((snapshot / "packaging-report.json").read_text())
            warnings = report.get("warnings", [])
            if bundle_warning:
                warnings.append(bundle_warning)
            if release.package_version and release.package_version != release.version:
                warnings.append(f"Tag is {release.version}; historical package.json says {release.package_version}")
            reconstructed_lock = source / "doc-reconstructed-package-lock.json"
            if reconstructed_lock.exists():
                shutil.copyfile(reconstructed_lock, snapshot / reconstructed_lock.name)
            manifest = {
                "schemaVersion": SCHEMA_VERSION, "version": release.version,
                "tag": release.tag, "aliases": release.aliases, "prerelease": release.prerelease,
                "sourceCommit": release.commit, "sourceDate": git(repo, "show", "-s", "--format=%cI", release.commit),
                "packageVersion": release.package_version, "profile": profile["profile"],
                "sourceOmissions": ["learning-environment/static"],
                "engine": args.engine, "containerImageId": image_id,
                "build": build_metadata, "basePath": args.base_path, "siteUrl": args.site_url,
                "recipeSha256": recipe_hash(), "packagingRecipeSha256": packaging_recipe_hash(),
                "warnings": warnings,
                "createdAt": datetime.datetime.now(datetime.timezone.utc).isoformat(),
                "files": file_hashes(snapshot),
            }
            write_json(snapshot / "manifest.json", manifest)
            archive_snapshot(snapshot, archive, release.version)
            snapshot.rename(destination)
    return manifest


def repackage_snapshot(destination, args):
    """Update presentation without rebuilding the historical source or library."""
    manifest_file = destination / "manifest.json"
    previous_bytes = manifest_file.read_bytes()
    previous = json.loads(previous_bytes)
    version = destination.name
    if (not TAG_PATTERN.fullmatch(version) or previous.get("version") != version
            or not isinstance(previous.get("sourceCommit"), str)
            or not re.fullmatch(r"[0-9a-f]{40,64}", previous["sourceCommit"])):
        raise ValueError(f"Invalid snapshot identity: {destination}")
    release = Release(version, previous.get("tag", version), previous["sourceCommit"],
                      previous.get("aliases", []), bool(previous.get("prerelease")))
    existing_snapshot(destination, release, args.base_path, args.site_url)
    archive = args.output / "archives" / f"3dmol-docs-{version}.tar.gz"
    packaging_hash = packaging_recipe_hash()
    if previous.get("packagingRecipeSha256") == packaging_hash:
        print(f"Reusing current packaging for {version}", flush=True)
        if not archive.exists():
            archive_snapshot(destination, archive, version)
        return previous

    print(f"Repackaging {version}", flush=True)
    previous_hash = hashlib.sha256(previous_bytes).hexdigest()
    backup = args.cache / "repackage-backups" / version / (previous_hash + ".tar.gz")
    with tempfile.TemporaryDirectory(prefix=f".repackage-{version}-", dir=destination.parent) as staging:
        staging = Path(staging)
        snapshot = staging / version
        run(["node", TOOLS / "package_version_docs.cjs", "--source", destination,
             "--destination", snapshot, "--version", version,
             "--base-path", args.base_path, "--site-url", args.site_url])
        report = json.loads((snapshot / "packaging-report.json").read_text())
        if report.get("failures") or not (snapshot / "doc/index.html").is_file():
            raise ValueError(f"Repackaging produced incomplete documentation for {version}")
        # Retain provenance files and any previously archived supporting files
        # which the new packager no longer encounters through a page reference.
        for relative in previous["files"]:
            target = snapshot / relative
            if not target.exists():
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(destination / relative, target)
        old_report = destination / "packaging-report.json"
        old_warnings = json.loads(old_report.read_text()).get("warnings", []) if old_report.exists() else []
        warnings = [warning for warning in previous.get("warnings", []) if warning not in old_warnings]
        warnings += report.get("warnings", [])
        hashes = file_hashes(snapshot)
        if any(hashes.get(name) != digest for name, digest in previous["files"].items()
               if name.startswith("build/")):
            raise ValueError(f"Repackaging changed the archived library for {version}")
        manifest = {
            **previous, "packagingRecipeSha256": packaging_hash,
            "repackageRecipeSha256": recipe_hash(), "previousManifestSha256": previous_hash,
            "repackagedAt": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "warnings": warnings, "files": hashes,
        }
        write_json(snapshot / "manifest.json", manifest)
        if backup.exists():
            with tarfile.open(backup) as tar:
                member = tar.extractfile(f"versions/{version}/manifest.json")
                if member is None or hashlib.sha256(member.read()).hexdigest() != previous_hash:
                    raise ValueError(f"Existing repackaging backup does not match {version}")
        else:
            archive_snapshot(destination, backup, version)
        staged_archive = staging / "archive.tar.gz"
        archive_snapshot(snapshot, staged_archive, version)
        archive.parent.mkdir(parents=True, exist_ok=True)
        old_directory = staging / "previous"
        destination.rename(old_directory)
        try:
            snapshot.rename(destination)
            staged_archive.replace(archive)
        except OSError:
            if destination.exists():
                shutil.rmtree(destination)
            old_directory.rename(destination)
            raise
    return manifest


def repackage_all(args):
    if not shutil.which("node"):
        raise ValueError("Node.js is required for the documentation packaging adapter")
    failures = []
    with output_lock(args.output):
        versions = args.output / "versions"
        versions.mkdir(exist_ok=True)
        manifests = sorted(path for path in versions.glob("*/manifest.json")
                           if not path.parent.name.startswith("."))
        for manifest_file in manifests:
            try:
                repackage_snapshot(manifest_file.parent, args)
            except (OSError, ValueError, KeyError, subprocess.CalledProcessError, tarfile.TarError) as error:
                message = str(error)
                print(f"FAILED {manifest_file.parent.name}: {message}", file=sys.stderr, flush=True)
                failures.append({"version": manifest_file.parent.name, "error": message})
        # Preserve the separate historical-build failure report.
        write_json(args.output / "repackage-failures.json", failures)
        update_index(args.output, args.base_path, args.site_url)
    print(f"Repackaged/reused: {len(manifests) - len(failures)} release(s); {len(failures)} failure(s). Output: {args.output}")
    return 1 if failures else 0


def update_index(output, base_path, site_url=None):
    versions = output / "versions"
    entries = []
    for manifest_file in versions.glob("*/manifest.json"):
        if manifest_file.parent.name.startswith("."):
            continue
        manifest = json.loads(manifest_file.read_text())
        if manifest.get("basePath") != base_path or (site_url and manifest.get("siteUrl") != site_url):
            raise ValueError(f"Snapshot uses a different hosting URL: {manifest_file.parent}")
        if (manifest.get("version") != manifest_file.parent.name
                or not TAG_PATTERN.fullmatch(manifest_file.parent.name)
                or not (manifest_file.parent / "doc/index.html").is_file()
                or manifest.get("files") != file_hashes(manifest_file.parent)):
            raise ValueError(f"Cannot index an incomplete or modified snapshot: {manifest_file.parent}")
        entries.append({key: manifest.get(key) for key in (
            "version", "tag", "sourceCommit", "packageVersion", "prerelease", "createdAt")})
    entries.sort(key=lambda entry: version_key(entry["version"]), reverse=True)
    for entry in entries:
        entry["url"] = urllib.parse.quote(entry["version"], safe=".-") + "/doc/index.html"
    stable = next((entry["version"] for entry in entries if not entry["prerelease"]), None)
    write_json(versions / "versions.json", {"schemaVersion": SCHEMA_VERSION, "latest": stable, "versions": entries})
    rows = "\n".join(
        f'<li><a href="{html.escape(entry["version"], quote=True)}/doc/index.html">'
        f'3Dmol.js {html.escape(entry["version"])}'
        f'{" (prerelease)" if entry["prerelease"] else ""}</a></li>' for entry in entries
    )
    page = f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>3Dmol.js documentation versions</title>
<style>body{{font:1rem/1.6 system-ui,sans-serif;max-width:55rem;margin:3rem auto;padding:0 1rem}}li{{margin:.4rem 0}}</style>
</head><body><h1>3Dmol.js documentation versions</h1>
<p>Each release keeps its own API documentation and example library. Historical releases may have a different appearance.</p>
<ul>{rows}</ul></body></html>
'''
    temporary = versions / "index.html.tmp"
    temporary.write_text(page)
    temporary.replace(versions / "index.html")


@contextlib.contextmanager
def output_lock(output):
    """Prevent concurrent publishers from overwriting the shared index."""
    import fcntl
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".generate-versions.lock").open("a") as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError(f"Another generator is writing {output}") from error
        yield


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--all", action="store_true", help="Build every discovered stable release tag")
    selection.add_argument("--version", action="append", help="Build a tag or version (repeat to select several)")
    selection.add_argument("--list", action="store_true", help="List discovered releases without building")
    selection.add_argument("--index-only", action="store_true", help="Regenerate the index from completed snapshots in --output")
    selection.add_argument("--repackage", action="store_true", help="Update packaging of existing snapshots without rebuilding historical sources")
    parser.add_argument("--json", action="store_true", help="Print --list results as JSON")
    parser.add_argument("--include-prereleases", action="store_true")
    parser.add_argument("--repo", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path, default=ROOT,
                        help="Site root containing versions/ and archives/ (default: repository root)")
    parser.add_argument("--cache", type=Path, default=ROOT / "tmp/versioned-docs-cache")
    parser.add_argument("--fetch", action="store_true", help="Refresh tags from --remote in a separate bare cache")
    parser.add_argument("--remote", default="origin")
    parser.add_argument("--offline", action="store_true", help="Use local tags, cached bundles, and npm's offline install mode")
    parser.add_argument("--engine", choices=("docker", "local"), default="docker")
    parser.add_argument("--base-path", default="/versions/", help="Public URL prefix for the versions directory")
    parser.add_argument("--site-url", default="https://3dmol.org")
    args = parser.parse_args(argv)
    for name in ("repo", "output", "cache"):
        setattr(args, name, getattr(args, name).resolve())
    if args.offline and args.fetch:
        parser.error("--offline and --fetch cannot be combined")
    if args.repackage and args.fetch:
        parser.error("--repackage uses existing snapshots and cannot be combined with --fetch")
    if not args.base_path.startswith("/") or any(part in (".", "..") for part in args.base_path.split("/")) or re.search(r"[?#\\\s]", args.base_path):
        parser.error("--base-path must be an absolute URL path without traversal, whitespace, query, or fragment")
    parts = [part for part in args.base_path.split("/") if part]
    args.base_path = "/" + "/".join(parts) + ("/" if parts else "")
    url = urllib.parse.urlsplit(args.site_url)
    if url.scheme not in ("https", "http") or not url.netloc or url.path not in ("", "/") or url.query or url.fragment or url.username:
        parser.error("--site-url must be an HTTP(S) origin")
    args.site_url = args.site_url.rstrip("/")
    return args


def main(argv=None):
    args = parse_args(argv)
    if args.repackage:
        return repackage_all(args)
    if args.index_only:
        with output_lock(args.output):
            (args.output / "versions").mkdir(exist_ok=True)
            update_index(args.output, args.base_path, args.site_url)
        return 0
    repo = args.repo
    if args.fetch:
        args.cache.mkdir(parents=True, exist_ok=True)
        repo = refresh_tags(repo, args.cache, args.remote)
    releases = discover_releases(repo, args.include_prereleases or bool(args.version))
    if args.version:
        selected = []
        for requested in args.version:
            release = next((entry for entry in releases if requested == entry.version or requested in entry.aliases), None)
            if not release:
                raise ValueError(f"No release tag matches {requested!r}; use --list or --fetch")
            if release not in selected:
                selected.append(release)
        releases = selected
    if args.list:
        if args.json:
            print(json.dumps([asdict(release) for release in releases], indent=2))
        else:
            for release in releases:
                mismatch = f" (package.json: {release.package_version})" if release.package_version != release.version else ""
                print(f"{release.version:18} {release.tag:20} {release.commit[:12]}{mismatch}")
        return 0
    if not releases:
        raise ValueError("No release tags found; fetch tags or use a repository with release tags")
    if not shutil.which("node"):
        raise ValueError("Node.js is required for the documentation packaging adapter")
    if (args.engine == "docker" and not shutil.which("docker")
            and any(not (args.output / "versions" / release.version / "manifest.json").exists() for release in releases)):
        raise ValueError("Docker is required for historical builds; install Docker or explicitly use --engine local")
    args.cache.mkdir(parents=True, exist_ok=True)
    (args.cache / "npm-install").mkdir(exist_ok=True)
    failures = []
    with output_lock(args.output):
        (args.output / "versions").mkdir(exist_ok=True)
        update_index(args.output, args.base_path, args.site_url)
        for release in releases:
            try:
                build_release(repo, release, args)
                update_index(args.output, args.base_path, args.site_url)
            except (OSError, ValueError, subprocess.CalledProcessError, urllib.error.URLError, tarfile.TarError) as error:
                message = str(error)
                if isinstance(error, subprocess.CalledProcessError) and error.stderr:
                    message += "\n" + error.stderr.strip()
                print(f"FAILED {release.version}: {message}", file=sys.stderr, flush=True)
                failures.append({"version": release.version, "tag": release.tag, "error": message})
        write_json(args.output / "failures.json", failures)
    print(f"Completed: {len(releases) - len(failures)} release(s); {len(failures)} failure(s). Output: {args.output}")
    return 1 if failures else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f"Error: {error}", file=sys.stderr)
        sys.exit(1)
