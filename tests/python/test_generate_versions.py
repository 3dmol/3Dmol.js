"""Release discovery and publishing tests using disposable repositories."""

import base64
import contextlib
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch


SCRIPT = Path(__file__).resolve().parents[2] / "scripts/generate_versions.py"
SPEC = importlib.util.spec_from_file_location("generate_versions", SCRIPT)
versions = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = versions
SPEC.loader.exec_module(versions)


class TemporaryRepository(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)
        self.repo = self.directory / "repo"
        self.repo.mkdir()
        self.git("init", "-q")
        self.git("config", "user.name", "Documentation test")
        self.git("config", "user.email", "docs-test@example.invalid")

    def git(self, *args):
        return versions.git(self.repo, *args)

    def commit(self, version="1.0.0", workspace=False):
        root = self.repo / "packages/3Dmol" if workspace else self.repo
        root.mkdir(parents=True, exist_ok=True)
        (root / "package.json").write_text(json.dumps({"name": "3dmol", "version": version}))
        if workspace:
            (self.repo / "package.json").write_text('{"private":true,"workspaces":["packages/*"]}')
        self.git("add", ".")
        self.git("commit", "-qm", "Fixture release", "--allow-empty")
        return self.git("rev-parse", "HEAD")

    def snapshot(self, release, output, base_path="/versions/"):
        destination = output / "versions" / release.version
        (destination / "doc").mkdir(parents=True)
        (destination / "doc/index.html").write_text("<h1>Documentation</h1>")
        # Nested manifests are assets too, and must be covered by integrity checks.
        (destination / "doc/manifest.json").write_text('{"asset":true}')
        manifest = {
            "schemaVersion": 1, "version": release.version, "tag": release.tag,
            "sourceCommit": release.commit, "packageVersion": release.package_version,
            "prerelease": release.prerelease, "basePath": base_path,
            "siteUrl": "https://3dmol.org", "files": versions.file_hashes(destination),
        }
        versions.write_json(destination / "manifest.json", manifest)
        return destination, manifest


class DiscoveryTests(TemporaryRepository):
    def test_discovers_numeric_order_aliases_and_stale_package_versions(self):
        commit = self.commit("2.5.2")
        for tag in ("2.5.3", "v2.5.3", "2.9.0", "2.10.0", "2.11.0-rc.2", "2.11.0-rc.10", "notes"):
            self.git("tag", tag)
        self.git("tag", "-a", "3.0.0", "-m", "Annotated release")
        releases = versions.discover_releases(self.repo)
        self.assertEqual([r.version for r in releases], ["3.0.0", "2.10.0", "2.9.0", "2.5.3"])
        self.assertEqual(releases[0].commit, commit)
        self.assertEqual(releases[-1].aliases, ["2.5.3", "v2.5.3"])
        self.assertEqual(releases[-1].package_version, "2.5.2")
        all_releases = versions.discover_releases(self.repo, include_prereleases=True)
        self.assertEqual([r.version for r in all_releases][1:3], ["2.11.0-rc.10", "2.11.0-rc.2"])

    def test_preserves_legacy_tag_spellings(self):
        self.commit("1.0")
        for tag in ("v1.0", "v1.01", "v1.2.0"):
            self.git("tag", tag)
        releases = versions.discover_releases(self.repo)
        self.assertEqual({r.version for r in releases}, {"1.0", "1.01", "1.2.0"})

    def test_conflicting_normalized_tags_are_rejected(self):
        self.commit()
        self.git("tag", "1.0.0")
        self.commit("1.0.1")
        self.git("tag", "v1.0.0")
        with self.assertRaisesRegex(ValueError, "different commits"):
            versions.discover_releases(self.repo)

    def test_workspace_package_is_used(self):
        self.commit("2.0.0-rc.1", workspace=True)
        self.git("tag", "2.0.0-rc.1")
        self.assertEqual(versions.discover_releases(self.repo, True)[0].package_version, "2.0.0-rc.1")

    def test_fetch_uses_a_separate_repository(self):
        self.commit()
        self.git("tag", "1.0.0")
        remote = self.directory / "remote"
        subprocess.run(["git", "clone", "-q", str(self.repo), str(remote)], check=True)
        versions.git(remote, "tag", "1.1.0")
        self.git("remote", "add", "origin", str(remote))
        cache = self.directory / "cache"
        cache.mkdir()
        mirror = versions.refresh_tags(self.repo, cache, "origin")
        self.assertEqual(self.git("tag"), "1.0.0")
        self.assertEqual({r.version for r in versions.discover_releases(mirror)}, {"1.0.0", "1.1.0"})

    def test_list_does_not_create_output_or_change_checkout(self):
        self.commit()
        self.git("tag", "1.0.0")
        before = self.git("status", "--porcelain")
        output = self.directory / "output"
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            self.assertEqual(versions.main(["--list", "--json", "--repo", str(self.repo), "--output", str(output)]), 0)
        self.assertEqual(json.loads(buffer.getvalue())[0]["version"], "1.0.0")
        self.assertFalse(output.exists())
        self.assertEqual(self.git("status", "--porcelain"), before)


class ArchiveTests(TemporaryRepository):
    def make_archive(self, name, contents=b"test", link=None):
        archive = self.directory / "test.tar.gz"
        with tarfile.open(archive, "w:gz") as tar:
            info = tarfile.TarInfo(name)
            if link is not None:
                info.type = tarfile.SYMTYPE
                info.linkname = link
                tar.addfile(info)
            else:
                info.size = len(contents)
                tar.addfile(info, io.BytesIO(contents))
        return archive

    def test_extract_rejects_traversal_and_external_symlinks(self):
        with self.assertRaisesRegex(ValueError, "Unsafe archive entry"):
            versions.safe_extract(self.make_archive("../escaped"), self.directory / "output")
        with self.assertRaisesRegex(ValueError, "Unsafe archive link"):
            versions.safe_extract(self.make_archive("link", link="../../escaped"), self.directory / "output")
        self.assertFalse((self.directory / "escaped").exists())

    def test_export_omits_only_deployment_symlink(self):
        self.commit()
        (self.repo / "learning-environment").mkdir()
        (self.repo / "learning-environment/static").symlink_to("../..")
        self.git("add", ".")
        self.git("commit", "-qm", "Deployment symlink")
        destination = self.directory / "source"
        versions.export_source(self.repo, self.git("rev-parse", "HEAD"), destination)
        self.assertTrue((destination / "package.json").is_file())
        self.assertFalse((destination / "learning-environment/static").exists())

    def test_extraction_checks_symlink_chains_without_python_data_filter(self):
        archive = self.directory / "links.tar"
        with tarfile.open(archive, "w") as tar:
            for name, target in (("a", "."), ("a/b", "..")):
                info = tarfile.TarInfo(name)
                info.type = tarfile.SYMTYPE
                info.linkname = target
                tar.addfile(info)
            info = tarfile.TarInfo("a/b/escaped")
            info.size = 4
            tar.addfile(info, io.BytesIO(b"test"))
        # Emulate the older unfiltered default even when these tests run on 3.14.
        extraction_filter = getattr(tarfile, "fully_trusted_filter", lambda member, _: member)
        with patch.object(tarfile, "data_filter", None, create=True), \
                patch.object(tarfile.TarFile, "extraction_filter", staticmethod(extraction_filter), create=True):
            with self.assertRaisesRegex(ValueError, "Unsafe archive link"):
                versions.safe_extract(archive, self.directory / "output")
        self.assertFalse((self.directory / "escaped").exists())

    def test_npm_bundle_is_integrity_checked_and_reusable_offline(self):
        data = self.make_archive("package/build/3Dmol-min.js", b"release library").read_bytes()
        metadata = {"version": "1.0.0", "dist": {
            "tarball": "https://registry.npmjs.org/3dmol/-/3dmol-1.0.0.tgz",
            "integrity": "sha512-" + base64.b64encode(hashlib.sha512(data).digest()).decode(),
        }}
        cache = self.directory / "cache"
        with patch.object(versions, "read_url", side_effect=[json.dumps(metadata).encode(), data]):
            bundle, warning = versions.npm_bundles("1.0.0", cache)
        self.assertIsNone(warning)
        self.assertEqual((bundle / "3Dmol-min.js").read_bytes(), b"release library")
        with patch.object(versions, "read_url", side_effect=AssertionError("Unexpected download")):
            self.assertEqual(versions.npm_bundles("1.0.0", cache, offline=True)[0], bundle)
        (cache / "bundles/1.0.0/package.tgz").write_bytes(b"corrupt")
        with self.assertRaisesRegex(ValueError, "integrity check failed"):
            versions.npm_bundles("1.0.0", cache, offline=True)

    def test_legacy_versions_are_never_resolved_as_npm_ranges(self):
        with patch.object(versions, "read_url", side_effect=AssertionError("Unexpected registry range lookup")):
            for version in ("1.0", "1.01"):
                bundle, warning = versions.npm_bundles(version, self.directory / "cache")
                self.assertIsNone(bundle)
                self.assertIn("Legacy tag", warning)


class PublishingTests(TemporaryRepository):
    def setUp(self):
        super().setUp()
        self.commit_sha = self.commit()
        self.release = versions.Release("1.0.0", "v1.0.0", self.commit_sha, ["v1.0.0"], False, "1.0.0")
        self.output = self.directory / "output"

    def test_base_path_normalization_matches_packager(self):
        for supplied, expected in (("//versions/", "/versions/"), ("/a//versions", "/a/versions/"), ("/", "/")):
            self.assertEqual(versions.parse_args(["--list", "--base-path", supplied]).base_path, expected)

    def test_reuse_requires_matching_identity_urls_and_assets(self):
        destination, manifest = self.snapshot(self.release, self.output)
        self.assertEqual(versions.existing_snapshot(destination, self.release, "/versions/", "https://3dmol.org"), manifest)
        with self.assertRaisesRegex(ValueError, "hosting URL"):
            versions.existing_snapshot(destination, self.release, "/archive/", "https://3dmol.org")
        different = versions.Release("1.0.0", "v1.0.0", "f" * 40, ["v1.0.0"], False)
        with self.assertRaisesRegex(ValueError, "source identity"):
            versions.existing_snapshot(destination, different, "/versions/", "https://3dmol.org")
        (destination / "doc/manifest.json").write_text("changed nested asset")
        with self.assertRaisesRegex(ValueError, "integrity check"):
            versions.existing_snapshot(destination, self.release, "/versions/", "https://3dmol.org")

    def test_index_lists_complete_snapshots_and_stable_latest(self):
        self.snapshot(self.release, self.output)
        prerelease = versions.Release("2.0.0-rc.1", "2.0.0-rc.1", self.commit_sha, ["2.0.0-rc.1"], True)
        self.snapshot(prerelease, self.output)
        incomplete = self.output / "versions/.staging-incomplete/ignored"
        incomplete.mkdir(parents=True)
        versions.write_json(incomplete / "manifest.json", {"version": "ignored"})
        versions.update_index(self.output, "/versions/")
        index = json.loads((self.output / "versions/versions.json").read_text())
        self.assertEqual(index["latest"], "1.0.0")
        self.assertEqual([entry["version"] for entry in index["versions"]], ["2.0.0-rc.1", "1.0.0"])
        self.assertIn('href="1.0.0/doc/index.html"', (self.output / "versions/index.html").read_text())

    def test_index_only_does_not_require_git_node_or_docker(self):
        self.snapshot(self.release, self.output)
        with patch.object(versions, "discover_releases", side_effect=AssertionError("Unexpected discovery")):
            self.assertEqual(versions.main(["--index-only", "--output", str(self.output)]), 0)
        self.assertTrue((self.output / "versions/index.html").exists())

    def test_failed_release_does_not_hide_successes_or_existing_versions(self):
        self.snapshot(self.release, self.output)
        newer = versions.Release("1.1.0", "1.1.0", self.commit_sha, ["1.1.0"], False)
        failed = versions.Release("1.2.0", "1.2.0", self.commit_sha, ["1.2.0"], False)

        def build(repo, release, args):
            if release == failed:
                raise ValueError("fixture build failed")
            return self.snapshot(release, args.output)[1]

        with patch.object(versions, "discover_releases", return_value=[failed, newer]), \
                patch.object(versions, "build_release", side_effect=build), \
                patch.object(versions.shutil, "which", return_value="node"), \
                contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            status = versions.main(["--all", "--repo", str(self.repo), "--engine", "local",
                                    "--output", str(self.output), "--cache", str(self.directory / "cache")])
        self.assertEqual(status, 1)
        index = json.loads((self.output / "versions/versions.json").read_text())
        self.assertEqual([entry["version"] for entry in index["versions"]], ["1.1.0", "1.0.0"])
        self.assertEqual(json.loads((self.output / "failures.json").read_text())[0]["version"], "1.2.0")

    def test_index_is_created_even_when_every_requested_build_fails(self):
        with patch.object(versions, "discover_releases", return_value=[self.release]), \
                patch.object(versions, "build_release", side_effect=ValueError("fixture build failed")), \
                patch.object(versions.shutil, "which", return_value="node"), \
                contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            status = versions.main(["--all", "--repo", str(self.repo), "--engine", "local",
                                    "--output", str(self.output), "--cache", str(self.directory / "cache")])
        self.assertEqual(status, 1)
        self.assertTrue((self.output / "versions/index.html").is_file())
        self.assertEqual(json.loads((self.output / "versions/versions.json").read_text())["versions"], [])


if __name__ == "__main__":
    unittest.main()
