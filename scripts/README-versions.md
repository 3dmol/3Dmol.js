# Versioned documentation

`generate_versions.py` discovers release tags and builds a separate documentation
snapshot from each tag's source. It uses the documentation generator and template
appropriate to that source, rather than rebuilding old APIs with today's template.
There is no manually maintained list of releases.

By default, output is written into the repository's site root, alongside the
development documentation at `/doc/`:

```text
<repository root>/
  doc/
  versions/
    index.html
    versions.json
    2.5.5/
      manifest.json
      doc/
      build/
      ...
    3.0.0/
      manifest.json
      doc/
      build/
      ...
  archives/
    3dmol-docs-2.5.5.tar.gz
    3dmol-docs-3.0.0.tar.gz
  failures.json
```

Each version includes its matching library and referenced local example assets.
External data services and third-party resources keep their external URLs.
The version index lists generated snapshots. Relative links connect `doc/` and
`versions/`, so the site can be served at the domain root or within a subdirectory.
Archive navigation, stylesheets, and scripts also resolve within that directory.
Include `versions/` when publishing the
site, preserving snapshots already published there. Keep `/doc/` for development
documentation.
The archives preserve each complete snapshot for backup or transfer, and
`failures.json` records builds that need attention.

## Running the builder

Use Python 3.10 or newer, Node.js 24, and Docker. The host's Node runtime packages the output;
Docker supplies the historical build environment for each version. Install the
packaging dependency separately to avoid triggering the current repository's full
build:

```sh
npm install --prefix /tmp/3dmol-docs-tooling --ignore-scripts --no-package-lock jsdom@26.1.0
export NODE_PATH=/tmp/3dmol-docs-tooling/node_modules
```

Run these commands from the repository root:

```sh
# Show the release tags available in this checkout, without building anything.
python3 scripts/generate_versions.py --list

# Build one release using its tag or normalized version.
python3 scripts/generate_versions.py --version 2.5.5

# Build all discovered stable releases, retaining valid existing snapshots.
python3 scripts/generate_versions.py --all

# Refresh remote tags in the isolated cache, then backfill including prereleases.
python3 scripts/generate_versions.py --fetch --all --include-prereleases
```

The default output is the repository root, with snapshots in `versions/`, backups
in `archives/`, and diagnostics in `failures.json`. `--output PATH` selects another
site root; the generator creates those same paths underneath it. The build cache
remains in `tmp/versioned-docs-cache`; use `--cache PATH` to change its location.
`--repo PATH` selects another local source repository. The source checkout is not
switched to historical tags; `--fetch` refreshes the isolated bare cache instead
of modifying the checkout's refs.

For output from the previous default, relocate `versions/`, `archives/`, and
`failures.json` from `tmp/versioned-docs/` into the repository root, preserving any
existing snapshots. Their manifests remain valid, so rebuilding is unnecessary.

For another hosting location, supply `--base-path` and `--site-url` consistently:

```sh
python3 scripts/generate_versions.py --all \
  --output ../3dmol-site \
  --base-path /versions/ \
  --site-url https://3dmol.org
```

`--engine local` is an explicit alternative for environments without Docker. It
uses the installed runtime, so it is useful for inspecting or testing one release
but does not reproduce all historical Node environments. Building all old releases
with a current Node runtime is not a substitute for the Docker build.
`--offline` uses local tags and cached bundles, enables npm's offline mode, and
disables container networking; dependency caches and container images must already
be available.

## Release discovery and historical builds

Tags determine the source commit and published version identity. A leading `v`
is removed for the version directory. Legacy names such as `v1.0` and `v1.01`
retain their historical version spelling after that prefix is removed; `1.01`
is not interpreted as `1.0.1`. Prereleases are excluded from `--all` unless
`--include-prereleases` is specified, and can always be selected explicitly.

Some historical tags have stale or missing `package.json` versions. For example,
tag `2.5.3` contains package version `2.5.2`. The tag remains authoritative, and the
package version is recorded rather than used to reject the release. `--all`
covers discovered Git release tags; an npm release without a corresponding tag
needs an exact source mapping before its documentation can be reproduced.

Build profiles are detected from each extracted source tree. The historical
families include:

| Source layout and configuration | Documentation build |
| --- | --- |
| Releases containing committed documentation | Preserve that release's generated documentation; reuse its library or reconstruct it from the original Grunt sources |
| Early JavaScript releases under `3Dmol/` | JSDoc 3 with the bundled `3Dmol-doc-template`, originally invoked through Grunt or Gulp |
| TypeScript releases using `better-docs` | JSDoc 4 with the historical template and TypeScript plugin |
| Releases using `clean-jsdoc-theme` | JSDoc 4 with that release's theme and TypeScript plugin |
| Releases with a local `jsdoc/` publisher | The release's local publisher and its dependencies |

Source layout matters as well as version: `2.0.0-rc.1`, for example, places its
package under `packages/3Dmol/`. Dependency versions and any compatibility
adjustments belong to the build recipe. Historical lockfiles should retain their
resolved Git dependency commits even when `package.json` names a moving branch.
For legacy Grunt/Gulp releases without a lockfile, `doc_versions.json` pins
JSDoc 3.6.7, TaffyDB 2.6.2, and Underscore 1.13.1. These are the versions in the
1.8.0 lockfile, whose template is identical to 1.3.7's. The pins prevent open-ended
JSDoc ranges from selecting an incompatible major version and explicitly supply
the template's imports. The temporary package changes are recorded and restored
after installation; the reconstructed lockfile accompanies the snapshot. Locked
releases continue to use their original dependency resolutions.
The earliest Grunt releases require separate WebGL and API concatenation steps.
The builder follows those prerequisites and corrects the historical
`3Dmol/3Dmol.js` input to the tracked `3Dmol/3dmol.js` spelling. Both the source
lists and the correction are recorded in the build manifest. This also supplies
the missing library for 1.0.2 without reinstalling dependencies or regenerating
its committed documentation. Reconstructed libraries use the original source
order and provide an unminified `3Dmol-min.js` alias for historical example URLs.
The 3.0.0 build temporarily pins its `glob` override to the already locked version
to avoid npm resolving a newer override during `npm ci`. This adjustment is
recorded in the manifest; the original package file is restored and the lockfile
is preserved.
If that publisher's required license sidecar is absent, the builder reconstructs
it from the release and production-dependency notices and records those sources.
For the `better-docs` 2.7.2 theme used by 2.0.0–2.0.3, the builder temporarily
conditions the component-script include on actual component doclets. The theme
otherwise requests `doc/build/entry.js` even when its component bundler produces
nothing. The original template is restored after rendering, and genuinely missing
component bundles still fail packaging validation.
The same theme includes CSS for an optional landing page whose images were never
shipped. When that landing page is disabled, only its missing-image rules are
removed from generated CSS; active documentation styles remain unchanged.

Ordinary build runs treat existing snapshots as immutable. They are reused when their source identity,
hosting URL, and recorded file checksums match. The build recipe digest is
recorded for provenance; changing the builder does not rebuild an accepted
snapshot. Keep the generated metadata with the snapshot so later runs can verify
it. A backfill continues after an individual version fails and exits
unsuccessfully if any requested build failed; inspect its output before
publishing the successful snapshots. A failed build must not be presented as a
successfully generated version.

## Automation and publishing

The **Versioned documentation** GitHub Actions workflow runs when a release is
published. It checks out the current default branch's builder and generates only
the released tag. A manual run accepts a version or `all` for a backfill, with an
option to include prereleases. It does not rebuild every release on ordinary
source pushes.

The workflow uploads the generated site as an artifact, including successful
outputs when part of a backfill fails. It does not deploy to the web server.
Actions artifacts have a retention limit, so copy accepted snapshots to permanent
hosting and backup storage before they expire. When adding one release to an
existing site, preserve the other version directories and regenerate the index
from the complete staging site; do not replace the whole version archive with a
single-release artifact.

After combining accepted snapshots in the same staging directory, rebuild
`versions/index.html` and `versions/versions.json` without running any historical
builds:

```sh
python3 scripts/generate_versions.py --index-only
```

The current documentation's **Versions** menu and release-documentation link
use relative paths to `versions/index.html`, outside the current documentation
tree. The paths are calculated separately for each page depth. The HTML index
and `versions.json` also use relative release links; resolve JSON URLs against
the URL of `versions.json`. Canonical metadata retains the configured public URL.

To apply updated packaging rules to existing snapshots without installing old
dependencies or rebuilding their documentation, run:

```sh
python3 scripts/generate_versions.py --repackage
```

This explicit action verifies each snapshot, keeps its source/build provenance,
updates packaged links and checksums, and regenerates its archive and the index.
Previous snapshots are backed up under `tmp/versioned-docs-cache/repackage-backups/`.
Failures are recorded separately in `repackage-failures.json`, preserving the
historical build report in `failures.json`. Ordinary `--all` runs continue to reuse
existing snapshots; repeating `--repackage` skips snapshots already packaged with
the current adapter.

To preview the default layout locally, serve the repository root and open
`http://localhost:8000/versions/`:

```sh
python3 -m http.server 8000
```

Before publishing, check a version's API page, tutorial navigation, and a live
example. Assets and executable example scripts should stay with that version,
including in old documentation that originally linked to the changing development
bundle.

## Tests

The orchestration tests use temporary repositories and do not need Docker:

```sh
python3 -m unittest discover -s tests/python -p 'test_generate_versions.py'
```

With the repository's development dependencies installed, run the build-profile,
packaging, and documentation regression tests:

```sh
node node_modules/jest/bin/jest.js tests/jsdoc --runInBand
```

A real historical build is a separate integration check and needs the selected
runtime, dependency downloads, and Docker when using the default engine.
