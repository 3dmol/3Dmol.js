#!/usr/bin/env node
'use strict';

// Run only in a disposable release checkout. The orchestrator chooses the
// container; this file also supports an explicitly requested local build.
const fs = require('node:fs');
const path = require('node:path');
const { createRequire } = require('node:module');
const { spawnSync } = require('node:child_process');
const vm = require('node:vm');
const profiles = require('./doc_versions.json');

function readJson(file) {
    return JSON.parse(fs.readFileSync(file, 'utf8'));
}

function inspectSource(source, requestedProfile) {
    source = path.resolve(source);
    const packageRoot = ['.', 'packages/3Dmol'].find(relative =>
        fs.existsSync(path.join(source, relative, 'jsdoc.conf.json')));
    if (!packageRoot) throw new Error(`No supported documentation layout in ${source}`);
    const root = path.join(source, packageRoot);
    const config = readJson(path.join(root, 'jsdoc.conf.json'));
    const template = config.opts?.template || '';
    let profile = requestedProfile;
    if (!profile) {
        if (fs.existsSync(path.join(root, 'doc/index.html'))) profile = 'archived-output';
        else if (fs.existsSync(path.join(root, 'jsdoc/publish.js'))) profile = 'modern-adapter';
        else if (template.includes('clean-jsdoc-theme')) profile = 'jsdoc4-clean-theme';
        else if (template.includes('better-docs')) profile = 'jsdoc4-better-docs';
        else if (fs.existsSync(path.join(root, '3Dmol')) && fs.existsSync(path.join(root, 'gulpfile.js'))) profile = 'legacy-gulp';
        else if (fs.existsSync(path.join(root, '3Dmol')) && fs.existsSync(path.join(root, 'Gruntfile.js'))) profile = 'legacy-grunt';
        else throw new Error(`Unknown documentation pipeline in ${root}; choose --profile explicitly`);
    }
    if (!Object.prototype.hasOwnProperty.call(profiles.profiles, profile)) throw new Error(`Unknown build profile: ${profile}`);
    return {
        profile,
        image: profiles.profiles[profile].image,
        packageRoot,
        sourceDirectory: fs.existsSync(path.join(root, 'src')) ? 'src' : '3Dmol',
        packageVersion: readJson(path.join(root, 'package.json')).version || null
    };
}

function buildEnvironment(cwd) {
    const env = Object.fromEntries(Object.entries(process.env).filter(([name]) =>
        !/(?:TOKEN|SECRET|PASSWORD|CREDENTIAL|PRIVATE_KEY|ACCESS_KEY|AUTH_SOCK)/i.test(name)
        && !/^GIT_|^npm_config_(?:userconfig|globalconfig)$/i.test(name)));
    return {
        ...env,
        npm_config_userconfig: path.join(cwd, '.doc-build-empty-user-npmrc'),
        npm_config_globalconfig: path.join(cwd, '.doc-build-empty-global-npmrc'),
        npm_config_audit: 'false', npm_config_fund: 'false',
        PUPPETEER_SKIP_DOWNLOAD: 'true', PUPPETEER_SKIP_CHROMIUM_DOWNLOAD: 'true',
        GIT_CONFIG_GLOBAL: '/dev/null', GIT_CONFIG_SYSTEM: '/dev/null',
        GIT_TERMINAL_PROMPT: '0',
        GIT_CONFIG_COUNT: '3',
        GIT_CONFIG_KEY_0: 'url.https://github.com/.insteadOf',
        GIT_CONFIG_VALUE_0: 'ssh://git@github.com/',
        GIT_CONFIG_KEY_1: 'url.https://github.com/.insteadOf',
        GIT_CONFIG_VALUE_1: 'git@github.com:',
        GIT_CONFIG_KEY_2: 'url.https://github.com/.insteadOf',
        GIT_CONFIG_VALUE_2: 'git://github.com/'
    };
}

function run(command, args, cwd, commands) {
    commands.push({ command, args, cwd });
    process.stderr.write(`+ ${command} ${args.join(' ')}\n`);
    const result = spawnSync(command, args, { cwd, stdio: 'inherit', env: buildEnvironment(cwd) });
    if (result.error) throw result.error;
    if (result.status !== 0) throw new Error(`${command} exited with ${result.status ?? result.signal}`);
}

function installDependencies(root, locked, commands, manifest, profile) {
    const packageFile = path.join(root, 'package.json');
    const original = fs.readFileSync(packageFile, 'utf8');
    const pkg = JSON.parse(original);
    const lockFile = path.join(root, 'package-lock.json');
    const originalLock = locked ? fs.readFileSync(lockFile, 'utf8') : null;
    const lock = locked ? JSON.parse(originalLock) : null;
    const adjustments = [];
    // Unlocked legacy releases either omit JSDoc or allow all newer majors.
    // Their bundled template requires the JSDoc 3 API and these direct imports.
    // Use the compatible toolchain recorded by the later, identical template.
    if (!locked) {
        const pins = profiles.profiles[profile]?.unlockedDevDependencies || {};
        for (const [name, version] of Object.entries(pins)) {
            const field = Object.prototype.hasOwnProperty.call(pkg.dependencies || {}, name)
                ? 'dependencies' : 'devDependencies';
            pkg[field] ||= {};
            const previous = pkg[field][name] ?? null;
            if (previous === version) continue;
            pkg[field][name] = version;
            adjustments.push({
                file: 'package.json', field: `${field}.${name}`, from: previous, to: version, temporary: true,
                reason: 'Use the legacy template toolchain when no historical lockfile exists.'
            });
        }
    }
    // The 3.0.0 lock retains nested pre-override glob versions. Recent npm
    // re-resolves this range during ci, then rejects the unchanged locked root.
    // Freeze this known combination to its original resolution for installation.
    const globOverride = 'glob@>=9 <14.0.2';
    const adjust = pkg.overrides?.[globOverride] === '^14.0.5'
        && lock?.packages?.['node_modules/glob']?.version === '14.0.6';
    if (adjust) {
        pkg.overrides[globOverride] = '14.0.6';
        adjustments.push({
            file: 'package.json', field: `overrides.${globOverride}`,
            from: '^14.0.5', to: '14.0.6', temporary: true,
            reason: 'Prevent npm ci from re-resolving the override beyond its original locked version.'
        });
    }
    if (adjustments.length) {
        manifest.installAdjustments = adjustments;
        fs.writeFileSync(packageFile, JSON.stringify(pkg, null, 2) + '\n');
    }
    try {
        run('npm', [locked ? 'ci' : 'install', '--ignore-scripts', '--no-audit', '--no-fund'], root, commands);
        if (locked && fs.readFileSync(lockFile, 'utf8') !== originalLock) {
            throw new Error('npm ci changed the original release lockfile');
        }
    } finally {
        if (adjustments.length) fs.writeFileSync(packageFile, original);
    }
}

function resolveFrom(root, request) {
    return require.resolve(request, { paths: [root] });
}

function versionOf(root, name) {
    try { return readJson(resolveFrom(root, `${name}/package.json`)).version; }
    catch {
        // Some modern templates do not export package.json. Locate their
        // metadata using Node's package search order without loading the template.
        for (const directory of createRequire(path.join(root, 'package.json')).resolve.paths(name) || []) {
            const file = path.join(directory, name, 'package.json');
            if (fs.existsSync(file)) return readJson(file).version || null;
        }
        return null;
    }
}

function usesPublisherHook(root, hook) {
    const publisher = path.join(root, 'jsdoc/publish.js');
    return fs.existsSync(publisher) && fs.readFileSync(publisher, 'utf8').includes(hook);
}

function ensureLicenseSidecar(root, min) {
    const tutorial = path.join(root, 'jsdoc/tutorial-examples.js');
    if (!usesPublisherHook(root, 'prepareTutorialExamples') || !fs.existsSync(tutorial)
        || !fs.readFileSync(tutorial, 'utf8').includes('build/3Dmol-min.js.LICENSE.txt')
        || fs.existsSync(min + '.LICENSE.txt')) return null;
    // Some release webpack configurations emit no extracted-comment sidecar,
    // although their documentation publisher requires one. Retain the available
    // release and runtime-dependency notices, without claiming an original file.
    const files = new Set();
    function collect(directory, excluded) {
        for (const entry of fs.readdirSync(directory, { withFileTypes: true })) {
            const file = path.join(directory, entry.name);
            if (entry.isDirectory() && !excluded.has(entry.name)) collect(file, excluded);
            else if (entry.isFile() && /^(?:licen[cs]e|copying|notice)(?:[._-].*)?$/i.test(entry.name)) files.add(file);
        }
    }
    collect(root, new Set(['node_modules', 'doc', 'build', '.git']));
    const visited = new Set();
    function collectDependencies(directory) {
        const pkg = readJson(path.join(directory, 'package.json'));
        for (const name of Object.keys({ ...pkg.dependencies, ...pkg.optionalDependencies })) {
            const directories = createRequire(path.join(directory, 'package.json')).resolve.paths(name) || [];
            const dependency = directories.map(base => path.join(base, name))
                .find(base => fs.existsSync(path.join(base, 'package.json')));
            if (!dependency || visited.has(dependency)) continue;
            visited.add(dependency);
            collect(dependency, new Set(['node_modules', '.git']));
            collectDependencies(dependency);
        }
    }
    collectDependencies(root);
    if (!files.size) throw new Error('Cannot reconstruct the required documentation license sidecar: no release license material');
    const sources = [...files].sort();
    fs.writeFileSync(min + '.LICENSE.txt',
        'Reconstructed documentation-build license notes; this is not the original distribution sidecar.\n\n'
        + sources.map(file => `--- ${path.relative(root, file)} ---\n${fs.readFileSync(file, 'utf8')}\n`).join('\n'));
    return {
        kind: 'reconstructed-license-sidecar', file: path.relative(root, min + '.LICENSE.txt'),
        sources: sources.map(file => path.relative(root, file))
    };
}

function copyBundles(directory, root) {
    if (!directory) return [];
    directory = path.resolve(directory);
    if (!fs.statSync(directory).isDirectory()) throw new Error('Bundle directory must be a directory');
    // Accept a flat build directory or an extracted npm package's root.
    if (fs.existsSync(path.join(directory, 'build'))) directory = path.join(directory, 'build');
    const output = path.join(root, 'build');
    fs.mkdirSync(output, { recursive: true });
    const copied = [];
    for (const entry of fs.readdirSync(directory, { withFileTypes: true })) {
        if (!entry.isFile() || !/\.(?:js|map|txt)$/.test(entry.name)) continue;
        fs.copyFileSync(path.join(directory, entry.name), path.join(output, entry.name));
        copied.push(entry.name);
    }
    return copied;
}

function expandSources(root, patterns, globSync) {
    const files = [];
    for (const pattern of patterns) {
        const exclude = pattern.startsWith('!');
        const matches = globSync(exclude ? pattern.slice(1) : pattern, { cwd: root, nodir: true });
        if (!exclude && matches.length === 0) throw new Error(`Missing legacy bundle input: ${pattern}`);
        for (const file of matches) {
            const index = files.indexOf(file);
            if (exclude && index >= 0) files.splice(index, 1);
            else if (!exclude && index < 0) files.push(file);
        }
    }
    return files;
}

function concatenateLegacy(root, profile) {
    const requireRelease = createRequire(path.join(root, 'package.json'));
    // Older npm trees keep glob inside Grunt rather than at the release root.
    // Resolve through its actual consumer, also avoiding an unrelated glob in
    // the current checkout when a local build lives beneath this repository.
    const requireGlob = profile === 'legacy-grunt'
        ? createRequire(requireRelease.resolve('grunt')) : requireRelease;
    const glob = requireGlob('glob');
    const globSync = glob.sync || glob.globSync;
    let patterns;
    const adjustments = [];
    const concatenations = [];
    const sourceNames = fs.readdirSync(path.join(root, '3Dmol'));
    const fixEntryCase = !sourceNames.includes('3Dmol.js') && sourceNames.includes('3dmol.js');
    let correctedEntryCase = false;
    const expand = sources => expandSources(root, sources.map(pattern => {
        // The earliest Gruntfiles used this spelling even though Git tracked
        // the lowercase file. Normalize before globbing so case-insensitive
        // hosts also deduplicate it against the later 3Dmol/*.js pattern.
        if (fixEntryCase && pattern === '3Dmol/3Dmol.js') {
            correctedEntryCase = true;
            return '3Dmol/3dmol.js';
        }
        return pattern;
    }), globSync);
    if (profile === 'legacy-grunt') {
        let config;
        // Read the original source ordering without loading plugins or invoking
        // Closure, tests, Python, or the old all-in-one build task.
        requireRelease('./Gruntfile.js')({
            initConfig(value) { config = value; },
            file: { readJSON(file) { return readJson(path.join(root, file)); } },
            registerTask() {}, loadNpmTasks() {}
        });
        const targets = Object.values(config?.concat || {}).filter(value => value?.src && value?.dest);
        const core = targets.find(target => /3Dmol-pre\.js$/.test(target.dest));
        const complete = targets.find(target => /(?:^|\/)3Dmol\.js$/.test(target.dest));
        if (!core || !complete) throw new Error('Unsupported Grunt concatenation layout; supply published bundles');
        const built = new Set();
        const active = new Set();
        const buildTarget = target => {
            if (built.has(target.dest)) return;
            if (active.has(target.dest)) throw new Error(`Circular Grunt concatenation: ${target.dest}`);
            active.add(target.dest);
            for (const input of target.src) {
                // Follow only required concatenation targets. In particular,
                // early releases build WebGL separately from the main API.
                const dependency = targets.find(candidate => candidate.dest === input);
                if (dependency) buildTarget(dependency);
            }
            const inputs = expand(target.src);
            const output = path.join(root, target.dest);
            fs.mkdirSync(path.dirname(output), { recursive: true });
            fs.writeFileSync(output, inputs.map(file => fs.readFileSync(path.join(root, file), 'utf8')).join('\n'));
            concatenations.push({ output: target.dest, inputs });
            active.delete(target.dest);
            built.add(target.dest);
        };
        buildTarget(complete);
        patterns = complete.src;
    } else {
        const file = path.join(root, 'gulpfile.js');
        const context = {
            require: requireRelease, exports: {}, module: { exports: {} },
            console, __dirname: root, __filename: file
        };
        vm.runInNewContext(fs.readFileSync(file, 'utf8'), context, { filename: file });
        if (!Array.isArray(context.coresrc) || !Array.isArray(context.extsrc)) {
            throw new Error('Unsupported Gulp concatenation layout; supply published bundles');
        }
        patterns = [...(context.jqsrc || []), ...context.extsrc, ...context.coresrc, ...(context.uisrc || [])];
    }
    const files = expand(patterns);
    const library = files.map(file => fs.readFileSync(path.join(root, file), 'utf8')).join('\n');
    const directory = path.join(root, 'build');
    fs.mkdirSync(directory, { recursive: true });
    fs.writeFileSync(path.join(directory, '3Dmol.js'), library);
    fs.writeFileSync(path.join(directory, '3Dmol-min.js'), library);
    if (correctedEntryCase) adjustments.push('Corrected the historical Grunt input 3Dmol/3Dmol.js to the tracked filename 3Dmol/3dmol.js.');
    adjustments.push('Generated an unminified library using the release build source order; 3Dmol-min.js is an unminified alias for historical example URLs.');
    return { kind: 'legacy-concatenation', inputs: files, ...(concatenations.length ? { concatenations } : {}), adjustments };
}

function ensureBundles(root, profile, commands) {
    const min = path.join(root, 'build/3Dmol-min.js');
    if (fs.existsSync(min)) {
        const adjustment = ensureLicenseSidecar(root, min);
        return { kind: 'existing', ...(adjustment ? { adjustments: [adjustment] } : {}) };
    }
    if (profile.startsWith('legacy-')) return concatenateLegacy(root, profile);
    if (profile === 'archived-output') {
        // Some early tags committed their documentation and Grunt dependencies,
        // but no viewer bundle. Build only the library from that same release.
        if (fs.existsSync(path.join(root, '3Dmol')) && fs.existsSync(path.join(root, 'Gruntfile.js'))) {
            return concatenateLegacy(root, 'legacy-grunt');
        }
        throw new Error('Archived documentation has no matching library; supply --bundle-dir');
    }
    const webpack = resolveFrom(root, 'webpack-cli/bin/cli.js');
    const config = fs.existsSync(path.join(root, 'webpack.prod.js')) ? 'webpack.prod.js' : 'webpack.config.js';
    if (!fs.existsSync(path.join(root, config))) throw new Error('No supported library build; supply --bundle-dir');
    run(process.execPath, [webpack, '--config', config, '--mode', 'production'], root, commands);
    if (!fs.existsSync(min)) throw new Error('Library build did not produce build/3Dmol-min.js');
    const adjustment = ensureLicenseSidecar(root, min);
    return { kind: 'webpack', config, ...(adjustment ? { adjustments: [adjustment] } : {}) };
}

function validatePublisherOutput(root) {
    if (usesPublisherHook(root, 'prepareRuntime') && fs.existsSync(path.join(root, 'jsdoc/runtime.js'))) {
        const assets = path.join(root, 'doc/_assets');
        if (!fs.existsSync(assets) || !fs.readdirSync(assets).some(file => /^runtime-[a-f0-9]+\.js$/.test(file))) {
            throw new Error('Documentation publisher did not emit its runtime bundle');
        }
    }
    if (usesPublisherHook(root, 'prepareTutorialExamples') && fs.existsSync(path.join(root, 'jsdoc/tutorial-examples.js'))) {
        const tutorial = fs.readFileSync(path.join(root, 'jsdoc/tutorial-examples.js'), 'utf8');
        for (const asset of ['tutorial.js', '3Dmol-min.js.LICENSE.txt']) {
            if (tutorial.includes(`'${asset}'`) && !fs.existsSync(path.join(root, 'doc/_assets', asset))) {
                throw new Error(`Documentation publisher did not emit its required ${asset}`);
            }
        }
    }
}

function documentationArguments(root, info) {
    const args = ['-c', 'jsdoc.conf.json', '-d', 'doc'];
    if (info.profile.startsWith('legacy-')) {
        args.push('-t', '3Dmol-doc-template', '-u', 'tutorials');
        for (const directory of ['3Dmol', ...(info.profile === 'legacy-gulp' ? ['3Dmol/ui'] : [])]) {
            const absolute = path.join(root, directory);
            if (!fs.existsSync(absolute)) continue;
            args.push(...fs.readdirSync(absolute).filter(file => file.endsWith('.js')).sort()
                .map(file => path.join(directory, file)));
        }
    } else args.push(info.sourceDirectory);
    const readme = ['doc.md', 'README.md'].find(file => fs.existsSync(path.join(root, file)));
    if (readme) args.push(readme);
    return args;
}

function prepareDocumentationTemplate(source, root, profile, manifest) {
    if (profile !== 'jsdoc4-better-docs') return () => {};
    const packageFile = resolveFrom(root, 'better-docs/package.json');
    if (readJson(packageFile).version !== '2.7.2') return () => {};
    const head = path.join(path.dirname(packageFile), 'tmpl/head.tmpl');
    const original = fs.readFileSync(head, 'utf8');
    const include = '<script src="./build/entry.js"></script>';
    if (!original.includes(include)) return () => {};
    const relative = path.relative(fs.realpathSync(source), fs.realpathSync(head));
    if (relative === '..' || relative.startsWith('..' + path.sep) || path.isAbsolute(relative)) {
        throw new Error('Historical template must be installed inside the disposable release checkout');
    }
    // This theme skips its component bundler when there are no component
    // doclets, but its head template still requests the nonexistent entry.js.
    // Use the same predicate as the publisher so real component bundles remain
    // required. Restore the installed template even if JSDoc fails.
    const conditional = "<?js if (this.find({kind: 'class', component: {isUndefined: false}}).length) { ?>\n"
        + include + '\n<?js } ?>';
    fs.writeFileSync(head, original.replace(include, conditional));
    manifest.documentationAdjustments = [{
        kind: 'better-docs-optional-component-entry', file: relative, temporary: true,
        reason: 'Include the component bundle only when the publisher has component doclets.'
    }];
    return () => fs.writeFileSync(head, original);
}

function finishDocumentationAssets(root, profile, manifest) {
    if (profile !== 'jsdoc4-better-docs' || versionOf(root, 'better-docs') !== '2.7.2') return;
    const config = readJson(path.join(root, 'jsdoc.conf.json'));
    const options = config.templates?.betterDocs || config.templates?.['better-docs'] || {};
    if (options.landing) return;
    const cssFile = path.join(root, 'doc/styles/app.min.css');
    if (!fs.existsSync(cssFile)) return;
    const original = fs.readFileSync(cssFile, 'utf8');
    const removed = [];
    // The same theme ships unused landing-page rules referencing images absent
    // from its package. Remove only those rules when no landing page is enabled;
    // active documentation styles and all other missing assets remain checked.
    const updated = original.replace(/([^{}]+)\{([^{}]*)\}/g, (rule, selectors, declarations) => {
        if (!selectors.split(',').every(selector => /^body\.landing(?![\w-])/.test(selector.trim()))) return rule;
        const asset = declarations.match(/url\(["']?(\.\.\/images\/(?:logo\.svg|check\.svg|map\.svg|bg-crud\.png|bg-filter\.png))["']?\)/);
        if (!asset || fs.existsSync(path.resolve(path.dirname(cssFile), asset[1]))) return rule;
        removed.push(selectors.trim());
        return '';
    });
    if (!removed.length) return;
    fs.writeFileSync(cssFile, updated);
    manifest.documentationAdjustments ||= [];
    manifest.documentationAdjustments.push({
        kind: 'better-docs-unused-landing-styles', file: 'doc/styles/app.min.css', selectors: removed,
        reason: 'Omit missing-image rules for the disabled optional landing page.'
    });
}

function buildVersionDocs(options) {
    const source = path.resolve(options.source);
    const info = inspectSource(source, options.profile);
    const root = path.join(source, info.packageRoot);
    const commands = [];
    const manifest = {
        schemaVersion: 1, ...info, node: process.version,
        npm: spawnSync('npm', ['--version'], { encoding: 'utf8', env: buildEnvironment(root) }).stdout?.trim() || null,
        commands, suppliedBundles: copyBundles(options.bundleDir, root)
    };
    const manifestPath = path.join(source, 'doc-build-manifest.json');
    try {
        if (info.profile === 'archived-output') {
            manifest.install = 'not-needed';
            manifest.bundles = ensureBundles(root, info.profile, commands);
        } else {
            const installRoot = fs.existsSync(path.join(source, 'package-lock.json')) ? source : root;
            const locked = fs.existsSync(path.join(installRoot, 'package-lock.json'));
            manifest.install = options.skipInstall ? 'existing-dependencies' : locked ? 'npm-ci' : 'npm-install-without-original-lockfile';
            if (!options.skipInstall) {
                installDependencies(installRoot, locked, commands, manifest, info.profile);
            }
            manifest.bundles = ensureBundles(root, info.profile, commands);
            const jsdoc = resolveFrom(root, 'jsdoc/jsdoc.js');
            if (info.profile === 'modern-adapter') fs.rmSync(path.join(root, 'doc'), { recursive: true, force: true });
            // JSDoc versions that log unhandled promise rejections can otherwise
            // exit successfully after an async template produces only partial output.
            const restoreTemplate = prepareDocumentationTemplate(source, root, info.profile, manifest);
            try {
                run(process.execPath, ['--unhandled-rejections=strict', jsdoc, ...documentationArguments(root, info)], root, commands);
            } finally {
                restoreTemplate();
            }
            finishDocumentationAssets(root, info.profile, manifest);
            validatePublisherOutput(root);
            manifest.documentationPackages = Object.fromEntries(
                (info.profile.startsWith('legacy-') ? ['jsdoc', 'taffydb', 'underscore']
                    : ['jsdoc', 'better-docs', 'clean-jsdoc-theme', '@jsdoc/salty', 'typescript'])
                    .map(name => [name, versionOf(root, name)]).filter(([, version]) => version));
            if (!locked && fs.existsSync(path.join(installRoot, 'package-lock.json'))) {
                // Keep reconstructed dependency resolutions with the artifact.
                fs.copyFileSync(path.join(installRoot, 'package-lock.json'), path.join(source, 'doc-reconstructed-package-lock.json'));
            }
        }
        if (!fs.existsSync(path.join(root, 'doc/index.html'))) throw new Error('Documentation build did not produce doc/index.html');
        manifest.status = 'success';
    } catch (error) {
        manifest.status = 'failed';
        manifest.error = error.message;
        throw error;
    } finally {
        fs.writeFileSync(manifestPath, JSON.stringify(manifest, null, 2) + '\n');
    }
    return manifest;
}

function parseArguments(argv) {
    const options = {};
    const values = new Map([['--source', 'source'], ['--profile', 'profile'], ['--bundle-dir', 'bundleDir']]);
    for (let i = 0; i < argv.length; i++) {
        const argument = argv[i];
        if (values.has(argument)) {
            if (!argv[i + 1] || argv[i + 1].startsWith('--')) throw new Error(`Missing value for ${argument}`);
            options[values.get(argument)] = argv[++i];
        } else if (argument === '--inspect') options.inspect = true;
        else if (argument === '--skip-install') options.skipInstall = true;
        else throw new Error(`Unknown argument: ${argument}`);
    }
    if (!options.source) throw new Error('Usage: build_version_docs.cjs --source DIR [--inspect] [--profile NAME] [--bundle-dir DIR] [--skip-install]');
    return options;
}

if (require.main === module) {
    try {
        const options = parseArguments(process.argv.slice(2));
        const result = options.inspect ? inspectSource(options.source, options.profile) : buildVersionDocs(options);
        process.stdout.write(JSON.stringify(result, null, 2) + '\n');
    } catch (error) {
        console.error(error.message);
        process.exitCode = 1;
    }
}

module.exports = { inspectSource, expandSources, concatenateLegacy, documentationArguments, prepareDocumentationTemplate, finishDocumentationAssets, parseArguments, buildEnvironment, buildVersionDocs };
