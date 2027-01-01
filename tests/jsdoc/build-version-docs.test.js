/** @jest-environment node */
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const { spawnSync } = require('node:child_process');
const {
    inspectSource, expandSources, concatenateLegacy, documentationArguments, prepareDocumentationTemplate, finishDocumentationAssets, parseArguments
} = require('../../scripts/build_version_docs.cjs');

let directory;
beforeEach(() => { directory = fs.mkdtempSync(path.join(os.tmpdir(), '3dmol-doc-builder-test-')); });
afterEach(() => { fs.rmSync(directory, { recursive: true, force: true }); });

function write(file, contents = '') {
    const target = path.join(directory, file);
    fs.mkdirSync(path.dirname(target), { recursive: true });
    fs.writeFileSync(target, typeof contents === 'string' ? contents : JSON.stringify(contents));
    return target;
}

function fixture(template, prefix = '') {
    write(path.join(prefix, 'package.json'), { name: '3dmol', version: '2.5.5' });
    write(path.join(prefix, 'jsdoc.conf.json'), { opts: { template } });
}

test.each([
    ['3Dmol-doc-template', 'Gruntfile.js', 'legacy-grunt'],
    ['3Dmol-doc-template', 'gulpfile.js', 'legacy-gulp'],
    ['./node_modules/better-docs', 'src/index.ts', 'jsdoc4-better-docs'],
    ['./node_modules/clean-jsdoc-theme', 'src/index.ts', 'jsdoc4-clean-theme'],
    ['./jsdoc', 'jsdoc/publish.js', 'modern-adapter']
])('discovers the pipeline from the release layout: %s', (template, marker, expected) => {
    fixture(template);
    write(marker);
    if (expected.startsWith('legacy-')) write('3Dmol/glviewer.js');
    expect(inspectSource(directory).profile).toBe(expected);
});

test('finds the workspace release package instead of assuming root sources', () => {
    write('package.json', { workspaces: ['packages/*'] });
    fixture('./node_modules/better-docs', 'packages/3Dmol');
    write('packages/3Dmol/src/index.ts');
    expect(inspectSource(directory)).toMatchObject({
        packageRoot: 'packages/3Dmol', sourceDirectory: 'src', profile: 'jsdoc4-better-docs'
    });
});

test('preserves already archived output and permits an explicit rebuild profile', () => {
    fixture('./node_modules/clean-jsdoc-theme');
    write('doc/index.html', '<title>Original archived documentation</title>');
    expect(inspectSource(directory).profile).toBe('archived-output');
    expect(inspectSource(directory, 'jsdoc4-clean-theme').profile).toBe('jsdoc4-clean-theme');
    expect(() => inspectSource(directory, 'made-up-profile')).toThrow('Unknown build profile');
});

test('legacy docs include UI sources and use README when doc.md is absent', () => {
    fixture('3Dmol-doc-template');
    write('3Dmol/glviewer.js');
    write('3Dmol/ui/ui.js');
    write('3Dmol/WebGL/math.js');
    write('README.md', '# Readme');
    const args = documentationArguments(directory, { profile: 'legacy-gulp', sourceDirectory: '3Dmol' });
    expect(args).toContain('3Dmol/glviewer.js');
    expect(args).toContain('3Dmol/ui/ui.js');
    expect(args).not.toContain('3Dmol/WebGL/math.js');
    expect(args.at(-1)).toBe('README.md');
    expect(args).toContain('3Dmol-doc-template');
});

test('legacy bundle inputs retain explicit ordering and exclude/reappend the worker', () => {
    const matches = {
        'core.js': ['core.js'], '*.js': ['core.js', 'worker.js', 'viewer.js'], 'worker.js': ['worker.js']
    };
    const expand = pattern => matches[pattern] || [];
    expect(expandSources(directory, ['core.js', '*.js', '!worker.js', 'worker.js'], expand))
        .toEqual(['core.js', 'viewer.js', 'worker.js']);
    expect(() => expandSources(directory, ['missing.js'], expand)).toThrow('Missing legacy bundle input');
});

test('legacy Grunt bundles use its nested glob instead of an ancestor checkout dependency', () => {
    write('node_modules/glob/index.js', 'throw new Error("Unrelated ancestor glob was loaded");');
    write('release/package.json', { name: 'historical-release' });
    write('release/node_modules/grunt/package.json', { name: 'grunt', main: 'index.js' });
    write('release/node_modules/grunt/index.js', 'throw new Error("Grunt tasks should not execute");');
    write('release/node_modules/grunt/node_modules/glob/index.js',
        'exports.sync = pattern => [pattern];');
    write('release/Gruntfile.js', `module.exports = grunt => grunt.initConfig({ concat: {
        core: {src: ['3Dmol/core.js'], dest: 'build/3Dmol-pre.js'},
        complete: {src: ['build/3Dmol-pre.js', '3Dmol/end.js'], dest: 'build/3Dmol.js'}
    }});`);
    write('release/3Dmol/core.js', 'var historical = true;');
    write('release/3Dmol/end.js', 'historical = false;');
    const root = path.join(directory, 'release');
    expect(concatenateLegacy(root, 'legacy-grunt').kind).toBe('legacy-concatenation');
    expect(fs.readFileSync(path.join(root, 'build/3Dmol-min.js'), 'utf8'))
        .toBe('var historical = true;\nhistorical = false;');
});

function earlyGruntFixture(caseInsensitive = false) {
    fixture('3Dmol-doc-template');
    write('node_modules/grunt/package.json', { name: 'grunt', main: 'index.js' });
    write('node_modules/grunt/index.js', 'throw new Error("Grunt tasks should not execute");');
    write('node_modules/grunt/node_modules/glob/index.js', `
        exports.sync = (pattern, options) => {
            if (pattern === '3Dmol/3Dmol.js') return ${caseInsensitive} ? [pattern] : [];
            if (pattern === '3Dmol/*.js') return ['3Dmol/3dmol.js', '3Dmol/viewer.js'];
            return require('fs').existsSync(require('path').join(options.cwd, pattern)) ? [pattern] : [];
        };
    `);
    write('Gruntfile.js', `module.exports = grunt => grunt.initConfig({ concat: {
        pre: {src: ['3Dmol/3Dmol.js', '3Dmol/*.js'], dest: 'build/3Dmol-pre.js'},
        webGL: {src: ['3Dmol/WebGL/math.js'], dest: 'build/webGL-pre.js'},
        test: {src: ['missing-test-only.js'], dest: 'build/3Dmol-pre.js'},
        big: {src: ['js/jquery.js', 'build/webGL-pre.js', 'build/3Dmol-pre.js'], dest: 'build/3Dmol.js'}
    }});`);
    write('3Dmol/3dmol.js', 'var bootstrap = true;');
    write('3Dmol/viewer.js', 'var viewer = true;');
    write('3Dmol/WebGL/math.js', 'var webgl = true;');
    write('js/jquery.js', 'var jquery = true;');
}

test.each([false, true])('early Grunt bundles normalize casing and build only required targets (case-insensitive glob=%s)', insensitive => {
    earlyGruntFixture(insensitive);
    const manifest = concatenateLegacy(directory, 'legacy-grunt');
    const expected = 'var jquery = true;\nvar webgl = true;\nvar bootstrap = true;\nvar viewer = true;';
    for (const name of ['3Dmol.js', '3Dmol-min.js']) {
        expect(fs.readFileSync(path.join(directory, 'build', name), 'utf8')).toBe(expected);
    }
    expect(manifest.concatenations).toEqual([
        { output: 'build/webGL-pre.js', inputs: ['3Dmol/WebGL/math.js'] },
        { output: 'build/3Dmol-pre.js', inputs: ['3Dmol/3dmol.js', '3Dmol/viewer.js'] },
        { output: 'build/3Dmol.js', inputs: ['js/jquery.js', 'build/webGL-pre.js', 'build/3Dmol-pre.js'] }
    ]);
    expect(manifest.adjustments).toContainEqual(expect.stringContaining('tracked filename 3Dmol/3dmol.js'));
});

test('archived docs reconstruct their same-release library without installation or rendering', () => {
    earlyGruntFixture();
    const html = '<!doctype html>\r\n<title>Original archived documentation</title>\r\n';
    write('doc/index.html', html);
    write('node_modules/jsdoc/jsdoc.js', 'throw new Error("Archived docs must not be rendered");');
    const npm = write('bin/npm', `#!${process.execPath}
        require('fs').writeFileSync('npm-observation.json', JSON.stringify(process.argv.slice(2)));
        if (process.argv[2] !== '--version') throw new Error('Archived docs must not install dependencies');
        console.log('8.19.4');
    `);
    fs.chmodSync(npm, 0o755);
    const result = spawnSync(process.execPath, [
        path.resolve(__dirname, '../../scripts/build_version_docs.cjs'), '--source', directory
    ], { encoding: 'utf8', cwd: directory,
        env: { ...process.env, PATH: path.dirname(npm) + path.delimiter + process.env.PATH } });
    expect(result.status).toBe(0);
    expect(fs.readFileSync(path.join(directory, 'doc/index.html'), 'utf8')).toBe(html);
    expect(JSON.parse(fs.readFileSync(path.join(directory, 'npm-observation.json'), 'utf8'))).toEqual(['--version']);
    expect(fs.readFileSync(path.join(directory, 'build/3Dmol-min.js'), 'utf8'))
        .toBe('var jquery = true;\nvar webgl = true;\nvar bootstrap = true;\nvar viewer = true;');
    const manifest = JSON.parse(fs.readFileSync(path.join(directory, 'doc-build-manifest.json'), 'utf8'));
    expect(manifest).toMatchObject({ profile: 'archived-output', status: 'success', install: 'not-needed',
        commands: [], suppliedBundles: [], bundles: { kind: 'legacy-concatenation' } });
    expect(manifest.bundles.concatenations).toHaveLength(3);
    expect(manifest.documentationPackages).toBeUndefined();
});

test('rejects missing CLI values instead of treating another flag as a path', () => {
    expect(() => parseArguments(['--source', '--inspect'])).toThrow('Missing value');
    expect(() => parseArguments(['--source', directory, '--unknown'])).toThrow('Unknown argument');
});

test('better-docs includes its optional bundle only for actual component doclets', () => {
    fixture('./node_modules/better-docs');
    write('node_modules/better-docs/package.json', { name: 'better-docs', version: '2.7.2' });
    const original = '<head><script src="./build/entry.js"></script><script src="scripts/app.js"></script></head>';
    const head = write('node_modules/better-docs/tmpl/head.tmpl', original);
    const manifest = {};
    const restore = prepareDocumentationTemplate(directory, directory, 'jsdoc4-better-docs', manifest);
    const render = require('underscore').template(fs.readFileSync(head, 'utf8'), {
        evaluate: /<\?js([\s\S]+?)\?>/g, interpolate: /<\?js=([\s\S]+?)\?>/g
    });
    const find = jest.fn(() => []);
    const withoutComponents = render.call({ find });
    expect(withoutComponents).not.toContain('build/entry.js');
    expect(withoutComponents).toContain('scripts/app.js');
    expect(find).toHaveBeenCalledWith({ kind: 'class', component: { isUndefined: false } });
    expect(render.call({ find: () => [{ component: { type: 'react' } }] })).toContain('build/entry.js');
    expect(manifest.documentationAdjustments[0].kind).toBe('better-docs-optional-component-entry');
    restore();
    expect(fs.readFileSync(head, 'utf8')).toBe(original);
});

test('restores the historical better-docs template when rendering fails', () => {
    fixture('./node_modules/better-docs');
    write('src/index.ts');
    write('build/3Dmol-min.js', 'window.$3Dmol = {};');
    write('node_modules/better-docs/package.json', { name: 'better-docs', version: '2.7.2' });
    const original = '<script src="./build/entry.js"></script>';
    const head = write('node_modules/better-docs/tmpl/head.tmpl', original);
    write('node_modules/jsdoc/package.json', { name: 'jsdoc', version: '4.0.0' });
    write('node_modules/jsdoc/jsdoc.js', 'throw new Error("Fixture publisher failure");');
    const result = spawnSync(process.execPath, [
        path.resolve(__dirname, '../../scripts/build_version_docs.cjs'), '--source', directory, '--skip-install'
    ], { encoding: 'utf8' });
    expect(result.status).not.toBe(0);
    expect(result.stderr).toContain('Fixture publisher failure');
    expect(fs.readFileSync(head, 'utf8')).toBe(original);
});

test.each([false, true])('better-docs prunes only unused missing-image rules (landing=%s)', landing => {
    fixture('./node_modules/better-docs');
    write('jsdoc.conf.json', { templates: { 'better-docs': { landing } } });
    write('node_modules/better-docs/package.json', { name: 'better-docs', version: '2.7.2' });
    const unused = 'body.landing .image img{content:url("../images/logo.svg")}';
    const active = 'body.layout .image img{content:url("../images/logo.svg")}';
    const supplied = 'body.landing .credentials{background:url("../images/map.svg")}';
    write('doc/images/map.svg', '<svg/>');
    const css = write('doc/styles/app.min.css', '@media screen{' + unused + supplied + '}' + active);
    const manifest = {};
    finishDocumentationAssets(directory, 'jsdoc4-better-docs', manifest);
    expect(fs.readFileSync(css, 'utf8')).toBe('@media screen{' + (landing ? unused : '') + supplied + '}' + active);
    expect(manifest.documentationAdjustments?.[0].selectors).toEqual(landing ? undefined : ['body.landing .image img']);
});

test('a locked build disables lifecycle scripts and records the successful pipeline', () => {
    fixture('./node_modules/clean-jsdoc-theme');
    const originalPackage = JSON.stringify({
        name: '3dmol', version: '3.0.0', overrides: { 'glob@>=9 <14.0.2': '^14.0.5' }
    });
    write('package.json', originalPackage);
    write('src/index.ts', '/** Example API. */');
    write('doc.md', '# Historical docs');
    const originalLock = JSON.stringify({
        lockfileVersion: 3, packages: { 'node_modules/glob': { version: '14.0.6' } }
    });
    write('package-lock.json', originalLock);
    write('build/3Dmol-min.js', 'window.$3Dmol = {};');
    write('node_modules/jsdoc/package.json', { name: 'jsdoc', version: '4.0.0' });
    write('node_modules/clean-jsdoc-theme/package.json', {
        name: 'clean-jsdoc-theme', version: '5.2.1', exports: { '.': './index.js' }
    });
    write('node_modules/jsdoc/jsdoc.js', `
        require('fs').mkdirSync('doc', {recursive:true});
        require('fs').writeFileSync('doc/index.html', '<title>Generated</title>');
    `);
    const npm = write('bin/npm', `#!${process.execPath}
        const fs = require('fs');
        if (process.argv[2] === '--version') console.log('10.0.0');
        else fs.writeFileSync('install-observation.json', JSON.stringify({
            args:process.argv.slice(2), token:process.env.NODE_AUTH_TOKEN || null,
            gitRewrite:process.env.GIT_CONFIG_VALUE_0,
            override:JSON.parse(fs.readFileSync('package.json', 'utf8')).overrides['glob@>=9 <14.0.2']
        }));
    `);
    fs.chmodSync(npm, 0o755);
    const result = spawnSync(process.execPath, [
        path.resolve(__dirname, '../../scripts/build_version_docs.cjs'), '--source', directory
    ], {
        encoding: 'utf8', env: {
            ...process.env, PATH: path.dirname(npm) + path.delimiter + process.env.PATH,
            NODE_AUTH_TOKEN: 'must-not-reach-builder'
        }
    });
    expect(result.status).toBe(0);
    const installation = JSON.parse(fs.readFileSync(path.join(directory, 'install-observation.json'), 'utf8'));
    expect(installation).toEqual({
        args: ['ci', '--ignore-scripts', '--no-audit', '--no-fund'],
        token: null, gitRewrite: 'ssh://git@github.com/', override: '14.0.6'
    });
    expect(fs.readFileSync(path.join(directory, 'package.json'), 'utf8')).toBe(originalPackage);
    expect(fs.readFileSync(path.join(directory, 'package-lock.json'), 'utf8')).toBe(originalLock);
    const manifest = JSON.parse(fs.readFileSync(path.join(directory, 'doc-build-manifest.json'), 'utf8'));
    expect(manifest).toMatchObject({
        status: 'success', install: 'npm-ci', profile: 'jsdoc4-clean-theme',
        bundles: { kind: 'existing' }, documentationPackages: { jsdoc: '4.0.0', 'clean-jsdoc-theme': '5.2.1' },
        installAdjustments: [expect.objectContaining({ from: '^14.0.5', to: '14.0.6', temporary: true })]
    });
});

test.each([
    ['legacy-grunt', false], ['legacy-gulp', false],
    ['legacy-grunt', true], ['legacy-gulp', true]
])('legacy dependency reconstruction preserves locked environments (%s, locked=%s)', (profile, locked) => {
    fixture('3Dmol-doc-template');
    write(profile === 'legacy-grunt' ? 'Gruntfile.js' : 'gulpfile.js');
    write('3Dmol/glviewer.js', '/** Historical viewer. */');
    write('build/3Dmol-min.js', 'window.$3Dmol = {};');
    const historical = locked
        ? { jsdoc: '3.6.4', taffydb: '2.6.2', underscore: '1.10.2' }
        : { jsdoc: '>=3.5.5' };
    const original = JSON.stringify({ name: '3dmol', version: '1.3.7',
        devDependencies: { grunt: '^1.0.2', ...historical } });
    write('package.json', original);
    const lock = JSON.stringify({ lockfileVersion: 3, packages: { '': { devDependencies: historical } } });
    if (locked) write('package-lock.json', lock);
    const expected = locked ? historical : { jsdoc: '3.6.7', taffydb: '2.6.2', underscore: '1.13.1' };
    for (const [name, version] of Object.entries(expected)) {
        write(`node_modules/${name}/package.json`, { name, version });
    }
    write('node_modules/jsdoc/jsdoc.js', `
        require('fs').mkdirSync('doc', {recursive:true});
        require('fs').writeFileSync('doc/index.html', '<title>Legacy docs</title>');
    `);
    const npm = write('bin/npm', `#!${process.execPath}
        const fs = require('fs');
        if (process.argv[2] === '--version') console.log('8.19.4');
        else {
            const pkg = JSON.parse(fs.readFileSync('package.json', 'utf8'));
            fs.writeFileSync('install-observation.json', JSON.stringify({command:process.argv[2], pkg}));
            if (!fs.existsSync('package-lock.json')) fs.writeFileSync('package-lock.json',
                JSON.stringify({lockfileVersion:3, packages:{'':pkg}}));
        }
    `);
    fs.chmodSync(npm, 0o755);
    const result = spawnSync(process.execPath, [
        path.resolve(__dirname, '../../scripts/build_version_docs.cjs'), '--source', directory
    ], { encoding: 'utf8', env: { ...process.env, PATH: path.dirname(npm) + path.delimiter + process.env.PATH } });
    expect(result.status).toBe(0);
    const observation = JSON.parse(fs.readFileSync(path.join(directory, 'install-observation.json'), 'utf8'));
    expect(observation.command).toBe(locked ? 'ci' : 'install');
    expect(observation.pkg.devDependencies).toEqual({ grunt: '^1.0.2', ...expected });
    expect(fs.readFileSync(path.join(directory, 'package.json'), 'utf8')).toBe(original);
    const manifest = JSON.parse(fs.readFileSync(path.join(directory, 'doc-build-manifest.json'), 'utf8'));
    expect(manifest.documentationPackages).toEqual(expected);
    if (locked) {
        expect(fs.readFileSync(path.join(directory, 'package-lock.json'), 'utf8')).toBe(lock);
        expect(manifest.installAdjustments).toBeUndefined();
    } else {
        expect(manifest.installAdjustments).toHaveLength(3);
        const reconstructed = JSON.parse(fs.readFileSync(path.join(directory, 'doc-reconstructed-package-lock.json'), 'utf8'));
        expect(reconstructed.packages[''].devDependencies).toEqual({ grunt: '^1.0.2', ...expected });
    }
});

test('an async template failure fails the build even when JSDoc handles rejections', () => {
    fixture('./node_modules/clean-jsdoc-theme');
    write('src/index.ts', '/** Example API. */');
    write('build/3Dmol-min.js', 'window.$3Dmol = {};');
    write('node_modules/jsdoc/package.json', { name: 'jsdoc', version: '4.0.0' });
    write('node_modules/jsdoc/jsdoc.js', `
        process.on('unhandledRejection', error => console.error(error));
        require('fs').mkdirSync('doc', {recursive:true});
        require('fs').writeFileSync('doc/index.html', '<title>Partial output</title>');
        Promise.reject(new Error('Template failed asynchronously'));
    `);
    const result = spawnSync(process.execPath, [
        path.resolve(__dirname, '../../scripts/build_version_docs.cjs'),
        '--source', directory, '--skip-install'
    ], { encoding: 'utf8' });
    expect(result.status).not.toBe(0);
    expect(result.stderr).toContain('Template failed asynchronously');
    const manifest = JSON.parse(fs.readFileSync(path.join(directory, 'doc-build-manifest.json'), 'utf8'));
    expect(manifest.status).toBe('failed');
});

test('modern builds record reconstructed notices and reject incomplete publisher output', () => {
    fixture('./jsdoc');
    write('src/index.ts', '/** Example API. */');
    write('LICENSE', 'Release license fixture');
    write('build/3Dmol-min.js', 'window.$3Dmol = {};');
    write('jsdoc/publish.js', 'prepareRuntime(); prepareTutorialExamples();');
    write('jsdoc/runtime.js', 'runtime-[contenthash:12].js');
    write('jsdoc/tutorial-examples.js', "'build/3Dmol-min.js.LICENSE.txt'; 'tutorial.js'; '3Dmol-min.js.LICENSE.txt';");
    write('doc/index.html', 'Old output');
    write('doc/_assets/tutorial.js', 'Stale tutorial output must not pass validation');
    write('node_modules/jsdoc/package.json', { name: 'jsdoc', version: '4.0.0' });
    write('node_modules/jsdoc/jsdoc.js', `
        const fs = require('fs');
        fs.mkdirSync('doc/_assets', {recursive:true});
        fs.writeFileSync('doc/index.html', '<title>Partial output</title>');
        fs.writeFileSync('doc/_assets/runtime-123abc.js', '// runtime');
    `);
    const result = spawnSync(process.execPath, [
        path.resolve(__dirname, '../../scripts/build_version_docs.cjs'),
        '--source', directory, '--profile', 'modern-adapter', '--skip-install'
    ], { encoding: 'utf8' });
    expect(result.status).not.toBe(0);
    expect(result.stderr).toContain('did not emit its required tutorial.js');
    expect(fs.readFileSync(path.join(directory, 'build/3Dmol-min.js.LICENSE.txt'), 'utf8'))
        .toContain('Release license fixture');
    const manifest = JSON.parse(fs.readFileSync(path.join(directory, 'doc-build-manifest.json'), 'utf8'));
    expect(manifest).toMatchObject({
        status: 'failed', bundles: { adjustments: [{ kind: 'reconstructed-license-sidecar', sources: ['LICENSE'] }] }
    });
});
