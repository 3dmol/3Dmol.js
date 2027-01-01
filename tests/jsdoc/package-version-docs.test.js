/** @jest-environment node */
'use strict';

const fs = require('node:fs/promises');
const os = require('node:os');
const path = require('node:path');
const vm = require('node:vm');
const { spawnSync } = require('node:child_process');
const { JSDOM } = require('jsdom');
const { packageVersionDocs } = require('../../scripts/package_version_docs.cjs');

let temporary, source, destination;
async function write(relative, contents = '') {
    const file = path.join(source, relative);
    await fs.mkdir(path.dirname(file), { recursive: true });
    await fs.writeFile(file, contents);
}
const read = relative => fs.readFile(path.join(destination, relative), 'utf8');
const document = async relative => new JSDOM(await read(relative)).window.document;
const run = options => packageVersionDocs({ source, destination, version: '2.5.5', ...options });

beforeEach(async () => {
    temporary = await fs.mkdtemp(path.join(os.tmpdir(), '3dmol-version-package-'));
    source = path.join(temporary, 'source');
    destination = path.join(temporary, 'site');
    await write('doc/index.html', '<title>Old documentation</title>');
    await write('build/3Dmol-min.js', '/* exact release bundle */');
});
afterEach(async () => { await fs.rm(temporary, { recursive: true, force: true }); });

test('archives matching runtime and recursively referenced examples without copying unrelated fixtures', async () => {
    const html = '<title>Old documentation</title>'
        + '<script src="https://3Dmol.org/build/3Dmol-min.js"></script>'
        + '<script>window.example = "https://3dmol.csb.pitt.edu/tests/fixture.pdb";</script>'
        + '<iframe src="../tests/example.html"></iframe>'
        + '<a href="https://3dmol.org/viewer.html?url=https://3dmol.org/tests/fixture.pdb">Viewer</a>'
        + '<pre><code>&lt;script src="https://3Dmol.org/build/3Dmol-min.js"&gt;&lt;/script&gt;</code></pre>';
    await write('doc/index.html', html);
    await write('tests/example.html', '<script src="../build/3Dmol-min.js"></script><img src="molecule.svg">');
    await write('tests/molecule.svg', '<svg/>');
    await write('tests/fixture.pdb', 'ATOM');
    await write('tests/unrelated-large-fixture.cif', 'DO NOT COPY');
    await write('viewer.html', '<link rel="stylesheet" href="viewer.css"><script src="viewer.js"></script>');
    await write('viewer.css', 'body { background: url("images/grid.png"); }');
    await write('viewer.js', 'window.release = "2.5.5";');
    await write('images/grid.png', 'image bytes');

    const report = await run();
    const page = await document('doc/index.html');
    expect(page.title).toBe('Old documentation');
    expect(page.querySelector('script[src]').getAttribute('src')).toBe('../build/3Dmol-min.js');
    expect(page.querySelector('script:not([src]):not([data-doc-archive-base])').textContent).toContain('../tests/fixture.pdb');
    expect(page.querySelector('iframe').getAttribute('src')).toBe('../tests/example.html');
    const viewer = new URL(page.querySelector('a').href, 'https://3dmol.org/versions/2.5.5/doc/index.html');
    expect(viewer.pathname).toBe('/versions/2.5.5/viewer.html');
    expect(viewer.searchParams.get('url')).toBe('tests/fixture.pdb');
    expect(page.querySelector('pre').textContent).toBe('<script src="https://3Dmol.org/build/3Dmol-min.js"></script>');
    expect(page.querySelector('[data-doc-version]').textContent).toBe('3Dmol.js 2.5.5 · All versions');
    expect(page.querySelector('[data-doc-version] a').getAttribute('href')).toBe('../../index.html');
    expect(await read('build/3Dmol-min.js')).toBe('/* exact release bundle */');
    expect(await read('images/grid.png')).toBe('image bytes');
    expect(await fs.readFile(path.join(source, 'doc/index.html'), 'utf8')).toBe(html);
    await expect(fs.stat(path.join(destination, 'tests/unrelated-large-fixture.cif'))).rejects.toMatchObject({ code: 'ENOENT' });
    expect(report.failures).toEqual([]);
    expect(report.warnings).toEqual([]);
});

test('keeps modern navigation, search props, redirects, and metadata inside a custom version prefix', async () => {
    await write('doc/index.html', '<link rel="canonical" href="https://3dmol.org/doc/">'
        + '<link rel="stylesheet" href="/doc/_assets/theme.css">'
        + '<script type="application/json" data-island-props>{"basePath":"/doc/","href":"/doc/glviewer/","slug":"glviewer/index.html","title":"3Dmol.js"}</script>'
        + '<script src="/doc/_assets/runtime.js"></script>');
    await write('doc/glviewer/index.html', '<h1 id="addmodel">GLViewer</h1>');
    await write('doc/_assets/theme.css', '@font-face { src: url("../fonts/local.woff2"); }');
    await write('doc/fonts/local.woff2', 'font');
    await write('doc/_assets/runtime.js', 'const href="/doc/glviewer/"; const slug="tutorials/code/index.html";');
    await write('doc/GLViewer.html', '<meta http-equiv="refresh" content="0;url=/doc/glviewer/">'
        + '<script>location.replace("/doc/glviewer/" + location.hash)</script>');
    await write('doc/glviewer/index.md', '[Home](/doc/index.md)\n'
        + '`https://3dmol.org/build/3Dmol-min.js`\n'
        + '```html\n<script src="https://3dmol.org/build/3Dmol-min.js"></script>\n```\n');
    await write('doc/index.md', '# Documentation');
    await write('doc/llms.txt', '[Viewer](https://3dmol.org/doc/glviewer/index.md)');
    await write('doc/sitemap.xml', '<urlset><url><loc>https://3dmol.org/doc/glviewer/</loc></url></urlset>');

    const report = await run({ basePath: '/archive/', siteUrl: 'https://docs.example.org' });
    expect(report.warnings).toEqual([]);
    const page = await document('doc/index.html');
    expect(page.querySelector('[rel="canonical"]').href).toBe('https://docs.example.org/archive/2.5.5/doc/');
    expect(JSON.parse(page.querySelector('[data-island-props]').textContent)).toEqual({
        basePath: './', href: 'glviewer/index.html', slug: 'glviewer/index.html', title: '3Dmol.js'
    });
    expect(await read('doc/_assets/runtime.js')).toContain('new URL("doc/glviewer/", globalThis.__3dmolDocArchiveRoot).href');
    expect(await read('doc/_assets/runtime.js')).toContain('const slug="tutorials/code/index.html"');
    const redirect = await document('doc/GLViewer.html');
    const replace = jest.fn();
    vm.runInNewContext(redirect.querySelector('script:not([data-doc-archive-base])').textContent, { location: { replace, hash: '#addmodel' } });
    expect(replace).toHaveBeenCalledWith('glviewer/#addmodel');
    expect(redirect.querySelector('meta').content).toBe('0;url=glviewer/index.html');
    expect(await read('doc/llms.txt')).toContain('https://docs.example.org/archive/2.5.5/doc/glviewer/index.md');
    expect(await read('doc/sitemap.xml')).toContain('<loc>https://docs.example.org/archive/2.5.5/doc/glviewer/</loc>');
    const markdown = await read('doc/glviewer/index.md');
    expect(markdown).toContain('[Home](../index.md)');
    expect(markdown).toContain('`https://3dmol.org/build/3Dmol-min.js`');
    expect(markdown).toContain('```html\n<script src="https://3dmol.org/build/3Dmol-min.js"></script>\n```');
});

test('pins CDN runtime requests while leaving external services alone', async () => {
    await write('doc/index.html', '<script src="https://cdn.jsdelivr.net/npm/3dmol@latest/build/3Dmol-min.js"></script>'
        + '<script src="https://code.jquery.com/jquery-3.6.3.min.js"></script>'
        + '<a href="https://example.org/doc/">External</a>');
    await run();
    const page = await document('doc/index.html');
    expect([...page.querySelectorAll('script[src]')].map(script => script.getAttribute('src'))).toEqual([
        '../build/3Dmol-min.js', 'https://code.jquery.com/jquery-3.6.3.min.js'
    ]);
    expect(page.querySelector('a').href).toBe('https://example.org/doc/');
});

test('preserves historical two-part release labels and links to the shared version picker', async () => {
    await write('doc/index.html', '<a href="/versions/index.html">All versions</a><a href="/versions/2.5.5/doc/">Newer release</a>');
    await run({ version: '1.01' });
    const page = await document('doc/index.html');
    expect([...page.querySelectorAll('a')].slice(0, 2).map(link => link.getAttribute('href')))
        .toEqual(['../../index.html', '../../2.5.5/doc/index.html']);
    expect(page.querySelector('[data-doc-version]').getAttribute('data-doc-version')).toBe('1.01');
});

test('can mount release directories directly under the site root', async () => {
    await write('doc/index.html', '<script src="/build/3Dmol-min.js"></script><a href="/index.html">Versions</a>');
    await run({ basePath: '/' });
    const page = await document('doc/index.html');
    expect(page.querySelector('script[src]').getAttribute('src')).toBe('../build/3Dmol-min.js');
    expect(page.querySelector('a').getAttribute('href')).toBe('../../index.html');
});

test('relocates Markdown viewer query URLs after decoding Markdown punctuation escapes', async () => {
    await write('viewer.html', '<title>Viewer</title>');
    await write('tests/benzene.sdf', 'benzene');
    await write('doc/index.md', '[View](/viewer.html?url=https://3dmol.org/tests/benzene.sdf\\&type=sdf)');
    const report = await run();
    expect(report.failures).toEqual([]);
    const text = await read('doc/index.md');
    const url = new URL(text.match(/\]\((.*)\)/)[1], 'https://3dmol.org/versions/2.5.5/doc/index.md');
    expect(url.searchParams.get('url')).toBe('tests/benzene.sdf');
    expect(url.searchParams.get('type')).toBe('sdf');
});

test('preserves module identifiers in historical documentation libraries', async () => {
    const library = 'if (typeof module === "object") { require("./IPv6"); require("./SecondLevelDomains"); require("./punycode"); }\n'
        + 'import("./helper.js");';
    await write('doc/index.html', '<script src="scripts/URI.js"></script>');
    await write('doc/scripts/URI.js', library);
    await write('doc/scripts/helper.js', 'export default 1;');
    const report = await run();
    expect(report.warnings).toEqual([]);
    expect(await read('doc/scripts/URI.js')).toBe(library);
});

test.each([
    ['/build/3Dmol.ui-min.js', 'build/3Dmol.ui-min.js'],
    ['./build/entry.js', 'doc/build/entry.js']
])('reports historical broken navigation but rejects missing executable asset %s', async (url, target) => {
    await write('doc/index.html', `<a href="MissingType.html">Missing old API</a><script src="${url}"></script>`);
    await expect(run()).rejects.toThrow(`missing asset target ${target}`);
    const report = JSON.parse(await read('packaging-report.json'));
    expect(report.warnings).toEqual(['doc/index.html: missing navigation target doc/MissingType.html']);
    expect(report.failures).toEqual([`doc/index.html: missing asset target ${target}`]);
});

test('does not overwrite an existing archive', async () => {
    await fs.mkdir(destination);
    await fs.writeFile(path.join(destination, 'manifest.json'), 'old snapshot');
    await expect(run()).rejects.toThrow('destination must be empty');
    expect(await read('manifest.json')).toBe('old snapshot');
});

test('rejects asset symlinks outside the release checkout', async () => {
    await fs.writeFile(path.join(temporary, 'private.js'), 'must stay outside');
    await fs.symlink(path.join(temporary, 'private.js'), path.join(source, 'doc/linked.js'));
    await expect(run()).rejects.toThrow('Asset escapes the release checkout');
});

test('requires a release-matched bundle and safe output paths', async () => {
    await expect(run({ destination: path.join(source, 'generated') })).rejects.toThrow('must not overlap');
    await expect(run({ version: '../latest' })).rejects.toThrow('normalized numeric release version');
    await expect(run({ basePath: '/versions/../' })).rejects.toThrow('base-path');
    await fs.rm(path.join(source, 'build/3Dmol-min.js'));
    await expect(run()).rejects.toThrow('release build/3Dmol-min.js');
});

test('loads navigation, styles and deferred script URLs below any site mount', async () => {
    const html = '<link rel="stylesheet" href="/doc/_assets/theme.css">'
        + '<a href="/doc/glviewer/">Viewer</a><a href="/versions/index.html">Versions</a>'
        + '<script src="/doc/_assets/runtime.js"></script>';
    await write('doc/index.html', html);
    await write('doc/glviewer/index.html', html);
    await write('doc/_assets/theme.css', 'body{background:url("/doc/images/grid.png")}');
    await write('doc/images/grid.png', 'image');
    await write('doc/_assets/runtime.js', 'globalThis.lookup = () => "/doc/glviewer/";');
    await run();
    for (const mount of ['/', '/nested/3dmol/']) {
        for (const file of ['doc/index.html', 'doc/glviewer/index.html']) {
            const base = `https://example.org${mount}versions/2.5.5/`;
            const url = new URL(file, base).href;
            const page = await document(file);
            const resolve = value => new URL(value, url).href;
            expect(resolve(page.querySelector('a').getAttribute('href'))).toBe(base + 'doc/glviewer/index.html');
            expect(resolve(page.querySelectorAll('a')[1].getAttribute('href'))).toBe(`https://example.org${mount}versions/index.html`);
            expect(resolve(page.querySelector('[data-doc-version] a').getAttribute('href'))).toBe(`https://example.org${mount}versions/index.html`);
            const css = resolve(page.querySelector('link').getAttribute('href'));
            expect(css).toBe(base + 'doc/_assets/theme.css');
            const image = (await read('doc/_assets/theme.css')).match(/url\("([^"]+)"\)/)[1];
            expect(new URL(image, css).href).toBe(base + 'doc/images/grid.png');
            const context = vm.createContext({ URL, document: { baseURI: url } });
            vm.runInContext(page.querySelector('[data-doc-archive-base]').textContent, context);
            vm.runInContext(await read('doc/_assets/runtime.js'), context);
            expect(context.lookup()).toBe(base + 'doc/glviewer/');
        }
    }
});

test('repackages an existing snapshot without duplicating banners or changing the library', async () => {
    await write('packaging-report.json', JSON.stringify({ version: '2.5.5', basePath: '/versions/' }));
    await write('doc/index.html', '<script src="/versions/2.5.5/build/3Dmol-min.js"></script>'
        + '<script src="/versions/2.5.5/doc/_assets/runtime.js"></script>'
        + '<a href="/versions/2.5.5/doc/glviewer/">Viewer</a>'
        + '<aside data-doc-version="2.5.5"><a href="/versions/">All versions</a></aside>');
    await write('doc/glviewer/index.html', '<a href="/versions/index.html">Versions</a>');
    await write('doc/_assets/runtime.js', 'globalThis.lookup = () => "/versions/2.5.5/doc/glviewer/";');
    await run();
    const firstHtml = await read('doc/index.html');
    const firstRuntime = await read('doc/_assets/runtime.js');
    const first = destination;
    destination = path.join(temporary, 'repackaged');
    const report = await run({ source: first });
    expect(report.failures).toEqual([]);
    expect(report.warnings).toEqual([]);
    expect(await read('doc/index.html')).toBe(firstHtml);
    expect(await read('doc/_assets/runtime.js')).toBe(firstRuntime);
    expect((await document('doc/index.html')).querySelectorAll('[data-doc-version]')).toHaveLength(1);
    expect(await read('build/3Dmol-min.js')).toBe('/* exact release bundle */');
});

test('keeps static module specifiers valid and leaves URL-shaped object keys alone', async () => {
    await write('doc/index.html', '<script type="module" src="/doc/_assets/runtime.mjs"></script>');
    await write('doc/_assets/runtime.mjs', 'import value from "/doc/_assets/helper.mjs";\n'
        + 'export { value } from "/doc/_assets/helper.mjs";\n'
        + 'const labels = {"/doc/glviewer/": "Viewer"};\n');
    await write('doc/_assets/helper.mjs', 'export const value = 1; export default value;');
    await run();
    const script = await read('doc/_assets/runtime.mjs');
    expect(script).toContain('import value from "./helper.mjs"');
    expect(script).toContain('export { value } from "./helper.mjs"');
    expect(script).toContain('{"/doc/glviewer/": "Viewer"}');
    const result = spawnSync(process.execPath, ['--check', path.join(destination, 'doc/_assets/runtime.mjs')], { encoding: 'utf8' });
    expect(result.stderr).toBe('');
    expect(result.status).toBe(0);
});

test('encodes shared release identifiers exactly once', async () => {
    await write('doc/index.html', '<a href="/versions/3.0.0%2Bmeta/doc/">Release</a>');
    await run();
    expect((await document('doc/index.html')).querySelector('a').getAttribute('href'))
        .toBe('../../3.0.0%2Bmeta/doc/index.html');
});
