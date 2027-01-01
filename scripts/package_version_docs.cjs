#!/usr/bin/env node
'use strict';

// Package an already-built release. Historical build tools are deliberately kept
// outside this script; only generated pages and their supporting assets change.
const fs = require('node:fs/promises');
const path = require('node:path');
const { JSDOM } = require('jsdom');

const PROJECT_HOSTS = new Set(['3dmol.org', 'www.3dmol.org', '3dmol.csb.pitt.edu']);
const SITE_PATH = /^(?:doc(?:\/|$)|build(?:\/|$)|tests(?:\/|$)|tutorials(?:\/|$)|doc-data(?:\/|$)|3Dmol(?:\/|$)|viewer\.(?:html|js|css)$)/;
const ASSET_EXTENSION = /\.(?:html?|css|js|mjs|json|md|txt|xml|svg|png|jpe?g|gif|ico|woff2?|ttf|otf|pdb|cif|bcif|sdf|mol2?|xyz|cube|pqr|gz)(?:[?#]|$)/i;
const QUOTED = /"(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*'|`(?:\\.|[^`\\])*`/g;

function normalizeBasePath(value) {
    if (!value.startsWith('/') || /[?#\\]/.test(value) || value.split('/').some(part => part === '..' || part === '.')) {
        throw new Error('base-path must be an absolute URL path without dot segments, query, or fragment');
    }
    return '/' + value.split('/').filter(Boolean).join('/') + (value === '/' ? '' : '/');
}

function within(root, file) {
    const relative = path.relative(root, file);
    return relative === '' || (!relative.startsWith('..' + path.sep) && relative !== '..' && !path.isAbsolute(relative));
}

async function exists(file) {
    try { return await fs.stat(file); } catch (error) {
        if (error.code === 'ENOENT' || error.code === 'ENOTDIR') return null;
        throw error;
    }
}

async function resolveDestination(value) {
    let parent = path.resolve(value);
    const missing = [];
    while (!(await exists(parent))) {
        missing.unshift(path.basename(parent));
        parent = path.dirname(parent);
    }
    return path.join(await fs.realpath(parent), ...missing);
}

async function packageVersionDocs({ source, destination, version, basePath = '/versions/', siteUrl = 'https://3dmol.org' }) {
    if (!/^[0-9]+\.[0-9]+(?:\.[0-9]+)?(?:-[0-9A-Za-z.-]+)?(?:\+[0-9A-Za-z.-]+)?$/.test(version || '')) {
        throw new Error('version must be a normalized numeric release version');
    }
    source = await fs.realpath(source);
    destination = await resolveDestination(destination);
    if (within(source, destination) || within(destination, source)) throw new Error('source and destination must not overlap');
    const origin = new URL(siteUrl);
    if (!['https:', 'http:'].includes(origin.protocol) || origin.pathname !== '/' || origin.search || origin.hash || origin.username || origin.password) {
        throw new Error('site-url must be an HTTP(S) origin');
    }
    siteUrl = origin.origin;
    basePath = normalizeBasePath(basePath);
    const prefix = basePath + encodeURIComponent(version) + '/';
    const repackaging = !!(await exists(path.join(source, 'packaging-report.json')));
    const hosts = new Set([...PROJECT_HOSTS, origin.hostname.toLowerCase()]);
    if (!(await exists(path.join(source, 'doc/index.html')))?.isFile()) throw new Error('source is missing doc/index.html');
    if (!(await exists(path.join(source, 'build/3Dmol-min.js')))?.isFile()) throw new Error('source is missing the release build/3Dmol-min.js');
    await fs.mkdir(destination, { recursive: true });
    if ((await fs.readdir(destination)).length) throw new Error('destination must be empty');

    const copied = new Set();
    const queue = [];
    const references = [];
    const warnings = new Set();

    async function copy(relative, recursive = false) {
        if (!relative || relative.startsWith('/') || relative.split('/').includes('..')) return false;
        const input = path.join(source, relative);
        const stat = await exists(input);
        if (!stat) return false;
        if (!within(source, await fs.realpath(input))) throw new Error(`Asset escapes the release checkout: ${relative}`);
        if (stat.isDirectory()) {
            if (!recursive) return false;
            for (const entry of await fs.readdir(input)) await copy(path.posix.join(relative, entry), true);
            return true;
        }
        if (!stat.isFile()) throw new Error(`Unsupported release asset: ${relative}`);
        if (copied.has(relative)) return true;
        copied.add(relative);
        const output = path.join(destination, relative);
        await fs.mkdir(path.dirname(output), { recursive: true });
        await fs.copyFile(input, output);
        // Keep distributed library files byte-for-byte unchanged. Generated
        // documentation scripts and example scripts may need URL relocation.
        if (!relative.startsWith('build/') && /\.(?:html?|css|js|mjs|md|xml|txt|json)$/i.test(relative)) queue.push(relative);
        return true;
    }

    await copy('doc', true);
    await copy('build', true);

    function relativeUrl(file, target, directory = false) {
        const relative = path.posix.relative(path.posix.dirname(file), target) || '.';
        return relative.split('/').map(encodeURIComponent).join('/') + (directory ? '/' : '');
    }

    function targetFor(value, file, { script = false } = {}) {
        if (!value || /^(?:#|\?|data:|blob:|mailto:|tel:|javascript:)/i.test(value)) return null;
        let parsed;
        const absolute = /^(?:[a-z][a-z0-9+.-]*:|\/\/)/i.test(value);
        if (absolute) {
            try { parsed = new URL(value, siteUrl); } catch { return null; }
            const host = parsed.hostname.toLowerCase();
            // Live examples must use the archived bundle even when the authored
            // page requested a different release from an npm CDN.
            const cdn = ((host === 'cdn.jsdelivr.net' && parsed.pathname.startsWith('/npm/3dmol'))
                || (host === 'unpkg.com' && parsed.pathname.startsWith('/3dmol')))
                && parsed.pathname.match(/\/build\/(3Dmol(?:\.ui)?(?:-min)?\.js)$/);
            if (cdn) parsed = new URL('/build/' + cdn[1], siteUrl);
            else if (!hosts.has(host)) return null;
        } else {
            // A theme also stores slugs such as "glviewer/index.html" and
            // labels such as "3Dmol.js" in scripts. Those are not URLs relative
            // to the current page. Only relocate explicit URL/path literals.
            if (script && !(/^\.{1,2}\//.test(value) && ASSET_EXTENSION.test(value))
                && !(value.startsWith('/') && (SITE_PATH.test(value.slice(1))
                    || value.startsWith(basePath) || value.startsWith('/versions/')))) return null;
            try { parsed = new URL(value, siteUrl + (repackaging ? prefix : '/') + file); } catch { return null; }
        }
        let pathname = parsed.pathname;
        // The shared picker and links to other versions deliberately leave the
        // selected snapshot. Do not package them as release-local files.
        for (const archiveBase of new Set([basePath, '/versions/'])) {
            let archivePath = pathname === archiveBase.replace(/\/$/, '') ? ''
                : pathname.startsWith(archiveBase) ? pathname.slice(archiveBase.length) : null;
            if (archivePath !== null) {
                try { archivePath = decodeURIComponent(archivePath); } catch { continue; }
                if (archivePath.split('/').includes('..') || /[\\\0]/.test(archivePath)) {
                    throw new Error(`Invalid archive link in ${file}: ${value}`);
                }
            }
            if (archivePath !== null && !pathname.startsWith(prefix)
                && (!archivePath || /^(?:index\.html|versions\.json)$/.test(archivePath)
                    || /^[0-9]+\.[0-9]+(?:\.[0-9]+)?(?:[-+][^/]*)?\//.test(archivePath))) {
                return { shared: !archivePath || archivePath.endsWith('/') ? archivePath + 'index.html' : archivePath,
                    query: parsed.search, hash: parsed.hash };
            }
        }
        if (pathname.startsWith(prefix)) pathname = pathname.slice(prefix.length);
        else pathname = pathname.replace(/^\//, '');
        // An absolute project-home link is intentional navigation outside the
        // snapshot, rather than a request to archive the whole website.
        if (!pathname || (absolute && !SITE_PATH.test(pathname))) return null;
        let decoded;
        try { decoded = decodeURIComponent(pathname); } catch { return null; }
        if (decoded.split('/').some(part => part === '..') || decoded.includes('\\') || decoded.includes('\0')) {
            throw new Error(`Invalid asset path in ${file}: ${value}`);
        }
        return { path: decoded, query: parsed.search, hash: parsed.hash, absolute };
    }

    async function relocate(value, file, { kind = 'navigation', absolute = false, script = false, preserveRelative = false, scriptRoot = false } = {}) {
        const target = targetFor(value, file, { script });
        if (!target) return value;
        if (target.shared) {
            return (absolute ? siteUrl + basePath + target.shared
                : relativeUrl(scriptRoot ? 'index.html' : file, '../' + target.shared)) + target.query + target.hash;
        }
        let relative = target.path;
        let stat = await exists(path.join(source, relative));
        // Older examples were authored relative to a flat documentation page;
        // recognize the historical data directories when a later theme nests it.
        if (!stat && file.startsWith('doc/')) {
            const data = relative.match(/(?:^|\/)(test_structs|doc-data)\/(.+)$/);
            if (data) {
                const candidates = data[1] === 'test_structs'
                    ? [`tests/test_structs/${data[2]}`]
                    : [`doc-data/${data[2]}`, `tutorials/doc-data/${data[2]}`];
                for (const candidate of candidates) {
                    const candidateStat = await exists(path.join(source, candidate));
                    if (candidateStat) { relative = candidate; stat = candidateStat; break; }
                }
            }
        }
        if (stat?.isDirectory()) {
            if ((await exists(path.join(source, relative, 'index.html')))?.isFile()) await copy(path.posix.join(relative, 'index.html'));
        } else if (stat?.isFile()) await copy(relative);

        references.push({ file, path: relative, kind });
        // CommonJS/AMD/ES-module identifiers are relative to the script, and
        // browser fetch paths can be relative to the document. Keeping the
        // original layout lets both continue working without guessing intent.
        if (preserveRelative && !target.absolute && !value.startsWith('/') && relative === target.path) return value;
        let query = target.query;
        // A viewer link may itself refer to a project-hosted molecule by URL.
        if (query && /(?:^|\/)viewer\.html$/.test(relative)) {
            const params = new URLSearchParams(query);
            if (params.has('url')) {
                const dataUrl = params.get('url');
                if (/^(?:https?:\/\/|\/)/i.test(dataUrl)) {
                    const updated = await relocate(dataUrl, relative, { kind: 'asset' });
                    if (updated !== dataUrl) { params.set('url', updated); query = '?' + params.toString(); }
                }
            }
        }
        const encoded = relative.split('/').map(encodeURIComponent).join('/');
        if (absolute) return siteUrl + prefix + encoded + query + target.hash;
        let directory = stat?.isDirectory() || relative.endsWith('/');
        if (kind === 'navigation' && directory && (await exists(path.join(source, relative, 'index.html')))?.isFile()) {
            relative = path.posix.join(relative, 'index.html');
            directory = false;
        }
        return relativeUrl(scriptRoot ? 'index.html' : file, relative, directory) + query + target.hash;
    }

    async function relocateLiterals(text, file, externalScript = false) {
        // Only literal URL values in executable scripts are changed. This is not
        // applied to the rendered source pages or code-example text.
        let result = '', end = 0;
        for (const match of text.matchAll(QUOTED)) {
            const quote = match[0][0];
            const raw = match[0].slice(1, -1);
            if (quote === '`' && raw.includes('${')) {
                if (/(?:3dmol\.org|3dmol\.csb\.pitt\.edu)\/build\//i.test(raw)) {
                    throw new Error(`${file}: cannot pin a dynamic project bundle URL`);
                }
                continue;
            }
            // Escaped quotes and control characters cannot form a standalone
            // file URL. Leave them to the historical program unchanged.
            if (/\\(?!\/)/.test(raw)) continue;
            let left = match.index - 1, right = match.index + match[0].length;
            while (left >= 0 && /\s/.test(text[left])) left--;
            while (right < text.length && /\s/.test(text[right])) right++;
            const before = text.slice(Math.max(0, left - 32), left + 1);
            // Property names and static module specifiers require literal
            // strings. Property names are identifiers rather than resource URLs.
            if (/[{,]$/.test(before) && text[right] === ':') continue;
            const moduleSpecifier = /\b(?:from|import)\s*$/.test(before) || /\brequire\s*\(\s*$/.test(before);
            const value = raw.replace(/\\\//g, '/');
            let updated = await relocate(value, file, {
                kind: 'script-reference', script: true, preserveRelative: true, scriptRoot: externalScript && !moduleSpecifier
            });
            if (updated === value) continue;
            if (moduleSpecifier && !/^(?:[a-z][a-z0-9+.-]*:|\.{1,2}\/|\/)/i.test(updated)) updated = './' + updated;
            const literal = quote + updated.replace(/\\/g, '\\\\').replace(new RegExp(quote, 'g'), '\\' + quote) + quote;
            // Browser URL strings in external scripts resolve against the page,
            // not the script. Capture the snapshot root in each HTML document so
            // callbacks and scripts shared by nested pages use the same assets.
            result += text.slice(end, match.index) + (externalScript && !moduleSpecifier
                ? `new URL(${literal}, globalThis.__3dmolDocArchiveRoot).href` : literal);
            end = match.index + match[0].length;
        }
        return result + text.slice(end);
    }

    async function relocateCss(text, file) {
        const pattern = /url\(\s*(["']?)([^)'"\s]+)\1\s*\)/g;
        let result = '', end = 0;
        for (const match of text.matchAll(pattern)) {
            const updated = await relocate(match[2], file, { kind: 'asset' });
            result += text.slice(end, match.index) + `url("${updated.replace(/"/g, '%22')}")`;
            end = match.index + match[0].length;
        }
        return result + text.slice(end);
    }

    async function processHtml(text, file) {
        const dom = new JSDOM(text);
        const document = dom.window.document;
        for (const node of document.querySelectorAll('[data-doc-version], script[data-doc-archive-base]')) node.remove();
        for (const node of document.querySelectorAll('[href], [src], [poster], [action], [data-href], [data-url], [data-pdb-url]')) {
            if (node.closest('pre, code')) continue;
            for (const name of ['href', 'src', 'poster', 'action', 'data-href', 'data-url', 'data-pdb-url']) {
                if (!node.hasAttribute(name)) continue;
                const navigation = (name === 'href' && node.tagName === 'A') || name === 'action';
                const canonical = name === 'href' && node.tagName === 'LINK' && node.rel === 'canonical';
                node.setAttribute(name, await relocate(node.getAttribute(name), file, {
                    kind: navigation || canonical ? 'navigation' : 'asset', absolute: canonical
                }));
            }
        }
        for (const node of document.querySelectorAll('script:not([src])')) {
            if (node.closest('pre, code')) continue;
            const type = (node.type || '').toLowerCase();
            if (/json/.test(type)) {
                // Hydration data has both actual URLs and theme-relative slugs.
                // Preserve slug/currentSlug and human labels verbatim.
                const walk = async (value, key) => {
                    if (Array.isArray(value)) return Promise.all(value.map(item => walk(item)));
                    if (value && typeof value === 'object') return Object.fromEntries(await Promise.all(
                        Object.entries(value).map(async ([name, item]) => [name, await walk(item, name)])));
                    return typeof value === 'string' && /^(?:href|src|url|mdUrl|sourceHref|basePath|searchIndexUrl)$/.test(key || '')
                        ? relocate(value, file, { kind: key === 'basePath' ? 'script-reference' : 'navigation', script: true }) : value;
                };
                try {
                    node.textContent = JSON.stringify(await walk(JSON.parse(node.textContent))).replace(/</g, '\\u003c');
                } catch (error) {
                    if (!(error instanceof SyntaxError)) throw error;
                    warnings.add(`${file}: could not inspect nonstandard JSON script`);
                }
            } else if (!type || /(?:javascript|ecmascript)/.test(type) || type === 'module') {
                node.textContent = await relocateLiterals(node.textContent, file);
            }
        }
        for (const node of document.querySelectorAll('style, [style]')) {
            if (node.closest('pre, code')) continue;
            if (node.tagName === 'STYLE') node.textContent = await relocateCss(node.textContent, file);
            else node.setAttribute('style', await relocateCss(node.getAttribute('style'), file));
        }
        const refresh = document.querySelector('meta[http-equiv="refresh" i]');
        if (refresh) {
            const match = refresh.content.match(/^(\s*\d+\s*;\s*url\s*=\s*)(.*)$/i);
            if (match) refresh.content = match[1] + await relocate(match[2], file);
        }
        if (file.startsWith('doc/')) {
            const banner = document.createElement('aside');
            banner.setAttribute('data-doc-version', version);
            banner.setAttribute('aria-label', 'Documentation version');
            banner.setAttribute('style', 'position:fixed;bottom:12px;right:12px;z-index:2147483647;padding:8px 12px;background:#fff;color:#222;border:1px solid #aaa;border-radius:4px;font:14px sans-serif;box-shadow:0 2px 6px #0002');
            banner.append(document.createTextNode(`3Dmol.js ${version} · `));
            const link = document.createElement('a');
            link.href = relativeUrl(file, '../index.html');
            link.textContent = 'All versions';
            banner.append(link);
            document.body.append(banner);
        }
        const bootstrap = document.createElement('script');
        bootstrap.setAttribute('data-doc-archive-base', '');
        bootstrap.textContent = 'globalThis.__3dmolDocArchiveRoot = new URL('
            + JSON.stringify(relativeUrl(file, '.', true)) + ', document.baseURI).href;';
        document.head.prepend(bootstrap);
        const output = dom.serialize();
        dom.window.close();
        return output;
    }

    async function processText(text, file) {
        const transform = async line => {
            // Link destinations and HTML/metadata URL attributes are safe to
            // rewrite without touching inline code or fenced program examples.
            const pattern = /\]\(([^\s)]+)\)|\b(?:href|src|sourceHref)=["']([^"']+)["']|https?:\/\/[^\s<>"')]+|<loc>([^<]+)<\/loc>/g;
            let result = '', end = 0;
            for (const match of line.matchAll(pattern)) {
                const original = match[1] || match[2] || match[3] || match[0];
                const value = file.endsWith('.md') ? original.replace(/\\([^\w\s])/g, '$1') : original;
                const updated = await relocate(value, file, { absolute: /^https?:/i.test(value) || !!match[3] });
                result += line.slice(end, match.index) + match[0].replace(original, updated);
                end = match.index + match[0].length;
            }
            return result + line.slice(end);
        };
        // Preserve fences and inline backticks in Markdown. XML and llms.txt
        // contain metadata rather than source examples.
        if (!file.endsWith('.md')) return transform(text);
        let fence;
        const lines = [];
        for (const line of text.split(/(?<=\n)/)) {
            const marker = line.match(/^ {0,3}(`{3,}|~{3,})/);
            if (fence) {
                if (marker && marker[1][0] === fence[0] && marker[1].length >= fence.length) fence = undefined;
                lines.push(line);
            } else if (marker) {
                fence = marker[1]; lines.push(line);
            } else {
                const pieces = line.split(/(`+[^`]*`+)/);
                lines.push((await Promise.all(pieces.map((piece, i) => i % 2 ? piece : transform(piece)))).join(''));
            }
        }
        return lines.join('');
    }

    for (let i = 0; i < queue.length; i++) {
        const file = queue[i];
        const output = path.join(destination, file);
        const text = await fs.readFile(output, 'utf8');
        let updated = text;
        if (/\.html?$/i.test(file)) updated = await processHtml(text, file);
        else if (/\.css$/i.test(file)) updated = await relocateCss(text, file);
        else if (/\.(?:js|mjs|json)$/i.test(file)) updated = await relocateLiterals(text, file, /\.(?:js|mjs)$/i.test(file));
        else updated = await processText(text, file);
        if (updated !== text) await fs.writeFile(output, updated);
    }

    const failures = new Set();
    for (const ref of references) {
        let target = path.join(destination, ref.path);
        let stat = await exists(target);
        if (stat?.isDirectory()) { target = path.join(target, 'index.html'); stat = await exists(target); }
        if (stat?.isFile()) continue;
        // A script can contain a URL prefix which is later concatenated with a
        // filename. Such prefixes cannot be validated as individual resources.
        if (ref.kind === 'script-reference' && ref.path.endsWith('/')) continue;
        const message = `${ref.file}: missing ${ref.kind} target ${ref.path}`;
        if (ref.kind === 'asset' || (ref.kind === 'script-reference' && ref.path.startsWith('build/'))) failures.add(message);
        else warnings.add(message);
    }
    const report = {
        version, basePath, siteUrl, url: siteUrl + prefix + 'doc/',
        files: copied.size, warnings: [...warnings].sort(), failures: [...failures].sort()
    };
    await fs.writeFile(path.join(destination, 'packaging-report.json'), JSON.stringify(report, null, 2) + '\n');
    if (failures.size) throw new Error(`Documentation packaging failed: ${[...failures].slice(0, 8).join('; ')}${failures.size > 8 ? ` (${failures.size} total)` : ''}`);
    return report;
}

async function main(argv) {
    const options = {};
    const names = { '--source': 'source', '--destination': 'destination', '--version': 'version', '--base-path': 'basePath', '--site-url': 'siteUrl' };
    for (let i = 0; i < argv.length; i++) {
        const key = names[argv[i]];
        if (!key || !argv[i + 1]) throw new Error('Usage: package_version_docs.cjs --source DIR --destination DIR --version VERSION [--base-path /versions/] [--site-url https://3dmol.org]');
        options[key] = argv[++i];
    }
    if (!options.source || !options.destination || !options.version) throw new Error('--source, --destination, and --version are required');
    const report = await packageVersionDocs(options);
    process.stdout.write(JSON.stringify(report) + '\n');
}

module.exports = { packageVersionDocs, normalizeBasePath };
if (require.main === module) main(process.argv.slice(2)).catch(error => { console.error(error.message); process.exitCode = 1; });
