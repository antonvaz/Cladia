// What the browser checks (test_*_ui.cjs) share: each runs on its own Cladia server and an empty
// scratch library, never on an existing Cladia, in a headless Chrome.
// Needs Playwright, Chrome (or CLADIA_CHROME) and CLADIA_PYTHON (CONTRIBUTING.md).
const { chromium } = require('playwright');
const { spawn } = require('node:child_process');
const fs = require('node:fs/promises'), net = require('node:net'), os = require('node:os'), path = require('node:path');
const assert = require('node:assert/strict');

// check(async ({page, api, …}) => {…}): fails on what the check asserts and on any error of the page.
// options: page (Playwright's page options), data (a folder copied as the library).
module.exports = async function check(run, options = {}) {
  const scratch = await fs.mkdtemp(path.join(os.tmpdir(), 'cladia-ui-')), data = path.join(scratch, 'data');
  const artifacts = path.resolve(process.env.CLADIA_FIGURE_ARTIFACTS ||
    path.join('build/ui-checks', path.basename(process.argv[1]).replace(/^test_|_ui\.cjs$/g, '')));  // screenshots
  await fs.mkdir(artifacts, { recursive: true });
  for (const folder of ['library', '.cladia']) await fs.mkdir(path.join(data, folder), { recursive: true });
  if (options.data) await fs.cp(options.data, data, { recursive: true });
  const listener = net.createServer();
  await new Promise(resolve => listener.listen(0, '127.0.0.1', resolve));
  const { port } = listener.address();
  await new Promise(resolve => listener.close(resolve));
  const base = `http://127.0.0.1:${port}`;
  const server = spawn(process.env.CLADIA_PYTHON || 'python', ['-m', 'uvicorn', 'cladia.server:app', '--host', '127.0.0.1', '--port', String(port)],
    { cwd: path.resolve(__dirname, '..'), env: { ...process.env, CLADIA_DATA: data }, windowsHide: true, stdio: 'pipe' });
  let log = '', browser;
  for (const stream of [server.stdout, server.stderr]) stream.on('data', text => { log += text; });
  server.on('error', e => { log += e.message; });
  const api = async (route, method = 'GET', body) => {
    const response = await fetch(base + route, { method, headers: { 'Content-Type': 'application/json' }, body: body && JSON.stringify(body) });
    assert(response.ok, `${route}: ${response.status} ${await response.clone().text()}`);
    return response.json();
  };
  const upload = async (filename, text, folder) => (await api('/api/library/upload', 'POST', { filename, text, folder })).ids[0];
  try {
    let ready = false;
    for (let i = 0; i < 100 && !ready; i++) {
      ready = await fetch(base + '/api/library').then(r => r.ok, () => false);
      if (!ready) await new Promise(resolve => setTimeout(resolve, 100));
    }
    assert(ready, log);
    browser = await chromium.launch({ executablePath: process.env.CLADIA_CHROME || 'C:/Program Files/Google/Chrome/Application/chrome.exe', headless: true });
    const page = await browser.newPage({ viewport: { width: 1450, height: 1000 }, ...options.page });
    const errors = [];
    page.on('pageerror', e => { errors.push(e.message); console.error('Page error:', e.message); });
    await run({ page, browser, base, api, upload, errors, scratch, artifacts });
    assert.deepEqual(errors, []);
  } catch (e) {
    console.error(e);
    process.exitCode = 1;
  } finally {
    if (browser) await browser.close();
    server.kill();
    if (server.exitCode === null) await new Promise(resolve => server.once('exit', resolve));
    await fs.rm(scratch, { recursive: true, force: true });
  }
};
