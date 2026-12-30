// Generated-tool regression smoke: real dialogs, registry submissions and native MAFFT.
const assert = require('node:assert/strict');
const check = require('./ui_check.cjs');

check(async ({ page, base, api, upload }) => {
  await api('/api/folders', 'POST', {name: 'Results'});
  const ids = [];
  for (const name of ['alpha', 'beta']) {
    const text = `>${name}\nATG${'GCT'.repeat(130)}TAA\n`;
    ids.push(await upload(name + '.fa', text, 'Results'));
  }
  const submitted = [];
  page.on('request', req => { if (req.method() === 'POST' && req.url().endsWith('/api/tool-registry/run')) submitted.push(req.postDataJSON()); });
  await page.goto(base);
  await page.waitForFunction(() => items.length >= 2 && document.querySelector('[data-tool=align]'));
  async function select(selection) {
    await page.evaluate(selection => { selected = selection; scheduleToolStates(); }, selection);
  }
  async function submit(category, operation, selection) {
    await select(selection);
    await page.locator(`#toolbar [data-tool=${category}]`).click();
    const dialog = page.locator(`#${category}-registered-dialog`);
    await dialog.waitFor({state: 'visible'});
    const label = operation === 'align.new' ? 'New alignment' : 'Find ORFs';
    await dialog.getByRole('button', {name: label, exact: true}).first().click();
    if (operation === 'annotate.orfs') await dialog.locator('[name=save_copy]').check();
    const destination = dialog.locator('.result-destination select');
    if (await destination.count()) await destination.selectOption('Results');
    const responsePromise = page.waitForResponse(r => r.request().method() === 'POST' && r.url().endsWith('/api/tool-registry/run'));
    await dialog.locator('.actions button[value=run]').click();
    const response = await responsePromise;
    assert(response.ok(), await response.text());
    const result = await response.json(), jobs = Array.isArray(result) ? result : [result];
    await dialog.waitFor({state: 'hidden'});
    const outputs = [];
    for (const job of jobs) {
      let completed;
      for (let i = 0; i < 300; i++) {
        completed = await api('/api/logs/' + job.id);
        if (['done', 'failed', 'cancelled'].includes(completed.status)) break;
        await new Promise(r => setTimeout(r, 200));
      }
      assert.equal(completed.status, 'done', JSON.stringify(completed));
      assert(completed.outputs.length);
      assert.match(completed.log, /Run details/);
      outputs.push(...completed.outputs);
    }
    assert.equal(submitted.at(-1).operation, operation);
    return outputs;
  }
  const aligned = await submit('align', 'align.new', ids);
  await submit('annotate', 'annotate.orfs', [ids[0]]);
  const registry = await api('/api/tool-registry');
  await page.evaluate(async () => { await refreshShown(); });
  for (const category of registry.categories) {
    await select(category.id === 'tree' ? [aligned[0].id] : ids);
    // Download sits beside Import, the other categories in the toolbar
    await page.locator(category.id === 'download' ? '#add-download' : `#toolbar [data-tool=${category.id}]`).click();
    const dialog = page.locator(`#${category.id}-registered-dialog`);
    await dialog.waitFor({state: 'visible'});
    assert(await dialog.locator('h3').textContent());
    await dialog.locator('.actions button[value=cancel]').click();
    await dialog.waitFor({state: 'hidden'});
  }
  const library = await api('/api/library');
  const entries = Array.isArray(library) ? library : library.items;
  for (const output of aligned) assert.equal(entries.find(i => i.id === output.id).folder, 'Results');
  console.log(JSON.stringify({passed: true, dialogs: registry.categories.length, submissions: submitted.map(s => s.operation)}));
});
