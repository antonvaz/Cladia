// Metadata tables and project ZIPs.
const path = require('node:path');
const assert = require('node:assert/strict');
const check = require('./ui_check.cjs');

check(async ({ page, base, api, upload, scratch }) => {
  const list = await upload('samples.fa', '>sampleA\nACGTACGT\n>sampleB\nACGTACGA\n');

  await page.goto(base);
  await page.waitForFunction(id => items.some(i => i.id === id), list);
  await page.evaluate(id => { selected = [id]; openMetaImport(); }, list);
  await page.locator('#meta-input').setInputFiles({ name: 'ambiguous.csv', mimeType: 'text/csv', buffer: Buffer.from('id,host\nsampleA,x\nsampleA,y\n') });
  await page.locator('#meta-preview').filter({ hasText: 'More than one row matches' }).waitFor();
  assert(await page.locator('#meta-run').isDisabled());
  await page.locator('#meta-input').setInputFiles({ name: 'metadata.csv', mimeType: 'text/csv', buffer: Buffer.from('id,host\nsampleA,Alga\nsampleB,Seaweed\n') });
  await page.waitForFunction(() => !document.getElementById('meta-run').disabled);
  await page.locator('#meta-run').click();
  await page.waitForFunction(() => !document.getElementById('meta-dialog').open);
  await page.locator('#settings-button').click();
  await page.locator('#settings-tabs [data-tab="space"]').click();
  await page.locator('#project-history').check();
  const downloadPromise = page.waitForEvent('download');
  await page.locator('#project-export').click();
  const download = await downloadPromise;
  const zip = path.join(scratch, 'Shared.zip');
  await download.saveAs(zip);
  await page.waitForFunction(() => !document.getElementById('project-choose').disabled);
  await page.locator('#project-file').setInputFiles(zip);
  await page.locator('#project-dialog[open]').waitFor();
  assert.match(await page.locator('#project-summary').textContent(), /1 items.*saved versions/);
  await page.locator('#project-name').fill('Shared project');
  await page.locator('#project-import').click();
  await page.waitForFunction(() => !document.getElementById('project-dialog').open);
  const all = await api('/api/library');
  assert.equal(all.filter(i => i.kind === 'list').length, 2);
  const imported = all.find(i => i.kind === 'sequence' && i.folder === 'Shared project' && i.name === 'sampleA');
  const metadata = await api(`/api/library/${imported.id}/metadata`);
  assert.equal(metadata.host, 'Alga');
  await page.locator('#project-file').setInputFiles({ name: 'bad.zip', mimeType: 'application/zip', buffer: Buffer.from('bad archive') });
  await page.locator('#project-status').filter({ hasText: 'Invalid project archive' }).waitFor();
  console.log('Browser smoke passed: ambiguous metadata blocked; metadata saved; ZIP exported/imported with history; invalid ZIP reported; no page errors.');
}, { page: { acceptDownloads: true, viewport: { width: 1200, height: 900 } } });
