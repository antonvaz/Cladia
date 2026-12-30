// Editing and saving sequences and alignments: what is typed meanwhile, and files changed elsewhere.
const assert = require('node:assert/strict');
const check = require('./ui_check.cjs');

check(async ({ page, base, api, upload }) => {
  const bases = async id => (await api(`/api/sequences/${id}`)).sequence;
  const a = await upload('a.fa', '>a\n' + 'ACGT'.repeat(30) + '\n');
  const list = await upload('l.fa', '>one\nACGTACGTAC\n>two\nGGGGCCCCGG\n>three\nTTTTAAAA\n');
  const aligned = await upload('al.fa', '>x\nAC--GTAC\n>y\nACGTGT--\n');
  const dialogs = []; let accept = true;
  page.on('dialog', d => { dialogs.push(d.message()); return accept ? d.accept() : d.dismiss(); });
  await page.goto(base); await page.waitForFunction(() => items.length === 6);

  // selects items and unlocks them for editing
  const open = async (ids, ready) => {
    await page.evaluate(ids => { selected = ids; return showSelection(); }, ids);
    await page.waitForFunction(ready);
    await page.evaluate(() => setEditMode(true));
    await page.waitForFunction(() => editable());
  };
  const unsaved = () => page.evaluate(() => hasUnsavedChanges());
  const save = () => page.evaluate(() => saveShown());

  // typed while a save is on its way: kept, and still unsaved
  await open([a], () => seqShown?.doc?.length === 120);
  await page.route('**/api/sequences/*', async route => { if (route.request().method() === 'PUT') await new Promise(r => setTimeout(r, 400)); await route.continue(); });
  await page.evaluate(() => { seqShown.doc.insert(0, 'AAAA'); const s = saveShown(); seqShown.doc.insert(0, 'CC'); return s; });
  assert.equal((await bases(a)).length, 124);
  assert.equal(await page.evaluate(() => seqShown.doc.length), 126);
  assert.equal(await unsaved(), true);
  await save();
  assert.equal((await bases(a)).length, 126);
  assert.equal(await unsaved(), false);
  await page.unroute('**/api/sequences/*');

  // changed by a job meanwhile: the edits here stay on screen, and saving asks
  const other = async id => { const data = await api(`/api/sequences/${id}`); await api('/api/locks/release', 'POST', { window: await page.evaluate(() => windowId) });
    await api(`/api/sequences/${id}`, 'PUT', { ...data, sequence: data.sequence + 'TTTTTTTTTT' }); };
  await page.evaluate(() => seqShown.doc.insert(0, 'G'));
  await other(a);
  await page.evaluate(() => loadList());
  await page.waitForTimeout(300);
  assert.equal(await page.evaluate(() => seqShown.doc.length), 127);
  accept = false; await save();
  assert.equal(dialogs.length, 1); assert.match(dialogs[0], /was changed after you opened it here/);
  assert.equal((await bases(a)).length, 136); assert.equal(await unsaved(), true);
  accept = true; await save();
  assert.equal((await bases(a)).length, 127); assert.equal(await unsaved(), false);
  const versions = await api(`/api/library/${a}/history`);
  assert(versions.versions.length >= 4);   // the other's version is among them

  // several sequences of a list: only the changed ones, one after the other
  await open([list + '-0', list + '-2'], () => seqShown?.docs?.length === 2);
  await page.evaluate(() => { seqShown.docs[0].insert(0, 'CC'); seqShown.docs[1].insert(0, 'GGG'); });
  await save();
  assert.deepEqual([await bases(list + '-0'), await bases(list + '-1'), await bases(list + '-2')], ['CCACGTACGTAC', 'GGGGCCCCGG', 'GGGTTTTAAAA']);
  assert.equal(await unsaved(), false);

  // an alignment
  await open([aligned], () => seqShown?.alignDoc?.names.length === 2);
  await page.evaluate(() => { seqShown.alignDoc.push(0, 0, 0, 1); refreshAlignment(); });
  assert.equal(await unsaved(), true);
  await page.evaluate(() => loadList()); await page.waitForTimeout(200);
  assert.equal(await unsaved(), true);
  const shown = await page.evaluate(() => seqShown.alignDoc.rows().map(r => r.sequence));
  await save();
  assert.equal(await unsaved(), false);
  assert.deepEqual((await api(`/api/alignment/${aligned}`)).map(r => r.sequence), shown);
  await page.evaluate(() => { seqShown.alignDoc.push(0, 0, 0, 1); refreshAlignment(); });
  await save();
  assert.equal(await unsaved(), false);   // the second save needs no question
  assert.equal(dialogs.length, 2);

  console.log(JSON.stringify({ passed: true, checks: ['typing while saving', 'changed elsewhere', 'several sequences', 'alignment gaps']}));
});
