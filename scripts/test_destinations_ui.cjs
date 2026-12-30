// The folder a result goes to: guessed from the inputs, asked when they are mixed.
const path = require('node:path');
const assert = require('node:assert/strict');
const check = require('./ui_check.cjs');

check(async ({ page, base, api, upload, artifacts }) => {
  for(const name of ['Project A','Project B','References']) await api('/api/folders','POST',{name});
  const add=(name,folder)=>upload(name+'.fa','>'+name+'\n'+'ACGT'.repeat(100)+'\n',folder);
  const a=await add('a','Project A'),a2=await add('a2','Project A'),b=await add('b','Project B'),ref=await add('ref','References');
  const requests=[];
  await page.route('**/api/tool-registry/run',async route=>{requests.push(route.request().postDataJSON());await route.fulfill({json:{id:'qa',status:'queued'}});});
  await page.goto(base);await page.waitForFunction(()=>items.length>=4);
  const align=page.locator('#align-registered-dialog'),choice=align.locator('.result-destination select'),run=align.locator('button[value=run]');
  async function open(tool,ids,operation){
    await page.evaluate(async({tool,ids,operation})=>{selected=ids;await openTool(tool);document.querySelector(`#${tool}-registered-dialog form`)._activateOperation(operation);},{tool,ids,operation});
    await page.locator(`#${tool}-registered-dialog`).waitFor({state:'visible'});
  }
  const pick=(slot,ids)=>page.evaluate(({slot,ids})=>document.querySelector('#align-registered-dialog form')._pickers[slot].set(ids),{slot,ids});
  await open('align',[a,a2],'align.new');assert.equal(await choice.inputValue(),'Project A');
  // Picker changes refresh the inferred folder without changing manual choices.
  await pick('sequences',[b]);assert.equal(await choice.inputValue(),'Project B');
  await pick('sequences',[a,b]);assert.equal(await choice.inputValue(),'');
  await run.click();assert.equal(requests.length,0);
  await choice.selectOption('Project A');
  await pick('sequences',[b,a2]);assert.equal(await choice.inputValue(),'Project A');
  await page.screenshot({path:path.join(artifacts,'combined-destination.png')});
  await run.click();await align.waitFor({state:'hidden'});
  assert.equal(requests.at(-1).folder,'Project A');
  await open('align',[a],'align.add');await pick('add_to',[ref]);
  assert.equal(await choice.inputValue(),'Project A','reference folder must not override the query');
  await choice.selectOption('/');await run.click();await align.waitFor({state:'hidden'});
  assert.equal(requests.at(-1).folder,null);assert.deepEqual(requests.at(-1).inputs.add_to,[ref]);
  for(const [tool,operation] of [['assemble','assemble.one'],['primers','primers.test'],['map','map.reads']]) {
    await page.evaluate(()=>setFolder('Project A'));await open(tool,[a2,b],operation);
    const dialog=page.locator(`#${tool}-registered-dialog`),result=dialog.locator('.result-destination select');
    assert.equal(await result.inputValue(),tool==='map'?'Project A':'',tool);
    await result.selectOption('Project B');
    await dialog.locator('.actions button[value=cancel]').click();await dialog.waitFor({state:'hidden'});
  }
  // Grouping mixed-folder sequences requires the same explicit destination.
  await page.evaluate(ids=>{window.grouping=groupSelected(ids,'Combined',false);},[a,b]);
  const dialog=page.getByRole('dialog').filter({has:page.getByRole('heading',{name:'Result destination',exact:true})});
  await dialog.waitFor();await dialog.getByLabel('Save result in').selectOption('Project B');
  await dialog.getByRole('button',{name:'Continue',exact:true}).click();await page.evaluate(()=>window.grouping);
  const grouped=await page.evaluate(()=>items.find(it=>it.name==='Combined'));
  assert.equal(grouped.folder,'Project B');
  console.log(JSON.stringify({passed:true,requests:requests.length,artifacts}));
}, { data: process.env.CLADIA_LONG_READ_DATA });
