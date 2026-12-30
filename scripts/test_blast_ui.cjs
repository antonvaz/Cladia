// Local/Online BLAST tabs, option persistence and dispatch without live BLAST requests.
const path = require('node:path');
const assert = require('node:assert/strict');
const check = require('./ui_check.cjs');

check(async ({ page, base, upload, artifacts }) => {
  const dna=await upload('dna.fa','>dna\n'+'ACGT'.repeat(50)),protein=await upload('protein.fa','>protein\n'+'MELWVKPQFSHDE'.repeat(10));
  let emptyLocal=false;const submitted=[];
  await page.route('**/api/tool-registry',async route=>{
    const response=await route.fetch(),registry=await response.json();
    const db=registry.engines.find(e=>e.id==='local_blast').options.find(o=>o.key==='database');
    db.choices=emptyLocal?[{value:'',label:'No local databases; add one in Settings → BLAST databases'}]:[
      {value:'local:dna-fixture',label:'DNA fixture',when:{key:'program',values:['megablast','dc-megablast','blastn','tblastn']}},
      {value:'local:protein-fixture',label:'Protein fixture',when:{key:'program',values:['blastx','blastp']}}];
    db.default=db.choices[0].value;
    await route.fulfill({json:registry});
  });
  await page.route('**/api/tool-registry/run',route=>{submitted.push(route.request().postDataJSON());return route.fulfill({json:{id:'ui-only-fixture'}});});
  await page.goto(base);await page.waitForFunction(()=>items.length===2);
  await page.evaluate(dna=>{selected=[dna];return openTool('blast');},dna);
  const dialog=page.locator('#blast-registered-dialog'),local=dialog.getByRole('tab',{name:'Local',exact:true}),online=dialog.getByRole('tab',{name:'Online',exact:true});
  const program=dialog.locator('[name=program]'),database=dialog.locator('[name=database]'),run=dialog.locator('button[value=run]');
  assert.equal(await dialog.locator('select[name=engine]').count(),0,'Location is not buried in an Engine dropdown');
  assert.equal(await online.getAttribute('aria-selected'),'true','Existing online default is preserved');
  assert((await online.boundingBox()).y<(await program.boundingBox()).y,'Location is chosen before the program');
  await program.selectOption('blastx');await dialog.locator('[name=entrez]').fill('Rhodophyta[organism]');await dialog.locator('[name=max_hits]').selectOption('100');
  await local.click();await program.selectOption('blastn');await dialog.locator('[name=max_hits]').selectOption('20');
  assert.equal(await database.inputValue(),'local:dna-fixture');assert.equal(await dialog.locator('[name=entrez]').count(),0);
  await online.click();assert.equal(await program.inputValue(),'blastx');assert.equal(await dialog.locator('[name=entrez]').inputValue(),'Rhodophyta[organism]');
  assert.equal(await dialog.locator('[name=max_hits]').inputValue(),'100');
  await online.focus();await page.keyboard.press('Home');
  assert.equal(await local.getAttribute('aria-selected'),'true');assert.equal(await program.inputValue(),'blastn');
  assert.deepEqual(await page.evaluate(()=>document.querySelector('#blast-registered-dialog form')._pickers.queries.ids()),[dna]);
  await page.screenshot({path:path.join(artifacts,'local.png')});
  await run.click();await dialog.waitFor({state:'hidden'});
  assert.equal(submitted[0].engine,'local_blast');assert.equal(submitted[0].options.database,'local:dna-fixture');
  assert(!Object.hasOwn(submitted[0].options,'entrez'),'Online-only settings never leak into a local request');
  await page.evaluate(()=>openTool('blast'));assert.equal(await local.getAttribute('aria-selected'),'true');
  await online.click();await page.screenshot({path:path.join(artifacts,'online.png')});
  await run.click();await dialog.waitFor({state:'hidden'});
  assert.equal(submitted[1].engine,'ncbi_blast');assert.equal(submitted[1].options.database,'nr');assert.equal(submitted[1].options.entrez,'Rhodophyta[organism]');
  await page.evaluate(()=>openTool('blast'));
  await page.evaluate(protein=>document.querySelector('#blast-registered-dialog form')._pickers.queries.set([protein]),protein);
  assert.equal(await program.inputValue(),'blastp');await local.click();assert.equal(await program.inputValue(),'blastp');assert.equal(await database.inputValue(),'local:protein-fixture');
  await page.keyboard.press('End');assert.equal(await online.getAttribute('aria-selected'),'true');
  await dialog.locator('button[value=cancel]').click();
  emptyLocal=true;await page.evaluate(()=>openTool('blast'));await local.click();
  assert(await run.isDisabled(),'Local runs require an installed database');await online.click();assert(await run.isEnabled(),'Online search stays available without local databases');
  await dialog.locator('button[value=cancel]').click();
  console.log(JSON.stringify({passed:true,checks:['prominent location tabs','keyboard navigation','per-engine option memory','shared query preservation','local/online request dispatch','protein compatibility','empty local database state']}));
});
