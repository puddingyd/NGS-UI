// Same case saved from two pages: automatic merge and the conflict dialog.
// Synthetic data only; run with NODE_PATH pointing at Playwright.
const {chromium}=require('playwright');
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict');
const repo=path.resolve(__dirname,'..');
const shots=process.env.SHOT_DIR||'';
let stored={revision:0,status:{},edits:{},comment:'',updated_by:'',updated_from:'',updated_at:null};
const puts=[];
const server=http.createServer((req,res)=>{
  const p=new URL(req.url,'http://localhost').pathname;
  const json=(code,value)=>{res.writeHead(code,{'Content-Type':'application/json'});res.end(JSON.stringify(value));};
  if(p==='/api/samples/S1/report'&&req.method==='PUT'){
    let body='';req.on('data',b=>body+=b);req.on('end',()=>{
      const payload=JSON.parse(body);puts.push(payload);
      if(payload.base_revision!==stored.revision){
        json(409,{detail:{code:'report_conflict',message:'此個案已被其他人儲存',revision:stored.revision,
          updated_by:stored.updated_by,updated_from:stored.updated_from,updated_at:stored.updated_at}});return;
      }
      stored={...stored,status:payload.status,edits:payload.edits,comment:payload.comment,
        revision:stored.revision+1,updated_by:'me',updated_from:'dgm',updated_at:new Date().toISOString()};
      json(200,stored);
    });return;
  }
  if(p.startsWith('/api/')){
    let value={};
    if(p==='/api/auth/me')value={username:'SYNTHETIC'};
    else if(p==='/api/samples/S1/report')value=stored;
    else if(p==='/api/options')value={category_options:[],category_counts:{},category_revision:'r'};
    else if(p==='/api/samples/unregistered')value={items:[],updated_at:1};
    else if(p==='/api/dragen/jobs')value={jobs:[]};
    else if(p==='/api/samples')value=[];
    json(200,value);return;
  }
  const target=path.resolve(repo,'frontend',p==='/'?'index.html':p.slice(1));
  if(!target.startsWith(path.join(repo,'frontend')+path.sep)||!fs.existsSync(target)){res.writeHead(404);res.end();return;}
  res.setHeader('Content-Type',target.endsWith('.js')?'text/javascript':target.endsWith('.css')?'text/css':'text/html; charset=utf-8');
  let body=fs.readFileSync(target,'utf8');
  if(p==='/app.js')body+=`
window.renderAll=()=>{updateSaveHint();};
window.conflictTest={state,saveChanges,
  begin(reports){state.currentLIS='S1';state.index=[{LIS_ID:'S1',sample_id:'S1'}];state.data={variants:{a:{gene_symbol:'GENEA'}}};
    state.reports=reports;_reportBase=_reportSnapshot(reports);state.dirty=false;},
  hint:()=>document.querySelector('.js-save-hint')?.textContent||''};`;
  res.end(body);
});
(async()=>{
  await new Promise(r=>server.listen(0,'127.0.0.1',r));
  const browser=await chromium.launch({executablePath:process.env.CHROME_EXECUTABLE_PATH||undefined,headless:true});
  try{
    const page=await browser.newPage({viewport:{width:1280,height:900}}),errors=[];
    page.on('pageerror',e=>errors.push(String(e)));
    await page.goto(`http://127.0.0.1:${server.address().port}/`);
    await page.waitForFunction(()=>window.conflictTest);

    // 1) Someone else marked variant b; this page marked variant a. Both kept, no dialog.
    await page.evaluate(()=>conflictTest.begin({revision:0,status:{},edits:{},comment:''}));
    stored={...stored,revision:1,status:{b:'2'},comment:'theirs',updated_by:'amy',updated_from:'dgx',updated_at:new Date().toISOString()};
    await page.evaluate(async()=>{conflictTest.state.reports.status.a='1';conflictTest.state.dirty=true;await conflictTest.saveChanges({silent:true});});
    assert.deepEqual(stored.status,{a:'1',b:'2'});
    assert.equal(stored.comment,'theirs');
    assert.equal(stored.revision,2);
    assert.equal(await page.locator('#report-conflict-modal').isHidden(),true);
    const hint=await page.evaluate(()=>conflictTest.hint());
    assert.match(hint,/已合併 amy（在 DGX）/);
    assert.equal(await page.evaluate(()=>conflictTest.state.reports.revision),2);
    assert.equal(await page.evaluate(()=>conflictTest.state.dirty),false);

    // 2) Both changed the comment: the dialog asks; "保留我的修改" saves mine.
    stored={...stored,revision:3,comment:'other comment',updated_by:'amy',updated_from:'dgx'};
    const saving=page.evaluate(async()=>{conflictTest.state.reports.comment='my comment';conflictTest.state.dirty=true;await conflictTest.saveChanges({silent:true});});
    await page.locator('#report-conflict-modal').waitFor({state:'visible'});
    const rows=await page.locator('.report-conflict-table tbody tr').allTextContents();
    assert.equal(rows.length,1);
    assert.match(rows[0],/Comment/);assert.match(rows[0],/my comment/);assert.match(rows[0],/other comment/);
    await page.keyboard.press('Escape');
    assert.equal(await page.locator('#report-conflict-modal').isVisible(),true,'Escape must not dismiss the dialog');
    if(shots)await page.locator('#report-conflict-modal .modal-card').screenshot({path:path.join(shots,'report-conflict.png')});
    await page.locator('[data-report-conflict="mine"]').click();
    await saving;
    assert.equal(stored.comment,'my comment');
    assert.deepEqual(stored.status,{a:'1',b:'2'});

    // 3) Both changed the same variant's status; "改用對方的修改" keeps theirs and needs no save.
    stored={...stored,revision:stored.revision+1,status:{a:'C',b:'2'},updated_by:'amy'};
    const before=puts.length;
    const saving2=page.evaluate(async()=>{conflictTest.state.reports.status.a='2';conflictTest.state.dirty=true;await conflictTest.saveChanges({silent:true});});
    await page.locator('#report-conflict-modal').waitFor({state:'visible'});
    assert.match(await page.locator('.report-conflict-table tbody').textContent(),/GENEA a 的狀態/);
    await page.locator('[data-report-conflict="theirs"]').click();
    await saving2;
    assert.equal(puts.length,before+1,'only the refused save was sent');
    assert.equal(await page.evaluate(()=>conflictTest.state.reports.status.a),'C');
    assert.equal(await page.evaluate(()=>conflictTest.state.dirty),false);

    // Phone width: dialog fits without horizontal page scroll.
    await page.setViewportSize({width:390,height:800});
    stored={...stored,revision:stored.revision+1,comment:'x'.repeat(200),updated_by:'amy'};
    const saving3=page.evaluate(async()=>{conflictTest.state.reports.comment='y'.repeat(200);conflictTest.state.dirty=true;await conflictTest.saveChanges({silent:true});});
    saving3.catch(()=>{});
    await page.locator('#report-conflict-modal').waitFor({state:'visible'});
    const widths=await page.evaluate(()=>({doc:document.documentElement.scrollWidth,win:window.innerWidth,card:document.querySelector('#report-conflict-modal .modal-card').getBoundingClientRect().right}));
    assert.ok(widths.card<=widths.win,JSON.stringify(widths));
    if(shots)await page.screenshot({path:path.join(shots,'report-conflict-phone.png')});
    await page.locator('[data-report-conflict="mine"]').click();
    await saving3;
    assert.equal(stored.comment,'y'.repeat(200));
    assert.deepEqual(errors,[]);
    console.log('report conflict browser test: ok');
  }finally{await browser.close();server.close();}
})().catch(e=>{console.error(e);process.exit(1);});
