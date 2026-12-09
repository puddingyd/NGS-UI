// Secondary progress (v10.122): topbar rows 二級 above 三級 and the modal bar.
// Synthetic data only; run with NODE_PATH pointing at Playwright.
const {chromium}=require('playwright');
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict');
const repo=path.resolve(__dirname,'..');
const shots=process.env.SHOTS||'';
let secondary={batch_name:'261209_WES',seq_type:'WES',host:'dgx',attempt:1,launched_at:'2026-12-09 09:00:00',finished:null,
  progress:{pct:45.2,phase:'nextflow',phase_label:'Nextflow',eta_seconds:4800,done_tasks:120,total_tasks:356,current:['PARABRICKS_FQ2BAM 3/8'],estimated_from:6,samples:8}};
let tertiary=true;
let last=secondary;
const job={job_id:'j1',state:'running',running:true,mode:'dragen',host:'dgm',sample_count:3,progress_pct:62,progress_eta_seconds:1500,step:'nextflow'};
const server=http.createServer((req,res)=>{
  const p=new URL(req.url,'http://localhost').pathname;
  const json=(code,value)=>{res.writeHead(code,{'Content-Type':'application/json'});res.end(JSON.stringify(value));};
  if(p==='/api/auth/me')return json(200,{id:1,username:'boss',name:'B',role:'admin'});
  if(p==='/api/secondary/launches/active')return json(200,{items:secondary?[secondary]:[]});
  if(p==='/api/secondary/launches')return json(200,{items:secondary?[secondary]:[]});
  if(p.startsWith('/api/secondary/launches/'))return json(200,{...(secondary||{...last,finished:'failed',closed_at:'2026-12-09 12:00:00'}),
    session:'ngs2_x',session_open:null,screen:'[aa/000001] NGS2:ALIGN:PARABRICKS_FQ2BAM (S1) | 3 of 8',log:''});
  if(p==='/api/dragen/jobs')return json(200,tertiary?[job]:[]);
  if(p==='/api/dragen/jobs/j1')return json(200,tertiary?job:{...job,state:'done',running:false});
  if(p.startsWith('/api/')){
    let value={};
    if(p==='/api/options')value={category_options:[],category_counts:{},category_revision:'r'};
    else if(p==='/api/samples/unregistered')value={items:[],updated_at:1};
    else if(p==='/api/samples')value=[];
    else if(p==='/api/secondary/fastqs')value={meta:{},wes:[],wgs:[]};
    return json(200,value);
  }
  const target=path.resolve(repo,'frontend',p==='/'?'index.html':p.slice(1));
  if(!target.startsWith(path.join(repo,'frontend')+path.sep)||!fs.existsSync(target)){res.writeHead(404);res.end();return;}
  res.setHeader('Content-Type',target.endsWith('.js')?'text/javascript':target.endsWith('.css')?'text/css':'text/html; charset=utf-8');
  res.end(fs.readFileSync(target));
});
(async()=>{
  await new Promise(r=>server.listen(0,r));
  const base=`http://127.0.0.1:${server.address().port}/`;
  const browser=await chromium.launch();
  const page=await browser.newPage({viewport:{width:1440,height:500}});
  try{
    await page.goto(base);
    await page.waitForFunction(()=>!document.getElementById('topbar-secondary-status').hidden
      && !document.getElementById('topbar-job-status').hidden);
    const rows=await page.$$eval('.topbar-job-row',els=>els.map(e=>({id:e.id,
      text:e.querySelector('.topbar-job-text').textContent,pct:e.querySelector('.topbar-job-pct').textContent,
      top:e.querySelector('.topbar-job-kind').getBoundingClientRect().top,
      bar:e.querySelector('.topbar-job-track').getBoundingClientRect().left})));
    assert.equal(rows[0].id,'topbar-secondary-status');
    assert.equal(rows[0].text,'261209_WES');
    assert.equal(await page.textContent('#topbar-secondary-status .topbar-job-eta'),'剩 1h20m');
    assert.equal(await page.textContent('#topbar-job-status .topbar-job-eta'),'剩 25m');
    assert.equal(rows[0].pct,'45%');
    assert.match(rows[1].text,/dragen@dgm · 3 samples/);
    assert.equal(rows[1].pct,'62%');
    assert.ok(rows[0].top<rows[1].top,'二級 above 三級');
    assert.ok(Math.abs(rows[0].bar-rows[1].bar)<1,'bars aligned');
    if(shots)await page.locator('.topbar').screenshot({path:`${shots}/topbar-wide.png`});
    // Narrow screens keep label, bar and percent.
    await page.setViewportSize({width:760,height:500});
    assert.equal(await page.$eval('#topbar-secondary-status .topbar-job-text',e=>e.getClientRects().length),0);
    if(shots)await page.locator('.topbar').screenshot({path:`${shots}/topbar-narrow.png`});
    await page.setViewportSize({width:1440,height:900});
    // Click the 二級 row: the modal opens on that batch with its progress bar.
    await page.click('#topbar-secondary-status .topbar-job-text');
    await page.waitForFunction(()=>!document.getElementById('secondary-launch-progress').hidden);
    assert.equal(await page.textContent('#secondary-launch-progress-text'),'45%');
    assert.match(await page.textContent('#secondary-launch-progress-step'),/Nextflow · PARABRICKS_FQ2BAM 3\/8 · 已完成 120\/356 個 task（預估） · 預估剩餘 約 1 小時 20 分/);
    if(shots)await page.locator('#secondary-launch-panel').screenshot({path:`${shots}/modal.png`});
    // Only 二級 left: the box keeps one row.
    tertiary=false;
    await page.waitForFunction(()=>document.getElementById('topbar-job-status').hidden,null,{timeout:20000});
    assert.equal(await page.$eval('#topbar-jobs',e=>e.hidden),false);
    // Failed: red, 失敗; closed (完成 / tmux ended): the row and the box go away.
    secondary={...secondary,finished:'failed'};last=secondary;
    await page.click('#secondary-launch-refresh');
    await page.waitForFunction(()=>document.querySelector('#topbar-secondary-status .topbar-job-pct').textContent==='失敗');
    assert.ok(await page.$eval('#topbar-secondary-status',e=>e.classList.contains('failed')));
    secondary=null;
    await page.click('#secondary-launch-refresh');
    await page.waitForFunction(()=>document.getElementById('topbar-jobs').hidden);
    assert.equal(await page.$eval('#secondary-launch-progress',e=>e.hidden),true);
    console.log('ok');
  }finally{await browser.close();server.close();}
})().catch(e=>{console.error(e);process.exit(1);});
