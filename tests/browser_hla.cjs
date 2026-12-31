// HLA card (v10.160): states, run / cancel, switching cases. Synthetic data only;
// run with NODE_PATH pointing at Playwright. SHOTS=dir saves screenshots.
const {chromium}=require('playwright');
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict');
const repo=path.resolve(__dirname,'..'),shots=process.env.SHOTS||'';
const html=fs.readFileSync(path.join(repo,'frontend/index.html'),'utf8');
const card=html.slice(html.indexOf('<div id="card-roh"'),html.indexOf('<div id="cat-acmg-sf-c"'));
const t1k=(gene,list,extra={})=>({gene:`HLA-${gene}`,tool:'T1K',status:list.length>1?'called':list.length?'single':'no_call',
  alleles:list.map((a,i)=>({allele:`${gene}*${a}`,also:[],full:[],quality:20+i,depth:30})),...extra});
const opti=(gene,list,same=true,other=list)=>({gene:`HLA-${gene}`,tool:'OptiType',status:'called',
  alleles:list.map(a=>({allele:`${gene}*${a}`,also:[],full:[]})),check:{tool:'T1K',same,alleles:other.map(a=>({allele:`${gene}*${a}`,also:[],full:[]}))}});
const result={schema:1,test_type:'WES',completed_at:1798700000,requested_by:'tester',tools:{OptiType:'1.3.5',T1K:'1.0.10',imgt:'3.65.0'},
  reads:{pairs:22510},genes:[opti('A',['02:01','11:01']),opti('B',['40:01','58:01'],false,['40:01','58:02']),opti('C',['03:02','03:02']),
  t1k('DRB1',['04:05','15:01']),t1k('DQA1',['01:02','03:03']),t1k('DQB1',['04:01','06:02']),t1k('DPA1',[]),t1k('DPB1',['05:01']),
  {...t1k('DRB4',['01:03']),status:'called'}]};
result.genes[4].alleles[1].also=['DQA1*03:09','DQA1*03:17'];
const base={result:null,partial:[],pgx_differences:[],stale:'',job:null,can_run:true,reason:''};
const partial=[{gene:'HLA-A',alleles:['A*02:01','A*11:01']},{gene:'HLA-B',alleles:['B*58:01','B*58:01']}];
const job={run_id:'a'.repeat(32),status:'running',step:'optitype',step_label:'OptiType：HLA-A、B、C',requested_by:'tester',host:'dgm',created:1798700000,cancel_requested:false};
const cases={
  EMPTY:{...base},PARTIAL:{...base,partial},
  DONE:{...base,result,job:{...job,status:'completed',step:'completed'},pgx_differences:[{gene:'HLA-B',hla:['B*40:01','B*58:01'],pgx:['B*40:01','B*58:02']}]},
  STALE:{...base,result,stale:'BAM 已更新，建議重新執行 HLA'},
  NOBAM:{...base,can_run:false,reason:'找不到這個個案的 BAM（或沒有 index），無法補跑 HLA。'},
  FAILED:{...base,partial,job:{...job,status:'failed',error:'<b>BAM 不是 GRCh38</b>'}},
  SLOW:{...base,partial},
};
const posts=[];let finish=false;
const page0=`<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<link rel="stylesheet" href="/style.css"><link rel="stylesheet" href="/hla.css"><style>body{display:block;margin:16px}</style>
<main style="max-width:1100px;margin:auto">${card}</main>
<script type="module">import {resetHlaSample} from '/hla.js';window.resetHlaSample=resetHlaSample;</script>`;
const server=http.createServer((req,res)=>{
  const p=new URL(req.url,'http://x').pathname,json=(code,v)=>{res.writeHead(code,{'Content-Type':'application/json'});res.end(JSON.stringify(v));};
  const m=p.match(/^\/api\/samples\/([^/]+)\/hla(.*)$/);
  if(m){
    const [,sid,rest]=m;
    if(rest.endsWith('/log'))return json(200,{log:'[hla] line <x>'});
    if(req.method==='POST'){
      posts.push(`${sid}${rest}`);
      if(sid==='EMPTY'&&rest==='/jobs')cases.EMPTY={...base,job};
      if(rest.endsWith('/cancel'))cases[sid]={...cases[sid],job:{...cases[sid].job,cancel_requested:true}};
      if(sid==='PARTIAL')return json(400,{detail:'這個個案的 HLA 分析已在執行中'});
      return json(200,cases[sid]);
    }
    if(finish&&sid==='EMPTY')return json(200,{...base,result});
    return sid==='SLOW'?setTimeout(()=>json(200,cases.SLOW),600):json(200,cases[sid]);
  }
  if(p==='/'){res.setHeader('Content-Type','text/html; charset=utf-8');return res.end(page0);}
  const f=path.join(repo,'frontend',path.basename(p));
  if(!fs.existsSync(f)){res.writeHead(404);return res.end();}
  res.setHeader('Content-Type',f.endsWith('.js')?'text/javascript':'text/css');res.end(fs.readFileSync(f));
});
(async()=>{
  await new Promise(r=>server.listen(0,'127.0.0.1',r));
  const browser=await chromium.launch(),page=await browser.newPage({viewport:{width:1200,height:900},deviceScaleFactor:2});
  const errors=[];page.on('pageerror',e=>errors.push(String(e)));
  const shot=name=>shots?page.locator('#card-hla').screenshot({path:`${shots}/hla-${name}.png`}):null;
  const open=async(sid,badge)=>{await page.evaluate(s=>resetHlaSample(s),sid);
    await page.waitForFunction(b=>document.getElementById('hla-badge').textContent===b,badge);};
  const text=()=>page.textContent('#hla-content');
  try{
    await page.goto(`http://127.0.0.1:${server.address().port}/`);await page.waitForFunction(()=>window.resetHlaSample);
    await open('PARTIAL','部分結果');await shot('partial');
    assert.equal(await page.textContent('#hla-run'),'補跑完整 HLA');
    assert.equal(await page.$$eval('.hla-table tbody tr',r=>r.length),2);
    await page.click('#hla-run');await page.waitForSelector('.roh-warning');
    assert.match(await text(),/已在執行中/);assert.equal(await page.isEnabled('#hla-run'),true);

    await open('NOBAM','尚未分型');await shot('nobam');
    assert.equal(await page.isEnabled('#hla-run'),false);assert.match(await text(),/找不到這個個案的 BAM/);

    await open('FAILED','部分結果');await shot('failed');
    assert.match(await text(),/失敗：<b>BAM 不是 GRCh38<\/b>/);
    await page.click('.hla-log-details summary');await page.waitForFunction(()=>/line <x>/.test(document.querySelector('.hla-log').textContent));

    await open('DONE','已完成');await shot('done');
    const rows=await page.$$eval('.hla-table tbody tr',r=>r.map(x=>[...x.children].map(c=>c.textContent)));
    assert.equal(rows.length,9);
    assert.deepEqual(rows[0].slice(0,5),['HLA-A','A*02:01','A*11:01','OptiType','T1K 結果相同']);
    assert.equal(rows[6][1],'無法判定');assert.match(rows[7][2],/可能是同型合子/);assert.match(rows[4][5],/DQA1\*03:09、DQA1\*03:17 無法區分/);
    assert.match(await text(),/HLA-B 與 PGx 的結果不同/);assert.match(await text(),/沒有偵測到 DRB3、DRB5/);
    await page.click('.hla-log-details summary');await page.waitForFunction(()=>/line <x>/.test(document.querySelector('.hla-log').textContent));await shot('done-log');
    await open('STALE','已完成');assert.match(await text(),/BAM 已更新/);

    // Run → running → stop request → finished; the page polls by itself.
    await open('EMPTY','尚未分型');await shot('empty');await page.click('#hla-run');
    await page.waitForSelector('#hla-cancel');await shot('running');
    assert.match(await text(),/執行中：OptiType/);assert.equal(await page.$('#hla-run'),null);
    await page.click('#hla-cancel');await page.waitForFunction(()=>/正在終止/.test(document.getElementById('hla-content').textContent));
    finish=true;await page.waitForFunction(()=>document.getElementById('hla-badge').textContent==='已完成',null,{timeout:8000});
    assert.deepEqual(posts,['PARTIAL/jobs','EMPTY/jobs',`EMPTY/jobs/${job.run_id}/cancel`]);

    // A late answer for the previous case is dropped.
    await page.evaluate(()=>{resetHlaSample('SLOW');resetHlaSample('NOBAM');});
    await page.waitForTimeout(900);assert.equal(await page.textContent('#hla-badge'),'尚未分型');
    // Only the job's sender (or an admin) sees 終止.
    cases.PARTIAL={...base,partial,job};await page.evaluate(()=>{window.NgsUser={canManageJob:()=>false};});
    await open('PARTIAL','執行中');assert.equal(await page.$('#hla-cancel'),null);

    await page.setViewportSize({width:390,height:844});await open('DONE','已完成');await shot('mobile');
    assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true,'no page overflow');
    assert.deepEqual(errors,[]);console.log('browser_hla ok');
  }finally{await browser.close();server.close();}
})().catch(e=>{console.error(e);process.exit(1);});
