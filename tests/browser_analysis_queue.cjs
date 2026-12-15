// 待分析清單 (v10.144): 勾選 → 帶入 adds rows to the 二級／三級 batch; 刪除重複二級
// locks the folder used by tertiary; LitVar2 update sits in 資料庫版本.
// Synthetic data only; run with NODE_PATH pointing at Playwright.
const {chromium}=require('playwright');
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict');
const repo=path.resolve(__dirname,'..');
const queue={
  updated_at:'2026-12-15 13:00:00',since:'2026-11-30 14:00',refreshing:false,
  secondary:[
    {sample_id:'26WE0200',reason:'有 FASTQ，還沒有二級結果',reagent:'new',fastq:{sample_id:'26WE0200',fastq_1:'/raw/R/26WE0200_R1.fastq.gz',fastq_2:'/raw/R/26WE0200_R2.fastq.gz',run:'261201_RUN',input_dir:'/raw/R'},fastq_run:'261201_RUN',times:{},running:false},
    {sample_id:'25WE0100',reason:'二級早於 alt-aware 修正',reagent:'old',fastq:null,times:{bam:'2026-10-01 10:00'},running:false},
  ],
  tertiary:[
    {sample_id:'24WE0001',reason:'三級早於二級',reagent:'old',ui_sample_id:'24WE0001-nckuh',batch:'B2',folder:'/o/B2/24WE0001',
     vcf:{path:'/o/B2/24WE0001/04_snv_indel/24WE0001.ensemble.fixed.vcf.gz',sample_id:'24WE0001',sample_dir:'/o/B2/24WE0001',input_dir:'/o/B2/24WE0001',batch_dir:'/o/B2',run:'B2',mito_vcf:'',seq_type:'WES'},
     times:{vcf:'2026-12-02 10:00',tertiary_snv:'2026-11-01 10:00'},running:false},
  ],
  duplicates:[{sample_id:'24WE0001',folders:[
    {path:'/o/B2/24WE0001',batch:'B2',used_by:['24WE0001-nckuh'],latest:true,times:{}},
    {path:'/o/B1/24WE0001',batch:'B1',used_by:[],latest:false,times:{folder:'2025-01-01 00:00'}},
  ]}],
};
const calls=[];
const server=http.createServer((req,res)=>{
  const p=new URL(req.url,'http://localhost').pathname;
  const json=(code,value)=>{res.writeHead(code,{'Content-Type':'application/json'});res.end(JSON.stringify(value));};
  let body='';req.on('data',b=>body+=b);req.on('end',()=>{
    if(p.startsWith('/api/')){
      if(req.method==='POST')calls.push([p,body?JSON.parse(body):null]);
      if(p==='/api/auth/me'){json(200,{id:1,username:'boss',name:'Boss',role:'admin'});return;}
      if(p==='/api/analysis-queue'){json(200,queue);return;}
      if(p==='/api/analysis-queue/duplicates/command'){json(200,{command:"sudo python3 - <<'NGSUI_DELETE_SECONDARY'\n...",targets:[{path:'/o/B1/24WE0001'}]});return;}
      if(p==='/api/references'){json(200,{items:[{key:'litvar2',name:'LitVar2',version:'2026-12-01',update:'每月 1 日自動',action:'litvar2_update',installed:true}]});return;}
      if(p==='/api/dragen/litvar2'){json(200,{running:false,state:'done',dataset_date:'2026-12-01'});return;}
      let value={};
      if(p==='/api/options')value={category_options:[],category_counts:{},category_revision:'r'};
      else if(p==='/api/samples/unregistered')value={items:[],updated_at:1};
      else if(p==='/api/dragen/jobs')value={jobs:[]};
      else if(p==='/api/samples')value=[];
      else if(p==='/api/dragen/vcfs')value={inhouse:[],dragen:[]};
      else if(p==='/api/secondary/fastqs')value={wes:[],wgs:[]};
      json(200,value);return;
    }
    const target=path.resolve(repo,'frontend',p==='/'?'index.html':p.slice(1));
    if(!target.startsWith(path.join(repo,'frontend')+path.sep)||!fs.existsSync(target)){res.writeHead(404);res.end();return;}
    res.setHeader('Content-Type',target.endsWith('.js')?'text/javascript':target.endsWith('.css')?'text/css':target.endsWith('.md')?'text/markdown; charset=utf-8':'text/html; charset=utf-8');
    res.end(fs.readFileSync(target,'utf8'));
  });
});
(async()=>{
  await new Promise(r=>server.listen(0,r));
  const base=`http://127.0.0.1:${server.address().port}/`;
  const browser=await chromium.launch();
  const page=await browser.newPage({viewport:{width:1400,height:900}});
  const errors=[];page.on('pageerror',e=>errors.push(String(e)));
  page.on('dialog',d=>d.accept());
  try{
    await page.goto(base);
    await page.waitForFunction(()=>document.getElementById('topbar-user')?.textContent==='boss');
    // LitVar2 button in 資料庫版本.
    await page.waitForSelector('#btn-litvar2-update');
    assert.equal(await page.$('#dragen-litvar2-update-btn'),null);
    // PGx unchecked by default.
    assert.equal(await page.$eval('#dragen-pgx',e=>e.checked),false);

    // 三級：勾選 → 帶入.
    await page.click('#btn-dragen-launch');
    await page.click('#dragen-queue-btn');
    await page.waitForSelector('#analysis-queue-rows input[data-key="24WE0001"]');
    assert.match(await page.textContent('#analysis-queue-title'),/三級/);
    assert.equal(await page.isVisible('#analysis-queue-filters'),false);
    await page.check('#analysis-queue-rows input[data-key="24WE0001"]');
    await page.click('#analysis-queue-import');
    assert.equal(await page.$eval('#analysis-queue-modal',e=>e.classList.contains('hidden')),true);
    assert.equal(await page.$eval('#dragen-modal',e=>e.classList.contains('hidden')),false);
    const batch=await page.textContent('#dragen-batch-list');
    assert.match(batch,/24WE0001-nckuh/);assert.match(batch,/WES/);
    assert.match(await page.textContent('.aq-import-note'),/已帶入 1/);
    await page.keyboard.press('Escape');

    // 二級：沒有 FASTQ 的不能勾；全選只選可帶入者.
    await page.click('#btn-secondary-launch');
    await page.click('#secondary-queue-btn');
    await page.waitForSelector('#analysis-queue-rows input[data-key="26WE0200"]');
    assert.equal(await page.$eval('#analysis-queue-rows input[data-key="25WE0100"]',e=>e.disabled),true);
    // 篩選：取消「未跑二級」後 26WE0200 隱藏，再勾回來.
    assert.equal(await page.isVisible('#analysis-queue-filters'),true);
    const selfpayCount = () => page.textContent('#analysis-queue-filters input[value="selfpay"] + span .muted');
    const before = Number(await selfpayCount());
    await page.uncheck('#analysis-queue-filters input[value="no_secondary"]');
    assert.equal(await page.$('#analysis-queue-rows input[data-key="26WE0200"]'),null);
    assert.equal(Number(await selfpayCount()), before - 1);
    await page.screenshot({path:'/tmp/aq_filters.png'});
    await page.check('#analysis-queue-filters input[value="no_secondary"]');
    await page.waitForSelector('#analysis-queue-rows input[data-key="26WE0200"]');
    await page.check('#analysis-queue-all');
    await page.click('#analysis-queue-import');
    assert.match(await page.textContent('#secondary-batch-list'),/26WE0200/);
    // Escape closes only the stacked list modal.
    await page.click('#secondary-queue-btn');
    await page.waitForSelector('#analysis-queue-modal:not(.hidden)');
    await page.keyboard.press('Escape');
    assert.equal(await page.$eval('#secondary-modal',e=>e.classList.contains('hidden')),false);
    await page.keyboard.press('Escape');

    // 刪除重複二級.
    await page.click('#btn-file-inventory');
    await page.click('#file-inventory-dupes');
    await page.waitForSelector('#secondary-dupes-rows input[data-path="/o/B1/24WE0001"]');
    assert.equal(await page.$eval('#secondary-dupes-rows input[data-path="/o/B2/24WE0001"]',e=>e.disabled),true);
    assert.match(await page.textContent('#secondary-dupes-rows'),/三級使用中：24WE0001-nckuh/);
    await page.check('#secondary-dupes-rows input[data-path="/o/B1/24WE0001"]');
    await page.click('#secondary-dupes-command');
    await page.waitForSelector('#secondary-dupes-output:not([hidden])');
    assert.match(await page.inputValue('#secondary-dupes-script'),/^sudo python3/);
    assert.deepEqual(calls.find(c=>c[0]==='/api/analysis-queue/duplicates/command')[1],{paths:['/o/B1/24WE0001']});
    if(process.env.SHOT)await page.screenshot({path:process.env.SHOT});
    assert.deepEqual(errors,[]);
    console.log('browser_analysis_queue ok');
  }finally{await browser.close();server.close();}
})().catch(e=>{console.error(e);process.exit(1);});
