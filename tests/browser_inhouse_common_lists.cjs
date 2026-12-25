// 院內常見清單／真實致病變異清單, WES／WGS (v10.146): admin-only "+" next to 1/2/C/0 and 設定 → 院內常見清單.
// Synthetic data only; run with NODE_PATH pointing at Playwright.
const {chromium}=require('playwright');
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict');
const repo=path.resolve(__dirname,'..');
let me={id:1,username:'boss',name:'管理者',role:'admin'};
const store={common:{wes:{},wgs:{}},keep:{wes:{},wgs:{}}};const history=[];
const calls=[];
const SEQS=['wes','wgs'];
const seqsOf=s=>s==='both'?SEQS:[s];
const view=()=>{const lists={};for(const n of ['common','keep']){const rows={};
  for(const q of SEQS)for(const [k,e] of Object.entries(store[n][q])){(rows[k]??={key:k,gene:e.gene,hgvs:e.hgvs,seqs:{}}).seqs[q]=e;}
  lists[n]=Object.values(rows);}
  return {revision:history.length,lists,labels:{common:'院內常見清單',keep:'真實致病變異清單'},seq_labels:{wes:'WES',wgs:'WGS'},history:[...history].reverse()};};
const server=http.createServer((req,res)=>{
  const p=new URL(req.url,'http://localhost').pathname;
  const json=(code,value)=>{res.writeHead(code,{'Content-Type':'application/json'});res.end(JSON.stringify(value));};
  let body='';req.on('data',b=>body+=b);req.on('end',()=>{
    if(p.startsWith('/api/inhouse-common-lists')){
      const u=new URL(req.url,'http://localhost');
      const parts=p.split('/');const name=parts[3];calls.push([req.method,p+u.search,body?JSON.parse(body):null]);
      if(name==='membership'){const k=u.searchParams.get('variant_id');
        json(200,{key:k,common:SEQS.filter(q=>store.common[q][k]),keep:SEQS.filter(q=>store.keep[q][k])});return;}
      if(req.method==='POST'){const b=JSON.parse(body);const qs=seqsOf(b.seq);
        for(const q of qs){for(const n of ['common','keep'])delete store[n][q][b.variant_id];
          store[name][q][b.variant_id]={note:b.note,gene:b.gene||'',hgvs:b.hgvs||'',added_by:'boss',added_at:'2026-12-16T01:00:00+00:00'};}
        history.push({at:'2026-12-16T01:00:00+00:00',by:'boss',action:'add',list:name,key:b.variant_id,seqs:qs,note:b.note});json(200,view());return;}
      if(req.method==='DELETE'){const key=decodeURIComponent(parts[4]);const qs=seqsOf(u.searchParams.get('seq'));
        for(const q of qs)delete store[name][q][key];
        history.push({at:'2026-12-16T02:00:00+00:00',by:'boss',action:'remove',list:name,key,seqs:qs});json(200,view());return;}
      json(200,view());return;
    }
    if(p==='/api/host/settings'){json(200,{current:'dgm',machine:'m1',revision:1,hosts:[{name:'dgm',current:true,ref_dir:'/r',nf_work_root:'/n'}],env_overrides:{},history:[]});return;}
    if(p.startsWith('/api/')){
      if(p==='/api/auth/me'){json(200,me);return;}
      let value={};
      if(p==='/api/options')value={category_options:[],category_counts:{},category_revision:'r'};
      else if(p==='/api/samples/unregistered')value={items:[],updated_at:1};
      else if(p==='/api/dragen/jobs')value={jobs:[]};
      else if(p==='/api/samples')value=[];
      json(200,value);return;
    }
    const target=path.resolve(repo,'frontend',p==='/'?'index.html':p.slice(1));
    if(!target.startsWith(path.join(repo,'frontend')+path.sep)||!fs.existsSync(target)){res.writeHead(404);res.end();return;}
    res.setHeader('Content-Type',target.endsWith('.js')?'text/javascript':target.endsWith('.css')?'text/css':'text/html; charset=utf-8');
    let out=fs.readFileSync(target,'utf8');
    if(p==='/app.js')out+=`
window.ihcTest={state,show(){
  const v={id:'chr1-100-GA-G',gene_symbol:'GENEA',HGVS:'GENEA:c.10del',inhouse_common:{level:1,target:4,basis:'院內 WES 3/100 位病人（3.0%）',penalty:4}};
  state.currentLIS='S1';state.data={meta:{test_type:'WES'},variants:{'chr1-100-GA-G':v}};state.reports={status:{},edits:{}};
  window.renderTierTabBar=window.renderActiveSnvTier=window.renderReportSections=window.updateInPanelCount=()=>{};
  const host=document.createElement('div');host.id='ihc-host';document.body.prepend(host);
  host.append(renderVariantCard(v,'chr1-100-GA-G','candidate',{index:1}));
  return v;},common:id=>_isNckuhCommon(state.data.variants[id]),
  rescued:id=>_isNckuhCommonRescued(state.data.variants[id],id,'snv'),
  tip:id=>_inhouseCommonTip(state.data.variants[id])};`;
    res.end(out);
  });
});
(async()=>{
  await new Promise(r=>server.listen(0,'127.0.0.1',r));
  const base=`http://127.0.0.1:${server.address().port}/`;
  const browser=await chromium.launch();
  const page=await browser.newPage({viewport:{width:1280,height:900}}),errors=[];
  page.on('pageerror',e=>errors.push(String(e)));
  page.on('dialog',d=>d.type()==='prompt'?d.accept('BAM 多數可見'):d.accept());
  try{
    await page.goto(base);
    await page.waitForFunction(()=>document.body.classList.contains('is-admin')&&window.ihcTest);
    await page.evaluate(()=>ihcTest.show());
    const plus='#ihc-host .ihc-plus';
    assert.equal(await page.$eval(plus,e=>e.getClientRects().length>0),true);
    // the "+" sits right after the 1/2/C/0 chips
    assert.equal(await page.$eval(plus,e=>e.previousElementSibling.classList.contains('status-radio')),true);
    await page.click(plus);
    await page.waitForSelector('#ihc-menu');
    await page.waitForSelector('#ihc-menu .ihc-menu-chip');
    const rows=await page.$$eval('#ihc-menu .ihc-menu-row',r=>r.map(x=>x.textContent));
    assert.deepEqual(rows,['院內常見清單WESWGS','真實致病變異清單WESWGS']);
    assert.equal(await page.$eval('#ihc-menu .ihc-menu-chip',e=>e.classList.contains('ihc-chip-case')),true);   // WES case: WES first
    // the WGS list does not change this WES case
    await page.click('#ihc-menu .ihc-chip-keep[data-seq=wgs]');
    await new Promise(r=>setTimeout(r,200));
    assert.equal(calls.find(c=>c[0]==='POST')[2].seq,'wgs');
    assert.equal(await page.evaluate(()=>ihcTest.state.data.variants['chr1-100-GA-G'].inhouse_common_list),undefined);
    await page.click(plus);
    await page.waitForSelector('#ihc-menu .ihc-chip-keep.ihc-chip-on[data-seq=wgs]');
    if(process.env.SHOT_DIR)await page.screenshot({path:path.join(process.env.SHOT_DIR,'ihc_menu.png'),clip:{x:0,y:0,width:900,height:260}});
    await page.click('#ihc-menu .ihc-chip-common[data-seq=wes]');
    await page.waitForFunction(()=>ihcTest.state.data.variants['chr1-100-GA-G'].inhouse_common_list==='common');
    const post=calls.filter(c=>c[0]==='POST').at(-1);
    assert.equal(post[1],'/api/inhouse-common-lists/common');
    assert.deepEqual(post[2],{variant_id:'chr1-100-GA-G',seq:'wes',note:'BAM 多數可見',gene:'GENEA',hgvs:'GENEA:c.10del'});
    const v=await page.evaluate(()=>ihcTest.state.data.variants['chr1-100-GA-G'].inhouse_common);
    assert.equal(v.level,2);assert.equal(v.manual,true);assert.match(v.basis,/^手動院內常見清單（WES）：BAM 多數可見/);
    assert.equal(await page.evaluate(()=>ihcTest.common('chr1-100-GA-G')),true);
    // ClinVar P/LP does not bring a listed variant back; a reviewer mark does
    await page.evaluate(()=>{ihcTest.state.data.variants['chr1-100-GA-G'].CLNSIG='Pathogenic';});
    assert.equal(await page.evaluate(()=>ihcTest.rescued('chr1-100-GA-G')),false);
    await page.evaluate(()=>{ihcTest.state.reports.status['chr1-100-GA-G']='1';});
    assert.equal(await page.evaluate(()=>ihcTest.rescued('chr1-100-GA-G')),true);
    // marked Causative in another case: shown (v10.147), unless on 院內常見清單
    await page.evaluate(()=>{ihcTest.state.reports.status={};const v=ihcTest.state.data.variants['chr1-100-GA-G'];
      v.CLNSIG='';v.inhouse_common={...v.inhouse_common,marked_count:2,marked:['24WE0011','25WE0002']};});
    assert.equal(await page.evaluate(()=>ihcTest.rescued('chr1-100-GA-G')),false);   // still on 院內常見清單
    await page.evaluate(()=>{const v=ihcTest.state.data.variants['chr1-100-GA-G'];delete v.inhouse_common_list;v.inhouse_common.manual=false;});
    assert.equal(await page.evaluate(()=>ihcTest.rescued('chr1-100-GA-G')),true);
    assert.match(await page.evaluate(()=>ihcTest.tip('chr1-100-GA-G')),/其他個案標為 Causative：2 例（24WE0011、25WE0002）/);
    // 真實致病變異清單: never hidden as 院內常見
    await page.evaluate(()=>{const v=ihcTest.state.data.variants['chr1-100-GA-G'];v.inhouse_common_list='keep';
      v.inhouse_common={...v.inhouse_common,manual:false,hide_wes:true};});
    assert.equal(await page.evaluate(()=>ihcTest.common('chr1-100-GA-G')),false);
    // users do not see the "+"
    me={id:2,username:'alice',name:'Alice',role:'user'};
    await page.reload();
    await page.waitForFunction(()=>window.ihcTest&&document.getElementById('topbar-user')?.textContent==='alice');
    await page.evaluate(()=>ihcTest.show());
    assert.equal(await page.$eval(plus,e=>e.getClientRects().length>0),false);

    // 設定 → 院內常見清單
    me={id:1,username:'boss',name:'管理者',role:'admin'};
    await page.reload();
    await page.waitForFunction(()=>document.body.classList.contains('is-admin'));
    await page.click('#btn-host-settings');
    await page.waitForSelector('#host-settings-body .host-settings-table');
    await page.click('.host-settings-tab[data-tab=inhouse-lists]');
    await page.waitForSelector('#inhouse-lists-body .ihc-admin-table');
    const sections=await page.$$eval('#inhouse-lists-body .ihc-admin-section h3',h=>h.map(x=>x.textContent));
    assert.deepEqual(sections,['院內常見清單（WES 1／WGS 0）','真實致病變異清單（WES 0／WGS 1）']);
    const keep=page.locator('#inhouse-lists-body .ihc-admin-section').nth(1);
    await keep.locator('input').nth(0).fill('chr19-15192298-G-A');
    await keep.locator('select').selectOption('both');
    await keep.locator('input').nth(1).fill('NOTCH3 R544C 台灣常見');
    await keep.locator('button',{hasText:'加入'}).click();
    await page.waitForFunction(()=>document.querySelectorAll('#inhouse-lists-body .ihc-admin-section h3')[1]?.textContent==='真實致病變異清單（WES 1／WGS 2）');
    if(process.env.SHOT_DIR)await page.screenshot({path:path.join(process.env.SHOT_DIR,'ihc_settings.png')});
    await page.locator('#inhouse-lists-body .ihc-admin-section').nth(0).locator('.ihc-admin-seq-x').click();
    await page.waitForFunction(()=>document.querySelector('#inhouse-lists-body .ihc-admin-section h3')?.textContent==='院內常見清單（WES 0／WGS 0）');
    assert.ok(calls.some(c=>c[0]==='DELETE'&&c[1].endsWith('?seq=wes')));
    assert.deepEqual(errors,[]);
    console.log('browser_inhouse_common_lists: ok');
  }finally{await browser.close();server.close();}
})().catch(e=>{console.error(e);process.exit(1);});
