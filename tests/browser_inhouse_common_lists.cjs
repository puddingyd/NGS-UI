// 院內常見清單／不扣分清單 (v10.145): admin-only "+" next to 1/2/C/0 and 設定 → 院內常見清單.
// Synthetic data only; run with NODE_PATH pointing at Playwright.
const {chromium}=require('playwright');
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict');
const repo=path.resolve(__dirname,'..');
let me={id:1,username:'boss',name:'管理者',role:'admin'};
let lists={common:[],keep:[]};const history=[];
const calls=[];
const view=()=>({revision:history.length,lists,labels:{common:'院內常見清單',keep:'不扣分清單'},history:[...history].reverse()});
const server=http.createServer((req,res)=>{
  const p=new URL(req.url,'http://localhost').pathname;
  const json=(code,value)=>{res.writeHead(code,{'Content-Type':'application/json'});res.end(JSON.stringify(value));};
  let body='';req.on('data',b=>body+=b);req.on('end',()=>{
    if(p.startsWith('/api/inhouse-common-lists')){
      const parts=p.split('/');const name=parts[3];calls.push([req.method,p,body?JSON.parse(body):null]);
      if(req.method==='POST'){const b=JSON.parse(body);for(const k of ['common','keep'])lists[k]=lists[k].filter(r=>r.key!==b.variant_id);
        lists[name].push({key:b.variant_id,note:b.note,gene:b.gene||'',hgvs:b.hgvs||'',added_by:'boss',added_at:'2026-12-16T01:00:00+00:00'});
        history.push({at:'2026-12-16T01:00:00+00:00',by:'boss',action:'add',list:name,key:b.variant_id,note:b.note});json(200,view());return;}
      if(req.method==='DELETE'){const key=decodeURIComponent(parts[4]);lists[name]=lists[name].filter(r=>r.key!==key);
        history.push({at:'2026-12-16T02:00:00+00:00',by:'boss',action:'remove',list:name,key});json(200,view());return;}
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
  state.currentLIS='S1';state.data={variants:{'chr1-100-GA-G':v}};state.reports={status:{},edits:{}};
  window.renderTierTabBar=window.renderActiveSnvTier=window.renderReportSections=window.updateInPanelCount=()=>{};
  const host=document.createElement('div');host.id='ihc-host';document.body.prepend(host);
  host.append(renderVariantCard(v,'chr1-100-GA-G','candidate',{index:1}));
  return v;},common:id=>_isNckuhCommon(state.data.variants[id]),
  rescued:id=>_isNckuhCommonRescued(state.data.variants[id],id,'snv')};`;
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
    const items=await page.$$eval('#ihc-menu .ihc-menu-item',b=>b.map(x=>x.textContent));
    assert.deepEqual(items,['加入院內常見清單','加入不扣分清單']);
    if(process.env.SHOT_DIR)await page.screenshot({path:path.join(process.env.SHOT_DIR,'ihc_menu.png'),clip:{x:0,y:0,width:900,height:260}});
    await page.click('#ihc-menu .ihc-menu-item');
    await page.waitForFunction(()=>ihcTest.state.data.variants['chr1-100-GA-G'].inhouse_common_list==='common');
    const post=calls.find(c=>c[0]==='POST');
    assert.equal(post[1],'/api/inhouse-common-lists/common');
    assert.deepEqual(post[2],{variant_id:'chr1-100-GA-G',note:'BAM 多數可見',gene:'GENEA',hgvs:'GENEA:c.10del'});
    const v=await page.evaluate(()=>ihcTest.state.data.variants['chr1-100-GA-G'].inhouse_common);
    assert.equal(v.level,2);assert.equal(v.manual,true);assert.match(v.basis,/^手動院內常見清單（BAM 多數可見）/);
    assert.equal(await page.evaluate(()=>ihcTest.common('chr1-100-GA-G')),true);
    // ClinVar P/LP does not bring a listed variant back; a reviewer mark does
    await page.evaluate(()=>{ihcTest.state.data.variants['chr1-100-GA-G'].CLNSIG='Pathogenic';});
    assert.equal(await page.evaluate(()=>ihcTest.rescued('chr1-100-GA-G')),false);
    await page.evaluate(()=>{ihcTest.state.reports.status['chr1-100-GA-G']='1';});
    assert.equal(await page.evaluate(()=>ihcTest.rescued('chr1-100-GA-G')),true);
    // 不扣分清單: never hidden as 院內常見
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
    assert.deepEqual(sections,['院內常見清單（1）','不扣分清單（0）']);
    const keep=page.locator('#inhouse-lists-body .ihc-admin-section').nth(1);
    await keep.locator('input').nth(0).fill('chr13-20189473-C-T');
    await keep.locator('input').nth(1).fill('GJB2 V37I');
    await keep.locator('button',{hasText:'加入'}).click();
    await page.waitForFunction(()=>document.querySelectorAll('#inhouse-lists-body .ihc-admin-section h3')[1]?.textContent==='不扣分清單（1）');
    if(process.env.SHOT_DIR)await page.screenshot({path:path.join(process.env.SHOT_DIR,'ihc_settings.png')});
    await page.locator('#inhouse-lists-body .ihc-admin-section').nth(0).locator('button',{hasText:'移出'}).click();
    await page.waitForFunction(()=>document.querySelector('#inhouse-lists-body .ihc-admin-section h3')?.textContent==='院內常見清單（0）');
    assert.deepEqual(errors,[]);
    console.log('browser_inhouse_common_lists: ok');
  }finally{await browser.close();server.close();}
})().catch(e=>{console.error(e);process.exit(1);});
