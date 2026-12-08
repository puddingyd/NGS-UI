// Account roles (v10.117): admin-only buttons hidden for users; 設定 →
// 帳號管理 lists accounts and sends role / disable / password / delete.
// Synthetic data only; run with NODE_PATH pointing at Playwright.
const {chromium}=require('playwright');
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict');
const repo=path.resolve(__dirname,'..');
let me={id:1,username:'boss',name:'管理者',role:'admin'};
let accounts=[
  {id:1,username:'boss',display_name:'管理者',role:'admin',disabled:false,created_at:'2026-12-01T00:00:00+00:00'},
  {id:2,username:'alice',display_name:'Alice',role:'user',disabled:false,created_at:'2026-12-02T00:00:00+00:00'},
];
const calls=[];
const server=http.createServer((req,res)=>{
  const p=new URL(req.url,'http://localhost').pathname;
  const json=(code,value)=>{res.writeHead(code,{'Content-Type':'application/json'});res.end(JSON.stringify(value));};
  let body='';req.on('data',b=>body+=b);req.on('end',()=>{
    if(p.startsWith('/api/admin/users')){
      calls.push([req.method,p,body?JSON.parse(body):null]);
      const id=Number(p.split('/')[4]);
      const target=accounts.find(a=>a.id===id);
      if(req.method==='PUT'){Object.assign(target,JSON.parse(body));json(200,{user:target});return;}
      if(req.method==='DELETE'){accounts=accounts.filter(a=>a.id!==id);json(200,{ok:true});return;}
      if(req.method==='POST'){json(200,{ok:true});return;}
      json(200,{users:accounts,me:1,roles:['admin','user']});return;
    }
    if(p==='/api/admin/audit'){json(200,{entries:[{at:'2026-12-08T01:00:00+00:00',action:'case_delete',by:'boss',sample:'S1'}]});return;}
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
    res.end(fs.readFileSync(target,'utf8'));
  });
});
const shown=(page,sel)=>page.$eval(sel,e=>getComputedStyle(e).display!=='none'&&!e.hidden);
// Actually on screen: .btn's display:inline-flex can override the hidden attribute.
const rendered=(page,sel)=>page.$eval(sel,e=>e.getClientRects().length>0);
(async()=>{
  await new Promise(r=>server.listen(0,r));
  const base=`http://127.0.0.1:${server.address().port}/`;
  const browser=await chromium.launch();
  const page=await browser.newPage();
  page.on('dialog',d=>d.accept());
  try{
    // Signed in as a normal user: admin-only controls are hidden.
    me={id:2,username:'alice',name:'Alice',role:'user'};
    await page.goto(base);
    await page.waitForFunction(()=>document.getElementById('topbar-user')?.textContent==='alice');
    assert.equal(await page.evaluate(()=>document.body.classList.contains('is-admin')),false);
    assert.equal(await rendered(page,'#btn-host-settings'),false);
    for(const sel of ['#pipeline-clean-nf-work','#dragen-litvar2-update-btn','#secondary-show-clean-command','.category-manage-btn'])
      assert.equal(await shown(page,sel),false,sel);
    assert.equal(await page.evaluate(()=>window.NgsUser.canManageJob('bob')),false);
    assert.equal(await page.evaluate(()=>window.NgsUser.canManageJob('alice')),true);
    assert.equal(await page.evaluate(()=>window.NgsUser.canManageJob('')),true);

    // Admin: 設定 visible, admin-only controls shown.
    me={id:1,username:'boss',name:'管理者',role:'admin'};
    await page.reload();
    await page.waitForFunction(()=>document.body.classList.contains('is-admin'));
    assert.equal(await rendered(page,'#btn-host-settings'),true);
    assert.equal(await shown(page,'.category-manage-btn'),true);
    await page.click('#btn-host-settings');
    await page.waitForSelector('#host-settings-body .host-settings-table');
    await page.click('.host-settings-tab[data-tab=accounts]');
    await page.waitForSelector('.account-admin-table tbody tr');
    assert.equal(await shown(page,'#host-settings-body'),false);
    if(process.env.SHOT)await page.screenshot({path:process.env.SHOT});
    const rows=await page.$$('.account-admin-table tbody tr');
    assert.equal(rows.length,2);
    // Own row: role, disable and delete are locked.
    assert.equal(await rows[0].$eval('select',s=>s.disabled),true);
    assert.equal(await rows[0].$eval('.btn-danger',b=>b.disabled),true);
    // alice: promote, disable, reset password, delete.
    await page.selectOption('.account-admin-table tbody tr:nth-child(2) select','admin');
    await page.waitForFunction(()=>/已將 alice 設為管理者/.test(document.getElementById('account-admin-body').textContent));
    await page.click('.account-admin-table tbody tr:nth-child(2) .account-admin-actions button:has-text("停用")');
    await page.waitForFunction(()=>/已停用 alice/.test(document.getElementById('account-admin-body').textContent));
    await page.click('.account-admin-table tbody tr:nth-child(2) button:has-text("重設密碼")');
    await page.fill('.account-admin-table tbody tr:nth-child(2) input[type=password]','newpw');
    await page.click('.account-admin-table tbody tr:nth-child(2) button:has-text("確認")');
    await page.waitForFunction(()=>/已重設 alice 的密碼/.test(document.getElementById('account-admin-body').textContent));
    await page.click('.account-admin-table tbody tr:nth-child(2) button:has-text("刪除")');
    await page.waitForFunction(()=>document.querySelectorAll('.account-admin-table tbody tr').length===1);
    assert.deepEqual(calls.filter(c=>c[0]!=='GET').map(c=>[c[0],c[1],c[2]]),[
      ['PUT','/api/admin/users/2',{role:'admin'}],
      ['PUT','/api/admin/users/2',{disabled:true}],
      ['POST','/api/admin/users/2/password',{password:'newpw'}],
      ['DELETE','/api/admin/users/2',null],
    ]);
    await page.click('.account-admin-audit summary');
    await page.waitForFunction(()=>/刪除個案/.test(document.querySelector('.account-admin-audit').textContent));
    console.log('browser_admin_roles ok');
  }finally{await browser.close();server.close();}
})().catch(e=>{console.error(e);process.exit(1);});
