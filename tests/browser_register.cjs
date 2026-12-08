// Login modal: 註冊 button switches to the register form and signs in.
// Synthetic data only; run with NODE_PATH pointing at Playwright.
const {chromium}=require('playwright');
const fs=require('node:fs'),path=require('node:path'),http=require('node:http'),assert=require('node:assert/strict');
const repo=path.resolve(__dirname,'..');
let user=null;const posts=[];
const server=http.createServer((req,res)=>{
  const p=new URL(req.url,'http://localhost').pathname;
  const json=(code,value)=>{res.writeHead(code,{'Content-Type':'application/json'});res.end(JSON.stringify(value));};
  if(p==='/api/auth/register'&&req.method==='POST'){
    let body='';req.on('data',b=>body+=b);req.on('end',()=>{
      const v=JSON.parse(body);posts.push(v);
      if(v.username==='taken'){json(409,{detail:'此帳號已被使用'});return;}
      user=v.username;json(200,{username:v.username,name:v.name});
    });return;
  }
  if(p.startsWith('/api/')){
    if(p==='/api/auth/me'){user?json(200,{username:user}):json(401,{detail:'not authenticated'});return;}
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
  let body=fs.readFileSync(target,'utf8');
  if(p==='/app.js')body+='\nwindow.registerTest={showLoginModal};\n';
  res.end(body);
});
(async()=>{
  await new Promise(r=>server.listen(0,r));
  const base=`http://127.0.0.1:${server.address().port}/`;
  const browser=await chromium.launch();
  const page=await browser.newPage();
  try{
    await page.goto(base);
    await page.waitForSelector('#login-form:not(.hidden)');
    const order=await page.$$eval('#login-form .modal-actions button',bs=>bs.map(b=>b.textContent.trim()));
    assert.deepEqual(order,['註冊','登入']);
    await page.fill('#login-username','newuser');
    await page.click('#btn-show-register');
    assert.ok(await page.isVisible('#register-form'));
    assert.ok(!(await page.isVisible('#login-form')));
    assert.equal(await page.inputValue('#register-username'),'newuser');
    await page.click('#btn-back-login');
    assert.ok(await page.isVisible('#login-form'));
    await page.click('#btn-show-register');
    await page.fill('#register-name','測試者');
    // A background poll hitting 401 (e.g. job recovery every 15 s) must
    // not switch back to the login form or move focus.
    await page.focus('#register-name');
    await page.evaluate(()=>window.registerTest.showLoginModal());
    assert.ok(await page.isVisible('#register-form'));
    assert.ok(!(await page.isVisible('#login-form')));
    assert.equal(await page.evaluate(()=>document.activeElement.id),'register-name');
    await page.fill('#register-password','1');
    await page.fill('#register-confirm','different');
    await page.click('#register-form button[type=submit]');
    assert.match(await page.textContent('#register-error'),/不一致/);
    assert.equal(posts.length,0);
    await page.fill('#register-username','taken');
    await page.fill('#register-confirm','1');
    await page.click('#register-form button[type=submit]');
    await page.waitForFunction(()=>/已被使用/.test(document.querySelector('#register-error').textContent));
    await page.fill('#register-username','newuser');
    await page.click('#register-form button[type=submit]');
    await page.waitForSelector('#login-modal.hidden',{state:'attached'});
    assert.deepEqual(posts.at(-1),{username:'newuser',name:'測試者',password:'1'});
    assert.equal(await page.inputValue('#register-password'),'');
    console.log('browser_register ok');
  }finally{await browser.close();server.close();}
})().catch(e=>{console.error(e);process.exit(1);});
