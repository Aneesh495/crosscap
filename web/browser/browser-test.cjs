const assert=require("node:assert/strict");
const {spawn}=require("node:child_process");
const {readFile}=require("node:fs/promises");
const {join}=require("node:path");
const {chromium}=require("playwright");
(async()=>{
 const production=process.argv.includes("--production");
 const base=production?"https://aneesh495.github.io/crosscap/":"http://127.0.0.1:9199/";
 const root=join(__dirname,"site");
 const server=production?null:spawn("python3",["-m","http.server","9199","--bind","127.0.0.1","--directory",root],{stdio:"ignore"});
 const browser=await chromium.launch({headless:true,args:["--use-gl=angle","--use-angle=swiftshader","--enable-unsafe-swiftshader"]});
 try{
  if(!production)for(let i=0;i<60;i++){try{if((await fetch(base)).ok)break;}catch{}await new Promise(r=>setTimeout(r,100));}
  if(production)for(const name of ["index.html","dist/main.js","dist/browser-worker.js","dist/pkg/crosscap_browser_bg.wasm"]){
   const r=await fetch(base+name+"?r="+Date.now());assert(r.ok,name);assert.deepEqual(Buffer.from(await r.arrayBuffer()),await readFile(join(root,name)));
  }
  const page=await browser.newPage({viewport:{width:1440,height:900},acceptDownloads:true});
  const errors=[];page.on("pageerror",e=>errors.push(e.message));
  page.on("request",r=>{if(!r.url().startsWith(base)&&!r.url().startsWith("data:")&&!r.url().startsWith("blob:"))errors.push(r.url());});
  await page.goto(base);
  const synced=()=>page.waitForFunction(()=>document.getElementById("engine-status")?.textContent==="Local WASM Engine Synchronized",undefined,{timeout:120000});
  try{await synced();}catch(e){throw Error(JSON.stringify({body:(await page.locator("body").innerText()).slice(0,2500),errors,reason:e.message}));}
  const badge=page.locator("#transport-badge");
  assert.match(await badge.textContent(),/REVERSED/);
  assert(await page.evaluate(()=>document.getElementById("domain-canvas").toDataURL().length>1500));
  await page.selectOption("#ctrl-surface","annulus");
  await page.waitForFunction(()=>document.getElementById("transport-badge")?.textContent?.includes("preserved"),undefined,{timeout:120000});
  await synced();
  await page.selectOption("#ctrl-surface","mobius");
  await page.waitForFunction(()=>document.getElementById("transport-badge")?.textContent?.includes("REVERSED"),undefined,{timeout:120000});
  for(const [tab,sel,pattern] of [["topology","#topology-summary",/non-orientable|NO/i],["traces","#determinant-cards",/Zeta Regularized/],["worldsheet","#worldsheet-cards",/Open \/ Closed Crosscap/],["casimir","#casimir-cards",/Gauss-Bonnet/],["hodge","#hodge-cards",/Stiefel-Whitney w1/]]){
   await page.locator(`button[data-tab="${tab}"]`).click();assert.match(await page.locator(sel).textContent(),pattern);
  }
  const download=page.waitForEvent("download",{timeout:120000});
  await page.locator("#btn-export").click();
  const exported=JSON.parse(await readFile(await(await download).path(),"utf8"));
  assert(exported.geometry&&exported.topology&&exported.spectrum);
  await page.fill("#ctrl-width","3.0");await page.locator("#ctrl-width").dispatchEvent("change");
  await page.waitForFunction(()=>!document.getElementById("error-banner")?.classList.contains("hidden"),undefined,{timeout:120000});
  await page.fill("#ctrl-width","0.8");await page.locator("#ctrl-width").dispatchEvent("change");
  await synced();
  await page.setViewportSize({width:390,height:844});assert(await page.evaluate(()=>document.documentElement.scrollWidth-innerWidth<=2));
  assert.deepEqual(errors,[]);
  console.log((production?"Production":"Local")+" browser: real Rust WASM Mobius/annulus, preserved/reversed transport, five analysis panes, JSON export, invalid geometry recovery and mobile.");
 }finally{await browser.close();server?.kill();}
})().catch(e=>{console.error(e);process.exitCode=1;});
