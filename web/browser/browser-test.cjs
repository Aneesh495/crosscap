const assert=require("node:assert/strict");
const {spawn}=require("node:child_process");
const {readFile}=require("node:fs/promises");
const {join}=require("node:path");
const {chromium}=require("playwright");
// Independent exact F2 rank from the exported mesh, not the native sweep.
function rank(columns) {
 const pivots = new Map();
 for(let column of columns) while(column) {
  const high = column.toString(2).length-1;
  if(!pivots.has(high)){pivots.set(high,column);break;}
  column ^= pivots.get(high);
 }
 return pivots.size;
}
function verifySublevels(topo) {
 assert.equal(topo.sublevel_field,"vertex_id_five_levels");
 const values = new Map(topo.vertices.map(v=>[v.id,(7*v.id+Math.floor(v.id/3))%5-2]));
 const edgeIds = new Map(topo.edges.map(e=>[[e.v0,e.v1].sort((a,b)=>a-b).join(","),e.id]));
 const levels=topo.sublevel_betti.levels;
 assert.deepEqual(levels.map(l=>l.threshold),[-2,-1,0,1,2]);
 for(const level of levels){
  const active=id=>values.get(id)<=level.threshold;
  const vertices=topo.vertices.filter(v=>active(v.id));
  const edges=topo.edges.filter(e=>active(e.v0)&&active(e.v1));
  const faces=topo.faces.filter(f=>f.vertices.every(active));
  const d1=edges.map(e=>(1n<<BigInt(e.v0))^(1n<<BigInt(e.v1)));
  const d2=faces.map(f=>f.vertices.reduce((column,v,i)=>{
   const key=[v,f.vertices[(i+1)%3]].sort((a,b)=>a-b).join(",");
   assert(edgeIds.has(key));
   return column^(1n<<BigInt(edgeIds.get(key)));
  },0n));
  const r1=rank(d1),r2=rank(d2);
  assert.deepEqual(level.cells,[vertices.length,edges.length,faces.length]);
  assert.deepEqual(level.betti,[vertices.length-r1,edges.length-r1-r2,faces.length-r2]);
 }
 assert.deepEqual(levels.at(-1).betti,topo.homology.betti_z2);
 return levels;
}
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
  const levels=verifySublevels(exported.topology);
  await page.locator('button[data-tab="topology"]').click();
  const table=page.locator("#betti-levels tbody tr");
  assert.equal(await table.count(),levels.length);
  for(const [i,level] of levels.entries()){
   assert.deepEqual(await table.nth(i).locator("th,td").allTextContents(),
    [level.threshold,...level.cells,...level.betti].map(String));
   await page.selectOption("#betti-threshold",String(i));
   assert.equal(await page.locator("#betti-selection").textContent(),
    `t = ${level.threshold} · H0 = ${level.betti[0]} · H1 = ${level.betti[1]} · H2 = ${level.betti[2]}`);
   assert.equal(await page.locator("#betti-levels tbody .selected-level").count(),1);
  }
  console.log("Actual exported WASM quotient: every displayed level independently ranked over F2; 5 threshold selections.");
  await page.fill("#ctrl-width","3.0");await page.locator("#ctrl-width").dispatchEvent("change");
  await page.waitForFunction(()=>!document.getElementById("error-banner")?.classList.contains("hidden"),undefined,{timeout:120000});
  await page.fill("#ctrl-width","0.8");await page.locator("#ctrl-width").dispatchEvent("change");
  await synced();
  await page.setViewportSize({width:390,height:844});assert(await page.evaluate(()=>document.documentElement.scrollWidth-innerWidth<=2));
  await page.selectOption("#betti-threshold","0");
  assert.match(await page.locator("#betti-selection").textContent(), /^t = -2 · H0 = /);
  assert(await page.locator("#betti-levels").isVisible());
  assert.deepEqual(errors,[]);
  console.log((production?"Production":"Local")+" browser: real Rust WASM Mobius/annulus, preserved/reversed transport, five analysis panes, JSON export, invalid geometry recovery and mobile.");
 }finally{await browser.close();server?.kill();}
})().catch(e=>{console.error(e);process.exitCode=1;});
