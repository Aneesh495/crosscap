export const hosted = document.documentElement.dataset.mode === "browser";
type Waiter = {resolve:(value:unknown)=>void;reject:(reason:Error)=>void;timer:ReturnType<typeof setTimeout>};
let worker:Worker|null=null;
let serial=0;
const pending=new Map<number,Waiter>();
function stop(reason:string):void {
  worker?.terminate();worker=null;
  for (const w of pending.values()){clearTimeout(w.timer);w.reject(new Error(reason));}
  pending.clear();
}
export function restartHostedWorker():void{
  if(hosted)stop("Superseded by a new parameter selection.");
}
function getWorker():Worker{
  if(worker)return worker;
  const w=new Worker("./dist/browser-worker.js",{type:"module"});
  w.onmessage=({data})=>{
    const waiter=pending.get(data.id);if(!waiter)return;
    pending.delete(data.id);clearTimeout(waiter.timer);
    if(data.error)waiter.reject(Error(data.error));else waiter.resolve(data.value);
  };
  w.onerror=()=>stop("The local numerical worker could not start.");
  worker=w;
  return w;
}
export async function browserPost<T>(route:string,body:unknown):Promise<T>{
  return new Promise<unknown>((resolve,reject)=>{
    const id=++serial;
    const timer=setTimeout(()=>stop("Local numerical worker exceeded its time budget; change the parameters to retry."),120000);
    pending.set(id,{resolve,reject,timer});
    getWorker().postMessage({id,route,body});
  }) as Promise<T>;
}
