import init, {browser_dispatch} from "./pkg/crosscap_browser.js";
const ready=init();
let queue=Promise.resolve();
self.onmessage=({data})=>{
  queue=queue.then(async()=>{
    try {await ready; self.postMessage({id:data.id,...JSON.parse(browser_dispatch(data.route,JSON.stringify(data.body)))});}
    catch(e){self.postMessage({id:data.id,error:String(e.message??e)});}
  });
};
