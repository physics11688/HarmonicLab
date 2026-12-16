import {chromium} from 'playwright';import {spawn} from 'node:child_process';import {readFileSync} from 'node:fs';
const server=spawn(process.platform==='win32'?'python':'python3',['-m','http.server','8765','--bind','127.0.0.1'],{stdio:'ignore'});let browser;
try{
 browser=await chromium.launch({headless:true});const page=await browser.newPage();const errors=[];
 page.on('pageerror',e=>errors.push(e.message));
 await page.goto('http://127.0.0.1:8765/index.html');
 await page.waitForFunction(()=>document.querySelector('#readyBadge').textContent==='準備OK',{},{timeout:90000});
 const result=await page.evaluate(async()=>{
  const out=[];
  for(const name of Object.keys(LOCAL_RECORDINGS)){
   const path=LOCAL_RECORDINGS[name].split('/').map(encodeURIComponent).join('/');
   const r=await fetch(path);if(!r.ok)throw Error(name+': HTTP '+r.status);
   const b=await r.arrayBuffer();if(new DataView(b).getUint32(0)!==0x52494646)throw Error(name+': invalid WAV');
   const decoded=await decodeRecording(b);if(!decoded.length)throw Error(name+': empty decode');
   const loaded=await getRecording(name);if(!loaded.byteLength)throw Error(name+': loader failed');
   out.push(name);
  }return out;
 });
 console.log('Verified recording fetch/decode:',result.join(', '));
 await page.selectOption('#inst','クラリネット');
 await page.waitForFunction(()=>document.querySelector('#readyBadge').textContent==='準備OK',{},{timeout:90000});
 if(await page.locator('#original').isDisabled())throw Error('Original disabled');
 if(errors.length)throw Error(errors.join('\n'));
}finally{await browser?.close();server.kill()}
