import {createServer} from 'node:http';
import {createReadStream} from 'node:fs';
import {stat} from 'node:fs/promises';
import {resolve,relative,isAbsolute,extname,join} from 'node:path';
const types={'.html':'text/html; charset=utf-8','.js':'text/javascript','.mjs':'text/javascript','.json':'application/json','.css':'text/css','.wav':'audio/wav','.aif':'audio/aiff','.png':'image/png','.svg':'image/svg+xml'};
export async function startTestServer(root=process.cwd()){
 root=resolve(root);
 const server=createServer(async(req,res)=>{
  try{
   if(!['GET','HEAD'].includes(req.method)){res.writeHead(405).end();return}
   const name=decodeURIComponent(new URL(req.url,'http://127.0.0.1').pathname);
   let file=resolve(root,'.'+name);
   const rel=relative(root,file);
   if(rel==='..'||rel.startsWith('..'+(process.platform==='win32'?'\\':'/'))||isAbsolute(rel)){res.writeHead(403).end();return}
   let s=await stat(file);
   if(s.isDirectory()){file=join(file,'index.html');s=await stat(file)}
   if(!s.isFile()){res.writeHead(404).end();return}
   const headers={'Content-Type':types[extname(file).toLowerCase()]||'application/octet-stream','Accept-Ranges':'bytes','Cache-Control':'no-store'};
   let start=0,end=s.size-1,status=200;
   const range=req.headers.range;
   if(range){
    const m=/^bytes=(\d*)-(\d*)$/.exec(range);
    if(!m||(!m[1]&&!m[2])){res.writeHead(416,{'Content-Range':'bytes */'+s.size}).end();return}
    if(!m[1])start=Math.max(0,s.size-Number(m[2]));else {start=Number(m[1]);if(m[2])end=Math.min(end,Number(m[2]))}
    if(start>end||start<0||start>=s.size){res.writeHead(416,{'Content-Range':'bytes */'+s.size}).end();return}
    status=206;headers['Content-Range']='bytes '+start+'-'+end+'/'+s.size;
   }
   headers['Content-Length']=Math.max(0,end-start+1);
   res.writeHead(status,headers);
   if(req.method==='HEAD'||s.size===0){res.end();return}
   const stream=createReadStream(file,{start,end});stream.on('error',()=>res.destroy());res.on('close',()=>stream.destroy());stream.pipe(res);
  }catch(e){if(!res.headersSent)res.writeHead(e.code==='ENOENT'?404:500);res.end()}
 });
 await new Promise((ok,fail)=>{server.once('error',fail);server.listen(0,'127.0.0.1',ok)});
 const url='http://127.0.0.1:'+server.address().port;
 return {url,close:async()=>{server.closeAllConnections();await new Promise(ok=>server.close(ok))}};
}
