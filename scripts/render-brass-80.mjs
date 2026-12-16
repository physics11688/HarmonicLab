import {simulate} from '../experiments/trumpet-engine-80.mjs';
import {readFileSync,writeFileSync} from 'node:fs';
import assert from 'node:assert/strict';
const zero=simulate({pressure:0,stretch:0,seconds:.02});
assert.equal(zero.diagnostics.peakPressure,0);assert.equal(zero.diagnostics.maxDisplacement,0);
const {cases,folder}=JSON.parse(readFileSync(process.argv[2],'utf8')),results=[];
for(const c of cases){
 try{
  const a=simulate(c.config);
  for(const key of ['x','pressure','apFlow','swept','gapHistory']){const v=a[key];writeFileSync(folder+'/'+c.id+'-'+key+'.f32',Buffer.from(v.buffer,v.byteOffset,v.byteLength))}
  if(a.frames.length)writeFileSync(folder+'/'+c.id+'-frames.json',JSON.stringify({reference:a.reference,nx:a.nx,nz:a.nz,frames:a.frames}));
  results.push({id:c.id,config:c.config,diagnostics:a.diagnostics,nodes:a.nodes,edges:a.edges});
  console.log(c.id,JSON.stringify(a.diagnostics));
 }catch(e){results.push({id:c.id,config:c.config,error:String(e)});console.log(c.id,String(e))}
}
writeFileSync(folder+'/stats.json',JSON.stringify(results));
