import {simulate} from '../experiments/trumpet-engine-84.mjs';
import {readFileSync,writeFileSync} from 'node:fs';
import assert from 'node:assert/strict';
const zero=simulate({pressure:0,contraction:0,seconds:.005,pre:0,nx:3,nz:9});
// Absolute tolerances account for floating-point cancellation in spring forces.
assert(Number.isFinite(zero.diagnostics.peakPressure)&&zero.diagnostics.peakPressure<1e-8,'unforced pressure exceeds 10 nPa');
assert(Number.isFinite(zero.diagnostics.maxDisplacement)&&zero.diagnostics.maxDisplacement<1e-12,'unforced displacement exceeds 1 pm');
assert.equal(zero.diagnostics.maxSealFlow,0);assert(zero.diagnostics.maxSideGap<1e-12);assert(zero.diagnostics.maxVolumeError<1e-8);
console.log('Unforced equilibrium:',JSON.stringify(zero.diagnostics));
const contracted=simulate({pressure:0,contraction:.22,seconds:.003,pre:0,nx:3,nz:9,activeMix:0});
assert(contracted.diagnostics.maxVelocity<1e-8,'active reference not in equilibrium');
assert(contracted.diagnostics.maxVolumeError<1e-8);
assert.equal(contracted.diagnostics.maxSealFlow,0);
console.log('Contracted equilibrium:',JSON.stringify(contracted.diagnostics));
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