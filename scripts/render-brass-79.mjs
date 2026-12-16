import {renderPhysical,analyzePhysical} from '../experiments/trumpet-engine-79.mjs';
import {readFileSync,writeFileSync} from 'node:fs';
const {cases,folder}=JSON.parse(readFileSync(process.argv[2],'utf8'));
const results=[];
for(const c of cases){
 try{
  const a=renderPhysical(c.config),s=analyzePhysical(a,392);
  const stats={id:c.id,config:c.config,...s,peak:a.peak,maxPressure:a.maxp,contactFraction:a.contactFraction,maxOverlap:a.maxOverlap};
  for(const [key,x] of [['audio',a.x],['flow',a.flow],['pressure',a.pressure],['aperture',a.aperture]]){
   writeFileSync(folder+'/'+c.id+'-'+key+'.f32',Buffer.from(x.buffer,x.byteOffset,x.byteLength));
  }
  results.push(stats);
 }catch(e){results.push({id:c.id,error:String(e),config:c.config})}
}
writeFileSync(folder+'/stats.json',JSON.stringify(results));