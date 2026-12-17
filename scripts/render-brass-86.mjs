import fs from 'node:fs';
import {simulate} from '../experiments/trumpet-engine-86.mjs';
const {cases,folder}=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));const stats=[];
for(const c of cases){
  const stat={id:c.id};
  try{
    let r;
    const start=performance.now();
    try{
      r=simulate(c.config);
    }finally{
      stat.simulation_ms=performance.now()-start;
    }
    for(const key of ['pressure','appliedPressure','boreFlow','gapHistory','bellFlow','radiated']){
      fs.writeFileSync(folder+'/'+c.id+'-'+key+'.f32',Buffer.from(r[key].buffer));
    }
    if(r.probes.length)fs.writeFileSync(folder+'/'+c.id+'-probes.json',JSON.stringify({geometry:r.probeGeometry,rate:r.rate/Math.round(r.rate/12000),samples:r.probes}));
    stat.diagnostics=r.diagnostics;
  }catch(e){
    stat.error=String(e);
  }
  stats.push(stat);
  console.log(c.id,stat.error??'done',stat.simulation_ms.toFixed(2)+' ms');
}
fs.writeFileSync(folder+'/stats.json',JSON.stringify(stats));
