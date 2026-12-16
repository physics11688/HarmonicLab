import fs from 'node:fs';
import {simulate} from '../experiments/trumpet-engine-86.mjs';
const {cases,folder}=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));const stats=[];
for(const c of cases){try{const r=simulate(c.config);for(const key of ['pressure','appliedPressure','boreFlow','gapHistory','bellFlow','radiated'])fs.writeFileSync(folder+'/'+c.id+'-'+key+'.f32',Buffer.from(r[key].buffer));if(r.probes.length)fs.writeFileSync(folder+'/'+c.id+'-probes.json',JSON.stringify({geometry:r.probeGeometry,rate:r.rate/Math.round(r.rate/12000),samples:r.probes}));stats.push({id:c.id,diagnostics:r.diagnostics});}catch(e){stats.push({id:c.id,error:String(e)});}console.log(c.id,stats.at(-1).error??'done');}
fs.writeFileSync(folder+'/stats.json',JSON.stringify(stats));
