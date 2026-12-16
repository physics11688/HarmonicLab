import fs from 'node:fs';
import {simulate} from '../experiments/trumpet-engine-85.mjs';
const {cases,folder}=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));const stats=[];
for(const c of cases){try{const r=simulate(c.config);for(const key of ['x','pressure','appliedPressure','boreFlow','apFlow','swept','gapHistory','borePower'])fs.writeFileSync(folder+'/'+c.id+'-'+key+'.f32',Buffer.from(r[key].buffer));stats.push({id:c.id,config:{...c.config,boreFit:undefined},diagnostics:r.diagnostics});}catch(e){stats.push({id:c.id,error:String(e)});}console.log(c.id,stats.at(-1).error??'done');}
fs.writeFileSync(folder+'/stats.json',JSON.stringify(stats));
