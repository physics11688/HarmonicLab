import assert from 'node:assert/strict';
import {PassiveBore} from '../experiments/passive-bore-85.mjs';
for(const rate of [96000,192000]){
 const b=new PassiveBore({R:1000,modes:[{f:350,d:100,K:3e9}]},rate);
 for(let n=0;n<rate/4;n++)b.step(n<rate/8?1e-4*Math.sin(2*Math.PI*350*n/rate):0);
 const e=b.energy();assert(e.stored>=0&&e.loss>=0);assert(Math.abs(e.residual)<1e-9*Math.max(e.work,1e-12));console.log(rate,e);
}
