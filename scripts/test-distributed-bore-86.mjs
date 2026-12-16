import assert from 'node:assert/strict';
import {DistributedBore} from '../experiments/distributed-bore-86.mjs';
for(const [rate,dx] of [[96000,.005],[192000,.0025]]){
 const b=new DistributedBore({dx},rate);
 for(let i=0;i<rate*.08;i++)b.step(i<rate*.04?1e-5*Math.sin(2*Math.PI*354*i/rate):0);
 const e=b.energy();assert(Number.isFinite(e.stored)&&e.stored>=0&&e.loss>=0);
 assert(Math.abs(e.residual)<1e-8*Math.max(e.work,1e-15));console.log(rate,e);
}
// Lossless uniform tube with matched termination: after onset input should approach Zc.
const b=new DistributedBore({length:.5,radius:.01,dx:.0025,anechoic:true,lossScale:0},96000);
let pp=0,uu=0;
for(let i=0;i<9600;i++){const u=1e-5*Math.sin(2*Math.PI*400*i/96000);const p=b.step(u);if(i>4800){pp+=p*p;uu+=u*u}}
const z=Math.sqrt(pp/uu),ref=1.2*343.2/(Math.PI*.01**2);
assert(Math.abs(z/ref-1)<.025);console.log('matched tube Z',z,ref);
