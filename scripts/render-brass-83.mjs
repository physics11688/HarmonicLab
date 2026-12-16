import {simulate} from '../experiments/trumpet-engine-83.mjs';
import {readFileSync,writeFileSync} from 'node:fs';
import assert from 'node:assert/strict';
const c=JSON.parse(readFileSync(process.argv[2],'utf8'));
const z=simulate({pressure:0,contraction:0,seconds:.003,pre:.004,nx:3,nz:9});
assert(z.diagnostics.maxVelocity<1e-8&&z.diagnostics.maxVolumeError<1e-8);
const a=simulate(c.config);
assert.equal(a.diagnostics.maxSealFlow,0);
assert(a.diagnostics.maxSideGap<1e-12);
const d=c.folder;
for(const k of ['x','pressure','apFlow','swept','gapHistory']){const v=a[k];writeFileSync(d+'/'+k+'.f32',Buffer.from(v.buffer,v.byteOffset,v.byteLength))}
writeFileSync(d+'/solid.json',JSON.stringify({diagnostics:a.diagnostics,nx:a.nx,nz:a.nz,frames:a.frames,reference:a.reference}));
