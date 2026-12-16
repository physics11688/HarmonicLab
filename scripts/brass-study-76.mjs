import {renderPhysical,analyzePhysical} from '../experiments/trumpet-engine-76.mjs';
import {mkdirSync,writeFileSync} from 'node:fs';import assert from 'node:assert/strict';
const out='experiments/brass-76';mkdirSync(out,{recursive:true});
const rms=x=>Math.sqrt(x.reduce((s,v)=>s+v*v,0)/x.length);
const choices=[],history=[];
const silent=renderPhysical({pressure:0});assert.equal(silent.peak,0);
function writeWav(path,x,rate,gain){
 const b=Buffer.alloc(44+2*x.length);b.write('RIFF');b.writeUInt32LE(b.length-8,4);b.write('WAVEfmt ',8);b.writeUInt32LE(16,16);b.writeUInt16LE(1,20);b.writeUInt16LE(1,22);b.writeUInt32LE(rate,24);b.writeUInt32LE(rate*2,28);b.writeUInt16LE(2,32);b.writeUInt16LE(16,34);b.write('data',36);b.writeUInt32LE(2*x.length,40);
 for(let i=0;i<x.length;i++)b.writeInt16LE(Math.round(Math.max(-.98,Math.min(.98,x[i]*gain))*32767),44+2*i);writeFileSync(path,b)
}
for(const target of [392,523,880])for(const pressure of [4500,9000]){
 let candidates=[];
 for(const ratio of [.89,.94,.99])for(const lip of [.8,.9])for(const R of [15e6,35e6]){
  const config={f0:target*ratio,lip,Ql:8,R,pressure,seconds:.5,mu:2*(440/target)**2};
  try{const a=renderPhysical(config),s=analyzePhysical(a,target),row={target,pressure,config,...s};history.push(row);if(s.rms>10&&s.corr>.8)candidates.push(row)}catch(e){history.push({target,pressure,config,error:String(e)})}
 }
 candidates.sort((a,b)=>Math.abs(a.cents)-Math.abs(b.cents));assert(candidates.length,'No stable oscillation');
 const best=candidates[0],a=renderPhysical(best.config),s=analyzePhysical(a,target);
 const off=renderPhysical({...best.config,feedback:false}),offStats=analyzePhysical(off,target);
 const high=renderPhysical({...best.config,rate:192000}),highStats=analyzePhysical(high,target);
 assert(Math.abs(s.cents)<80,'Off pitch');
 // A numerical convergence diagnostic, not a guarantee of convergence.
 const id=target+'-'+pressure;const gain=Math.min(.12/Math.max(rms(a.x),1e-8),.95/a.peak);
 writeWav(out+'/'+id+'.wav',a.x,a.rate,gain);
 // Long-term pressure/flow/aperture traces at 2 kHz for interactive future use.
 const traces=[];for(let i=0;i<a.x.length;i+=48)traces.push([i/a.rate,a.pressure[i],a.aperture[i]*1000,a.flow[i]*1e6]);
 writeFileSync(out+'/'+id+'-trace.json',JSON.stringify(traces));
 const row={...best,id,feedbackOffRms:offStats.rms,feedbackRatio:s.rms/Math.max(offStats.rms,1e-12),rate192k:{...highStats},maxPressure:a.maxp};
 choices.push(row);console.log('Self oscillation',JSON.stringify(row));
}
assert(choices.length===6);assert(choices.some(c=>c.feedbackRatio>10),'No evidence of feedback-driven oscillation');
const result={status:'complete',note:'Synthetic modal bore; not an actual trumpet impedance. Radiation is an uncalibrated proxy. No prescribed waveform or pitch correction.',choices,history,zeroPressurePeak:silent.peak};
writeFileSync(out+'/results.json',JSON.stringify(result,null,2));
const sections=choices.map(c=>'<section><h2>'+c.target+' Hz・口腔圧 '+c.pressure+' Pa</h2><p>発振周波数 '+c.hz.toFixed(2)+' Hz（'+c.cents.toFixed(1)+' cent）／192 kHz再計算 '+c.rate192k.hz.toFixed(2)+' Hz</p><p>帰還あり／なしの定常RMS比 '+c.feedbackRatio.toFixed(1)+'</p><audio controls preload="none" src="'+c.id+'.wav"></audio><p><a href="'+c.id+'-trace.json">圧力・開口・流量の時系列</a></p></section>').join('');
writeFileSync(out+'/index.html','<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>HarmonicLab 7.6</title><style>body{font:16px system-ui;max-width:850px;margin:auto;padding:18px;background:#f4f6fa;color:#182b40}section{background:white;padding:14px;border-radius:10px;margin:14px 0}audio{width:100%}</style><h1>7.6 唇・気柱の自励振動</h1><p>録音も倍音の指定も使わず、圧力差・唇の質量とばね・非線形流量・管のモードから音を生成。管のモードと放射係数は仮定値です。各音は個別に仮の共鳴周波数を設定し、音量を正規化しています。実物の金管音や実音量を再現したと主張するものではありません。</p>'+sections+'<p><a href="results.json">全探索と数値検証</a> · <a href="../brass-75/">7.5</a> · <a href="../../">本体</a></p></html>');
