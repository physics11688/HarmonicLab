from pathlib import Path
import re, subprocess, tempfile
root=Path(__file__).resolve().parents[1]
p=root/'index.html'
html=p.read_text()
assert len(html)<300000 and max(map(len,html.splitlines()))<100000
def replace(old,new):
 global html
 assert html.count(old)==1,old[:100]
 html=html.replace(old,new)
engine=(root/'experiments/trumpet-engine.mjs').read_text().replace('export function render(', 'function renderMeasuredTrumpet(')
replace('<option value="recording" selected>実演録音（おすすめ）</option>', '<option value="recording" selected>実演録音（おすすめ）</option><option value="measured">実演から合成（トランペット）</option>')
replace('<section id="physicalLab">','''<section id="measuredLab" hidden style="background:white;border:1px solid #dce4eb;border-radius:14px;padding:18px;margin:12px 0">
<h2>実演から音を作る</h2><p>実演16録音から音高・強弱・時間の変化を補間します。生成した音を下の倍音グラフで編集できます。</p>
<div class="row"><label>実音 <select id="measuredNote" disabled><option>読み込み中</option></select></label><label>長さ <select id="measuredDuration"><option>1</option><option selected>2</option><option>3</option></select> 秒</label></div>
<label>強弱 <output id="measuredVelocityRead">50%</output><input type="range" id="measuredVelocity" min="0" max="100" value="50"></label><div class="row"><button id="measuredApply" class="primary" disabled>音を生成・解析</button></div><p id="measuredStatus" class="mini" role="status"></p></section>
<details id="physicalExperiment"><summary>息と管から音を作る（物理モデル実験）</summary><section id="physicalLab">''')
replace('</p></section><div class="workspace">','</p></section></details><div class="workspace">')
replace("async function selectPreset(){", """let measuredModel=null, measuredPromise=null;
"""+engine+"""
async function ensureMeasuredModel(){
 if(measuredModel)return measuredModel;
 if(!measuredPromise)measuredPromise=(async()=>{const r=await fetch('./experiments/trumpet-model.json',{cache:'no-cache'});if(!r.ok)throw Error('HTTP '+r.status);const m=await r.json();if(!Array.isArray(m.records)||m.records.length!==16)throw Error('音色モデルが不正です');return measuredModel=m;})().catch(e=>{measuredPromise=null;throw e});
 return measuredPromise;
}
async function measuredPreset(ticket){
 const current=()=>ticket===presetTicket&&$('sourceMode').value==='measured'&&$('inst').value==='トランペット';
 const note=$('measuredNote'),apply=$('measuredApply'),msg=$('measuredStatus');
 apply.disabled=true;msg.textContent='音色モデルを準備中…';
 try{
 const m=await ensureMeasuredModel();if(!current())return;
 if(note.disabled){
 const groups=[1,3].map(l=>m.records.filter(r=>r.layer===l).map(r=>r.f0));
 const low=Math.ceil(69+12*Math.log2(Math.max(...groups.map(a=>Math.min(...a)))/440));
 const high=Math.floor(69+12*Math.log2(Math.min(...groups.map(a=>Math.max(...a)))/440));
 if(!Number.isFinite(low)||!Number.isFinite(high)||low>high)throw Error('音高範囲が不正です');
 note.replaceChildren();for(let i=low;i<=high;i++)note.add(new Option(['C','C♯','D','E♭','E','F','F♯','G','A♭','A','B♭','B'][i%12]+(Math.floor(i/12)-1),440*2**((i-69)/12)));
 note.selectedIndex=Math.floor(note.length/2);note.disabled=false;
 }
 status('合成音を準備中…');await tick();if(!current())return;
 const rate=44100,f=+note.value;
 data=renderMeasuredTrumpet(m,f,+$('measuredVelocity').value/100,+$('measuredDuration').value,rate,32);
 sr=rate;$('f0').value=f;gains.fill(0);points.fill(0);$('res').value=100;
 $('sourceBadge').textContent='実演由来の合成音';$('provenance').textContent='VSCO 2 CE / CC0 · 16録音から抽出したモデル（実録音そのものではない）';
 $('info').textContent='合成音 · '+f.toFixed(2)+' Hz · '+(data.length/rate).toFixed(2)+' s';
 await analyze(++job);if(!current())return;
 msg.textContent='生成完了。もとの音・変えた音で聴き比べよう。'; 
 }catch(e){if(current()){msg.textContent='合成エラー: '+e.message;status(msg.textContent);busy=false;setEnabled(false)}}
 finally{if(current())apply.disabled=false}
}
async function selectPreset(){""")
replace("let p=PRESETS[name];if($('sourceMode').value==='local')", """$('measuredLab').hidden=$('sourceMode').value!=='measured';if($('sourceMode').value==='measured'){await measuredPreset(t);return}let p=PRESETS[name];if($('sourceMode').value==='local')""")
replace("let ok=local?!!LOCAL_SAMPLES[o.value]:!!PRESETS[o.value];","let ok=$('sourceMode').value==='measured'?o.value==='トランペット':local?!!LOCAL_SAMPLES[o.value]:!!PRESETS[o.value];")
replace("$('inst').onchange=selectPreset;", """$('measuredVelocity').oninput=()=>$('measuredVelocityRead').value=$('measuredVelocity').value+'%';
$('measuredApply').onclick=selectPreset;
$('measuredNote').onchange=selectPreset;
$('measuredDuration').onchange=selectPreset;
$('inst').onchange=selectPreset;""")
html=re.sub(r'HARMONIC LAB / 6\.[0-9]+ DEV','HARMONIC LAB / 6.9',html,flags=re.I)
html=re.sub(r'Harmonic Lab 6\.[0-9]+ DEV /','Harmonic Lab 6.9 /',html)
for code in re.findall(r'<script\b[^>]*>(.*?)</script>',html,re.S|re.I):
 with tempfile.NamedTemporaryFile(suffix='.js',mode='w') as f:
  f.write(code);f.flush();subprocess.run(['node','--check',f.name],check=True)
p.write_text(html)
print('Integrated measured synthesis; script syntax OK')
