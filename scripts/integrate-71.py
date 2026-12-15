from pathlib import Path
import re, subprocess, tempfile
root=Path(__file__).resolve().parents[1]
p=root/'index.html'
html=p.read_text()
assert len(html)<300000 and max(map(len,html.splitlines()))<100000
engine=(root/'experiments/trumpet-engine-71.mjs').read_text().replace('export function render(', 'function renderMeasuredTrumpet(').replace('export function ', 'function ')
start=html.index('// Experimental temporal regularization:')
end=html.index('async function ensureMeasuredModel()',start)
html=html[:start]+engine+'\n'+html[end:]
def replace(a,b):
 global html
 assert html.count(a)==1,a
 html=html.replace(a,b)
replace('<p id="measuredStatus"', '<label>発音の切れ <output id="attackRead">70%</output><input id="measuredAttack" type="range" min="0" max="100" value="70"></label><label>金管の輝き <output id="brillianceRead">35%</output><input id="measuredBrilliance" type="range" min="0" max="100" value="35"></label><p class="mini">発音の切れは立ち上がりの時間を、輝きは強奏録音のスペクトルへの近づき方を調整します。両方0%で従来方式。</p><button id="measuredLegacy" type="button">従来の発音に戻す</button><p id="measuredStatus"')
replace("rate,32,+$('measuredClarity').value/100);","rate,32,+$('measuredClarity').value/100,+$('measuredAttack').value/100,+$('measuredBrilliance').value/100);")
replace("$('measuredApply').onclick=selectPreset;","for(const [id,out] of [['measuredAttack','attackRead'],['measuredBrilliance','brillianceRead']])$(id).oninput=()=>$(out).value=$(id).value+'%';\n$('measuredLegacy').onclick=()=>{for(const [id,out] of [['measuredAttack','attackRead'],['measuredBrilliance','brillianceRead']]){$(id).value=0;$(out).value='0%'}selectPreset()};\n$('measuredApply').onclick=selectPreset;")
html=re.sub(r'HARMONIC LAB / 7\.0','HARMONIC LAB / 7.1',html,flags=re.I)
html=html.replace('Harmonic Lab 7.0 /','Harmonic Lab 7.1 /')
for code in re.findall(r'<script\b[^>]*>(.*?)</script>',html,re.S|re.I):
 with tempfile.NamedTemporaryFile(suffix='.js',mode='w') as f:
  f.write(code);f.flush();subprocess.run(['node','--check',f.name],check=True)
p.write_text(html)
with (root/'RESEARCH.md').open('a') as f:
 f.write('\n\n## 7.1 DEV: 金管の発音時間と輝き\n- Dannenberg et al. 1998, https://www.cs.cmu.edu/~rbd/papers/tptenv98/tptenv98.htm : アーティキュレーションと強弱によって包絡線形状が変化。https://pubmed.ncbi.nlm.nih.gov/22280689/ : 強奏時の非線形伝播と高周波成分。今回の実装は物理的衝撃波シミュレーションではない。\n- 16録音の既存モデルを用い、発音部分の時間伸縮を定常部から分離。強奏層スペクトルをエネルギー保存で発音付近に混合する独立スライダーを追加。どちらも0なら旧方式。32倍音・従来の安定化を維持。時間・混合係数は聴覚検証用の設計値。旧モデルの64フレーム・分析窓による時間解像度制約あり。トランペットのみ。聴覚評価は未実施。\n')
