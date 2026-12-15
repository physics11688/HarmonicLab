from pathlib import Path
import re, subprocess, tempfile
root=Path(__file__).resolve().parents[1]
p=root/'index.html'
html=p.read_text()
assert len(html)<300000 and max(map(len,html.splitlines()))<100000
engine=(root/'experiments/trumpet-engine.mjs').read_text().replace('export function stabilizedModel(', 'function stabilizedModel(').replace('export function render(', 'function renderMeasuredTrumpet(')
start=html.index('// Independent spectral interpolation model.')
end=html.index('async function ensureMeasuredModel()',start)
html=html[:start]+engine+'\n'+html[end:]
def replace(a,b):
 global html
 assert html.count(a)==1,a
 html=html.replace(a,b)
replace('<button id="measuredApply" class="primary" disabled>音を生成・解析</button>', '<button id="measuredApply" class="primary" disabled>音を生成・解析</button>')
replace('<p id="measuredStatus"','<label>倍音の安定化（実験） <output id="clarityRead">0%</output><input id="measuredClarity" type="range" min="0" max="100" value="0"></label><p class="mini">0%は従来音。発音・減衰の形を残し、定常部の速い揺らぎを調整します。透明感への効果は聴き比べで確認してください。</p><p id="measuredStatus"')
replace("rate,32);\n sr=rate;", "rate,32,+$('measuredClarity').value/100);\n sr=rate;")
replace("$('measuredApply').onclick=selectPreset;","$('measuredClarity').oninput=()=>$('clarityRead').value=$('measuredClarity').value+'%';\n$('measuredApply').onclick=selectPreset;")
html=re.sub(r'HARMONIC LAB / 6\.9','HARMONIC LAB / 7.0',html,flags=re.I)
html=html.replace('Harmonic Lab 6.9 /','Harmonic Lab 7.0 /')
for code in re.findall(r'<script\b[^>]*>(.*?)</script>',html,re.S|re.I):
 with tempfile.NamedTemporaryFile(suffix='.js',mode='w') as f:
  f.write(code);f.flush();subprocess.run(['node','--check',f.name],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
p.write_text(html)
with (root/'RESEARCH.md').open('a') as f:
 f.write('\n\n## 7.0 DEV: 定常部の倍音安定化\n- Acquilino et al., ISMIR 2023, pp.684–691, Fig.5: https://archives.ismir.net/ismir2023/paper/000081.pdf 。高評価音のスペクトルピークが時間的に安定していたとの観察。透明感や合成音改善の因果関係は未実証。\n- 独自実験: 定常部の倍音振幅/包絡比、相対位相、音高比を7フレーム近傍で平滑化し、発音・減衰部は保持。残差雑音の混合量も調整。0%は旧方式。専門家評価データによる学習は未実施。\n- 本体の実演合成モードに安定化スライダーを追加。数値・ブラウザ試験を設定。聴覚評価は未実施。\n')
