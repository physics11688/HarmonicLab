from pathlib import Path
import json,re,urllib.request,hashlib,subprocess,tempfile
root=Path(__file__).resolve().parents[1]
p=root/'index.html'
html=p.read_text()
assert len(html)<300000 and max(map(len,html.splitlines()))<100000
m=re.search(r'(?m)^const PRESETS=(\{.*\});$',html)
presets=json.loads(m.group(1))
# Only VSCO CE files whose redistribution license is verified on publisher site.
assets=root/'audio'/'recordings'
assets.mkdir(parents=True,exist_ok=True)
manifest={}
for name,v in presets.items():
    url=v['url']
    if not url.startswith('https://raw.githubusercontent.com/sgossner/VSCO-2-CE/master/'):continue
    try:
        with urllib.request.urlopen(url,timeout=40) as r: raw=r.read(20_000_001)
        assert 44<len(raw)<=20_000_000 and raw[:4]==b'RIFF' and raw[8:12]==b'WAVE'
        subprocess.run(['ffprobe','-v','error','-show_entries','stream=codec_type','-of','csv=p=0','-i','pipe:0'],input=raw,check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
        path='audio/recordings/'+v['file']
        (root/path).write_bytes(raw)
        manifest[name]={'path':path,'url':url,'credit':v['credit'],'sha256':hashlib.sha256(raw).hexdigest()}
        print('Verified recording:',name,len(raw))
    except Exception as e: print('Recording unavailable:',name,type(e).__name__)
assert 'トランペット' in manifest and len(manifest)>=5
(assets/'SOURCES.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
def replace(old,new):
    global html
    assert html.count(old)==1,old[:100]
    html=html.replace(old,new)
replace('const PRESETS=', 'const LOCAL_RECORDINGS='+json.dumps({k:v['path'] for k,v in manifest.items()},ensure_ascii=False,separators=(',',':'))+';\nconst PRESETS=')
replace('let r=await fetch(p.url,{mode:',"let r=await fetch(LOCAL_RECORDINGS[name]||p.url,{mode:")
replace('<option value="local">すぐ鳴る音源（同梱）</option><option value="recording">実演録音（ネット）</option>', '<option value="local">MIDI生成音源（比較用）</option><option value="recording" selected>実演録音（おすすめ）</option>')
replace('<select id="stackEngine">','<select id="stackEngine"><option value="natural" selected>実演の発音・揺らぎを保持（新方式）</option>')
replace('<input type="checkbox" id="pureStack">','<input type="checkbox" id="pureStack" checked>')
replace('function playPure(){', '''// Recording-preserving spectral model; independent implementation, not libdamp.
function naturalWeight(bin,spacing,n,residual,transient){
 const h=Math.round(bin/spacing),d=Math.abs(bin/spacing-h);
 const width=Math.min(.46,Math.max(.20,1.8/spacing));
 const inner=width*.55;
 const u=Math.max(0,Math.min(1,(d-inner)/(width-inner)));
 const harmonic=h>=1&&h<=32?1-u*u*(3-2*u):0;
 const selected=h>=1&&h<=n?harmonic:0;
 // Preserve original complex phase; residual never restores removed harmonic centers.
 return selected+(1-harmonic)*Math.max(residual,transient);
}
function playPure(){''')
replace("if(mode==='pulse'){", """if(mode==='natural'){
 const spacing=fr.f*size/rate,re=fr.re.slice(),im=fr.im.slice();
 const prev=m.frames[Math.max(0,k-1)];
 let flux=0,energy=0;
 for(let j=1;j<=size/2;j++){const a=Math.hypot(re[j],im[j]),b=Math.hypot(prev.re[j],prev.im[j]);flux+=Math.max(0,a-b);energy+=a;}
 const transient=Math.min(.9,3*flux/Math.max(1e-9,energy));
 for(let j=0;j<=size/2;j++){
 const gain=naturalWeight(j,spacing,n,.18,transient);
 re[j]*=gain;im[j]*=gain;if(j>0&&j<size/2){re[size-j]*=gain;im[size-j]*=gain}}
 fft(re,im,true);
 for(let i=0;i<size;i++){let p=fr.start+i;if(p>=0&&p<out.length){out[p]+=re[i]*win[i];norm[p]+=win[i]*win[i]}}
 if(k%12===0)await tick();continue;
 }
 if(mode==='pulse'){""")
replace("({pulse:'周期波形合成（実験）'","({natural:'実演の発音・揺らぎ保持',pulse:'周期波形合成（実験）'")
replace('時変方式は録音の複素スペクトルを帯域分離して再合成します。','新方式は録音の位相・音高変動を維持し、発音時の非周期成分を多めに残します。純粋な倍音だけを確認する場合は時変倍音方式を選んでください。')
replace('Harmonic Lab 6.5 DEV /','Harmonic Lab 6.8 DEV /')
# Preserve source selection on offline copy (already selected, avoid duplicate attribute).
html=html.replace(".replace('value=\"recording\"','value=\"recording\" selected')","")
# Offline export must embed recording assets before using relative paths; existing EMBEDDED takes precedence.
# Validate all script syntax and the new mask behavior.
for code in re.findall(r'<script\b[^>]*>(.*?)</script>',html,re.S|re.I):
    with tempfile.NamedTemporaryFile(suffix='.js',mode='w') as f:
        f.write(code);f.flush()
        subprocess.run(['node','--check',f.name],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
fn=re.search(r'function naturalWeight\([\s\S]*?\n\}',html).group()
checks=r"""
for(const spacing of [3,6,12,24])for(const n of [1,8,16,32]){
 for(let j=0;j<1024;j++){let v=naturalWeight(j,spacing,n,.18,.9);if(!Number.isFinite(v)||v<0||v>1.000001)throw Error('mask bounds')}
 for(let h=1;h<=32;h++){let v=naturalWeight(h*spacing,spacing,n,.18,.9);if(v!==(h<=n?1:0))throw Error('harmonic isolation')}
 if(naturalWeight(.5*spacing,spacing,n,.18,.9)<=naturalWeight(.5*spacing,spacing,n,.18,0))throw Error('transient residual')
}
console.log('Mask checks passed')
"""
subprocess.run(['node','-e',fn+'\n'+checks],check=True)
p.write_text(html)
research=root/'RESEARCH.md'
with research.open('a') as f:
    f.write('\n\n## 6.8 DEV: 実演録音優先・過渡残差保持\n- VSCO 2 CE（CC0、https://versilian-studios.com/vsco-community/）の検証済み録音を個別ファイルとして同梱。出典とSHA256はaudio/recordings/SOURCES.json。未取得録音は既存URLを維持。\n- 実演録音を初期選択に変更。既存方式は保持。新方式は時変STFTの複素位相と音高変動を保持し、滑らかな倍音マスクと正のスペクトルフラックスに応じた残差を加える独自実装。Pulsetable/SMS完全移植ではない。\n- 参考: https://mtg.upf.edu/node/251 ; https://www.mdpi.com/2076-3417/6/5/127 ; https://www.audiolabs-erlangen.de/resources/MIR/2026_DittmarSBM_PulsetableSynthesis_DAFx\n- Actionsで録音形式、JS構文、マスク境界と倍音中心の分離を検証。聴覚・実機・実録音の再合成評価は未確認。main未統合。\n')
print('6.8 migration complete:',len(manifest),'recordings')
