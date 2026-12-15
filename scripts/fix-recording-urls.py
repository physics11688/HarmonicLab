from pathlib import Path
import re, json, subprocess, tempfile
root=Path(__file__).resolve().parents[1]
p=root/'index.html'
s=p.read_text()
assert len(s)<300000 and max(map(len,s.splitlines()))<100000
pattern=r'async function getRecording\(name\)\{[^\n]*\}'
new="""async function getRecording(name){
 const p=PRESETS[name];if(!p)throw Error('実録音が未収録です');
 if(EMBEDDED[name])return bytes64(EMBEDDED[name]);
 const c=await cachedBytes(p.url);if(c)return c;
 const local=LOCAL_RECORDINGS[name];
 const urls=local?[local.split('/').map(encodeURIComponent).join('/'),p.url]:[p.url];
 const errors=[];
 for(const url of urls){try{
 const r=await fetch(url,{mode:'cors',signal:typeof AbortSignal.timeout==='function'?AbortSignal.timeout(20000):undefined});
 if(!r.ok)throw Error('HTTP '+r.status);
 const b=await r.arrayBuffer();if(b.byteLength<1000)throw Error('音声ファイルが短すぎます');
 const magic=new DataView(b).getUint32(0);if(![0x52494646,0x464f524d,0x664c6143].includes(magic))throw Error('音声形式が不正です');
 await saveBytes(p.url,b);return b;
 }catch(e){errors.push(e.message)}}
 throw Error(errors.join(' / '));
}"""
s,n=re.subn(pattern,lambda _:new,s)
assert n==1
old="status('音源を取得できませんでした。ネット接続を確認して「再試行」を押すか、別の楽器を選んでください。')"
assert s.count(old)==1
s=s.replace(old,"status('音源を取得できませんでした: '+e.message+'。再試行してください。')")
for code in re.findall(r'<script\b[^>]*>(.*?)</script>',s,re.S|re.I):
 with tempfile.NamedTemporaryFile(suffix='.js',mode='w') as f:
  f.write(code);f.flush();subprocess.run(['node','--check',f.name],check=True)
p.write_text(s)
