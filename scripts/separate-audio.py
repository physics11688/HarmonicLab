from pathlib import Path
import base64, hashlib, json, re, io, wave
root = Path(__file__).resolve().parents[1]
page = root / "index.html"
html = page.read_text(encoding="utf-8")
pattern = r'(?m)^const LOCAL_SAMPLES\s*=\s*(\{[^\n]*\});[ \t]*$'
m = re.search(pattern, html)
if not m:
    raise SystemExit("Expected LOCAL_SAMPLES declaration not found")
samples = json.loads(m.group(1))
assert isinstance(samples, dict) and len(samples) >= 10
if all(isinstance(v,str) and v.startswith("audio/local/") for v in samples.values()):
    print("Already migrated")
    raise SystemExit(0)
assets = {}
manifest = {}
for i,(name,value) in enumerate(samples.items(),1):
    raw = base64.b64decode(value,validate=True)
    with wave.open(io.BytesIO(raw)) as w:
        assert w.getnframes() > 0 and w.getframerate() > 0
    path = f"audio/local/{i:02d}.wav"
    assets[path] = raw
    manifest[name] = path
old = "await load(new File([bytes64(clip)],name+'-TimGM.wav'));"
new = "let bytes=await localSampleBytes(clip);if(t!==presetTicket)return;await load(new File([bytes],name+'-TimGM.wav'));"
assert html.count(old)==1
html = html.replace(old,new)
loader = """
async function localSampleBytes(clip){
 if(!clip.startsWith('audio/local/'))return bytes64(clip);
 const key=new URL(clip,document.baseURI).href;
 const cached=await cachedBytes(key);if(cached)return cached;
 const response=await fetch(key);if(!response.ok)throw Error('HTTP '+response.status);
 const bytes=await response.arrayBuffer();
 if(bytes.byteLength<44||new DataView(bytes).getUint32(0)!==0x52494646)throw Error('WAV音源が不正です');
 await saveBytes(key,bytes);return bytes;
}
"""
html = re.sub(pattern,lambda _: "const LOCAL_SAMPLES="+json.dumps(manifest,ensure_ascii=False,separators=(",",":"))+";\n"+loader,html,count=1)
# Preserve the existing single-file offline export by embedding local audio only in the downloaded copy.
old = "let html=pristineHTML.replace("
new = """let localOffline={};for(let [name,clip] of Object.entries(LOCAL_SAMPLES))localOffline[name]=encodeBytes(await localSampleBytes(clip));let html=pristineHTML.replace(/const LOCAL_SAMPLES\\s*=\\s*\\{[^\\n]*\\};/,()=> 'const LOCAL_SAMPLES='+JSON.stringify(localOffline)+';').replace("""
assert html.count(old)==1
html=html.replace(old,new)
assert max(map(len,html.splitlines()))<100000
assert all(value not in html for value in samples.values())
for path,raw in assets.items():
    p=root/path
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_bytes(raw)
    assert p.read_bytes()==raw
page.write_text(html,encoding="utf-8")
print("Migrated",len(assets),"WAV files;",sum(map(len,assets.values())),"bytes; HTML",len(html.encode()),"bytes")
for name,path in manifest.items():
    print(name,path,hashlib.sha256(assets[path]).hexdigest()[:12])
