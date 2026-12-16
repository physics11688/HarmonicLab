from pathlib import Path
import re, subprocess, tempfile
html = Path("index.html").read_text(encoding="utf-8")
with tempfile.TemporaryDirectory() as tmp:
    for i, code in enumerate(re.findall(r'<script\b[^>]*>(.*?)</script>', html, re.S | re.I)):
        p = Path(tmp) / f"script-{i}.js"
        p.write_text(code, encoding="utf-8")
        subprocess.run(["node", "--check", str(p)], check=True)
print("Script syntax OK")
