"""Verify immutable packaged reference files before executing simulations."""
from pathlib import Path
import hashlib, json
root=Path(__file__).resolve().parents[1]
manifest=json.loads((root/'SHA256_MANIFEST.json').read_text())
fail=[]
for name,expected in manifest.items():
    path=root/name
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
        fail.append(name)
if fail: raise SystemExit('Verification failed: '+', '.join(fail))
print(f'Verified {len(manifest)} files.')
