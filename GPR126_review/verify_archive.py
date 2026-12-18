"""Offline check of the unmodified internal review bundle."""
from pathlib import Path
import hashlib
root=Path(__file__).resolve().parent
rows=(root/'MANIFEST.sha256').read_text(encoding='utf-8').splitlines()
for line in rows:
    h,name=line.split('  ',1)
    f=(root/name).resolve()
    if not f.is_relative_to(root): raise RuntimeError('Unsafe path: '+name)
    if not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest()!=h:
        raise RuntimeError('Missing or modified file: '+name)
print('Verified',len(rows),'files.')
