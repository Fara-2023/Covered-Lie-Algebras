"""Restore large original result files, verifying their SHA-256 hashes."""
import hashlib
import json
from pathlib import Path
import zipfile

ROOT=Path(__file__).resolve().parent
rows=json.loads((ROOT/"archived_large_files.json").read_text())
for row in rows:
    target=ROOT/row["destination"]
    with zipfile.ZipFile(ROOT/row["archive"]) as z:
        data=z.read(row["member"])
    if hashlib.sha256(data).hexdigest()!=row["sha256"]:
        raise RuntimeError(f"Hash mismatch: {target}")
    target.parent.mkdir(parents=True,exist_ok=True)
    if target.exists() and hashlib.sha256(target.read_bytes()).hexdigest()!=row["sha256"]:
        raise RuntimeError(f"Refusing to overwrite modified file: {target}")
    if not target.exists():
        target.write_bytes(data)
    print("Verified",row["destination"])
