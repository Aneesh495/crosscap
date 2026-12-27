#!/usr/bin/env python3
"""Deterministic source-only artifact for the abstract filtration study."""
from pathlib import Path
import gzip
import hashlib
import io
import json
import sys
import tarfile

ROOT = Path(__file__).resolve().parents[2]
FILES = sorted([
    "LICENSE",
    "crates/crosscap-topology/src/finite_filtration.rs",
    "study/finite-filtration/README.md",
    "study/finite-filtration/main.rs",
    "study/finite-filtration/fixtures/delayed-triangle.txt",
    "study/finite-filtration/fixtures/sphere.txt",
    "study/finite-filtration/verify.sh",
    "study/finite-filtration/package.py",
    "study/finite-filtration/verify-package.sh",
])
MANIFEST = "study/finite-filtration/source-manifest.json"

def package(destination):
    data = {}
    for name in FILES:
        p = ROOT / name
        if not p.is_file() or p.is_symlink():
            raise ValueError("missing regular source input: " + name)
        data[name] = p.read_bytes()
    manifest = {"format": 1, "files": [
        {"path": name, "bytes": len(value), "sha256": hashlib.sha256(value).hexdigest(), "mode": "0644"}
        for name, value in sorted(data.items())
    ]}
    data[MANIFEST] = (json.dumps(manifest, sort_keys=True, separators=(",", ":")) + "\n").encode()
    output = io.BytesIO()
    with gzip.GzipFile(filename="", fileobj=output, mode="wb", mtime=0) as gz:
        with tarfile.open(fileobj=gz, mode="w", format=tarfile.USTAR_FORMAT) as archive:
            for name, value in sorted(data.items()):
                entry = tarfile.TarInfo(name)
                entry.size = len(value)
                entry.mode = 0o644
                entry.uid = entry.gid = entry.mtime = 0
                entry.uname = entry.gname = ""
                archive.addfile(entry, io.BytesIO(value))
    artifact = output.getvalue()
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(artifact)
    print(f"filtration source inputs={len(FILES)} bytes={len(artifact)} sha256={hashlib.sha256(artifact).hexdigest()}")

if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1].startswith("-"):
        raise SystemExit("usage: package.py output.tar.gz")
    package(Path(sys.argv[1]))
