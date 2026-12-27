#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$root/artifacts" "$tmp/extracted"
archive="$root/artifacts/finite-filtration-source.tar.gz"
python3 "$root/study/finite-filtration/package.py" "$archive"
python3 "$root/study/finite-filtration/package.py" "$tmp/repeat.tar.gz"
cmp "$archive" "$tmp/repeat.tar.gz"
python3 - "$root" "$archive" <<'PY'
import hashlib, json, subprocess, sys, tarfile
root, archive = sys.argv[1:]
expected = {}
# Check the separate allowlist against the actual tracked study subtree and
# canonical module, not solely the archive's description of itself.
rows = subprocess.check_output(["git", "-C", root, "ls-files", "-s", "-z", "--",
    "LICENSE", "crates/crosscap-topology/src/finite_filtration.rs", "study/finite-filtration"])
for entry in rows.split(b"\0"):
    if not entry:
        continue
    meta, name = entry.decode().split("\t", 1)
    mode, blob, stage = meta.split()
    assert mode == "100644" and stage == "0"
    expected[name] = blob
with tarfile.open(archive, "r:gz") as tar:
    manifest_path = "study/finite-filtration/source-manifest.json"
    receipt = json.load(tar.extractfile(manifest_path))
    assert receipt["format"] == 1 and len(receipt["files"]) == 9
    assert sorted(row["path"] for row in receipt["files"]) == sorted(expected)
    assert sorted(tar.getnames()) == sorted(list(expected) + [manifest_path])
    for row in receipt["files"]:
        name = row["path"]
        member = tar.getmember(name)
        assert member.isfile() and member.mode == int(row["mode"], 8) == 0o644
        assert member.mtime == member.uid == member.gid == 0
        data = tar.extractfile(member).read()
        assert len(data) == row["bytes"] and hashlib.sha256(data).hexdigest() == row["sha256"]
        assert hashlib.sha1(("blob " + str(len(data)) + "\0").encode() + data).hexdigest() == expected[name]
print("verified exact nine-file abstract filtration source archive")
PY
bash "$root/study/finite-filtration/verify.sh"
tar -xzf "$archive" -C "$tmp/extracted"
(
    cd "$tmp/extracted"
    bash study/finite-filtration/verify.sh
    python3 study/finite-filtration/package.py "$tmp/repacked.tar.gz"
)
cmp "$archive" "$tmp/repacked.tar.gz"
echo "verified source and relocated native study and byte-identical repack"
