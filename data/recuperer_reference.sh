#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
f=Gmax_275_v2.0.fa
url="https://github.com/JPhilippeBeaulieu/BVG-Devoir2/releases/download/reference-v1/$f"
empreinte=8637435d46409d46d0ae4920738f85f478c574c21fdb77d4e131abccf9360fbf
verifier() {
    python3 - "$1" "$empreinte" <<'PY'
import hashlib, sys
h = hashlib.sha256()
with open(sys.argv[1], 'rb') as f:
    for bloc in iter(lambda: f.read(1048576), b''):
        h.update(bloc)
if h.hexdigest() != sys.argv[2]:
    sys.exit("Empreinte SHA-256 incorrecte. Vérifier le fichier avant de poursuivre.")
PY
}
pointeur_lfs() {
    [[ -f "$f" && $(wc -c < "$f") -lt 256 ]] &&
    grep -Fxq 'version https://git-lfs.github.com/spec/v1' "$f" &&
    grep -Fxq "oid sha256:$empreinte" "$f" &&
    grep -Fxq 'size 994811891' "$f"
}
if [[ ! -e "$f" ]] || pointeur_lfs; then
    tmp=$(mktemp "./$f.XXXXXX")
    trap 'rm -f "$tmp"' EXIT
    curl --fail --location --retry 3 --output "$tmp" "$url"
    verifier "$tmp"
    if pointeur_lfs; then
        mv "$tmp" "$f"
    else
        mv -n "$tmp" "$f"
    fi
fi
verifier "$f"
echo "FASTA vérifié : $f"
