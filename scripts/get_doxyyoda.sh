#!/usr/bin/env bash
# Fetch the doxyYoda HTML theme into docs/doxyYoda/.
set -euo pipefail
ver=0.2.2
digest=edbd5f13cd2a611cccd5a8e020df3298b084056f48cb8b5ae07c461ecc97ae3a
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
root=$(cd -- "$script_dir/.." && pwd)
dest="$root/docs/doxyYoda"
if [ -s "$dest/html/header.html" ] && [ -s "$dest/html/footer.html" ] &&
   [ -s "$dest/css/doxyYoda.min.css" ] && [ -s "$dest/xml/doxyYoda.xml" ] &&
   [ -f "$dest/version.txt" ] && [ "$(cat "$dest/version.txt")" = "$ver" ]; then
  echo "doxyYoda ${ver} already present"
  exit 0
fi
tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT
url="https://github.com/HaoZeke/doxyYoda/releases/download/v${ver}/doxyYoda_${ver}.tar.gz"
if [ -n "${GITHUB_RUN_ID:-}" ]; then
  url+="?run=${GITHUB_RUN_ID}-${GITHUB_RUN_ATTEMPT:-1}"
fi
curl -fSL --retry 3 --retry-all-errors "$url" -o "$tmp"
printf '%s  %s\n' "$digest" "$tmp" | sha256sum -c -
mkdir -p "$root/docs"
tar -xf "$tmp" -C "$root/docs"
echo "extracted doxyYoda ${ver} -> docs/doxyYoda"
