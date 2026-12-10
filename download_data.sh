#!/bin/bash
# Download the data for this repository from Zenodo and unpack it into place.
# Usage: ./download_data.sh            download everything (about 6.4 GB)
#        ./download_data.sh FILE...    download only some archives, e.g. ref.tar benchmark-data.tar callsets-hg002.tar
set -euo pipefail
cd "$(dirname "$0")"

ZENODO_RECORD=25045718
BASE="https://zenodo.org/records/$ZENODO_RECORD/files"

if [ $# -gt 0 ]; then
    FILES=("$@")
else
    FILES=($(cut -d' ' -f3 md5sums.txt))
fi

for f in "${FILES[@]}"; do
    echo "== $f"
    wget -c -O "$f" "$BASE/$f?download=1"
    grep " $f\$" md5sums.txt | md5sum -c -
    tar xf "$f"
    rm "$f"
done
