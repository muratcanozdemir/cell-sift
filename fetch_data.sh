#!/usr/bin/env bash
# Download the third-party data at the exact versions used. Not stored in this repository.
# Lu et al. 2025 data and code: GPL-3.0. DebarcodeR (jurkatFCB): MIT.
set -euo pipefail
cd "$(dirname "$0")"

# StoichRNA flow cytometry files (CC BY 4.0), for `cell-sift stoich`. 1.1 GB, so only on request.
if [ "${1:-}" = stoich ]; then
    zip=data/stoichrna/Figure_6_logic_gates.zip
    mkdir -p data/stoichrna
    [ -s "$zip" ] || curl -fL --retry 3 -o "$zip" \
        https://zenodo.org/api/records/24961656/files/Figure_6_logic_gates.zip/content
    echo "868d51675bd6ed3006940d05a8f4288076c8a49768d7f25a302b117af55c83b7  $zip" | sha256sum -c
    exit
fi

# Lu et al. supplement (CC BY-NC 4.0), for `cell-sift refswap`. Only on request.
if [ "${1:-}" = supplement ]; then
    xlsx=data/lu_supplement/si_002.xlsx
    mkdir -p data/lu_supplement
    [ -s "$xlsx" ] || curl -fL --retry 3 -o "$xlsx" https://ndownloader.figshare.com/files/54243391
    echo "abecfdf4dd61b0b663c299517aafc693f107bde1d06303a4ed39b95285a6754a  $xlsx" | sha256sum -c
    exit
fi

lu=data/lu_repo
if [ ! -d "$lu" ]; then
    git clone https://github.com/birtwistlelab/MuSIC-Fluorescent-Protein-Barcodes--Spectral_Unmixing "$lu"
fi
git -C "$lu" checkout -q 06f68762250d1e6d481be8eb502a96952465d8d0

mkdir -p data/debarcoder
curl -fL --retry 3 -o data/debarcoder/jurkatFCB.rda \
    https://raw.githubusercontent.com/bjreisman/DebarcodeR/37795366e89a1a26a691aedee2c2652d22afd71b/data/jurkatFCB.rda

# Protein spectra from FPbase, for `cell-sift transfer`. A live database, so not pinned to a version;
# the values used are written to results/transfer/proteins.csv. Only that one analysis needs it.
mkdir -p data/fpbase
if [ ! -s data/fpbase/proteins.json ]; then
    query='{"query":"{ proteins { name defaultState { exMax emMax extCoeff qy spectra { subtype data } } } }"}'
    if curl -fL --retry 3 -m 120 -o data/fpbase/proteins.part -H 'Content-Type: application/json' \
        -d "$query" https://www.fpbase.org/graphql/; then
        mv data/fpbase/proteins.part data/fpbase/proteins.json
    else
        echo "warning: FPbase spectra not downloaded; 'cell-sift transfer' will not run" >&2
    fi
fi
