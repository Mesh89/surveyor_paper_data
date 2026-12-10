#!/bin/bash
# Build the benchmarking tool (compare from SurVeyor 0.9) and fetch the reference genomes.
# The SurVeyor calls in callsets/ were made with SurVeyor 0.12.1; only the benchmarking tool comes from 0.9,
# because the figure scripts use compare options (--force-ids) that later versions removed.
# Requirements: wget, unzip, xz, gzip, md5sum, a C++11 compiler, cmake, make, and the HTSlib build
# dependencies (zlib, bzip2, liblzma, libcurl). Tested with GCC 10.2.
set -euo pipefail
cd "$(dirname "$0")"

if [ ! -x SurVeyor-0.9/bin/compare ]; then
    wget -q -O SurVeyor-0.9.tar.gz https://github.com/Mesh89/SurVeyor/archive/refs/tags/0.9.tar.gz
    tar xzf SurVeyor-0.9.tar.gz && rm SurVeyor-0.9.tar.gz
    (cd SurVeyor-0.9 && ./build_htslib.sh && cmake -DCMAKE_BUILD_TYPE=Release . && make compare)
fi

cd ref
# Downloads go to a temporary name and are renamed only when complete, so an interrupted run is redone.
fetch() {  # fetch URL OUTPUT
    wget -O "$2.part" "$1" && mv "$2.part" "$2"
}
[ -e GRCh38_full_analysis_set_plus_decoy_hla.fa ] || fetch https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa GRCh38_full_analysis_set_plus_decoy_hla.fa
[ -e TAIR10_chr_all.fa ] || unzip -o tair10.zip
[ -e GCF_002263795.2_ARS-UCD1.3_genomic.fna ] || { fetch https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/002/263/795/GCF_002263795.2_ARS-UCD1.3/GCF_002263795.2_ARS-UCD1.3_genomic.fna.gz ARS.fna.gz && gunzip -c ARS.fna.gz > ARS.fna.part && mv ARS.fna.part GCF_002263795.2_ARS-UCD1.3_genomic.fna && rm ARS.fna.gz; }
[ -e GCF_000001635.27_GRCm39_genomic.fna ] || { fetch https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/635/GCF_000001635.27_GRCm39/GCF_000001635.27_GRCm39_genomic.fna.gz GRCm39.fna.gz && gunzip -c GRCm39.fna.gz > GRCm39.fna.part && mv GRCm39.fna.part GCF_000001635.27_GRCm39_genomic.fna && rm GRCm39.fna.gz; }
[ -e IRGSP-1.0_genomic.fna ] || { unxz -c IRGSP-1.0_genomic.fna.xz > IRGSP.fna.part && mv IRGSP.fna.part IRGSP-1.0_genomic.fna; }

# Verify every reference (also on reruns). If a check fails, delete that file and run setup.sh again.
md5sum -c <<'EOF'
64b32de2fc934679c16e83a2bc072064  GRCh38_full_analysis_set_plus_decoy_hla.fa
fc72584ded612adf0e20d199b8507653  TAIR10_chr_all.fa
aa05e55bc03c268dfb0e0e1bd4336e6a  GCF_002263795.2_ARS-UCD1.3_genomic.fna
dfb4be77c2031b87848c0de819763b90  GCF_000001635.27_GRCm39_genomic.fna
90b8919fd938ce2eb40a83da674d8b3f  IRGSP-1.0_genomic.fna
EOF
