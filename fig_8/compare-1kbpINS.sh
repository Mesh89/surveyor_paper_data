# Benchmark one sample against benchmark insertions >= 1,000 bp (Supplementary Fig. S13).
# Usage: compare-1kbpINS.sh SAMPLE CALLER CALLDIR OUTDIR [--ignore-seq]
SAMPLE=$1
CALLER=$2
CALLDIR=$3
OUTDIR=$4
EXTRA=$5

mkdir -p $OUTDIR
../SurVeyor-0.9/bin/compare ../benchmark-data/hgsvc3/$SAMPLE.INSDEL.1kbpINS.vcf.gz $CALLDIR/$CALLER/$SAMPLE.vcf.gz -T ../ref/simpleRepeat.hg38.bed -R ../ref/GRCh38_full_analysis_set_plus_decoy_hla.fa --report --bdup-ids ../benchmark-data/hgsvc3/DUP.ids --force-ids $EXTRA > $OUTDIR/$SAMPLE.txt
