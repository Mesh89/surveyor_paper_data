# Benchmark one sample restricted to benchmark SVs of length MIN-MAX (Supplementary Fig. S12).
# Usage: compare-w-range.sh SAMPLE CALLER CALLDIR MIN MAX OUTDIR [--ignore-seq]
SAMPLE=$1
CALLER=$2
CALLDIR=$3
MIN=$4
MAX=$5
OUTDIR=$6
EXTRA=$7

mkdir -p $OUTDIR
B_FILE=$OUTDIR/$SAMPLE.$MIN-$MAX.benchmark.vcf.gz
bcftools view -i "(strlen(ALT)-1>=$MIN && strlen(ALT)-1<=$MAX) || (strlen(REF)-1>=$MIN && strlen(REF)-1<=$MAX)" ../benchmark-data/hgsvc3/$SAMPLE.INSDEL.vcf.gz -Oz -o $B_FILE
../SurVeyor-0.9/bin/compare $B_FILE $CALLDIR/$CALLER/$SAMPLE.vcf.gz -T ../ref/simpleRepeat.hg38.bed -R ../ref/GRCh38_full_analysis_set_plus_decoy_hla.fa --report --bdup-ids ../benchmark-data/hgsvc3/DUP.ids --force-ids $EXTRA > $OUTDIR/$SAMPLE.$MIN-$MAX.txt
rm $B_FILE
