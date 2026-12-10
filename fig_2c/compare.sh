SAMPLE=$1
CALLER=$2

B_FILE=../benchmark-data/hg002/HG002.T2TQ100-V1.1.SV.confident.vcf.gz
C_FILE=$CALLER/$SAMPLE.vcf.gz
bcftools view -T ../benchmark-data/hg002/HG002.T2TQ100-V1.1.benchmark.bed ../callsets/hg002/$CALLER/$SAMPLE.vcf.gz -Oz -o $C_FILE
../SurVeyor-0.9/bin/compare $B_FILE $C_FILE -T ../ref/simpleRepeat.hg38.bed -R ../ref/GRCh38_full_analysis_set_plus_decoy_hla.fa --bdup-ids ../benchmark-data/hg002/DUP.ids --report > $CALLER/$SAMPLE.txt
rm $C_FILE
