SAMPLE=$1
CALLER=$2
MIN=$3
MAX=$4

B_FILE=$CALLER/$SAMPLE.$MIN-$MAX.benchmark.vcf.gz
C_FILE=$CALLER/$SAMPLE.$MIN-$MAX.callset.vcf.gz

bcftools view -i "(strlen(ALT)-1>=$MIN && strlen(ALT)-1<=$MAX) || (strlen(REF)-1>=$MIN && strlen(REF)-1<=$MAX)" ../benchmark-data/hg002/HG002.T2TQ100-V1.1.SV.confident.vcf.gz -Oz -o $B_FILE
bcftools view -T ../benchmark-data/hg002/HG002.T2TQ100-V1.1.benchmark.bed ../callsets/hg002/$CALLER/$SAMPLE.vcf.gz -Oz -o $C_FILE
../SurVeyor-0.9/bin/compare $B_FILE $C_FILE -T ../ref/simpleRepeat.hg38.bed -R ../ref/GRCh38_full_analysis_set_plus_decoy_hla.fa --bdup-ids ../benchmark-data/hg002/DUP.ids --report > $CALLER/$SAMPLE.$MIN-$MAX.txt

rm $B_FILE $C_FILE
