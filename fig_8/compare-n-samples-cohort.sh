# HG00096 genotyped with SurVeyor cohort mode using a catalogue built from N samples (Supplementary Fig. S14).
# Usage: compare-n-samples-cohort.sh N
N=$1

mkdir -p surveyor-by-cohort-size
../SurVeyor-0.9/bin/compare ../benchmark-data/hgsvc3/HG00096.INSDEL.vcf.gz ../callsets/hgsvc3-clustered-regt/surveyor-bySN/$N.vcf.gz -T ../ref/simpleRepeat.hg38.bed -R ../ref/GRCh38_full_analysis_set_plus_decoy_hla.fa --report --bdup-ids ../benchmark-data/hgsvc3/DUP.ids --force-ids > surveyor-by-cohort-size/$N.txt
