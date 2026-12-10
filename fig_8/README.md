Please execute

```
./run_benchmark.sh
python3 ../scripts/generate-stacked-bar-chart.py figs/samples.txt figs/callers.txt figs/ --separate-legend

mkdir sens-by-SN/
../SurVeyor-0.9/bin/compare ../benchmark-data/hgsvc3/HG00096.INSDEL.vcf.gz ../callsets/hgsvc3/cutesv/HG00096.vcf.gz -T ../ref/simpleRepeat.hg38.bed -R ../ref/GRCh38_full_analysis_set_plus_decoy_hla.fa --ignore-seq | grep -v NONE | cut -d" " -f1 | sort | uniq > sens-by-SN/cutesv-compare.txt
../SurVeyor-0.9/bin/compare ../benchmark-data/hgsvc3/HG00096.INSDEL.vcf.gz ../callsets/hgsvc3-clustered-regt/surveyor/HG00096.vcf.gz -T ../ref/simpleRepeat.hg38.bed -R ../ref/GRCh38_full_analysis_set_plus_decoy_hla.fa --ignore-seq | grep -v NONE | cut -d" " -f1 | sort | uniq > sens-by-SN/surveyor-compare.txt
../SurVeyor-0.9/bin/compare ../benchmark-data/hgsvc3/HG00096.INSDEL.vcf.gz ../callsets/hgsvc3/sniffles/HG00096.vcf.gz -T ../ref/simpleRepeat.hg38.bed -R ../ref/GRCh38_full_analysis_set_plus_decoy_hla.fa --ignore-seq | grep -v NONE | cut -d" " -f1 | sort | uniq > sens-by-SN/sniffles-compare.txt
python3 recall-by-sample-number.py ../fig_7/variants_GRCh38_sv_insdel_alt_HGSVC2024v1.0.vcf.gz HG00096 sens-by-SN/cutesv-compare.txt sens-by-SN/sniffles-compare.txt sens-by-SN/surveyor-compare.txt --dup-ids ../benchmark-data/hgsvc3/DUP.ids --outdir sens-by-SN/
```

figs/ will contain Fig. 8a
sens-by-SN/plots/standard_{DEL,DUP,INS}.png will contain Fig. 8b

Supplementary Figs. S12 (HG00096 by variant length), S13 (benchmark insertions >= 1,000 bp) and S14 (sensitivity by cohort size):

```
./run_supplementary.sh
python3 ../scripts/generate-stacked-bar-chart.py figs/main-by-len/samples.txt figs/main-by-len/callers.txt figs/main-by-len/ --separate-legend
python3 ../scripts/generate-stacked-bar-chart.py figs/main-1kbpINS/samples.txt figs/main-1kbpINS/callers.txt figs/main-1kbpINS/ --separate-legend
python3 plot-n-cohort-samples.py surveyor-by-cohort-size/ -o sens-by-cohort-size.pdf
```

`../benchmark-data/hgsvc3/<sample>.INSDEL.1kbpINS.vcf.gz` are the benchmark insertions of at least 1,000 bp that are not
duplications (not in `DUP.ids`). `../callsets/hgsvc3-clustered-regt/surveyor-bySN/<N>.vcf.gz` is HG00096 genotyped with a
catalogue built from N samples. In S13, "SurVeyor-denovo" is `../callsets/hgsvc3/surveyor` and "SurVeyor-cohort" is
`../callsets/hgsvc3-clustered-regt/surveyor`.
