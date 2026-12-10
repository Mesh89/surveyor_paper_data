HG002, three Illumina libraries (GIAB 30x, PCR-free, PCR+), benchmarked against the GIAB T2T-Q100 v1.1 SV benchmark
(SVs >= 50 bp, allele count >= 1, confident regions). Stratification BEDs are from the GIAB GRCh38 genome stratifications.

Please execute

```
./run_benchmark.sh
python3 ../scripts/generate-bar-charts.py figs/main/samples.txt figs/callers.txt figs/main/
for s in giab30 pcr-free pcr-plus ; do
    python3 ../scripts/generate-bar-charts.py figs/$s-stratified/samples.txt figs/callers.txt figs/$s-stratified/ --oblique
    python3 ../scripts/generate-bar-charts.py figs/$s-by-len/samples.txt figs/callers.txt figs/$s-by-len/
done
```

Fig. 2c is the three F1 panels in figs/main/ (`fig.{del,dup,ins}_f1.pdf`); figs/main/ also has the sensitivity and precision panels of the supplementary HG002 figure. The stratified and by-length supplementary figures (sensitivity panels) are in the other folders of figs/. The last length bin, labelled "10001+", is 10,001-100,000 bp.
