Use of the inversions validation process

```
./validate_sr_inversions.sh $VCF $LR_FQ $OUTDIR $OUT_PREFIX $THREADS
```

Necessary tools:
- bcftools
- samtools
- minimap2
- python3

Python 3 packages:
- pysam
- ssw
- pyfaidx

## Inputs and results used in the paper (Fig. 5, Supplementary Figs. S9-S11)

`data/<sample>/` holds, for the six HGSVC3 samples:

- `SR/<caller>-validate/` (Delly, Smoove, SurVeyor): `<caller>.vcf.gz` is the exact callset that was validated in the paper, and `<caller>.validated-{simple-inv,with-indel,fps}.vcf.gz` is the output of `validate_sr_inversions.sh` (true positives, ambiguous, false positives).
- `SR/clustered.vcf.gz`, `SR/clustered-validate/`, `SR/tp-clustered/clustered.vcf.gz`: the short-read callsets merged, and the merged true positives.
- `cuteSV.vcf.gz`, `sniffles.vcf.gz`, `npInv.vcf.gz`: long-read inversion calls; `clustered*.vcf.gz`: these merged and validated with the same procedure.

The HGSVC3 inversion benchmark used by S9 is `../benchmark-data/hgsvc3/<sample>.INV.vcf.gz`.

To recompute the figures without rerunning the validation (Python >= 3.7, pysam, matplotlib, numpy, matplotlib-venn, bcftools and bedtools on the PATH):

```
cd data
python3 plot_performance.py     # Fig. 5a-c (tp_counts.png, precision.png, ambiguous_explanation.png), S11 (total_calls.png, ambiguous_counts.png)
python3 plot_venn_sr_lr.py      # Fig. 5d (per_sample_lr_vs_sr.png), S9 (lr_callers_mean_{sensitivity,precision}.png)
python3 draw-venn.py HG00096/ HG00512/ HG00513/ HG00864/ HG01505/ NA19650/ -o venn_lr-sum.png --sum   # S10a
python3 draw-venn.py HG00096/ HG00512/ HG00513/ HG00864/ HG01505/ NA19650/ -o venn_lr.png             # S10b
```
