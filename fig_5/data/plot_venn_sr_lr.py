#!/usr/bin/env python3

import subprocess
import matplotlib.pyplot as plt
import numpy as np
import os
import matplotlib.patches as mpatches

# List of sample IDs and LR callers
samples = ["HG00096", "HG00512", "HG00513", "HG00864", "HG01505", "NA19650"]
callers = ["cuteSV", "sniffles", "npInv"]

# Directories for storing intermediate BEDs
tmp_dir1 = 'tmp_bed_files/per_sample_lr_vs_sr'
os.makedirs(tmp_dir1, exist_ok=True)
tmp_dir2 = 'tmp_bed_files/benchmark_metrics'
os.makedirs(tmp_dir2, exist_ok=True)

# Helper to convert VCF with END to BED
def vcf_to_bed(vcf_path, bed_path):
    cmd = f"bcftools query -f '%CHROM\t%POS\t%END\n' {vcf_path} > {bed_path}"
    subprocess.run(cmd, shell=True, check=True)

# Helper to convert Benchmark VCF lacking END into BED
# by computing END = POS + abs(SVLEN)
def bench_vcf_to_bed(vcf_path, bed_path):
    cmd = (
        f"bcftools query -f '%CHROM\t%POS\t%INFO/SVLEN\n' {vcf_path} | "
        "awk '{len = ($3 < 0) ? -$3 : $3; print $1\"\t\"$2\"\t\"($2+len)}' > " + bed_path
    )
    subprocess.run(cmd, shell=True, check=True)

# Count lines helper
def count_lines(path):
    return int(subprocess.check_output(f"wc -l < {path}", shell=True).decode().strip())

# ----------------------------------------
# Part 1: Per-sample overlap (LR vs SR)
# ----------------------------------------
only_lr_vs_sr = []
only_sr_vs_lr = []
both_lr_sr = []

for sample in samples:
    sample_dir = os.path.join(tmp_dir1, sample)
    os.makedirs(sample_dir, exist_ok=True)

    lr_bed = os.path.join(sample_dir, 'lr.bed')
    sr_bed = os.path.join(sample_dir, 'sr.bed')
    both_bed = os.path.join(sample_dir, 'both.bed')
    only_lr = os.path.join(sample_dir, 'only_lr.bed')
    only_sr = os.path.join(sample_dir, 'only_sr.bed')

    # Create BEDs
    vcf_to_bed(f"{sample}/clustered.validated-simple-inv.vcf.gz", lr_bed)
    vcf_to_bed(f"{sample}/SR/tp-clustered/clustered.vcf.gz", sr_bed)

    # Intersect
    subprocess.run(f"bedtools intersect -a {lr_bed} -b {sr_bed} -u > {both_bed}", shell=True, check=True)
    subprocess.run(f"bedtools intersect -a {lr_bed} -b {sr_bed} -v > {only_lr}", shell=True, check=True)
    subprocess.run(f"bedtools intersect -a {sr_bed} -b {lr_bed} -v > {only_sr}", shell=True, check=True)

    # Record
    both_lr_sr.append(count_lines(both_bed))
    only_lr_vs_sr.append(count_lines(only_lr))
    only_sr_vs_lr.append(count_lines(only_sr))

# Plot per-sample LR vs SR
fig, ax = plt.subplots(figsize=(10, 4 + len(samples)*0.4))
for idx, sample in enumerate(reversed(samples)):
    lr_c = only_lr_vs_sr[::-1][idx]
    sr_c = only_sr_vs_lr[::-1][idx]
    both_c = both_lr_sr[::-1][idx]
    tot = lr_c + sr_c + both_c
    fracs = [lr_c/tot, both_c/tot, sr_c/tot]
    left = 0
    colors = ['orange','purple','skyblue']
    counts = [lr_c, both_c, sr_c]
    for frac, c, cnt in zip(fracs, colors, counts):
        ax.barh(idx, frac, left=left, color=c, edgecolor='black', height=0.6)
        if cnt:
            ax.text(left+frac/2, idx, str(cnt), ha='center', va='center', color='white' if c=='purple' else 'black')
        left += frac
ax.set_yticks(range(len(samples)))
ax.set_yticklabels(list(reversed(samples)))
ax.set_xlabel('Proportion')
ax.set_title('Per-sample Overlap: Long-read vs Short-read')
# Legend with explicit handles
ax.legend(handles=[
    mpatches.Patch(color='orange', label='Only LR'),
    mpatches.Patch(color='purple', label='Both'),
    mpatches.Patch(color='skyblue', label='Only SR')
], loc='lower right')
plt.tight_layout()
plt.savefig('per_sample_lr_vs_sr.png')
plt.show()

# ----------------------------------------
# Part 2: Per-sample sensitivity & precision vs Benchmark
# ----------------------------------------
# Storage for metrics
sens = {caller: [] for caller in callers}
prec = {caller: [] for caller in callers}

# Compute per-sample metrics
for caller in callers:
    for sample in samples:
        sample_dir = os.path.join(tmp_dir2, caller, sample)
        os.makedirs(sample_dir, exist_ok=True)

        lr_bed = os.path.join(sample_dir, 'lr.bed')
        bench_bed = os.path.join(sample_dir, 'bench.bed')
        tp_sens_bed = os.path.join(sample_dir, 'tp_sens.bed')
        fn_bed = os.path.join(sample_dir, 'fn.bed')
        tp_prec_bed = os.path.join(sample_dir, 'tp_prec.bed')
        fp_bed = os.path.join(sample_dir, 'fp.bed')

        # Create BEDs
        vcf_to_bed(f"{sample}/{caller}.vcf.gz", lr_bed)
        bench_vcf_to_bed(f"../../benchmark-data/hgsvc3/{sample}.INV.vcf.gz", bench_bed)

        # TP for sensitivity = benchmark ∩ lr
        subprocess.run(f"bedtools intersect -a {bench_bed} -b {lr_bed} -f 0.8 -r -u > {tp_sens_bed}", shell=True, check=True)
        # FN = benchmark - lr
        subprocess.run(f"bedtools intersect -a {bench_bed} -b {lr_bed} -f 0.8 -r -v > {fn_bed}", shell=True, check=True)
        # TP for precision = lr ∩ benchmark
        subprocess.run(f"bedtools intersect -a {lr_bed} -b {bench_bed} -f 0.8 -r -u > {tp_prec_bed}", shell=True, check=True)
        # FP = lr - benchmark
        subprocess.run(f"bedtools intersect -a {lr_bed} -b {bench_bed} -f 0.8 -r -v > {fp_bed}", shell=True, check=True)

        tp1 = count_lines(tp_sens_bed)
        fn = count_lines(fn_bed)
        tp2 = count_lines(tp_prec_bed)
        fp = count_lines(fp_bed)

        sens[caller].append(tp1/(tp1+fn) if tp1+fn>0 else 0)
        prec[caller].append(tp2/(tp2+fp) if tp2+fp>0 else 0)

# Compute mean metrics per caller
mean_sens = [np.mean(sens[c]) for c in callers]
mean_prec = [np.mean(prec[c]) for c in callers]

# Plot sensitivity
fig, ax = plt.subplots()
ax.bar(callers, mean_sens, color='purple', edgecolor='black')
ax.set_ylim(0,1)
ax.set_ylabel('Sensitivity')
ax.set_title('Mean Sensitivity per Caller')
for idx, val in enumerate(mean_sens): ax.text(idx, val/2, f"{val:.2f}", ha='center', va='center', color='white')
plt.tight_layout()
plt.savefig('lr_callers_mean_sensitivity.png')
plt.show()

# Plot precision
fig, ax = plt.subplots()
ax.bar(callers, mean_prec, color='orange', edgecolor='black')
ax.set_ylim(0,1)
ax.set_ylabel('Precision')
ax.set_title('Mean Precision per Caller')
for idx, val in enumerate(mean_prec): ax.text(idx, val/2, f"{val:.2f}", ha='center', va='center', color='white')
plt.tight_layout()
plt.savefig('lr_callers_mean_precision.png')
plt.show()
