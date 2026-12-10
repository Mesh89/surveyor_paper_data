#!/usr/bin/env python3
import os
import subprocess
import matplotlib.pyplot as plt
import numpy as np

# Path to your bcftools binary (adjust if needed)
BCFTOOLS = "bcftools"

# Define callers, suffixes and samples
callers   = ["delly", "smoove", "surveyor"]
suffixes  = ["validate", "validate", "validate"]
colors = ["#ff7f0e", "#7f7f7f", "#2ca02c"]
samples   = ["HG00096", "HG00512", "HG00513", "HG00864", "HG01505", "NA19650"]
cnv_dir   = "../../benchmark-data/hgsvc3"

# Prepare containers for metrics
tp_counts      = {c: [] for c in callers}
precisions     = {c: [] for c in callers}
unknown_counts = {c: [] for c in callers}
total_counts   = {c: [] for c in callers}
decomposed     = {c: {"Ns": [], "Nu": [], "Ni": [], "Nnone": []} for c in callers}

def capitalize(s):
    return s[0].upper() + s[1:]

for caller, suffix in zip(callers, suffixes):
    for sample in samples:
        base        = f"{sample}/SR/{caller}-{suffix}"
        tp_vcf      = f"{base}/{caller}.validated-simple-inv.vcf.gz"
        fp_vcf      = f"{base}/{caller}.validated-fps.vcf.gz"
        unk_vcf     = f"{base}/{caller}.validated-with-indel.vcf.gz"
        ref_simple  = f"{sample}/SR/surveyor-validate/surveyor.validated-simple-inv.vcf.gz"
        ref_unknown = f"{sample}/SR/surveyor-validate/surveyor.validated-with-indel.vcf.gz"
        cnv_vcf     = os.path.join(cnv_dir, f"{sample}.INSDEL.vcf.gz")

        # TP, FP, Unknown counts
        tp = len(subprocess.check_output(f"{BCFTOOLS} view -H {tp_vcf}", shell=True).splitlines())
        fp = len(subprocess.check_output(f"{BCFTOOLS} view -H {fp_vcf}", shell=True).splitlines())
        unk = len(subprocess.check_output(f"{BCFTOOLS} view -H {unk_vcf}", shell=True).splitlines())

        precision = tp / (tp+fp) if tp+fp > 0 else 0.0
        tp_counts[caller].append(tp)
        precisions[caller].append(precision)
        unknown_counts[caller].append(unk)
        total_counts[caller].append(tp + fp + unk)

        # Decomposition
        if unk == 0:
            decomposed[caller]["Ns"].append(0)
            decomposed[caller]["Nu"].append(0)
            decomposed[caller]["Ni"].append(0)
            decomposed[caller]["Nnone"].append(0)
            continue

        # Write BED files
        for bed_file, vcf in [("target.bed", unk_vcf),
                              ("simple.bed", ref_simple),
                              ("unknown.bed", ref_unknown)]:
            bed = subprocess.check_output(
                f"{BCFTOOLS} query -f '%CHROM\\t%POS\\t%END\\n' {vcf}",
                shell=True, text=True)
            with open(bed_file, "w") as f:
                f.write(bed)

        Ns = int(subprocess.check_output("bedtools intersect -a target.bed -b simple.bed -u | wc -l", shell=True))
        Nu = int(subprocess.check_output("bedtools intersect -a target.bed -b unknown.bed -u | wc -l", shell=True))
        subprocess.run("bedtools intersect -a target.bed -b simple.bed unknown.bed -v > unmatched.bed",
                       shell=True, check=True)

        # Insertions within ±100bp
        ins_bed = subprocess.check_output(
            f"""{BCFTOOLS} view -i 'SVTYPE="INS"' {cnv_vcf} | \
{BCFTOOLS} query -f '%CHROM\\t%POS\\t%END\\n' | \
awk '{{s=($2-100<0?0:$2-100); e=$3+100; print $1 "\\t" s "\\t" e}}'""",
            shell=True, text=True)
        with open("insertions.bed", "w") as f:
            f.write(ins_bed)

        Ni = int(subprocess.check_output("bedtools intersect -a unmatched.bed -b insertions.bed -u | wc -l", shell=True))
        Nnone = unk - Ns - Nu - Ni

        decomposed[caller]["Ns"].append(Ns)
        decomposed[caller]["Nu"].append(Nu)
        decomposed[caller]["Ni"].append(Ni)
        decomposed[caller]["Nnone"].append(Nnone)

# Cleanup temporary files
for f in ["target.bed", "simple.bed", "unknown.bed", "unmatched.bed", "insertions.bed"]:
    if os.path.exists(f):
        os.remove(f)

# Common x-axis
x     = np.arange(len(samples))
width = 0.25

# 1) True Positive Counts chart
fig, ax = plt.subplots(figsize=(10, 6))
for i, caller in enumerate(callers):
    ax.bar(x + i*width, tp_counts[caller], width, label=capitalize(caller), color=colors[i])
ax.set_xticks(x + width*(len(callers)-1)/2)
ax.set_xticklabels(samples)
ax.set_xlabel("Sample")
ax.set_ylabel("True Positive Count")
# ax.set_title("TP inversions per caller")
ax.legend()
plt.tight_layout()
fig.savefig("tp_counts.png")
plt.close(fig)

# 2) Precision chart
fig, ax = plt.subplots(figsize=(10, 6))
for i, caller in enumerate(callers):
    ax.bar(x + i*width, precisions[caller], width, label=capitalize(caller), color=colors[i])
ax.set_xticks(x + width*(len(callers)-1)/2)
ax.set_xticklabels(samples)
ax.set_xlabel("Sample")
ax.set_ylabel("Precision")
# ax.set_title("Precision per caller")
# ax.legend()
plt.tight_layout()
fig.savefig("precision.png")
plt.close(fig)

# 3) Unknown Counts chart
fig, ax = plt.subplots(figsize=(10, 6))
for i, caller in enumerate(callers):
    ax.bar(x + i*width, unknown_counts[caller], width, label=capitalize(caller), color=colors[i])
ax.set_xticks(x + width*(len(callers)-1)/2)
ax.set_xticklabels(samples)
ax.set_xlabel("Sample")
ax.set_ylabel("Number of ambiguous inversions")
ax.set_title("Ambiguous count per caller")
# ax.legend()
plt.tight_layout()
fig.savefig("ambiguous_counts.png")
plt.close(fig)

# 4) Total Calls chart
fig, ax = plt.subplots(figsize=(10, 6))
for i, caller in enumerate(callers):
    ax.bar(x + i*width, total_counts[caller], width, label=capitalize(caller), color=colors[i])
ax.set_xticks(x + width*(len(callers)-1)/2)
ax.set_xticklabels(samples)
ax.set_xlabel("Sample")
ax.set_ylabel("Number of called inversions")
ax.set_title("Number of inversions per caller")
ax.legend()
plt.tight_layout()
fig.savefig("total_calls.png")
plt.close(fig)

# 5) Stacked Decomposition Chart
width = 0.8
fig, ax = plt.subplots(figsize=(10, 6))
caller = "delly"
Ns    = np.array(decomposed[caller]["Ns"])
Nu    = np.array(decomposed[caller]["Nu"])
Ni    = np.array(decomposed[caller]["Ni"])
Nnone = np.array(decomposed[caller]["Nnone"])
ax.bar(x, Ns, width, label=f"Overlap a SurVeyor TP")
ax.bar(x, Nu, width, bottom=Ns, label=f"Overlap a SurVeyor uncertain")
ax.bar(x, Ni, width, bottom=Ns+Nu, label=f"Inversion with insertion")
ax.bar(x, Nnone, width, bottom=Ns+Nu+Ni, label=f"Unexplained")
ax.set_xticks(x)
ax.set_xticklabels(samples)
ax.set_xlabel("Sample")
ax.set_ylabel("SV Count")
ax.set_title("Reasons for ambiguous inversions")
ax.legend(bbox_to_anchor=(0.02, 0.98), loc='upper left', frameon=True, framealpha=0.8)
plt.tight_layout()
fig.savefig("ambiguous_explanation.png")
plt.close(fig)

total_avg = np.mean(Ns) + np.mean(Nu) + np.mean(Ni) + np.mean(Nnone)
print(round(np.mean(Ns)/total_avg, 2)*100, "% Overlap with SurVeyor TP")
print(round(np.mean(Nu)/total_avg, 2)*100, "% Overlap with SurVeyor uncertain")
print(round(np.mean(Ni)/total_avg, 2)*100, "% Inversion with insertion")
print(round(np.mean(Nnone)/total_avg, 2)*100, "% Remaining")
print()

print("Saved charts: tp_counts.png, precision.png, ambiguous_counts.png, total_calls.png, sv_decomposition_stacked_bar.png")

for caller in callers:
    avg_tp = np.mean(tp_counts[caller])
    avg_prec = np.mean(precisions[caller])
    avg_calls = np.mean(total_counts[caller])
    print(f"{caller}: tp_count = {avg_tp:.3f}, precision = {avg_prec:.3f}, total_calls = {avg_calls:.3f}")
