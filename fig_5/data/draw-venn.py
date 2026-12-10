#!/usr/bin/env python3
import os
import glob
import math
import argparse
import matplotlib.pyplot as plt
from matplotlib_venn import venn3, venn3_circles
import pysam

def parse_vcf_by_sample(file_path):
    """
    Parse a VCF file using pysam and return:
      - sample_variants: dict mapping each sample to a set of (chrom, pos, ref, alt)
      - samples: list of sample names from the VCF header
    """
    vcf_in = pysam.VariantFile(file_path)
    samples = list(vcf_in.header.samples)
    sample_variants = {sample: set() for sample in samples}
    
    for record in vcf_in.fetch():
        for sample in samples:
            gt = record.samples[sample].get("GT")
            if gt is None:
                continue
            # For each allele in the genotype, if it's > 0, that's a variant
            for allele in gt:
                if allele is not None and allele > 0:
                    # allele indices are 1-based for record.alts
                    variant_key = record.id
                    sample_variants[sample].add(variant_key)
    
    return sample_variants, samples

def compute_venn_counts(sample_variants):
    """
    Given a dictionary mapping sample -> set(variants), compute the counts for the 7 regions
    of a 3-sample Venn diagram.
    Returns a dict mapping region code to integer count, where region codes are:
      '100','010','001','110','101','011','111'
    """
    samples = list(sample_variants.keys())
    if len(samples) != 3:
        raise ValueError("Expected exactly 3 samples in the VCF.")
    
    S1, S2, S3 = sample_variants[samples[0]], sample_variants[samples[1]], sample_variants[samples[2]]
    return {
        '100': len(S1 - S2 - S3),
        '010': len(S2 - S1 - S3),
        '001': len(S3 - S1 - S2),
        '110': len((S1 & S2) - S3),
        '101': len((S1 & S3) - S2),
        '011': len((S2 & S3) - S1),
        '111': len(S1 & S2 & S3),
    }

def process_folder(folder):
    """
    In each folder, we expect three gzipped VCF files:
      - *.validated-simple-inv.vcf.gz (TPs)
      - *.validated-with-indel.vcf.gz (uncertain)
      - *.validated-fps.vcf.gz (FPs)
    
    This function parses each file by sample and computes the Venn region counts.
    Returns a tuple (combined, samples) where:
      - combined is a dict mapping region code -> (TP_count, uncertain_count, FP_count)
      - samples is the list of sample names from the TPs VCF.
    """
    tp_files = glob.glob(os.path.join(folder, "*.validated-simple-inv.vcf.gz"))
    uncertain_files = glob.glob(os.path.join(folder, "*.validated-with-indel.vcf.gz"))
    fp_files = glob.glob(os.path.join(folder, "*.validated-fps.vcf.gz"))

    if not (tp_files and uncertain_files and fp_files):
        print(f"Skipping {folder}: missing one or more required VCF files.")
        return None, None
    
    tp_file = tp_files[0]
    uncertain_file = uncertain_files[0]
    fp_file = fp_files[0]
    
    # Parse the VCFs; get sample names from the TPs file.
    tp_sample_variants, samples = parse_vcf_by_sample(tp_file)
    uncertain_sample_variants, _ = parse_vcf_by_sample(uncertain_file)
    fp_sample_variants, _ = parse_vcf_by_sample(fp_file)
    
    # Compute region counts for each file.
    tp_counts = compute_venn_counts(tp_sample_variants)
    uncertain_counts = compute_venn_counts(uncertain_sample_variants)
    fp_counts = compute_venn_counts(fp_sample_variants)
    
    # Combine counts for each region into a tuple: (TP_count, uncertain_count, FP_count)
    combined = {}
    for region in tp_counts.keys():
        combined[region] = (
            tp_counts[region],
            uncertain_counts[region],
            fp_counts[region]
        )
    
    return combined, samples

def main():
    parser = argparse.ArgumentParser(
        description="Generate a 3-sample Venn diagram from VCF files. "
                    "Each circle corresponds to one sample. Use --sum to display only the sum of (TP, Uncertain, FP) averages per region; "
                    "otherwise, each region shows three separate values. Circle areas use a log scale."
    )
    parser.add_argument("folders", nargs="+", help="Folders to process.")
    parser.add_argument("-o", "--output", default="venn_diagram.png",
                        help="Output file name for the resulting Venn diagram.")
    parser.add_argument("--sum", action="store_true",
                        help="If set, display only the sum of average counts per Venn region instead of separate TP, Uncertain, FP values.")
    args = parser.parse_args()
    
    all_results = []
    sample_names = None
    
    # Process each folder and accumulate results.
    for folder in args.folders:
        combined, samples = process_folder(folder)
        if combined is not None:
            all_results.append(combined)
            if sample_names is None:
                sample_names = samples
    
    if not all_results:
        print("No valid folders processed. Exiting.")
        return
    if sample_names is None or len(sample_names) != 3:
        print("Could not determine three sample names from the VCFs. Exiting.")
        return
    
    # Define the seven regions.
    regions = ['100', '010', '001', '110', '101', '011', '111']
    # Sum results: region -> [TP_sum, uncertain_sum, FP_sum]
    sum_results = {r: [0, 0, 0] for r in regions}
    n = len(all_results)
    
    for res in all_results:
        for r in regions:
            sum_results[r][0] += res[r][0]
            sum_results[r][1] += res[r][1]
            sum_results[r][2] += res[r][2]
    
    # Compute the average counts per region.
    avg_results = {}
    for r in regions:
        tp_avg = sum_results[r][0] / n
        un_avg = sum_results[r][1] / n
        fp_avg = sum_results[r][2] / n
        avg_results[r] = (tp_avg, un_avg, fp_avg)
    
    # Use a log scale for the Venn subset sizes (log1p to keep zero as zero).
    venn_subsets = {}
    for r in regions:
        total_avg = sum(avg_results[r])
        venn_subsets[r] = math.log1p(total_avg)
    
    # Create the Venn diagram.
    plt.figure(figsize=(8, 8))
    v = venn3(subsets=venn_subsets, set_labels=(sample_names[0], sample_names[1], sample_names[2]))
    venn3_circles(subsets=venn_subsets, linewidth=1.0, color="black")
    
    # Label each region.
    for region in regions:
        tp_avg, un_avg, fp_avg = avg_results[region]
        lbl = v.get_label_by_id(region)
        if lbl is not None:
            if args.sum:
                total = tp_avg + un_avg + fp_avg
                lbl.set_text(f"{total:.1f}")
            else:
                lbl.set_text(f"TP: {tp_avg:.1f}\nUncertain: {un_avg:.1f}\nFP: {fp_avg:.1f}")
    
    title = "Average Variant Overlaps per Sample (Log-scaled circles)"
    if args.sum:
        title += " -- Sum Only"
    plt.title(title)
    plt.savefig(args.output, bbox_inches="tight")
    print(f"Venn diagram saved to {args.output}")

if __name__ == "__main__":
    main()
