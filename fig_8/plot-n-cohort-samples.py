#!/usr/bin/env python3
import os
import re
import argparse
import matplotlib.pyplot as plt


def main(folder, output_file):
    # Prepare data structures for file indices and sensitivity values
    indices = []
    del_vals = []
    dup_vals = []
    ins_vals = []

    # Compile regex patterns
    pattern_del = re.compile(r'DEL SENSITIVITY:.*?= ([0-9.]+)')
    pattern_dup = re.compile(r'DUP SENSITIVITY:.*?= ([0-9.]+)')
    pattern_ins = re.compile(r'INS SENSITIVITY:.*?= ([0-9.]+)')

    # Read files and extract values
    file_data = []
    for fname in os.listdir(folder):
        if fname.endswith('.txt'):
            try:
                idx = int(os.path.splitext(fname)[0])
            except ValueError:
                continue
            path = os.path.join(folder, fname)
            with open(path) as f:
                content = f.read()
            file_data.append((idx, content))

    if not file_data:
        print("No .txt files found in the specified folder.")
        return

    # Sort by file index
    file_data.sort(key=lambda x: x[0])
    for idx, content in file_data:
        indices.append(idx)
        m_del = pattern_del.search(content)
        m_dup = pattern_dup.search(content)
        m_ins = pattern_ins.search(content)
        del_vals.append(float(m_del.group(1)) if m_del else float('nan'))
        dup_vals.append(float(m_dup.group(1)) if m_dup else float('nan'))
        ins_vals.append(float(m_ins.group(1)) if m_ins else float('nan'))

    # Plotting
    plt.figure()
    plt.plot(indices, del_vals, marker='o', label='DEL Sensitivity')
    plt.plot(indices, dup_vals, marker='s', label='DUP Sensitivity')
    plt.plot(indices, ins_vals, marker='^', label='INS Sensitivity')
    plt.xlabel('Cohort size')
    plt.ylabel('Sensitivity')
    plt.title('Sensitivity by cohort size')
    plt.legend()
    plt.tight_layout()
    plt.savefig(output_file)
    print(f"Plot saved to {output_file}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Plot DEL, DUP, and INS sensitivities from folder of text files')
    parser.add_argument('folder', help='Path to the folder containing 1.txt, 2.txt, ...')
    parser.add_argument('-o', '--output', default='sensitivities.png', help='Output file for the plot')
    args = parser.parse_args()
    main(args.folder, args.output)
