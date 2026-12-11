# surveyor_paper_data

Data and scripts to reproduce the benchmarks in the SurVeyor paper.

* All SurVeyor callsets in `callsets/` were produced with SurVeyor 0.12.1
  (https://github.com/Mesh89/SurVeyor/releases/tag/0.12.1).
* The benchmarking tool is `compare` from SurVeyor 0.9. The figure scripts use
  `compare --force-ids`, which later versions removed, so `compare` must be built from the 0.9 tag.

## Setup

The data (callsets, benchmarks, repeat annotations and a few large figure inputs, about 6.4 GB) are on Zenodo
(https://doi.org/10.5281/zenodo.25045718). `download_data.sh` downloads the archives, checks them against `md5sums.txt` and unpacks them
into the folders the scripts expect. To fetch only part of the data, name the archives, e.g.
`./download_data.sh ref.tar benchmark-data.tar callsets-hg002.tar`. The archive names are listed in `md5sums.txt`:
`ref.tar` and `benchmark-data.tar` are needed by every figure, `figure-data.tar` holds the inputs of `fig_5`,
`fig_6a` and `fig_7`, and `callsets-<dataset>.tar` holds one folder of `callsets/` (see the table below).

`setup.sh` then downloads SurVeyor 0.9, builds `compare` into `SurVeyor-0.9/bin/`, downloads/unpacks the
reference genomes into `ref/` and checks their md5 sums:
```
./download_data.sh
./setup.sh
```

Requirements: a C++11 compiler newer than GCC 4.8 (tested with GCC 10.2), cmake, make, autoconf, wget, unzip, xz,
md5sum; bcftools and tabix; Python 3.7+ with numpy, matplotlib and pysam (matplotlib-venn for Fig. S10); bedtools
(Fig. 5); truvari 5.3 and jq (Fig. S1).

Then follow the instructions in the folder of the figure you want to reproduce.

## Callsets

`callsets/<dataset>/<caller>/<sample>.vcf.gz` (`mus_musculus`: `callsets/mus_musculus/<caller>.vcf.gz`), one folder per dataset:

| Folder | Used by |
|---|---|
| `hgsvc3` | `fig_2a`, `fig_3`, `truvari_a`; `hgsvc3/insurveyor+survindel2` Supplementary Table 9; `hgsvc3/surveyor` (de novo) also `fig_8` (S13); `hgsvc3/{cutesv,sniffles}` `fig_8` (Fig. 8, S13) |
| `hg002-subsample` | `fig_2b` |
| `hg002` | `fig_2c` (also the stratified and by-length supplementary figures) |
| `ara`, `bos_taurus`, `oryza_sativa`, `mus_musculus` | `fig_4` |
| `nygc-regt` | `fig_6a` |
| `hgsvc3-regt` | `fig_6b`, `truvari_b` |
| `hgsvc3-INStoDUP-regt` | `fig_6c` |
| `hgsvc3-clustered-regt` | `fig_7` (7a), `fig_8`, `truvari_c`; `{cutesv,sniffles}` `truvari_c`, `fig_8` (S12) and Supplementary Table 5; `surveyor-bySN` `fig_8` (S14) |

There are two sets of cuteSV and Sniffles calls for the six HGSVC3 long-read samples. `hgsvc3/{cutesv,sniffles}` (February 2026)
were used for Fig. 8 and Supplementary Fig. S13; `hgsvc3-clustered-regt/{cutesv,sniffles}` (July/August 2025) for
Supplementary Figs. S1c and S12 and the call counts in Supplementary Table 5.

The SurVeyor re-genotyping VCFs (`*-regt/surveyor`) keep only records with at least one
non-reference allele (`bcftools +fill-tags input.vcf.gz -- -t AC,AN | bcftools view --min-ac 1`).

## What the package covers

* Main figures 2-8 and Supplementary Figs. S1-S7 and S9-S14: data and scripts are in the `fig_*` and `truvari_*` folders.
  Fig. 5 and Figs. S9-S11 are re-plotted from the saved inversion validation results (`fig_5/data`); re-running the
  validation itself needs the HGSVC3 PacBio HiFi reads.
* Supplementary Tables 1-5 are call counts of the VCFs in `callsets/` and `benchmark-data/` (for Table 4, the
  PRECISION denominators reported by `compare` in `fig_4`).
* Supplementary Tables 7 and 9 are averages of `compare` results over subsets of the HGSVC3 samples (Table 7: per
  superpopulation, using the `fig_3` results; Table 9: `callsets/hgsvc3/insurveyor+survindel2` benchmarked as in `fig_3`).
  No separate script is provided for them.
* Not reproducible from this package: Fig. 1 and Fig. S8 (drawings), Supplementary Table 6 (feature importances of the
  trained SurVeyor model) and Supplementary Table 8 (runtime measurements).

## License

The scripts in this repository are released under the GNU General Public License v3.0 (see `LICENSE`), the same
license as SurVeyor.
