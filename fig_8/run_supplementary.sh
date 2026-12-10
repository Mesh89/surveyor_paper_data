# Supplementary Figs. S12 (HG00096 by length), S13 (insertions >= 1 kbp) and S14 (sensitivity by cohort size).
CR=../callsets/hgsvc3-clustered-regt/   # SurVeyor cohort-mode genotypes; cuteSV and Sniffles calls used for S12
LR=../callsets/hgsvc3/                  # cuteSV and Sniffles calls used for S13; SurVeyor de novo calls

# S12
for range in "50 100" "101 500" "501 1000" "1001 5000" "5001 10000" "10001 100000" ; do
	./compare-w-range.sh HG00096 surveyor $CR $range surveyor
	./compare-w-range.sh HG00096 surveyor $CR $range surveyor-ignore_seq --ignore-seq
	for caller in cutesv sniffles ; do
		./compare-w-range.sh HG00096 $caller $CR $range $caller
		./compare-w-range.sh HG00096 $caller $CR $range $caller-ignore_seq --ignore-seq
	done
done

# S13
cat samples.txt | while read sample ; do
	./compare-1kbpINS.sh $sample surveyor $CR surveyor-1kbpINS
	./compare-1kbpINS.sh $sample surveyor $CR surveyor-ignore_seq-1kbpINS --ignore-seq
	./compare-1kbpINS.sh $sample surveyor $LR surveyor-denovo-1kbpINS
	./compare-1kbpINS.sh $sample surveyor $LR surveyor-denovo-ignore_seq-1kbpINS --ignore-seq
	for caller in cutesv sniffles ; do
		./compare-1kbpINS.sh $sample $caller $LR $caller-1kbpINS
		./compare-1kbpINS.sh $sample $caller $LR $caller-ignore_seq-1kbpINS --ignore-seq
	done
done

# S14
for n in 1 `seq 5 5 60` 63 ; do
	./compare-n-samples-cohort.sh $n
done
