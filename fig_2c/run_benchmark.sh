S=../benchmark-data/hg002/stratifications
for caller in delly manta smoove surveyor ; do
	mkdir -p $caller
	for sample in giab-30x pcr-free pcr-plus ; do
		./compare.sh $sample $caller
		./compare-w-bed.sh $sample $caller $S/GRCh38_alldifficultregions.bed.gz alldifficultregions
		./compare-w-bed.sh $sample $caller $S/GRCh38_lowmappabilityall.bed.gz lowmappabilityall
		./compare-w-bed.sh $sample $caller $S/GRCh38_segdups.bed.gz segdups
		./compare-w-bed.sh $sample $caller $S/GRCh38_gclt25orgt65_slop50.bed.gz gccontent
		./compare-w-bed.sh $sample $caller $S/GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz lowcomplexity
		for range in "50 100" "101 500" "501 1000" "1001 5000" "5001 10000" "10001 100000" ; do
			./compare-w-range.sh $sample $caller $range
		done
	done
done
