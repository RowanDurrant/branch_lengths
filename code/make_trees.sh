## Install iqtree onto your path
## Decide where you want to run this file _from_ (JD is currently running from main repo directory)
## point to the files you want with a relative path from the run point
for i in output/time_biased_subsampling/*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

	#move to trees folder
	mv output/time_biased_subsampling/*.treefile output/time_biased_trees
	mv $i output/time_biased_subsampling/old
	#remove extra files
	rm output/time_biased_subsampling/*.bionj
	rm output/time_biased_subsampling/*.iqtree
	rm output/time_biased_subsampling/*.phy
	rm output/time_biased_subsampling/*.gz
	rm output/time_biased_subsampling/*.log
	rm output/time_biased_subsampling/*.mldist
done
