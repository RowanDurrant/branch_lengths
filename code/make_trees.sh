## Install iqtree onto your path
## Decide where you want to run this file _from_ (JD is currently running from main repo directory)
## point to the files you want with a relative path from the run point
for i in output/simulation_subsampled/*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

	#move to trees folder
	mv output/simulation_subsampled/*.treefile output/simulation_trees
	mv $i output/simulation_subsampled/old
	#remove extra files
	rm output/simulation_subsampled/*.bionj
	rm output/simulation_subsampled/*.iqtree
	rm output/simulation_subsampled/*.phy
	rm output/simulation_subsampled/*.gz
	rm output/simulation_subsampled/*.log
	rm output/simulation_subsampled/*.mldist
done
