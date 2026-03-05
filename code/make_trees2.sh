for i in output/overdispersion_subsampled/*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

    #move to trees folder
    mv output/overdispersion_subsampled/*.treefile output/overdispersion_trees
    
	#remove extra files
	rm output/overdispersion_subsampled/*.bionj
	rm output/overdispersion_subsampled/*.iqtree
	rm output/overdispersion_subsampled/*.phy
	rm output/overdispersion_subsampled/*.gz
	rm output/overdispersion_subsampled/*.log
	rm output/overdispersion_subsampled/*.mldist
done
