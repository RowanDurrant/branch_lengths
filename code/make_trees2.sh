for i in output/z_testing/*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

    #move to trees folder
    #mv output/overdispersion_subsampled/*.treefile output/overdispersion_trees
    
	#remove extra files
	rm output/z_testing/*.bionj
	rm output/z_testing/*.iqtree
	rm output/z_testing/*.phy
	rm output/z_testing/*.gz
	rm output/z_testing/*.log
	rm output/z_testing/*.mldist
done
