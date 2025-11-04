for i in output/deterministic/deterministic_*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i -m JC || continue

	#remove extra files
	rm output/deterministic/*.bionj
	rm output/deterministic/*.iqtree
	rm output/deterministic/*.phy
	rm output/deterministic/*.gz
	rm output/deterministic/*.log
	rm output/deterministic/*.mldist
done
