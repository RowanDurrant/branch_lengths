for i in *.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

	#remove extra files
	rm *.bionj
	rm *.iqtree
	rm *.phy
	rm *.gz
	rm *.log
	rm *.mldist
done
