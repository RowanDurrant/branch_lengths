for i in *.fasta; do
	[ -f "$i" ] || break
	bin/iqtree -s $i || continue
done