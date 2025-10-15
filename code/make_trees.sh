## Install iqtree onto your path
## Decide where you want to run this file _from_ (JD is currently running from main repo directory)
## point to the files you want with a relative path from the run point
for i in output/line_outbreak/*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

	#move to trees folder
	#mv output/line_outbreak/*.treefile output/overdispersion_trees

	#remove extra files
	rm output/line_outbreak/*.bionj
	rm output/line_outbreak/*.iqtree
	rm output/line_outbreak/*.phy
	rm output/line_outbreak/*.gz
	rm output/line_outbreak/*.log
	rm output/line_outbreak/*.mldist
done
