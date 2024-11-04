## Install iqtree onto your path
## Decide where you want to run this file _from_ (JD is currently running from main repo directory)
## point to the files you want with a relative path from the run point
for i in input/af1b_trees/*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue
done
