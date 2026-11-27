for i in output/rabies_alt/rabies_1.7_0.5*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

	#remove extra files
	rm output/overdispersion_subsampled/*.bionj
	rm output/overdispersion_subsampled/*.iqtree
	rm output/overdispersion_subsampled/*.phy
	rm output/overdispersion_subsampled/*.gz
	rm output/overdispersion_subsampled/*.log
	rm output/overdispersion_subsampled/*.mldist
done
for i in output/rabies_alt/rabies_1.05_0.5*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

	#remove extra files
	rm output/overdispersion_subsampled/*.bionj
	rm output/overdispersion_subsampled/*.iqtree
	rm output/overdispersion_subsampled/*.phy
	rm output/overdispersion_subsampled/*.gz
	rm output/overdispersion_subsampled/*.log
	rm output/overdispersion_subsampled/*.mldist
done
for i in output/rabies_alt/rabies_1.7_0.25*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

	#remove extra files
	rm output/overdispersion_subsampled/*.bionj
	rm output/overdispersion_subsampled/*.iqtree
	rm output/overdispersion_subsampled/*.phy
	rm output/overdispersion_subsampled/*.gz
	rm output/overdispersion_subsampled/*.log
	rm output/overdispersion_subsampled/*.mldist
done
for i in output/rabies_alt/rabies_1.05_0.25*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

	#remove extra files
	rm output/overdispersion_subsampled/*.bionj
	rm output/overdispersion_subsampled/*.iqtree
	rm output/overdispersion_subsampled/*.phy
	rm output/overdispersion_subsampled/*.gz
	rm output/overdispersion_subsampled/*.log
	rm output/overdispersion_subsampled/*.mldist
done
for i in output/rabies_alt/rabies_1.7_1_*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

	#remove extra files
	rm output/overdispersion_subsampled/*.bionj
	rm output/overdispersion_subsampled/*.iqtree
	rm output/overdispersion_subsampled/*.phy
	rm output/overdispersion_subsampled/*.gz
	rm output/overdispersion_subsampled/*.log
	rm output/overdispersion_subsampled/*.mldist
done
for i in output/rabies_alt/rabies_1.05_1_*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

	#remove extra files
	rm output/overdispersion_subsampled/*.bionj
	rm output/overdispersion_subsampled/*.iqtree
	rm output/overdispersion_subsampled/*.phy
	rm output/overdispersion_subsampled/*.gz
	rm output/overdispersion_subsampled/*.log
	rm output/overdispersion_subsampled/*.mldist
done
for i in output/rabies_alt/rabies_1.7_2*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

	#remove extra files
	rm output/overdispersion_subsampled/*.bionj
	rm output/overdispersion_subsampled/*.iqtree
	rm output/overdispersion_subsampled/*.phy
	rm output/overdispersion_subsampled/*.gz
	rm output/overdispersion_subsampled/*.log
	rm output/overdispersion_subsampled/*.mldist
done
for i in output/rabies_alt/rabies_1.05_2*.fasta; do
	[ -f "$i" ] || break
	iqtree -s $i || continue

	#remove extra files
	rm output/overdispersion_subsampled/*.bionj
	rm output/overdispersion_subsampled/*.iqtree
	rm output/overdispersion_subsampled/*.phy
	rm output/overdispersion_subsampled/*.gz
	rm output/overdispersion_subsampled/*.log
	rm output/overdispersion_subsampled/*.mldist
done