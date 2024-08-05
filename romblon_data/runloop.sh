for i in {1..1000}; do
	bin/iqtree -s romblonSeq_24.aln.fasta || continue
	Rscript runloop.R
	rm romblonSeq_24.aln.fasta.bionj
	rm romblonSeq_24.aln.fasta.ckp.gz
	rm romblonSeq_24.aln.fasta.iqtree
	rm romblonSeq_24.aln.fasta.log
	rm romblonSeq_24.aln.fasta.model.gz
	rm romblonSeq_24.aln.fasta.treefile
	rm romblonSeq_24.aln.fasta.uniqueseq.phy
done