# branch_lengths
NOTE: some FASTA and tree files are too big for GitHub!

## input
Elaine's simulation output; parameters for site-specific mutation model

## code
Base simulations: either Elaine's output (found in input folder) or an outbreak generated using the weird outbreak generator.R script (this makes the "line" and "star" outbreaks; I will change the name to something sensible at some point) or the deterministic.R script (all cases get the same number of mutations; this script includes the mutation generation step so the next part can be skipped)

Mutation models: either simulate_branches_time_sites.R, which is used for Elaine's simulation output and introduces mutations per unit time with site-specific rates, or simulate_branches_time_weird.R, which does the same thing but for the "star" and "line outbreaks". Both should use a function defined in mutation_function_time_sites.R; the weird outbreaks script currently used simulate_branches_time.R and needs updating/rerunning.

Subsampling.R takes the output FASTA file and downsamples the sequences.

make_trees.sh is a shell script that makes trees from all the FASTA files with IQtree.

Analysis: plot_equation_curve.R plots the branch lengths of each subsampled tree against the proposed formula. accuracy.R assesses the accuracy of the method by calculating the proportion of cases sequenced from the branch lengths. star_outbreak.R and line_outbreak.R does the same as plot_equation_curve but for the extreme outbreaks. total_diversity.R plots the tree length of each susbampled tree against a curve with a square root relationship to proportion sequenced.

## output
- deterministic: stuff to do with the deterministic simulations
- line_outbreak & star_outbreak: stuff to do with those weird outbreaks
- simulation_output: FASTA and CSV files generated from Elaine's simulations, pre-subsampling
- simulation_subsampled: as above but subsampled
- simulation_trees: the phylogenetic trees generated from the above output.
