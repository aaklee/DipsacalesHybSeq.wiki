Here, I will walk you through data cleaning and nuclear tree inference for Dipsacales loci targeted using the Angiosperms353 probe set. Before we begin, the raw hyb-seq data (available on NCBI through BioProject XXX) was assembled using HybPiper, following Matt Johnson's tutorials to [run HybPiper](https://github.com/mossmatters/HybPiper/wiki/Tutorial), [assess paralogs](https://github.com/mossmatters/HybPiper/wiki/Paralogs), and [obtain flanking regions](https://github.com/mossmatters/HybPiper/wiki/Introns). This data cleaning pipeline is modeled after the data cleaning used in Yang and Smith (2014), and aims to retain as much information per locus while reducing the number of spurious sequences by using a tree-based, rather than sequence-based, approach. We use a couple of interchangeable terminologies, the latter of which make it easier to process data straight out from HybPiper: exon-only = dna ; exon+flanking = supercontig.

# Requirements
- PASTA version 1.8.5
- RAxML version 8.2.12
- Phyutility version 2.2.6
- ASTRAL-III version 5.7.3
- TreeShrink version 1.3.8b
- in your conda environment:
   - [SeqIO](https://anaconda.org/anaconda/biopython)
   - [DendroPy](https://anaconda.org/bioconda/dendropy)
   - [AMAS](https://anaconda.org/bioconda/amas)
   - [pandas](https://anaconda.org/anaconda/pandas)
   - [numpy](https://anaconda.org/anaconda/numpy)

# 0. Combined locus and taxon filtering
Please follow Ian's notebook on [calculating and partitioning assembled sequence statistics](https://github.com/aaklee/DipsacalesHybSeq/blob/master/code_notebooks/Baits_stats.ipynb). We selected taxa based on locus recovery from the final clustered heatmap, and only filtered out loci if they were flagged as potential paralogs through HybPiper. Because so many loci were filtered out in this way, we opted to keep whichever loci remained to maximize matrix occupancy.

# 1. Retrieve aa/exon/intron/supercontig sequences
Run `retrieve_hybpiper_sequences.py`. this is a modified version of `retrieve_sequences.py` from the original HybPiper repo, optimized for our data.

Usage when you know that you want to exclude a subset of taxa:
`retrieve_hybpiper_sequences.py -hy [hybpiper output directory] -tf [hybpiper target sequences file] -ta [.txt list of taxon names to exclude] -tm exclude -rt -co -ep`

# 2. Align sequences
Use `run_pasta.py` to generate batch files to run the PASTA aligner using default parameters. This should produce one new directory for each alignment. Inside, you'll find the alignments, as well as a gene tree.

Usage:
`run_pasta.py [dir of FASTA files]`

# 3. Remove extremely gappy regions
Use `clean_aln.py` with a cutoff=0.05. I tested multiple cutoffs, but found that this initial cleaning step made a better result when it was very light.

Usage:
`clean_aln.py [alignment directory] 0.05`

# 4. Infer gene trees
Use your fast tree inference program of choice. I used RAxML, but you're welcome to use IQTree or any other option. I have a batch script that will generate gene tree jobs for all alignments - just change the directory in the FILES variable.

Usage:
modify `raxml.sh`

# 5. Trim spuriously long tips from trees/alignments
Here, I diverge a little bit from Yang and Smith (2014) in that I do not consider branch lengths relative to sister branches, only if their absolute length is spuriously long. Test a set of relaxed and conservative "-b" cutoffs, which can tune how sensitively tree diameter changes when pruning long branches. [See the TreeShrink repo for more detail](https://github.com/uym2/TreeShrink)

Usage:
`setup_treeshrink.py [path to locus alignments] [path to gene trees] [output directory]`
`python TreeShrink-1.3.8b/run_treeshrink.py -i [input directory] -t input.tre -a input.fasta -f -b 0.1 2> log`

You can also use an absolute branch length cutoff to prune tips using `trim_long_tips.py`.

Usage:
`trim_long_tips.py -t [tree directory] -a [cleaned alignment directory] -c 0.45`

# 6. Align cleaned/trimmed alignments
PASTA alignment again!

Usage:
`run_pasta.py [dir of alignment files, post trim_long_tips.py]`

# 7. Remove gappy regions less conservatively
This step produces the final alignments. Here, we can be a little more liberal in cleaning up any ugly gappy regions in the alignments. I like to use clear away sites with >30% missing data, so I use a cutoff=0.30.

Usage:
`clean_aln.py [alignment directory] 0.30`

# 8. Infer "final" gene trees
This will be the last gene tree inference step. I, again, use RAxML, but feel free to use whichever algorithm you'd like! If using my `raxml.sh` script, please remember again to change the FILES variable!

Usage:
modify `raxml.sh`

# 9. Compile alignment datasets
To do the actual species tree inference analyses, you need to combine the alignments and trees into exon-only, flanking region-only, and exon+flanking region datasets. (Usage 1) The `tree_inference_set.py` script will take alignments and concatenate/partition them, and it will take trees and put them into one file. This will also produce text files that are just lists of which files were concatenated/put together. These will prepare the data for concatenated maximum likelihood and multispecies coalescent analyses. (Usage 2) You can also use `missing_loci.py` to fill in the blanks between data partitions to take a complete picture of loci recovered. If many exon loci were filtered out, then exon+flanking trees and alignments will be used to fill in for those in that analysis (and vice versa).

Usage 1:
`tree_inference_set.py [alignment directory] [tree directory] [datatype]`

Usage 2:
`missing_loci.py -sa [supercontig/exon+flanking region alignments] -st [supercontig/exon+flanking region trees] -ea [exon alignments] -et [exon trees]`

# 10a. Collapse gene tree nodes
This is an additional step, but I also collapsed gene tree nodes below 33% bootstrap support. This has been pretty useful for the coalescent ASTRAL analysis because it does not take into account bootstrap support, and those relationships are poorly supported and can be contentious, essentially contributing poor information to the species tree inference. This script runs over a text file that is just a list of paths to trees (coming from `missing_loci.py [] -b`). This will produce three files: `exon_collapsed33.gene.tre`, `supercontig_collapsed33.gene.tre`, and `supercontig-exon_collapsed33.gene.tre`.

Usage:

`tree_inference_set.py [alignment directory] [tree directory] [datatype]`

OR

`missing_loci.py -sa [supercontig/exon+flanking region alignments] -st [supercontig/exon+flanking region trees] -ea [exon alignments] -et [exon trees] -b`

THEN

`collapse_nodes.py [list of trees] 33`

# 11. Species tree inference
Multispecies coalescence in ASTRAL: `for $i in *collapsed33.gene.tre ; do $j=(echo $i | cut -d. -f1) ; astral -i $i -o $j.tre; done`

Concatenated maximum likelihood in RAxML: Please run RAxML on a parallel/multi-core/multi-threaded system. It will take forever with this much data! Below is just an example. If running on an SLURM scheduler, try the following variables/batch script: `--ntasks-per-node=2 --nodes=8 --cpus-per-task=16`

`srun --mpi=pmi2 raxmlHPC-HYBRID -f a -x 65135 -p 13534 -m GTRGAMMA -# 500 -T $SLURM_CPUS_PER_TASK -s supercontig-exon.gene.aln -n supercontig-exon.p05.edges45.p30.rax.out -q supercontig-exon_partitions.txt`


# References
> Yang, Y., and S. A. Smith. 2014. Orthology Inference in Nonmodel Organisms Using Transcriptomes and Low-Coverage Genomes: Improving Accuracy and Matrix Occupancy for Phylogenomics. Molecular Biology and Evolution 31: 3081–3092.
