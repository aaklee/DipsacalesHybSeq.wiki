Here I'll walk through the concordance analysis for [Lee _et al._, (20XX)]() using the [Angiosperm353 baits](https://arborbiosci.com/genomics/targeted-sequencing/mybaits/mybaits-expert/mybaits-expert-angiosperms-353/). Parts of these analyses were adapted from [Miao Sun's blog](https://www.sunmiao.name/post/phypartspiecharts/) and [Matt Johnson's GitHub](https://github.com/mossmatters/MJPythonNotebooks/blob/master/PhyParts_PieCharts.ipynb)

## 0. Setting up and downloading data
As always, I recommend compartmentalizing workflows in [`conda` environments](https://docs.conda.io/projects/conda/en/latest/user-guide/getting-started.html). I'll be using one called `phylo` ([Appendix 1](https://github.com/aaklee/DipsacalesHybSeq/wiki/Concordance-analysis#appendix-1-conda-environment-specifications)), which contains all of the phylogenetic-related packages I need. 

```bash
(base) ➜  ~ $ conda activate phylo
(phylo) ➜  ~ $ mkdir Concordance_analysis
(phylo) ➜  ~ $ cd Concordance_analysis
```

Now I'll download the [227 gene trees that Aaron built using RAxML] v8.2.12 ([Stamatakis, 2014](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3998144/)). For our final analysis I used gene trees with lowly supported nodes (ML bootstrap support < 33) collapsed into polytomies using DendroPy v4.4.0 ([Sukumaran and Holder, 2010](https://pubmed.ncbi.nlm.nih.gov/20421198/)) and the [ASTRAL-III](https://github.com/smirarab/ASTRAL) ([Zhang _et al._, 2018](https://doi.org/10.1186/s12859-018-2129-y)) species tree topology that resulted from them. However, for transparency I'll show how to recreate the analysis from the raw gene trees.
 
```bash
(phylo) ➜  Concordance_analysis $ mv ~/Downloads/gene_trees.zip .
(phylo) ➜  Concordance_analysis $ unzip gene_trees.zip
```

## 1. Building the species tree
First, I'll collapse lowly supported nodes, as Aaron did, but this time using [`newick_utils`](https://github.com/tjunier/newick_utils) ([Junier and Zdobnov, 2010](https://pubmed.ncbi.nlm.nih.gov/20472542/)).

```bash
(phylo) ➜  Concordance_analysis $ cat gene_trees/*.tre > Dipsacales-gene-trees.unrooted.trees
(phylo) ➜  Concordance_analysis $ nw_ed Dipsacales-gene-trees.unrooted.trees 'i & b<=33' o > Dipsacales-gene-trees.BS33.unrooted.trees
```

It's important to remember that ASTRAL is a tool for building *unrooted species trees using unrooted gene trees*, and so I've added the `unrooted` suffix, above, but we'll **need rooted trees for the concordance analysis** later. Now to build the species tree.

```
(phylo) ➜  Concordance_analysis $ java -jar ~/Dropbox/apps/ASTRAL/astral.5.7.3.jar -i Dipsacales-gene-trees.BS33.unrooted.trees -o Dipsacales-species-tree.BS33.unrooted.tre 2> astral.log
```

## 2. Rerooting trees
For a full walkthrough of all of the code to reroot trees, see my [Dipsacales-concordance-analysis Juptyer Notebook](https://nbviewer.jupyter.org/github/aaklee/DipsacalesHybSeq/blob/concordance/Notebooks/Dipsacales-concordance-analysis.ipynb). In short, I first rerooted the species tree with our successive outgroups, _Paracryphia alticola_ and _Ilex crenata_, using [`ete3`](http://etetoolkit.org) ([Huerta-Cepas _et al._, 2016](https://academic.oup.com/mbe/article/33/6/1635/2579822)).

```python
with open(working_dir / "Dipsacales-species-tree.BS33.rooted.topology.tre", "w+") as r:
    with open(unrooted_sptree_path, "r") as s:
        sptree = Tree(s.readline())
    sptree.set_outgroup("Ilex_crenata")
    r.write(sptree.write(format=9))
```

because [PhyParts](https://bitbucket.org/blackrim/phyparts/src/master/) ([Smith _et al._, 2015](https://bmcevolbiol.biomedcentral.com/articles/10.1186/s12862-015-0423-0)) takes only a species tree *topology* as input, I removed all branch annotations by using `format=9` when writing to `Dipsacales-species-tree.BS33.rooted.topology.tre`.

Next, I rerooted each gene tree in a similar way, but it was slightly more complicated because most gene trees contain a unique set of taxa and some may not contain either of our outgroups. I proceeded by rooting all trees preferentially with _Ilex_, because it is the most distant outgroup, and then by _Paracryphia_ in all those trees that did not contain _Ilex_. I set aside the trees that contained neither (9/227), and rooted them all individually.

```python
with open(working_dir/"Dipsacales-gene-trees.BS33.rooted.trees", "w+") as r:
    rooted = []
    problems = []
    with open(genetreespath, "r") as g:
        for line in g.readlines():
            genetree = Tree(line)
            if "Ilex_crenata" in genetree.get_leaf_names():
                genetree.set_outgroup("Ilex_crenata")
                rooted.append(genetree.write()+"\n")
            elif "Paracryphia_alticola" in genetree.get_leaf_names():
                genetree.set_outgroup("Paracryphia_alticola")
                rooted.append(genetree.write()+"\n")
            else:
                problems.append(genetree)
    r.writelines(rooted)
print("{} gene trees were easily rooted".format(len(rooted)))
print("{} gene trees will need to be manually rooted".format(len(problems)))
```
```
>>> 218 gene trees were easily rooted
>>> 9 gene trees will need to be manually rooted
```

Manually rerooting the gene trees based on the species tree and/or previous Dipsacales hypotheses was done again using the `set_outgroup` method, and the nine rooted trees were appended to `Dipsacales-gene-trees.BS33.rooted.trees`.

```python
fixed = []
genetree = problems[0]
genetree.set_outgroup("Viburnum_vernicosum")
fixed.append(genetree.write()+"\n")
...
genetree = problems[8]
genetree.set_outgroup("Lonicera_xylosteum")
fixed.append(genetree.write()+"\n")
with open(working_dir/"Dipsacales-gene-trees.BS33.rooted.trees", "a") as r:
    r.writelines(fixed)
```

## 3. Concordance analysis
After rerooting all of the gene trees and species tree, we can do the PhyParts concordance analysis.

```bash
(phylo) ➜  Concordance_analysis $ mkdir phyparts
(phylo) ➜  Concordance_analysis $ cd phyparts
(phylo) ➜  phyparts $ java -jar phyparts-0.0.1-SNAPSHOT-jar-with-dependencies.jar -a 1 -v -d ../Dipsacales-gene-trees.BS33.rooted.trees -m ../Dipsacales-species-tree.BS33.rooted.topology.tre
```

This should produce the same output as [here](https://github.com/aaklee/DipsacalesHybSeq/tree/concordance/Data/Concordance_analysis/phyparts). The files needed to do visualizations following Matt Johnson's [PhyParts PieCharts](https://github.com/mossmatters/MJPythonNotebooks/blob/master/PhyParts_PieCharts.ipynb) are
- `out.concon.tre`
- `out.hist`
- `out.node.key`

I won't go into the details of plotting because I copied Matt's code more-or-less verbatim and a link to the Jupyter Notebook can be found above.

## 4. _Heptacodium_ and _Zabelia_ alternative placements
Concordance analysis does not assess the magnitude of disparity between a given gene tree and the species tree topology, and it is possible that alternative topologies do not significantly violate the placement of individual taxa, such as _Heptacodium_ as sister to the Caprifolieae. For example, if any member of Caprifolieae crosses the bipartition (Caprifolioideae | everything else), that gene tree would not be congruent with the species tree at that node, even if _Heptacodium_ remained sister to the remaining members of Caprifolieae. I address this in detail in the [final portion of the concordance analysis Jupyter Notebook](https://nbviewer.jupyter.org/github/aaklee/DipsacalesHybSeq/blob/concordance/Notebooks/Dipsacales-concordance-analysis.ipynb#Heptacodium-and-Zabelia-alternative-placements), but I'll briefly describe the process for _Heptacodium_ here.

First, I extracted all gene trees that contained _Heptacodium_, at least one member of Caprifolieae, and at least one member of Linnina. Next, I counted all gene trees where _Heptacodium_ was exclusively sister to a group of Caprifolieae or Linnina taxa, and those that were ambiguous or showed other relationships. A similar exercise was conducted for _Zabelia_ relative to the rest of Linnina, and for the major Caprifolieae relationships. However, there were not enough gene trees with all members of the Caprifolieae where _Lonicera_ was monophyletic to draw any conclusions.

## References
- Huerta-Cepas, J., F. Serra, P. Bork. (2016) **ETE 3: Reconstruction, Analysis, and Visualization of Phylogenomic Data**. Molecular Biology and Evolution, Volume 33, Issue 6, Pages 1635–1638.
- Johnson, M. G., L. Pokorny, S. Dodsworth, L. R. Botigué, R. S. Cowan, W. L. Eiserhardt, N. Epitawalage, et al. (2018) **A Universal Probe Set for Targeted Sequencing of 353 Nuclear Genes from Any Flowering Plant Designed Using k-Medoids Clustering**. Systematic Biology: 13.
- Junier, T., and E. M. Zdobnov. (2010) **The Newick Utilities: High-throughput Phylogenetic tree Processing in the UNIX Shell**. Bioinformatics 26:1669-1670.
- Lee, Aaron K., I. S. Gilman, M. Srivastav, A. Lerner, M. J. Donoghue, W. L. Clement. (_Accepted_) **Reconstructing Dipsacales phylogeny using Angiosperms353: Issues and insights**. American Journal of Botany.
- Smith, S.A., Moore, M.J., Brown, J.W. et al. (2015) **Analysis of phylogenomic datasets reveals conflict, concordance, and gene duplications with examples from animals and plants.** BMC Evol Biol 15, 150.
- Stamatakis, A. (2014) **RAxML version 8: a tool for phylogenetic analysis and post-analysis of large phylogenies**. Bioinformatics 30: 1312–1313.
- Sukumaran, J., and M. T. Holder. (2010) **DendroPy: a Python library for phylogenetic computing**. Bioinformatics 26: 1569–1571.
- Zhang, Chao, Maryam Rabiee, Erfan Sayyari, and Siavash Mirarab. (2018) **ASTRAL-III: Polynomial Time Species Tree Reconstruction from Partially Resolved Gene Trees.** BMC Bioinformatics 19 (S6): 153.

## Appendix 1: `conda` environment specifications
```bash
# packages in environment at /Users/iangilman/miniconda3/envs/phylo:
#
# Name                    Version                   Build  Channel
appnope                   0.1.0           py36h9f0ad1d_1001    conda-forge
argcomplete               1.12.0             pyh9f0ad1d_0    conda-forge
argh                      0.26.2                py36_1001    conda-forge
arrow                     0.15.7           py36h9f0ad1d_0    conda-forge
attrs                     19.3.0                     py_0    conda-forge
backcall                  0.2.0              pyh9f0ad1d_0    conda-forge
beagle-lib                3.1.2                h04f5b5a_1    bioconda
bedtools                  2.29.2               h37cfd92_0    bioconda
biopython                 1.77             py36h37b9a7d_0    conda-forge
bleach                    3.1.5              pyh9f0ad1d_0    conda-forge
brotlipy                  0.7.0           py36h37b9a7d_1000    conda-forge
bwa                       0.7.17               h2573ce8_7    bioconda
bz2file                   0.98                       py_0    conda-forge
bzip2                     1.0.8                h0b31af3_2    conda-forge
ca-certificates           2020.6.20            hecda079_0    conda-forge
certifi                   2020.6.20        py36h9f0ad1d_0    conda-forge
cffi                      1.14.0           py36h356ff06_0    conda-forge
chardet                   3.0.4           py36h9f0ad1d_1006    conda-forge
cmarkgfm                  0.4.2            py36h0b31af3_2    conda-forge
cryptography              2.9.2            py36hc9d8292_0    conda-forge
curl                      7.71.0               hbdca1c0_0    conda-forge
custom-inherit            2.3.0              pyh9f0ad1d_0    conda-forge
cutadapt                  1.18             py36h1de35cc_1    bioconda
cycler                    0.10.0                     py_2    conda-forge
dbus                      1.13.6               h2f22bb5_0    conda-forge
decorator                 4.4.2                      py_0    conda-forge
defusedxml                0.6.0                      py_0    conda-forge
docutils                  0.16             py36h9f0ad1d_1    conda-forge
entrypoints               0.3             py36h9f0ad1d_1001    conda-forge
ete3                      3.1.1              pyh9f0ad1d_2    conda-forge
expat                     2.2.9                h4a8c4bd_2    conda-forge
freetype                  2.10.2               h8da9a1a_0    conda-forge
future                    0.18.2           py36h9f0ad1d_1    conda-forge
gettext                   0.19.8.1          h46ab8bc_1002    conda-forge
gffutils                  0.10.1                     py_0    bioconda
glib                      2.65.0               h577aef8_0    conda-forge
goatools                  1.0.6              pyh864c0ab_1    bioconda
graphviz                  2.42.3               h98dfb87_0    conda-forge
h5py                      2.10.0          nompi_py36h106b333_102    conda-forge
hdf5                      1.10.5          nompi_h3e39495_1104    conda-forge
html5lib                  1.1                pyh9f0ad1d_0    conda-forge
htslib                    1.9                  h3a161e8_7    bioconda
icu                       64.2                 h6de7cb9_1    conda-forge
idna                      2.9                        py_1    conda-forge
importlib-metadata        1.6.1            py36h9f0ad1d_0    conda-forge
importlib_metadata        1.6.1                         0    conda-forge
ipykernel                 5.3.0            py36h95af2a2_0    conda-forge
ipyparallel               6.3.0            py36h9f0ad1d_0    conda-forge
ipyrad                    0.9.54             pyh9f0ad1d_0    bioconda
ipython                   7.15.0           py36h9f0ad1d_0    conda-forge
ipython_genutils          0.2.0                      py_1    conda-forge
iqtree                    2.0.3                h7eed37d_0    bioconda
jedi                      0.17.1           py36h9f0ad1d_0    conda-forge
jinja2                    2.11.2             pyh9f0ad1d_0    conda-forge
joblib                    0.16.0                     py_0    conda-forge
jpeg                      9d                   h0b31af3_0    conda-forge
jsonschema                3.2.0            py36h9f0ad1d_1    conda-forge
jupyter_client            6.1.3                      py_0    conda-forge
jupyter_core              4.6.3            py36h9f0ad1d_1    conda-forge
keyring                   21.2.1           py36h9f0ad1d_0    conda-forge
kiwisolver                1.2.0            py36h863e41a_0    conda-forge
krb5                      1.17.1               h14dd6a4_1    conda-forge
libblas                   3.8.0               16_openblas    conda-forge
libcblas                  3.8.0               16_openblas    conda-forge
libclang                  9.0.1           default_hf57f61e_0    conda-forge
libcurl                   7.71.0               he6690cf_0    conda-forge
libcxx                    10.0.0               h1af66ff_2    conda-forge
libdeflate                1.0                  h1de35cc_1    bioconda
libedit                   3.1.20191231         hed1e85f_0    conda-forge
libffi                    3.2.1                         1    bioconda
libgfortran               4.0.0                         2    conda-forge
libiconv                  1.15              h0b31af3_1006    conda-forge
liblapack                 3.8.0               16_openblas    conda-forge
libllvm8                  8.0.1                h770b8ee_0    conda-forge
libllvm9                  9.0.1                h7475705_1    conda-forge
libopenblas               0.3.9                h3d69b6c_0    conda-forge
libpng                    1.6.37               hbbe82c9_1    conda-forge
libpq                     12.2                 h489d428_1    conda-forge
libsodium                 1.0.17               h01d97ff_0    conda-forge
libssh2                   1.9.0                h39bdce6_2    conda-forge
libtiff                   4.1.0                h2ae36a8_6    conda-forge
libtool                   2.4.6             h1de35cc_1002    conda-forge
libwebp-base              1.1.0                h0b31af3_3    conda-forge
libxcb                    1.13              h1de35cc_1002    conda-forge
libxml2                   2.9.10               h53d96d6_0    conda-forge
libxslt                   1.1.33               h320ff13_0    conda-forge
llvm-openmp               10.0.0               h28b9765_0    conda-forge
llvmlite                  0.32.1           py36hde82470_0    conda-forge
lxml                      4.5.1            py36h2ab0afd_0    conda-forge
lz4-c                     1.9.2                h4a8c4bd_1    conda-forge
markupsafe                1.1.1            py36h37b9a7d_1    conda-forge
matplotlib                3.2.2                         0    conda-forge
matplotlib-base           3.2.2            py36h83d3ec1_0    conda-forge
missingno                 0.4.2                    pypi_0    pypi
mistune                   0.8.4           py36h37b9a7d_1001    conda-forge
mrbayes                   3.2.6                         0    BioBuilds
multipledispatch          0.6.0                      py_0    conda-forge
muscle                    3.8.1551             h770b8ee_5    bioconda
nbconvert                 5.6.1            py36h9f0ad1d_1    conda-forge
nbformat                  5.0.6                      py_0    conda-forge
ncurses                   6.1               h0a44026_1002    conda-forge
notebook                  6.0.3            py36h9f0ad1d_0    conda-forge
nspr                      4.20              h0a44026_1000    conda-forge
nss                       3.47                 hc0980d9_0    conda-forge
numba                     0.49.1           py36hcc1bba6_0    conda-forge
numpy                     1.17.5           py36hde6bac1_0    conda-forge
olefile                   0.46                       py_0    conda-forge
openjdk                   11.0.1            hbbe82c9_1018    conda-forge
openssl                   1.1.1g               h0b31af3_1    conda-forge
packaging                 20.4               pyh9f0ad1d_0    conda-forge
pandas                    1.0.5            py36hcc1bba6_0    conda-forge
pandoc                    2.9.2.1                       0    conda-forge
pandocfilters             1.4.2                      py_1    conda-forge
parso                     0.7.0              pyh9f0ad1d_0    conda-forge
pasta                     1.8.5                     dev_0    <develop>
patsy                     0.5.1                      py_0    conda-forge
pcre                      8.44                 h4a8c4bd_0    conda-forge
perl                      5.26.2            haec8ef5_1006    conda-forge
pexpect                   4.8.0            py36h9f0ad1d_1    conda-forge
pickleshare               0.7.5           py36h9f0ad1d_1001    conda-forge
pigz                      2.3.4                hbbe82c9_1    conda-forge
pillow                    7.1.2            py36h2ae5dfa_0    conda-forge
pip                       20.1.1                     py_1    conda-forge
pkginfo                   1.5.0.1                    py_0    conda-forge
prank                     v.170427             h04f5b5a_2    bioconda
prometheus_client         0.8.0              pyh9f0ad1d_0    conda-forge
prompt-toolkit            3.0.5                      py_1    conda-forge
pthread-stubs             0.4               h1de35cc_1001    conda-forge
ptyprocess                0.6.0                   py_1001    conda-forge
pycparser                 2.20                       py_0    conda-forge
pydot                     1.4.1           py36h9f0ad1d_1002    conda-forge
pyfaidx                   0.5.9              pyh4c3bd37_0    bioconda
pygments                  2.6.1                      py_0    conda-forge
pygraphviz                1.3.1                    py36_0    bioconda
pyopenssl                 19.1.0                     py_1    conda-forge
pyparsing                 2.4.7              pyh9f0ad1d_0    conda-forge
pypng                     0.0.20                     py_0    conda-forge
pyqt                      5.12.3           py36haa9e2f4_3    conda-forge
pyqt5-sip                 4.19.18                  pypi_0    pypi
pyqtchart                 5.12                     pypi_0    pypi
pyqtwebengine             5.12.1                   pypi_0    pypi
pyrsistent                0.16.0           py36h37b9a7d_0    conda-forge
pysam                     0.15.3           py36h726f235_1    bioconda
pysocks                   1.7.1            py36h9f0ad1d_1    conda-forge
python                    3.6.10          h4334963_1011_cpython    conda-forge
python-dateutil           2.8.1                      py_0    conda-forge
python-wget               3.2                      py36_0    bioconda
python_abi                3.6                     1_cp36m    conda-forge
pytz                      2020.1             pyh9f0ad1d_0    conda-forge
pyzmq                     19.0.1           py36h820b253_0    conda-forge
qt                        5.12.5               h514805e_3    conda-forge
readline                  8.0                  hcfe32e1_0    conda-forge
readme_renderer           24.0                       py_0    conda-forge
reportlab                 3.5.42           py36h2fb7658_0    conda-forge
requests                  2.24.0             pyh9f0ad1d_0    conda-forge
requests-toolbelt         0.9.1                      py_0    conda-forge
samtools                  1.9                 h8aa4d43_12    bioconda
scikit-learn              0.21.3           py36hd4ffd6c_0    conda-forge
scipy                     1.4.1            py36h1dac7e4_3    conda-forge
seaborn                   0.10.1                     py_0    conda-forge
send2trash                1.5.0                      py_0    conda-forge
setuptools                47.3.1           py36h9f0ad1d_0    conda-forge
simplejson                3.8.1                    py36_0    bioconda
six                       1.15.0             pyh9f0ad1d_0    conda-forge
sqlite                    3.30.1               h93121df_0    conda-forge
statsmodels               0.11.1           py36h37b9a7d_2    conda-forge
terminado                 0.8.3            py36h9f0ad1d_1    conda-forge
testpath                  0.4.4                      py_0    conda-forge
tk                        8.6.10               hbbe82c9_0    conda-forge
tornado                   6.0.4            py36h37b9a7d_1    conda-forge
toyplot                   0.19.0             pyh9f0ad1d_0    conda-forge
toytree                   1.1.4              pyh9f0ad1d_0    conda-forge
tqdm                      4.46.1             pyh9f0ad1d_0    conda-forge
traitlets                 4.3.3            py36h9f0ad1d_1    conda-forge
twine                     3.1.1                    py36_0    conda-forge
urllib3                   1.25.9                     py_0    conda-forge
vsearch                   2.15.0               he641558_0    bioconda
wcwidth                   0.2.5              pyh9f0ad1d_0    conda-forge
webencodings              0.5.1                      py_1    conda-forge
wheel                     0.34.2                     py_1    conda-forge
xlrd                      1.2.0              pyh9f0ad1d_1    conda-forge
xlsxwriter                1.3.2              pyh9f0ad1d_0    conda-forge
xopen                     0.7.3                      py_0    bioconda
xorg-kbproto              1.0.7             h1de35cc_1002    conda-forge
xorg-libice               1.0.10               h01d97ff_0    conda-forge
xorg-libsm                1.2.3             h01d97ff_1000    conda-forge
xorg-libx11               1.6.9                h0b31af3_0    conda-forge
xorg-libxau               1.0.9                h1de35cc_0    conda-forge
xorg-libxdmcp             1.1.3                h01d97ff_0    conda-forge
xorg-libxext              1.3.4                h01d97ff_0    conda-forge
xorg-libxrender           0.9.10            h01d97ff_1002    conda-forge
xorg-renderproto          0.11.1            h1de35cc_1002    conda-forge
xorg-xextproto            7.3.0             h1de35cc_1002    conda-forge
xorg-xproto               7.0.31            h1de35cc_1007    conda-forge
xz                        5.2.5                h0b31af3_0    conda-forge
zeromq                    4.3.2                h6de7cb9_2    conda-forge
zipp                      3.1.0                      py_0    conda-forge
zlib                      1.2.11            h0b31af3_1006    conda-forge
zstd                      1.4.4                h4b3e974_3    conda-forge
```