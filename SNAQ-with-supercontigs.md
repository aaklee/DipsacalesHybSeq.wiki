We used SNAQ within PhyloNetworks v.0.11.0 (Soltis-Lemus and Ane, 2016) in julia v1.5.3 to assess the likelihoods of strictly bifurcating versus network (hybrid) topologies, following [the tutorials](https://crsl4.github.io/PhyloNetworks.jl/latest/). Because we were mainly interested in introgression events involving *Heptacodium* and the Linnina, we first reduced our supercontig (exon+flanking) gene trees to the 13 most data-rich taxa representing each major clade: 

- *Ilex crenata*
- *Triplostegia glandulifera*
- *Centranthus ruber*
- *Dipelta floribunda* 
- *Morina longifolia*
- *Zabelia dielsii*
- *Lonicera caerulea* 
- *Triosteum himalayanum*
- *Heptacodium miconioides*
- *Symphoricarpos occidentalis*
- *Leycesteria formosa*
- *Weigela florida* and
- *Viburnum vernicosum*

This left us with the 50 gene trees the [`SNAQ` directory](). Then, using Yale's Farnam Cluster for additional compute resources, we created our initial, purely bifurcating network (no hybridization events).

```julia
julia> using Pkg, PhyloNetworks, CSV
julia> astraltree = readTopology("supercontig.pruned.rooted.tre")
julia> genetrees = readMultiTopology("supercontig.pruned.genetrees.rooted.trees")
julia> q,t = countquartetsintrees(genetrees)
julia> df = writeTableCF(q,t)
julia> CSV.write("tableCF.csv", df)
julia> CFDF = readTableCF("tableCF.csv")
julia> net0 = snaq!(astraltree, CFDF, hmax=0, filename="Dipsacales-net0", seed=1234)
MaxNet is (Triosteum_himalayanum,Symphoricarpos_occidentalis,(((Heptacodium_miconioides,(((((Centranthus_ruber,Triplostegia_glandulifera):0.7998810975062484,Morina_longifolia):0.19279106630083853,Dipelta_floribunda):0.23418436943479568,Zabelia_dielsii):1.5604491166295467,(Weigela_florida,(Viburnum_vernicosum,Ilex_crenata):1.1876043696536538):0.6610323678835013):0.6400070669733106):2.3996751814765447,Lonicera_caerulea):0.06235078009633463,Leycesteria_formosa):0.18218172908580454);
with -loglik 1991.4888212493402
```

Using our `net0`, we can build networks with one or more hybridization events.

```julia
julia> net1 = snaq!(net0, CFDF, hmax=1, filename="Dipsacales-net1", seed=1235)
MaxNet is (Triosteum_himalayanum,Symphoricarpos_occidentalis,(((Heptacodium_miconioides,((Weigela_florida,((Viburnum_vernicosum,Ilex_crenata):0.6279453249551997)#H14:1.5227443456739762::0.910851852
3951521):0.978870566015707,((Dipelta_floribunda,(Morina_longifolia,(Triplostegia_glandulifera,(Centranthus_ruber,#H14:0.005429316359301187::0.08914814760484788):0.6947236020658557):0.86654075035109
99):0.21779045248595397):0.27267455458380474,Zabelia_dielsii):2.0472419248486897):0.550943213407125):2.3946255975087234,Lonicera_caerulea):0.06232686069593768,Leycesteria_formosa):0.182196242039247
28);
```

The best scoring `net1`  tree could not be rooted due to the position of the introgression event. We followed the [rerooting guide](https://crsl4.github.io/PhyloNetworks.jl/dev/man/fixednetworkoptim/#Candidate-networks-compatible-with-a-known-outgroup) to see if other networks were close in likelihood and root-compatible.
```julia
julia> file = "Dipsacales-net1.networks"
julia> netlist = readMultiTopology(file)
julia> scoresInString = read(`sed -E 's/.+with -loglik ([0-9]+.[0-9]+).+/\1/' $file`, String)
"1518.94425080696\n1673.986101246603\n12623.6994704311\n13497.27584918563\n13608.813175469\n14777.75810905931\n15385.7362549396\n15762.59958915045\n"
julia> scores = parse.(Float64, split(scoresInString))
8-element Array{Float64,1}:
  1518.94425080696
  1673.986101246603
 12623.6994704311
 13497.27584918563
 13608.813175469
 14777.75810905931
 15385.7362549396
 15762.59958915045
```

We repeated the process allowing two hybridization events.
```julia
with -loglik 1518.94425080696
julia> net2 = snaq!(net0, CFDF, hmax=2, filename="Dipsacales-net2", seed=12346)
MaxNet is (Triosteum_himalayanum,Symphoricarpos_occidentalis,((Leycesteria_formosa)#H14:::0.9511562760161456,(Lonicera_caerulea,(Heptacodium_miconioides,(((Weigela_florida,((Viburnum_vernicosum,Ilex_crenata):0.596726440722693)#H16:1.6040461268822988::0.9109343230836199):0.9786471451635279,(Zabelia_dielsii,(Dipelta_floribunda,(Morina_longifolia,(Triplostegia_glandulifera,(Centranthus_ruber,#H16:9.99061935713384::0.0890656769163801):0.6729944618996265):0.8656035344136424):0.21621193140046396):0.2740930510663099):2.04576949719442):0.0,#H14:::0.04884372398385439):0.5681639810491521):2.9514643233411437):0.10762088062965702):0.12796016748460654);
with -loglik 1453.5148972129834
```

Again, we had to dig into the list of `net2` networks to find a compatible topology. The most likely networks are shown below.

<img src="https://github.com/aaklee/DipsacalesHybSeq/blob/38cfd8f0bd16d28beb85c31e9f234bd85b24a60a/Figures/SNAQ/Appendix_S2.png" width="500">