# HZAM.jl

HZAM (Hybrid Zone with Assortative Mating) is an individual-based model of a hybrid zone 
arising from secondary contact between two populations in a two-dimensional range. It was 
used for the paper "Magic traits, search costs, and the persistence of species in secondary 
contact" (Farley and Irwin).

## Package features
- Simulate secondary contact with any combination of hybrid fitness, assortative mating 
  strength, mate search cost, and dispersal distance.
- Choose the genetic architecture: which loci encode the mating preference, the mating cue 
  and hybrid survival (so that any of these traits can be pleiotropic, e.g. magic cues and 
  magic preferences), and whether the preference loci act additively or are paired with the 
  cue loci (multivariate preference).
- Measure cline width over time, bimodality and population overlap, and record the 
  frequency of each mating trait phenotype every generation.
- Categorize simulation outcomes (bimodal or unimodal hybrid zone, narrow or broad overlap 
  zone, blending, or extinction).
- Watch the population while a simulation runs.

## Getting started

From the root of the repository, start Julia with the package's environment and load it:

```julia
julia --project=HZAM

julia> using HZAM
```

See [Running one simulation](@ref) and [Running a simulation set](@ref) for examples. The 
scripts used to make the paper's figures are in the `make_figures` folder of the repository.
