# Running a simulation set

To run one simulation for every combination of hybrid fitness and assortative mating 
strength use [`HZAM.run_HZAM_set`](@ref). For example, the magic cue set with three loci per 
trait and a 1% search cost:

```julia
using HZAM

HZAM.run_HZAM_set(
    "low_reject_separate_fmt", # set name
    9,                         # total loci
    4:6,                       # mating preference loci
    1:3,                       # mating cue loci
    1:3,                       # hybrid survival loci
    0.01,                      # search cost per rejected male
    HZAM.w_hyb_set,            # hybrid fitness values
    HZAM.S_AM_set,             # assortative mating strengths
    "HZAM-J_2D_results/my_run",
)
```

The outcome of each simulation is saved as a JLD2 file in `HZAM-J_2D_results/my_run/<set 
name>`. `HZAM.w_hyb_set` and `HZAM.S_AM_set` are the values used in the paper (13 hybrid 
fitness values from 0 to 1 and `S_AM` = 1, 3, 10, 30, 100, 300, 1000 and `Inf`).

The nine sets in the paper can be run together with 
[`HZAM.run_HZAM_sets_complete_three_loci`](@ref) (or the one-locus and nine-locus 
versions), which saves them to `HZAM-J_2D_results/<run name>_three_loci`. Running several 
of these with different run names gives the replicate runs.

## Working with the output

Load every outcome in a set folder into a matrix (hybrid fitness × assortative mating 
strength) with [`HZAM.load_from_folder`](@ref), and classify each outcome with 
[`HZAM.categorize`](@ref):

```julia
outcome_array = HZAM.load_from_folder("HZAM-J_2D_results/my_run/low_reject_separate_fmt")

categories = HZAM.categorize.(outcome_array) # 7 where an outcome is missing
```

The full outcomes are large, so for the figures they are condensed with 
[`HZAM.extract_all`](@ref), which saves the categories, overlaps and bimodalities of every 
set in a run (use [`HZAM.extract_search_cost_data`](@ref) for sets that vary the search 
cost instead of the hybrid fitness). The paper shows, for each parameter combination, the 
first outcome type to occur three times across replicate runs; 
[`HZAM.first_to_three`](@ref) runs another replicate for every parameter combination that 
does not yet have one.
