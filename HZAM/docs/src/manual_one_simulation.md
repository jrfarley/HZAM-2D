# Running one simulation

To run a single simulation use [`HZAM.run_one_HZAM_sim`](@ref):

```julia
outcome = HZAM.run_one_HZAM_sim(w_hyb, S_AM, intrinsic_R; keyword arguments...)
```

The three positional arguments are the hybrid fitness (`w_hyb`, between 0 and 1), the 
strength of assortative mating (`S_AM`: how many times more likely a female is to accept a 
male of her own type than one of the other parental type; 1 is random mating and `Inf` is 
complete assortative mating) and the intrinsic growth rate (`intrinsic_R`, 1.1 in the 
paper). Everything else is set with keyword arguments; see 
[`HZAM.run_one_HZAM_sim`](@ref) for the full list and defaults.

## How the simulation works

The range is the unit square, divided into a 10 × 10 grid of zones that are used to find 
nearby individuals quickly. The simulation starts with `K_total` individuals spread evenly 
over the range: those in the left half are homozygous for allele 0 at every locus and those 
in the right half are homozygous for allele 1.

Each generation:
1. Each female's expected number of offspring is calculated from the local population 
   density (Beverton–Holt growth; see [`HZAM.Population.calc_growth_rates`](@ref)).
2. Each female is presented with males in order of distance and accepts each with a 
   probability that depends on how well his mating cue matches her mating preference (see 
   [`HZAM.Mating.calc_match_strength`](@ref)). If no male is left within the search radius, 
   the radius widens. A female who has rejected more than 100 males stops searching and 
   does not reproduce.
3. The number of offspring is drawn from a Poisson distribution whose mean is reduced by 
   the search cost: `(1 - per_reject_cost)^rejects`.
4. Each offspring receives one randomly chosen allele at each locus from each parent.
5. Each offspring survives to adulthood with a probability that depends on its genotype at 
   the hybrid survival loci and on `w_hyb` (see 
   [`HZAM.Population.calc_survival_fitness_epistasis`](@ref)).
6. Surviving offspring disperse from their mother's location (normally distributed 
   distance with standard deviation `sigma_disp`, in a random direction).
7. The parent generation is replaced by the offspring.

Every 50 generations the cline width of the trait chosen by `cline_width_loci` is measured.

## Genetic architecture

The loci encoding each trait are set with `female_mating_trait_loci` (mating preference), 
`male_mating_trait_loci` (mating cue) and `hybrid_survival_loci`, out of `total_loci` loci. 
Loci shared by two traits are pleiotropic, and loci not used by any trait are neutral. The 
three-locus sets in the paper used:

| Setup | `total_loci` | Preference | Cue | Hybrid survival |
|---|---|---|---|---|
| No pleiotropy | 12 | `4:6` | `7:9` | `1:3` |
| Magic cue | 9 | `4:6` | `1:3` | `1:3` |
| Magic preference | 9 | `1:3` | `4:6` | `1:3` |
| Matching | 9 | `4:6` | `4:6` | `1:3` |
| Full pleiotropy | 6 | `1:3` | `1:3` | `1:3` |

Set `mating_preference_type = "multivariate"` to pair each preference locus with a cue 
locus (see [`HZAM.Mating.calc_match_strength_multivariate`](@ref)).

## Watching the simulation as it runs

With `do_plot = true` (the default) a window shows the location and mating cue of every 
individual, updated every `plot_int` generations. With `gene_plot = true` the window instead 
shows histograms of the phenotypes for each trait. Set `do_plot = false` when running 
simulations in bulk. `save_plot = true` also saves each frame as a PNG named by generation, 
in `HZAM-J_2D_results/plots/population` (or `HZAM-J_2D_results/plots/phenotypes` with 
`gene_plot = true`). Frames from a later run overwrite those of an earlier one.

## Simulation output

[`HZAM.run_one_HZAM_sim`](@ref) returns an [`HZAM.DataAnalysis.OutputData`](@ref) with the 
simulation parameters, the final population (locations and genotypes), the cline widths 
measured every 50 generations, the final population overlap and bimodality, and the 
proportion of each mating preference and mating cue phenotype in every generation. Use 
[`HZAM.categorize`](@ref) to classify the outcome.

The output is not saved automatically. To save it, use the JLD2 package:

```julia
using JLD2
using HZAM

# magic cue, w_hyb = 0.9, S_AM = 10, 5% search cost
outcome = HZAM.run_one_HZAM_sim(
    0.9, 10, 1.1;
    total_loci = 9,
    female_mating_trait_loci = 4:6,
    male_mating_trait_loci = 1:3,
    hybrid_survival_loci = 1:3,
    per_reject_cost = 0.05,
    do_plot = false,
)

HZAM.categorize(outcome) # 1 to 6, see HZAM.categorize

@save "magic_cue.jld2" outcome
```
