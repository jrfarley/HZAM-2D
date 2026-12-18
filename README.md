# HZAM-2D

Code and data for the paper "Magic traits, search costs, and the persistence of species in 
secondary contact" by Jack Farley and Darren Irwin.

HZAM (Hybrid Zone with Assortative Mating) is an individual-based model of a hybrid zone 
arising from secondary contact between two populations in a two-dimensional range. The 
model is a Julia package in the `HZAM` folder. It was originally written by Darren Irwin and 
expanded upon by Jack Farley.

## Requirements

Julia 1.12. Install the exact package versions used for the paper from the root of the 
repository:

```
julia --project=HZAM -e 'using Pkg; Pkg.instantiate()'
```

## Reproducing the figures

```
julia --project=HZAM make_figures/make_plots.jl
```

This remakes every figure in the paper from the saved results and saves it to `figures/` 
(EPS, plus PDF for Fig. 2 and PNG for the outcome figures). Each script in `make_figures` 
can also be run on its own.

| Figure | Script | Input |
|---|---|---|
| 1 | `make_methods_plot.jl` | `HZAM-J_2D_results/example.jld2` |
| 2 | `make_phenotypes_plot.jl` | `HZAM-J_2D_results/example_outcomes_6000_gen/examples/` |
| 3, 4, A-1, A-2 | `make_main_plot.jl` | `HZAM-J_2D_results_categorized/` (`mmt_three_loci`, `fmt_three_loci`, `mmt_one_locus`, `mmt_nine_loci`) |
| A-3 | `make_search_cost_supplement_plot.jl` | `HZAM-J_2D_results_categorized/supplement/` |

## Rerunning the simulations

Simulations are random (no seed is set), so reruns will differ in detail from the saved 
results. Each full set takes a long time; the scripts run simulations in parallel with 
`Distributed`.

| Script | Produces |
|---|---|
| `Run_main_simulation_set.jl` | Three-locus outcomes (Figs. 3 and 4) |
| `Run_supplementary_one_locus_set.jl` | One-locus outcomes (Fig. A-1) |
| `Run_supplementary_nine_loci_set.jl` | Nine-locus outcomes (Fig. A-2) |
| `Run_supplementary_search_cost_simulation_set.jl` | Search cost outcomes (Fig. A-3) |
| `demo.jl` | The example simulation in Fig. 1 |
| `run_example_sims.jl` | The four example simulations in Fig. 2 |

The run scripts save the full outcome of every simulation in `HZAM-J_2D_results/` (not 
committed, because of its size) and then condense them into the categorized results in 
`HZAM-J_2D_results_categorized/`, which the figures are made from. Each parameter 
combination is run three times, then rerun until one outcome type has occurred three times.

## Repository layout

- `HZAM/`: the HZAM package (`src`), its tests (`test`) and documentation (`docs`).
- `make_figures/`: scripts that make the paper's figures.
- `figures/`: the figures.
- `HZAM-J_2D_results_categorized/`: the categorized outcome of every simulation, one 
  folder per run.
- `HZAM-J_2D_results/`: full simulation outcomes; only the examples used in Figs. 1 and 2 
  are committed.

## Documentation

The documentation for the package is in `HZAM/docs/build` (open `index.html`). It 
describes how the model works and how to run single simulations and sets of simulations. To 
rebuild it:

```
cd HZAM
julia --project=. docs/make.jl
```

To run the package's tests:

```
cd HZAM
julia --project=. -e 'using Pkg; Pkg.test()'
```

## License

MIT; see `LICENSE`.
