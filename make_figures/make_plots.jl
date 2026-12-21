#=
Generate every figure in the paper from the saved simulation outcomes.

Run from the root of the repository:

	julia --project=HZAM make_figures/make_plots.jl

Each script can also be run on its own. Figures are saved to `figures/`.
=#

# Figure 1: example cline fits (figures/methods_fig.eps)
include("make_methods_plot.jl")

# Figure 2: four example simulations (figures/phenotypes_over_time.eps)
include("make_phenotypes_plot.jl")

# Figures 3, 4, A-1 and A-2: outcomes for every parameter combination
# (figures/three_loci_mmt, three_loci_fmt, one_locus_mmt and nine_loci_mmt)
include("make_main_plot.jl")

# Figure A-3: outcomes with varying search costs (figures/search_cost_supplement)
include("make_search_cost_supplement_plot.jl")
