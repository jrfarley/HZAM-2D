# Run the example simulation shown in Fig. 1 and save it to HZAM-J_2D_results/example.jld2.
# Simulations are random (no seed is set), so a new run will differ slightly from the one 
# used in the paper, which is included in the repository.

include("HZAM/src/HZAM.jl")

import .HZAM
using JLD2 # needed for saving / loading data in Julia format

outcome = HZAM.run_one_HZAM_sim(0.9, 1, 1.1; # hybrid fitness; assortative mating strength; 
	# intrinsic growth rate
	K_total = 20000, max_generations = 100,
	do_plot = true, plot_int = 10,
	total_loci = 3,
	female_mating_trait_loci = 1:3,
	male_mating_trait_loci = 1:3,
	hybrid_survival_loci = 1:3,
	per_reject_cost = 0.0,
	sigma_disp = 0.03,
	sigma_comp = 0.01,
	gene_plot = false,
	cline_width_loci = "mmt",
	mating_preference_type = "additive",
)


@save "HZAM-J_2D_results/example.jld2" outcome
