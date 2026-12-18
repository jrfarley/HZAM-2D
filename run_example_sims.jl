# Run the four example simulations shown in Fig. 2 (6,000 generations each) and save them to 
# HZAM-J_2D_results/example_outcomes_6000_gen/. Simulations are random (no seed is set), so 
# new runs will differ from the ones used in the paper, which are included in the repository 
# in HZAM-J_2D_results/example_outcomes_6000_gen/examples/.

include("HZAM/src/HZAM.jl")
import .HZAM
using JLD2 # needed for saving / loading data in Julia format

# Each entry: (hybrid_survival_loci, per_reject_cost, output_filename)
configs = [
	(7:9, 0.0, "no_pleiotropy.jld2"),
	(7:9, 0.05, "no_pleiotropy_search_cost.jld2"),
	(4:6, 0.0, "magic_cue.jld2"), # hybrid survival loci = mating cue loci
	(4:6, 0.05, "magic_cue_search_cost.jld2"),
]

mkpath("HZAM-J_2D_results/example_outcomes_6000_gen")

for (hybrid_survival_loci, per_reject_cost, filename) in configs
	outcome = HZAM.run_one_HZAM_sim(0.9, 10, 1.1; # hybrid fitness; assortative mating 
		# strength; intrinsic growth rate
		K_total = 20000, max_generations = 6000,
		do_plot = false,
		total_loci = 9,
		female_mating_trait_loci = 1:3,
		male_mating_trait_loci = 4:6,
		hybrid_survival_loci,
		per_reject_cost,
		sigma_disp = 0.03,
		sigma_comp = 0.01,
	)

	@save "HZAM-J_2D_results/example_outcomes_6000_gen/$filename" outcome
end
