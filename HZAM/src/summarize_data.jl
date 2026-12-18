using ColorSchemes
using Colors
using Dates
using JLD2
using LsqFit: curve_fit
using Statistics
using MannKendall

"Compute the mean value of a vector."
mean(itr) = sum(itr) / length(itr)



"The set of hybrid fitnesses (w_hyb) values that will be run"
global w_hyb_set = [1, 0.98, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.0]


"The set of assortative mating strengths (S_AM) values that will be run"
global S_AM_set = [1, 3, 10, 30, 100, 300, 1000, Inf]

"Evenly spaced x coordinates over the range."
global spaced_locations = collect(Float32, 0:0.01:1)

"""
The names of the simulation setups. In the paper, \"separate_mmt\" is the magic preference
setup (the mating cue is separate from the hybrid survival loci), \"separate_fmt\" is the
magic cue setup, \"separate_hst\" is assortative mating by matching with a separate hybrid
survival trait, and \"low_reject\"/\"high_reject\" add a search cost of 1%/5% per rejected male.
"""
global set_names = ["full_pleiotropy", "no_pleiotropy", "separate_mmt", "separate_fmt",
	"separate_hst", "low_reject_full_pleiotropy", "high_reject_full_pleiotropy",
	"low_reject_no_pleiotropy", "high_reject_no_pleiotropy",
	"low_reject_separate_fmt", "high_reject_separate_fmt"]

"""
	JobParams

The parameters for a single simulation run, as passed to [`job`](@ref). The fields match the
arguments of [`run_one_HZAM_sim`](@ref), with `sc` the per-rejection search cost and
`filename` the path where the outcome is saved.
"""
struct JobParams
	w_hyb::Real
	S_AM::Real
	intrinsic_R::Real
	K_total::Int
	max_generations::Int
	total_loci::Int
	female_mating_trait_loci::Union{UnitRange{<:Integer}, Vector{<:Integer}}
	male_mating_trait_loci::Union{UnitRange{<:Integer}, Vector{<:Integer}}
	hybrid_survival_loci::Union{UnitRange{<:Integer}, Vector{<:Integer}}
	survival_fitness_method::String
	sc::Real
	sigma_disp::Real
	run_name::String
	cline_width_loci::String
	mating_preference_type::String
	filename::String
end

"""
	run_HZAM_sets_complete_three_loci(run_name::String;
		set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}} = 1:9,
		w_hyb_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}} = w_hyb_set,
		S_AM_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}} = S_AM_set,
		max_generations::Integer = 1500,
		K_total::Integer = 20000,
		cline_width_loci = "mmt",
	)

Run the main set of simulations with three loci per trait and save the outcomes to 
`HZAM-J_2D_results/<run_name>_three_loci`.

# Arguments

- `run_name::String`: the name of the run, used to name the output folder.
- `set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}}`: which sets to run (the sets 
are full pleiotropy, no pleiotropy, magic cue, magic preference, etc.).
- `w_hyb_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}}`: which w_hyb values to use.
- `S_AM_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}}`: which S_AM values to use.
- `max_generations::Integer`: how many generations to run the simulations for.
- `K_total::Integer`: the carrying capacity of the simulated range.
- `cline_width_loci`: either "mmt" or "fmt"; the trait whose cline width is tracked.
"""
function run_HZAM_sets_complete_three_loci(run_name::String;
	set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}} = 1:9,
	w_hyb_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}} = w_hyb_set,
	S_AM_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}} = S_AM_set,
	max_generations::Integer = 1500,
	K_total::Integer = 20000,
	cline_width_loci = "mmt",
)
	dir = "HZAM-J_2D_results/$(run_name)_three_loci"

	set_names = ["full_pleiotropy", "no_pleiotropy", "separate_mmt", "separate_fmt",
		"separate_hst", "low_reject_full_pleiotropy", "high_reject_full_pleiotropy",
		"low_reject_no_pleiotropy", "high_reject_no_pleiotropy",
		"low_reject_separate_fmt", "high_reject_separate_fmt"]
	total_loci = [6, 12, 9, 9, 9, 6, 6, 9, 9, 9, 9]
	female_mating_trait_loci = [1:3, 4:6, 1:3, 4:6, 4:6, 1:3, 1:3, 4:6, 4:6, 4:6, 4:6]
	male_mating_trait_loci = [1:3, 7:9, 4:6, 1:3, 4:6, 1:3, 1:3, 7:9, 7:9, 1:3, 1:3]
	hybrid_survival_loci = [1:3, 1:3, 1:3, 1:3, 1:3, 1:3, 1:3, 1:3, 1:3, 1:3, 1:3]
	per_reject_cost = [0, 0, 0, 0, 0, 0.01, 0.05, 0.01, 0.05, 0.01, 0.05]


	println("$(nprocs()) threads running")
	@sync @distributed for i in set_numbers
		run_HZAM_set(
			set_names[i],
			total_loci[i],
			female_mating_trait_loci[i],
			male_mating_trait_loci[i],
			hybrid_survival_loci[i],
			per_reject_cost[i],
			w_hyb_set_of_run,
			S_AM_set_of_run,
			dir;
			max_generations,
			K_total,
			cline_width_loci,
		)
		println("--------------------")
		println(string(set_names[i], " completed successfully!"))
		println("--------------------")
	end
end


"""
	run_HZAM_sets_complete_one_locus(run_name;
		set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}} = 1:9,
		w_hyb_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}} = w_hyb_set,
		S_AM_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}} = S_AM_set,
		max_generations::Integer = 1500,
		K_total::Integer = 20000,
	)

Run the main set of simulations with one locus per trait and save the outcomes to 
`HZAM-J_2D_results/<run_name>_one_locus`.

# Arguments

- `run_name`: the name of the run, used to name the output folder.
- `set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}}`: which sets to run (the sets 
are full pleiotropy, no pleiotropy, magic cue, magic preference, etc.).
- `w_hyb_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}}`: which w_hyb values to use.
- `S_AM_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}}`: which S_AM values to use.
- `max_generations::Integer`: how many generations to run the simulations for.
- `K_total::Integer`: the carrying capacity of the simulated range.
"""
function run_HZAM_sets_complete_one_locus(run_name;
	set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}} = 1:9,
	w_hyb_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}} = w_hyb_set,
	S_AM_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}} = S_AM_set,
	max_generations::Integer = 1500,
	K_total::Integer = 20000,
)
	dir = "HZAM-J_2D_results/$(run_name)_one_locus"


	set_names = ["full_pleiotropy", "no_pleiotropy", "separate_mmt", "separate_fmt",
		"separate_hst", "low_reject_full_pleiotropy", "high_reject_full_pleiotropy",
		"low_reject_no_pleiotropy", "high_reject_no_pleiotropy",
		"low_reject_separate_fmt", "high_reject_separate_fmt"]
	total_loci = [2, 4, 3, 3, 3, 2, 2, 3, 3, 3, 3]
	female_mating_trait_loci = [[1], [2], [1], [2], [2], [1], [1], [2], [2], [2], [2]]
	male_mating_trait_loci = [[1], [3], [2], [1], [2], [1], [1], [3], [3], [1], [1]]
	hybrid_survival_loci = [[1], [1], [1], [1], [1], [1], [1], [1], [1], [1], [1]]
	per_reject_cost = [0, 0, 0, 0, 0, 0.01, 0.05, 0.01, 0.05, 0.01, 0.05]

	println("$(nprocs()) threads running")
	@sync @distributed for i in set_numbers
		run_HZAM_set(
			set_names[i],
			total_loci[i],
			female_mating_trait_loci[i],
			male_mating_trait_loci[i],
			hybrid_survival_loci[i],
			per_reject_cost[i],
			w_hyb_set_of_run,
			S_AM_set_of_run,
			dir;
			max_generations,
			K_total,
		)
		println("--------------------")
		println(string(set_names[i], " completed successfully!"))
		println("--------------------")
	end
end

"""
	run_HZAM_sets_complete_nine_loci(run_name;
		set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}} = 1:9,
		w_hyb_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}} = w_hyb_set,
		S_AM_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}} = S_AM_set,
		max_generations::Integer = 1500,
		K_total::Integer = 20000,
		cline_width_loci = "mmt",
	)

Run the main set of simulations with nine loci per trait and save the outcomes to 
`HZAM-J_2D_results/<run_name>_nine_loci`.

# Arguments

- `run_name`: the name of the run, used to name the output folder.
- `set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}}`: which sets to run (the sets 
are full pleiotropy, no pleiotropy, magic cue, magic preference, etc.).
- `w_hyb_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}}`: which w_hyb values to use.
- `S_AM_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}}`: which S_AM values to use.
- `max_generations::Integer`: how many generations to run the simulations for.
- `K_total::Integer`: the carrying capacity of the simulated range.
- `cline_width_loci`: either "mmt" or "fmt"; the trait whose cline width is tracked.
"""
function run_HZAM_sets_complete_nine_loci(run_name;
	set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}} = 1:9,
	w_hyb_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}} = w_hyb_set,
	S_AM_set_of_run::Union{UnitRange{<:Real}, Vector{<:Real}} = S_AM_set,
	max_generations::Integer = 1500,
	K_total::Integer = 20000,
	cline_width_loci = "mmt",
)
	dir = "HZAM-J_2D_results/$(run_name)_nine_loci"
	dir = "HZAM-J_2D_results/$(run_name)_nine_loci"

	set_names = ["full_pleiotropy", "no_pleiotropy", "separate_mmt", "separate_fmt",
		"separate_hst", "low_reject_full_pleiotropy", "high_reject_full_pleiotropy",
		"low_reject_no_pleiotropy", "high_reject_no_pleiotropy",
		"low_reject_separate_fmt", "high_reject_separate_fmt"]
	total_loci = [18, 36, 27, 27, 27, 18, 18, 27, 27, 27, 27]
	female_mating_trait_loci = [1:9, 10:18, 1:9, 10:18, 10:18, 1:9, 1:9, 10:18, 10:18, 10:18, 10:18]
	male_mating_trait_loci = [1:9, 19:27, 10:18, 1:9, 10:18, 1:9, 1:9, 19:27, 19:27, 1:9, 1:9]
	hybrid_survival_loci = [1:9, 1:9, 1:9, 1:9, 1:9, 1:9, 1:9, 1:9, 1:9, 1:9, 1:9]
	per_reject_cost = [0, 0, 0, 0, 0, 0.01, 0.05, 0.01, 0.05, 0.01, 0.05]

	println("$(nprocs()) threads running")
	@sync @distributed for i in set_numbers
		run_HZAM_set(
			set_names[i],
			total_loci[i],
			female_mating_trait_loci[i],
			male_mating_trait_loci[i],
			hybrid_survival_loci[i],
			per_reject_cost[i],
			w_hyb_set_of_run,
			S_AM_set_of_run,
			dir;
			max_generations,
			K_total,
			cline_width_loci,
		)
		println("--------------------")
		println(string(set_names[i], " completed successfully!"))
		println("--------------------")
	end
end

"""
	categorize(outcome; categorization_loci = "mmt")::Integer

Classify a simulation outcome using the trait given by `categorization_loci` ("mmt" for the 
mating cue, "fmt" for the mating preference). Return:

1. bimodal hybrid zone (0.5 ≤ bimodality ≤ 0.95)
2. unimodal hybrid zone (bimodality < 0.5)
3. narrow overlap zone (bimodality > 0.95, overlap < 0.3)
4. broad overlap zone (bimodality > 0.95, overlap ≥ 0.3)
5. blended (see [`is_blended`](@ref))
6. extinction (see [`is_one_species_extinct`](@ref))
7. no outcome (`outcome` is `missing`)
"""
function categorize(outcome; categorization_loci = "mmt")::Integer
	# if there is no simulation outcome return 7 (not one of the 6 outcome types)
	if ismissing(outcome)
		return 7
	end

	loci::Union{UnitRange{<:Integer}, Vector{<:Integer}} = [1]

	if categorization_loci == "fmt"
		loci = outcome.sim_params.female_mating_trait_loci
	else
		loci = outcome.sim_params.male_mating_trait_loci
	end

	# return 6 when one of the initial populations is extinct, 5 when the two populations are blended
	if is_one_species_extinct(outcome; categorization_loci)
		return 6
	elseif is_blended(outcome)
		return 5
	end

	# calculate the proportion of the simulated range occupied by both populations
	overlap = Population.calc_species_overlap(
		outcome.population_data.population,
		0.03,
		0.01,
		loci,
	)[1]

	# calculate the hybrid zone bimodality	
	bimodality = DataAnalysis.calc_bimodality(outcome.population_data, loci)

	# bimodality determines if the simulation outcome is overlap, bimodal, or Unimodal
	# overlap determines if the simulation outcome is narrow overlap or broad overlap
	if bimodality > 0.95
		return overlap < 0.3 ? 3 : 4
	elseif bimodality < 0.5
		return 2
	end

	return 1
end

"""
	is_one_species_extinct(outcome::HZAM.DataAnalysis.OutputData; categorization_loci = "mmt")::Bool

Determine if one parental phenotype has gone extinct: at the end of the simulation, one 
parental phenotype is absent and the other makes up more than half of the population. 
Parental phenotypes are trait values within 0.1 of 0 or 1.
"""
function is_one_species_extinct(outcome; categorization_loci = "mmt")::Bool
	# phenotype_counts stores the number of individuals with each categorization_loci phenotype for each generation
	# num_loci is the number of loci in the trait of interest (as determined by categorization_loci)
	if categorization_loci=="fmt"
		phenotype_counts = outcome.population_tracking_data[1]
		num_loci = length(outcome.sim_params.female_mating_trait_loci)
	else
		phenotype_counts = outcome.population_tracking_data[2]
		num_loci = length(outcome.sim_params.male_mating_trait_loci)
	end

	# phenotype counts at the end of the simulation
	final_phenotype_counts = phenotype_counts[end]

	species_A_proportion = sum(final_phenotype_counts[1:(Integer(floor(0.2*num_loci))+1)])

	species_B_proportion = sum(final_phenotype_counts[(Integer(ceil(1.8*num_loci))+1):length(final_phenotype_counts)])

	return (species_A_proportion == 0 && species_B_proportion > 0.5) || (species_B_proportion == 0 && species_A_proportion>0.5)
end

"""
	is_blended(outcome::HZAM.DataAnalysis.OutputData)::Bool

Determine if a simulation outcome is blended.

An outcome with bimodality > 0.95 is never blended. Otherwise it is blended if the cline 
width ever exceeded 1 (the width of the range), or if a Mann-Kendall test finds an 
increasing trend in the cline width over the measurements from the 11th onward (generations 
550 to 1500 in a 1500-generation run).
"""
function is_blended(outcome)::Bool
	# Simulation outcomes with bimodality>0.95 are not blended. Otherwise they are if the 
	# cline width ever exceeds the width of the simulated range.
	if outcome.bimodality > 0.95
		return false
	elseif maximum(outcome.hybrid_zone_width) > 1
		return true
	end

	# Perform a Mann-Kendall test to determine if the cline width is increasing
	cline_widths = outcome.hybrid_zone_width[11:end]
	test = mk_original_test(cline_widths)

	return test.trend=="increasing"
end


"""
	run_HZAM_set(
		set_name::String,
		total_loci::Int,
		female_mating_trait_loci::Union{UnitRange{<:Integer}, Vector{<:Integer}},
		male_mating_trait_loci::Union{UnitRange{<:Integer}, Vector{<:Integer}},
		hybrid_survival_loci::Union{UnitRange{<:Integer}, Vector{<:Integer}},
		per_reject_cost::Real,
		w_hyb_set::Union{UnitRange{<:Real}, Vector{<:Real}},
		S_AM_set::Union{UnitRange{<:Real}, Vector{<:Real}},
		dir::String;
		intrinsic_R::Real = 1.1, K_total::Int = 20000, max_generations::Int = 1500,
		survival_fitness_method::String = "epistasis", sigma_disp = 0.03,
		cline_width_loci = "mmt",
	)

Run the simulation for every combination of hybrid fitness and assortative mating 
strength and store the outcome of each simulation in a JLD2 file in `dir/set_name`.

# Arguments
- `set_name::String`: the name assigned to the set of simulations.
- `total_loci::Int`: the total number of loci in the genome.
- `female_mating_trait_loci`: the loci specifying the female's mate preference.
- `male_mating_trait_loci`: the loci specifying the male's mating cue.
- `hybrid_survival_loci`: the loci specifying the probability of survival to adulthood.
- `per_reject_cost::Real`: the fitness loss of a female per male rejected (due to search 
time, etc.). Can take values of 0 to 1.
- `w_hyb_set`: the hybrid fitness values to run.
- `S_AM_set`: the assortative mating strengths to run.
- `dir::String`: the parent folder for the output.
- `intrinsic_R::Real=1.1`: the intrinsic growth rate.
- `K_total::Int=20000`: the carrying capacity of the environment.
- `max_generations::Int=1500`: the number of generations that the simulation will run.
- `survival_fitness_method::String="epistasis"`: the method used to calculate the 
probability of survival to adulthood.
- `sigma_disp=0.03`: the standard deviation of the normal distribution determining how far 
offspring will disperse from their mothers.
- `cline_width_loci="mmt"`: either "mmt" or "fmt"; the trait whose cline width is tracked.
"""
function run_HZAM_set(
	set_name::String,
	total_loci::Int,
	female_mating_trait_loci::Union{UnitRange{<:Integer}, Vector{<:Integer}},
	male_mating_trait_loci::Union{UnitRange{<:Integer}, Vector{<:Integer}},
	hybrid_survival_loci::Union{UnitRange{<:Integer}, Vector{<:Integer}},
	per_reject_cost::Real,
	w_hyb_set::Union{UnitRange{<:Real}, Vector{<:Real}},
	S_AM_set::Union{UnitRange{<:Real}, Vector{<:Real}},
	dir::String;
	intrinsic_R::Real = 1.1, K_total::Int = 20000, max_generations::Int = 1500,
	survival_fitness_method::String = "epistasis", sigma_disp = 0.03,
	cline_width_loci = "mmt",
)
	dir = mkpath(string(dir, "/", set_name))

	# Loop through the different simulation sets
	for i in eachindex(w_hyb_set)
		for j in eachindex(S_AM_set)
			w_hyb = w_hyb_set[i]
			S_AM = S_AM_set[j]

			run_name =
				string(
					"HZAM_simulation_run_gen", max_generations, "_SC",
					per_reject_cost, "_Whyb", w_hyb, "_SAM", S_AM,
				)

			println("Beginning: $run_name")
			# run one simulation by calling the function defined above:
			outcome = run_one_HZAM_sim(
				w_hyb,
				S_AM,
				intrinsic_R;
				K_total,
				max_generations,
				total_loci,
				female_mating_trait_loci,
				male_mating_trait_loci,
				hybrid_survival_loci,
				survival_fitness_method,
				per_reject_cost,
				sigma_disp,
				do_plot = false,
				run_name = run_name,
				cline_width_loci,
			)
			println("Ending: $run_name")

			if !isnothing(outcome)
				run_name_full_gen =
					string(
						"HZAM_simulation_run_gen", max_generations, "_SC",
						per_reject_cost, "_Whyb", w_hyb, "_SAM", S_AM,
					)
				filename = string(dir, "/", run_name_full_gen, ".jld2")
				@save filename outcome
			end
		end # of S_AM loop
	end # of w_hyb loop   
end

"""
	job(params::JobParams)

Run one simulation with the given parameters and save the outcome to `params.filename`.
"""
function job(params::JobParams)
	println("Beginning: $(params.run_name)")
	# run one simulation by calling the function defined above:
	outcome = run_one_HZAM_sim(
		params.w_hyb,
		params.S_AM,
		params.intrinsic_R;
		params.K_total,
		params.max_generations,
		params.total_loci,
		params.female_mating_trait_loci,
		params.male_mating_trait_loci,
		params.hybrid_survival_loci,
		params.survival_fitness_method,
		per_reject_cost = params.sc,
		params.sigma_disp,
		do_plot = false,
		params.run_name,
		params.cline_width_loci,
		params.mating_preference_type,
	)
	println("Ending: $(params.run_name)")

	if !isnothing(outcome)
		@save params.filename outcome
	end
end




"""
	read_directory(dir::String, set::String)

Load the simulation outcomes for the given simulation set (e.g. "full_pleiotropy") from 
every run folder in the given directory. Return one outcome array per run folder (see 
[`load_from_folder`](@ref)).
"""
function read_directory(dir::String, set::String)
	input_folders = readdir(dir, join = true)
	outcome_arrays = []
	for folder in input_folders
		try
			push!(outcome_arrays, load_from_folder("$(folder)/$(set)"))
		catch
		end
	end
	return outcome_arrays
end

"""
	load_from_folder(dir::String)

Load the data from each simulation output file stored in the given directory into an array 
organized by hybrid fitness and assortative mating strength.
"""
function load_from_folder(dir::String)
	outcome_array = Array{Union{DataAnalysis.OutputData, Missing}, 2}(
		undef, length(w_hyb_set), length(S_AM_set),
	)
	for i in eachindex(outcome_array)
		outcome_array[i] = missing
	end
	try
		files = readdir(dir)
		for file in files
			path = string(dir, "/", file)
			if occursin(".jld2", path)
				@load path outcome

				println(outcome.sim_params)

				if outcome.sim_params.S_AM in S_AM_set
					outcome_array[
						indexin(outcome.sim_params.w_hyb, w_hyb_set)[1],
						indexin(outcome.sim_params.S_AM, S_AM_set)[1],
					] = outcome
				end
			end
		end
	catch
	end
	return outcome_array
end

"""
	calc_extinction_frequencies()

Count how many of the first three runs (`Run3_three_loci_1` to `_3` in 
`HZAM-J_2D_results_categorized/mmt_three_loci`) ended in extinction, for every simulation 
setup and parameter combination. Return the totals as an array indexed by hybrid fitness 
(rows, `w_hyb_set`) and assortative mating strength (columns, `S_AM_set`). Used for the 
extinction frequencies reported in the paper.
"""
function calc_extinction_frequencies()
	extinctions_array = Array{Integer, 2}(
		undef, length(w_hyb_set), length(S_AM_set),
	)

	for j in eachindex(extinctions_array)
		extinctions_array[j]=0
	end

	for i in 1:3
		source_dir = "HZAM-J_2D_results_categorized/mmt_three_loci/Run3_three_loci_$i"
		files = readdir(source_dir)

		for file in files
			path = string(source_dir, "/", file)
			@load path outcome_array
			for j in eachindex(extinctions_array)
				if ismissing(outcome_array[j])
					continue
				end
				categorized_outcome = Integer(outcome_array[j])
				if outcome_array[j] == 6
					extinctions_array[j] += 1
				end
			end
		end
	end

	return extinctions_array
end

"""
	extract_data(source_folder::String, source_setup::String, output_folder::String, categorization_loci::String)

Load all of the simulation outcomes in a folder and condense the data by removing anything 
not used in the paper. Saves `outcome_array` (the category from [`categorize`](@ref)), 
`parameters_array`, `overlap_array`, and `bimodality_array`, each indexed by hybrid fitness 
(rows, `w_hyb_set`) and assortative mating strength (columns, `S_AM_set`), to 
`output_folder/source_setup.JLD2`.

# Arguments
- `source_folder::String`: the folder where the simulation outcomes are stored
- `source_setup::String`: the simulation setup of interest (e.g. "no_pleiotropy")
- `output_folder::String`: where the output is to be stored
- `categorization_loci::String`: whether mmt or fmt is used for categorizing outcomes
"""
function extract_data(source_folder::String, source_setup::String, output_folder::String, categorization_loci::String)
	source_dir = string(source_folder, "/", source_setup)
	files=[]
	try
		files = readdir(source_dir)
	catch
		return
	end
	outcome_array = Array{Integer, 2}(
		undef, length(w_hyb_set), length(S_AM_set),
	)
	parameters_array = Array{Union{DataAnalysis.SimParams, Missing}, 2}(
		undef, length(w_hyb_set), length(S_AM_set),
	)
	overlap_array = Array{Union{<:Real, Missing}, 2}(
		undef, length(w_hyb_set), length(S_AM_set),
	)
	bimodality_array = Array{Union{<:Real, Missing}, 2}(
		undef, length(w_hyb_set), length(S_AM_set),
	)
	for i in eachindex(outcome_array)
		outcome_array[i] = 7
		parameters_array[i] = missing
		overlap_array[i] = missing
		bimodality_array[i] = missing
	end
	for file in files
		path = string(source_dir, "/", file)
		if occursin(".jld2", path)
			@load path outcome

			if categorization_loci == "fmt"
				loci = outcome.sim_params.female_mating_trait_loci
			else
				loci = outcome.sim_params.male_mating_trait_loci
			end

			outcome_array[
				indexin(outcome.sim_params.w_hyb, w_hyb_set)[1],
				indexin(outcome.sim_params.S_AM, S_AM_set)[1],
			] = categorize(outcome; categorization_loci)
			parameters_array[
				indexin(outcome.sim_params.w_hyb, w_hyb_set)[1],
				indexin(outcome.sim_params.S_AM, S_AM_set)[1],
			] = outcome.sim_params
			overlap_array[
				indexin(outcome.sim_params.w_hyb, w_hyb_set)[1],
				indexin(outcome.sim_params.S_AM, S_AM_set)[1],
			] = HZAM.Population.calc_species_overlap(
				outcome.population_data.population,
				0.03,
				0.01,
				loci,
			)[1]
			bimodality_array[
				indexin(outcome.sim_params.w_hyb, w_hyb_set)[1],
				indexin(outcome.sim_params.S_AM, S_AM_set)[1],
			] = HZAM.DataAnalysis.calc_bimodality(outcome.population_data, loci)
		end
	end
	results_folder = mkpath(output_folder)
	@save string(results_folder, "/", source_setup, ".JLD2") outcome_array parameters_array overlap_array bimodality_array
end

"""
	extract_search_cost_data(
		source_folder::String,
		source_setup::String,
		output_folder::String,
		categorization_loci::String;
		sc_set = [0.0, 0.001, 0.003, 0.01, 0.02, 0.05, 0.1],
		S_AM_set = [3, 10, 30, 100, 300, 1000],
	)

Like [`extract_data`](@ref), but for simulation sets that vary the search cost instead of 
the hybrid fitness (as in the search cost supplement). The saved arrays are indexed by 
search cost (rows, `sc_set`) and assortative mating strength (columns, `S_AM_set`).

# Arguments
- `source_folder::String`: the folder where the simulation outcomes are stored
- `source_setup::String`: the simulation setup of interest (e.g. "multivariate_preference_w_hyb_09_1")
- `output_folder::String`: where the output is to be stored
- `categorization_loci::String`: whether mmt or fmt is used for categorizing outcomes
- `sc_set`: the search costs (per rejected male) used in the simulation set
- `S_AM_set`: the assortative mating strengths used in the simulation set
"""
function extract_search_cost_data(
	source_folder::String,
	source_setup::String,
	output_folder::String,
	categorization_loci::String;
	sc_set = [0.0, 0.001, 0.003, 0.01, 0.02, 0.05, 0.1],
	S_AM_set = [3, 10, 30, 100, 300, 1000],
)
	source_dir = string(source_folder, "/", source_setup)
	files = readdir(source_dir)

	outcome_array = fill!(Array{Integer, 2}(undef, length(sc_set), length(S_AM_set)), 7)
	parameters_array = Array{Union{DataAnalysis.SimParams, Missing}, 2}(
		missing, length(sc_set), length(S_AM_set),
	)
	overlap_array = Array{Union{Real, Missing}, 2}(missing, length(sc_set), length(S_AM_set))
	bimodality_array = Array{Union{Real, Missing}, 2}(missing, length(sc_set), length(S_AM_set))

	for file in files
		path = string(source_dir, "/", file)
		if occursin(".jld2", path)
			@load path outcome

			if categorization_loci == "fmt"
				loci = outcome.sim_params.female_mating_trait_loci
			else
				loci = outcome.sim_params.male_mating_trait_loci
			end

			i = indexin(outcome.sim_params.per_reject_cost, sc_set)[1]
			j = indexin(outcome.sim_params.S_AM, S_AM_set)[1]
			if isnothing(i) || isnothing(j)
				continue # parameter combination not in the requested sets
			end

			outcome_array[i, j] = categorize(outcome; categorization_loci)
			parameters_array[i, j] = outcome.sim_params
			overlap_array[i, j] = Population.calc_species_overlap(
				outcome.population_data.population,
				0.03,
				0.01,
				loci,
			)[1]
			bimodality_array[i, j] = DataAnalysis.calc_bimodality(outcome.population_data, loci)
		end
	end
	results_folder = mkpath(output_folder)
	@save string(results_folder, "/", source_setup, ".JLD2") outcome_array parameters_array overlap_array bimodality_array
end

"""
	extract_all(source_dir::String, output_dir::String; set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}} = 1:9, categorization_loci = "mmt")

Condense all of the simulation results data into a format easier to work with.

# Arguments
- `source_dir::String`: the directory storing the simulation outcomes
- `output_dir::String`: the output directory to be created
- `set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}} = 1:9`: the simulation setups used
- `categorization_loci = "mmt"`: the loci used to categorize simulation outcomes (either "fmt" or "mmt")
"""
function extract_all(source_dir::String, output_dir::String; set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}} = 1:9, categorization_loci = "mmt")
	input_folders = readdir(source_dir)
	for folder in input_folders
		for set in set_numbers
			try
				extract_data("$(source_dir)/$folder", set_names[set], "$(output_dir)/$folder", categorization_loci)
			catch
			end
		end
	end
end

"""
	first_to_three(source_dir::String, output_dir::String; set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}} = 1:9, categorization_loci = "mmt")

For each parameter combination, check whether any outcome type has occurred at least three 
times across the runs in `source_dir`. Run one more simulation for every combination where 
none has, saving the outcomes to `output_dir`. Return true if every combination already 
had an outcome type occurring three times. Saved outcomes do not record the mating 
preference type or survival fitness method, so new runs use the defaults ("additive" and 
"epistasis").

# Arguments
- `source_dir::String`: the directory storing the simulation outcomes
- `output_dir::String`: the output directory to be created
- `set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}} = 1:9`: the simulation setups used
- `categorization_loci = "mmt"`: the loci used to categorize simulation outcomes (either "fmt" or "mmt")
"""
function first_to_three(source_dir::String, output_dir::String; set_numbers::Union{UnitRange{<:Integer}, Vector{<:Integer}} = 1:9, categorization_loci = "mmt")
	completed = true

	w_hyb_set = [1, 0.98, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.0]

	S_AM_set = [1, 3, 10, 30, 100, 300, 1000, Inf]

	# Return the first outcome type to occur three times in `outcomes` (7 if none). Here it
	# only matters whether some type has occurred three times, which decides whether another
	# run is needed; the figures use the same rule to choose the outcome shown.
	function first_to_three(outcomes)
		occurences = zeros(Int, 6)
		for outcome in outcomes
			if !ismissing(outcome) && outcome in 1:6
				occurences[outcome] += 1
				if occurences[outcome] == 3
					return outcome
				end
			end
		end
		return 7
	end

	for set_number in set_numbers
		println(set_names[set_number])
		outcome_arrays = HZAM.read_directory(source_dir, set_names[set_number])

		categorized_outcome_arrays = [categorize.(outcome_array; categorization_loci) for outcome_array in outcome_arrays]


		first_to_three_outcome_array = first_to_three.([getindex.(categorized_outcome_arrays, i) for i in CartesianIndices(outcome_arrays[1])])

		indices = findall(x->x==7, first_to_three_outcome_array)
		# skip parameter combinations with no saved runs (their parameters are unknown)
		filter!(i -> any(a -> !ismissing(a[i]), outcome_arrays), indices)

		println(indices)
		if length(indices) > 0
			completed = false
		end

		results_folder = mkpath("$(output_dir)/$(set_names[set_number])")
		@sync @distributed for i in indices
			w_hyb = w_hyb_set[i[1]]
			S_AM = S_AM_set[i[2]]

			# use the parameters of any saved run for this parameter combination
			sample = first(skipmissing(getindex.(outcome_arrays, Ref(i))))

			run_name =
				string(
					"HZAM_simulation_run_gen", sample.sim_params.max_generations, "_SC",
					sample.sim_params.per_reject_cost, "_Whyb", sample.sim_params.w_hyb,
					"_SAM", sample.sim_params.S_AM,
				)


			println("Beginning: $run_name")
			# run one simulation by calling the function defined above:
			outcome = HZAM.run_one_HZAM_sim(
				w_hyb,
				S_AM,
				sample.sim_params.intrinsic_R;
				K_total = sample.sim_params.K_total,
				max_generations = sample.sim_params.max_generations,
				total_loci = sample.sim_params.total_loci,
				female_mating_trait_loci = sample.sim_params.female_mating_trait_loci,
				male_mating_trait_loci = sample.sim_params.male_mating_trait_loci,
				hybrid_survival_loci = sample.sim_params.hybrid_survival_loci,
				per_reject_cost = sample.sim_params.per_reject_cost,
				sigma_disp = sample.sim_params.sigma_disp,
				do_plot = false,
				cline_width_loci = categorization_loci,
			)
			println("Ending: $run_name")

			if !isnothing(outcome)
				run_name_full_gen =
					string(
						"HZAM_simulation_run_gen", sample.sim_params.max_generations, "_SC",
						sample.sim_params.per_reject_cost, "_Whyb", sample.sim_params.w_hyb,
						"_SAM", sample.sim_params.S_AM,
					)
				filename = string(results_folder, "/", run_name_full_gen, ".jld2")
				@save filename outcome
			end
		end
	end

	return completed
end
