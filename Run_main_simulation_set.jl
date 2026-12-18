using Distributed
interrupt()
rmprocs(20)
addprocs(4)

@everywhere begin
	using Pkg
	Pkg.activate("HZAM")
	Pkg.instantiate()
	Pkg.precompile()
end

@everywhere begin
	include("HZAM/src/HZAM.jl")
	import .HZAM
end

# the simulation outcomes are saved in run_dir
run_name = "NEW_HZAM_RUN"
run_dir = "HZAM-J_2D_results/$run_name"

# setups 6 and 7 (low/high search cost with full pleiotropy) are omitted 
set_numbers = [1, 2, 3, 4, 5, 8, 9, 10, 11]

# run 3 replicates of each simulation setup
for replicate in 1:3
	HZAM.run_HZAM_sets_complete_three_loci("$run_name/replicate_$replicate"; set_numbers)
end


completed = false
global replicate = 4

# continue running simulations until each set of simulation parameters has an outcome 
# type that has occurred 3 times
while !completed
	global completed = HZAM.first_to_three(run_dir, "$run_dir/replicate_$replicate"; set_numbers, categorization_loci = "mmt")
	global replicate += 1
end

# save the data in a condensed format that's easier to work with
HZAM.extract_all(run_dir, "HZAM-J_2D_results_categorized/$run_name"; set_numbers)
