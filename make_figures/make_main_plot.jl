#=
Make the outcome figures: Fig. 3 (three loci, categorized by mating cue), Fig. 4 (magic cue
sets, categorized by mating preference), Fig. A-1 (one locus) and Fig. A-2 (nine loci).

Each figure is a grid of heatmaps, one per simulation set, showing the outcome type for every
combination of assortative mating strength and hybrid fitness. Each heatmap cell shows the
outcome of repeated runs of that parameter combination (see `make_plot_first_to_three`).

Input: the categorized outcomes in HZAM-J_2D_results_categorized/ (one folder per run,
made by `HZAM.extract_all`). Run from the root of the repository.
Output: figures/<name>.eps and figures/<name>.png.
=#

include("$(dirname(@__DIR__))/HZAM/src/HZAM.jl")
import .HZAM
using JLD2 # needed for saving / loading data in Julia format
using CairoMakie # used for plotting
using Colors

CairoMakie.activate!() # HZAM activates GLMakie when it is loaded

"Colours for the outcome types (1 to 7, in the order returned by `HZAM.categorize`)."
colors = [
	RGB(246 / 255, 154 / 255, 153 / 255),
	RGB(228 / 255, 64 / 255, 32 / 255),
	RGB(166 / 255, 206 / 255, 227 / 255),
	RGB(31 / 255, 120 / 255, 180 / 255),
	RGB(177 / 255, 89 / 255, 40 / 255),
	RGB(0 / 255, 0 / 255, 0 / 255),
	RGB(255 / 255, 255 / 255, 255 / 255),
]

"File names (without extension) of the categorized outcomes for each simulation set."
folders = [
	"no_pleiotropy",
	"low_reject_no_pleiotropy",
	"high_reject_no_pleiotropy",
	"separate_fmt",
	"low_reject_separate_fmt",
	"high_reject_separate_fmt",
	"separate_mmt",
	"separate_hst",
	"full_pleiotropy",
]

"Subplot titles"
names = [
	"No Pleiotropy (NP)",
	"Low Search Cost, NP",
	"High Search Cost, NP",
	"Magic Cue (MC)",
	"Low Search Cost, MC",
	"High Search Cost, MC",
	"Magic Preference",
	"Matching",
	"Full Pleiotropy",
]

"Colour squares for the legend"
group_color = [PolyElement(color = color, strokecolor = :transparent)
			   for color in colors]

"Outcome names for the legend"
labels = ["Bimodal hybrid zone", "Unimodal hybrid zone", "Narrow overlap zone", "Broad overlap zone", "Blended", "Extinction", "Uncategorizable"]

"Hybrid fitness values (rows of the outcome arrays)."
w_hyb_set = [1, 0.98, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.0]

"Assortative mating strengths (columns of the outcome arrays)."
S_AM_set = [1, 3, 10, 30, 100, 300, 1000, Inf]


"""
	make_subplot(output_array::Array{<:Real}, ax::Makie.Axis)

Make a subplot showing the outcome type for every combination of hybrid fitness and
assortative mating strength.

# Arguments
- `output_array::Array{<:Real}`: the outcome type for every parameter combination, indexed
by hybrid fitness (rows, `w_hyb_set`) and assortative mating strength (columns, `S_AM_set`).
- `ax::Makie.Axis`: the axis where the subplot will be placed.
"""
function make_subplot(output_array::Array{<:Real}, ax::Makie.Axis)
	# flip the rows so that hybrid fitness increases up the y axis
	output_array = output_array[end:-1:1, :]

	heatmap!(
		ax,
		output_array',
		colormap = colors,
		colorrange = (1, 7),
	)

	ax.xticks = (collect(1:length(S_AM_set)), [string.(Int.(S_AM_set[1:end-1])); "Inf"])
	ax.yticks = (collect(1:length(w_hyb_set)), string.(reverse(w_hyb_set)))
end

"""
	make_plot_first_to_three(
		outcome_folders::Vector{String},
		set_numbers,
		output_name::String;
		single_row = false,
	)

Make a figure with one subplot per simulation set, showing for each parameter combination
the first outcome type to occur three times, going through the runs in the order of
`outcome_folders`. If no outcome type occurred three times, the cell is shown as
uncategorizable (white).

# Arguments
- `outcome_folders::Vector{String}`: the folders with the categorized outcomes of each run.
- `set_numbers`: the simulation sets to plot (indices into `folders`).
- `output_name::String`: the file name (without extension) of the saved figure.
- `single_row = false`: if true, place the subplots in a single row and label them A–C
(used for Fig. 4, which shows only the magic cue sets).
"""
function make_plot_first_to_three(outcome_folders, set_numbers, output_name; single_row = false)
	first_to_three_outcome_arrays = Vector{<:Any}(undef, 9)

	"Return the first outcome type to occur three times in `categorized_outcomes` (7 if none)."
	function first_to_three(categorized_outcomes)
		occurences = zeros(Int, 6)
		for outcome in categorized_outcomes
			if !ismissing(outcome) && outcome in 1:6
				occurences[outcome] += 1
				if occurences[outcome] == 3
					return outcome
				end
			end
		end
		return 7
	end

	for set in set_numbers
		# load the categorized outcomes of every run that includes this set
		categorized_outcome_arrays = []
		for folder in outcome_folders
			try
				@load "$(folder)/$(folders[set]).JLD2" outcome_array

				push!(categorized_outcome_arrays, outcome_array)
			catch
			end
		end

		first_to_three_outcome_arrays[set] = first_to_three.([getindex.(categorized_outcome_arrays, j) for j in CartesianIndices(categorized_outcome_arrays[end])])
	end

	if !single_row
		f = Figure(size = (1000, 1150), pt_per_unit = 2)
	else
		f = Figure(size = (1000, 500), pt_per_unit = 2)
	end

	g = f[1, 1] = GridLayout()

	panel_letters = ["A", "B", "C", "D", "E", "F", "G", "H", "I"]

	if single_row
		panel_letters = [missing, missing, missing, "A", "B", "C", missing, missing, missing]
	end

	for i in set_numbers
		row = single_row ? 1 : Int(ceil(i / 3))
		col = (i-1)%3+1
		ax = Axis(
			g[row, col],
			xlabel = rich("Assortative mating (", rich("S", font = :italic), subscript("AM"), ")"),
			ylabel = rich("Hybrid fitness (", rich("w", font = :italic), subscript("hyb"), ")"),
			xticklabelrotation = π / 2,
			title = names[i],
			aspect = 1,
			# the grid is hidden behind the heatmap, but its transparent lines are saved as
			# low-resolution images in EPS files, which makes the cell edges uneven
			xgridvisible = false,
			ygridvisible = false,
			xticklabelsize = 18,
			yticklabelsize = 18,
			xlabelsize = 20,
			ylabelsize = 20,
			titlesize = 22,
		)
		make_subplot(first_to_three_outcome_arrays[i], ax)

		Label(
			g[row, col, TopLeft()],
			panel_letters[i],
			fontsize = 28,
			font = :bold,
			padding = (0, 5, 5, 0),
			halign = :left,
			valign = :top,
		)
	end

	# legend (without "Uncategorizable")
	Legend(
		f[2, :],
		group_color[1:6],
		labels[1:6],
		orientation = :horizontal,
		tellheight = true,
		labelsize = 20,
		nbanks = 2,
		labelvalign = :center,
	)
	resize_to_layout!(f)

	display(f)
	save("$(dirname(@__DIR__))/figures/$output_name.eps", f)
	save("$(dirname(@__DIR__))/figures/$output_name.png", f; px_per_unit = 2)
end

# Fig. 3
make_plot_first_to_three(["HZAM-J_2D_results_categorized/mmt_three_loci/Run3_three_loci_$i" for i in 1:11], 1:9, "three_loci_mmt")
# Fig. A-2
make_plot_first_to_three(["HZAM-J_2D_results_categorized/mmt_nine_loci/Run3_nine_loci_$i" for i in 1:10], 1:9, "nine_loci_mmt")
# Fig. A-1
make_plot_first_to_three(["HZAM-J_2D_results_categorized/mmt_one_locus/Run3_one_locus_$i" for i in 1:9], 1:9, "one_locus_mmt")
# Fig. 4
make_plot_first_to_three(["HZAM-J_2D_results_categorized/fmt_three_loci/fmt_clines_three_loci_$i" for i in 1:11], 4:6, "three_loci_fmt"; single_row = true)
