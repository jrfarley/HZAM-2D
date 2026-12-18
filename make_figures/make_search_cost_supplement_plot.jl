#=
Make Fig. A-3: outcomes of simulations with varying search costs and assortative mating
strengths for three genetic architectures (rows A–C), at hybrid fitness 1 (left) and 0.9
(right). Each cell is a pie chart of the outcome types of four simulations.

Input: the categorized outcomes in HZAM-J_2D_results_categorized/supplement/ (made by
`HZAM.extract_search_cost_data`), named <set>_<run number>.JLD2. Run from the root of the
repository.
Output: figures/search_cost_supplement.eps and figures/search_cost_supplement.png.
=#

include("$(dirname(@__DIR__))/HZAM/src/HZAM.jl")
import .HZAM
using JLD2
using CairoMakie # used for plotting
using Colors

CairoMakie.activate!() # HZAM activates GLMakie when it is loaded

"Colours for outcome types 1 to 6 (in the order returned by `HZAM.categorize`)."
colors = [
	RGB(246 / 255, 154 / 255, 153 / 255),
	RGB(228 / 255, 64 / 255, 32 / 255),
	RGB(166 / 255, 206 / 255, 227 / 255),
	RGB(31 / 255, 120 / 255, 180 / 255),
	RGB(177 / 255, 89 / 255, 40 / 255),
	RGB(0 / 255, 0 / 255, 0 / 255),
]

"Assortative mating strengths (columns of each panel)."
S_AM_set = [3, 10, 30, 100, 300, 1000]

"Search costs per rejected male of the rows in the stored outcome arrays."
stored_sc_set = [0, 0.001, 0.003, 0.01, 0.02, 0.05, 0.1]

"Search costs per rejected male shown in the figure (rows of each panel)."
sc_set = [0.001, 0.003, 0.01, 0.02, 0.05, 0.1]

"""
	load_four_outcomes(index::CartesianIndex, path::String)

Return the outcome types of the first four runs (files `path_1.JLD2` to `path_8.JLD2`) that
have an outcome for the parameter combination at `index`.
"""
function load_four_outcomes(index, path)
	j = 1
	outcomes = Array{Integer}(undef, 4)

	for i in 1:8
		filename = string(path, "_", i, ".JLD2")
		try
			@load filename outcome_array
			outcome = outcome_array[index]
			if outcome != 7
				outcomes[j] = outcome
				j += 1
			end
		catch
		end
		if j > 4
			break
		end
	end

	if j <= 4
		println("Fewer than four outcomes for $path at $index")
	end

	return outcomes
end

"""
	load_set(path::String)

Return a matrix (`sc_set` × `S_AM_set`) with the four outcome types for each parameter
combination of the simulation set at `path`.
"""
function load_set(path)
	rows = indexin(sc_set, stored_sc_set) # rows of the stored arrays to plot
	[load_four_outcomes(CartesianIndex(rows[i], j), path) for i in 1:length(sc_set), j in 1:length(S_AM_set)]
end

"""
	subplot(path::String, gl::Makie.GridLayout)

Draw a grid of pie charts showing the outcome types for the simulation set at `path`, with
search cost on the y axis and assortative mating strength on the x axis.
"""
function subplot(path, gl)
	grid_data = load_set(path)

	for i in 1:length(sc_set), j in 1:length(S_AM_set)
		ax = Axis(gl[i, j],
			xgridvisible = false, ygridvisible = false,
			aspect = DataAspect(),
		)

		data = grid_data[i, j]

		# proportion of runs with each outcome type
		counts = [count(==(k), data) for k in 1:6]
		fracs = counts ./ sum(counts)

		pie!(
			ax,
			fracs,
			color = colors,
		)
		hidedecorations!(ax)  # hide the ticks, grid and labels
		hidespines!(ax)  # hide the frame
	end

	for i in 1:length(sc_set)
		Label(gl[i, 0], "$(sc_set[i]*100)", tellwidth = false, fontsize = 18)
	end
	for i in 1:length(S_AM_set)
		Label(gl[length(sc_set)+1, i], "$(S_AM_set[i])", tellwidth = false, fontsize = 18)
	end

	Label(gl[1:length(sc_set), -1], "Search cost (%)", rotation = pi/2, tellwidth = false, fontsize = 20)
	colsize!(gl, -1, 15)

	colsize!(gl, 0, 30)

	for i in 1:length(S_AM_set)
		colsize!(gl, i, 30)
	end
	for i in 1:length(sc_set)
		rowsize!(gl, i, 30)
	end

	Label(gl[length(sc_set)+2, 1:length(S_AM_set)], rich("Assortative mating (", rich("S", font = :italic), subscript("AM"), ")"), tellwidth = false, fontsize = 20)

	rowgap!(gl, 10)
	colgap!(gl, 10)
end

"""
	make_plot()

Make Fig. A-3 and save it to the figures folder.
"""
function make_plot()
	# simulation sets for each panel, in the order A (w_hyb = 1), A (w_hyb = 0.9), B, B, C, C
	paths = [
		"HZAM-J_2D_results_categorized/supplement/three_mmt_one_fmt_w_hyb_1",
		"HZAM-J_2D_results_categorized/supplement/three_mmt_one_fmt_w_hyb_09",
		"HZAM-J_2D_results_categorized/supplement/one_mmt_three_fmt_replicate",
		"HZAM-J_2D_results_categorized/supplement/one_mmt_three_fmt_w_hyb_09",
		"HZAM-J_2D_results_categorized/supplement/multivariate_replicate",
		"HZAM-J_2D_results_categorized/supplement/multivariate_preference_w_hyb_09",
	]

	set_theme!(
		Theme(
			Axis = (
				xticklabelsize = 18,
				yticklabelsize = 18,
				xlabelsize = 20,
				ylabelsize = 20,
				titlesize = 22,
			),
		),
	)

	fig = Figure(size = (1450, 1150), figure_padding = (10, 80, 10, 10))
	g = fig[1, 1] = GridLayout(hgap = 0, vgap = 0)

	# Column 1 = A/B/C letters, columns 2 & 4 = panel groups, column 3 = gap
	for i in 1:6
		gl = g[((i+1)÷2), 3+(-1)^(i%2)] = GridLayout(hgap = 0, vgap = 0)
		subplot(paths[i], gl)
	end

	Label(g[0, 2], "Hybrid fitness = 1", tellwidth = false, fontsize = 22, font=:bold)
	Label(g[0, 4], "Hybrid fitness = 0.9", tellwidth = false, fontsize = 22, font=:bold)

	Label(g[1, 1], "A", fontsize=28, font=:bold, tellwidth=true, halign=:center)
	Label(g[2, 1], "B", fontsize=28, font=:bold, tellwidth=true, halign=:center)
	Label(g[3, 1], "C", fontsize=28, font=:bold, tellwidth=true, halign=:center)

	group_color = [PolyElement(color = color, strokecolor = :transparent)
				for color in colors]
	labels = ["Bimodal hybrid zone", "Unimodal hybrid zone", "Narrow overlap zone",
			"Broad overlap zone", "Blended", "Extinction"]

	Legend(
		g[4, 1:4],
		group_color,
		labels,
		orientation = :horizontal,
		tellheight = true,
		labelsize = 20,
		nbanks = 2,
		labelvalign = :center,
	)

	# sizing calls go last, after every column/row has content
	colsize!(g, 1, 40)
	colsize!(g, 3, 60)
	rowgap!(g, 10)
	colgap!(g, 10)

	resize_to_layout!(fig)
	save("$(dirname(@__DIR__))/figures/search_cost_supplement.eps", fig)
	save("$(dirname(@__DIR__))/figures/search_cost_supplement.png", fig; px_per_unit = 2)
end

make_plot()
