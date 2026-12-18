"Functions involved in mate selection and generating the offspring genotype."
module Mating
import ..Population

"""
	distance(x1::Float32, y1::Float32, x2::Float32, y2::Float32)

Compute the distance between `(x1,y1)` and `(x2,y2)`.
"""
function distance(x1::Float32, y1::Float32, x2::Float32, y2::Float32)
	return sqrt((x1 - x2)^2 + (y1 - y2)^2)
end

"""
	choose_closest_male(
		zones::Matrix{Population.Zone},
		zone_indices::Vector{CartesianIndex{2}},
		elig_M::Dict{CartesianIndex,<:Vector{<:Integer}},
		x_location_mother::Float32,
		y_location_mother::Float32,
		neighbourhood_size::Float32
	)

Find the eligible male closest to the given location, searching the given zones and
ignoring males farther away than `neighbourhood_size`.

Return the male's index within his zone and the index of that zone. Return -1 for both
values if no eligible male is found.

# Arguments
- `zones::Matrix{Population.Zone}`: the matrix storing the population data for each zone.
- `zone_indices::Vector{CartesianIndex{2}}`: the indices of the zones to be checked for the closest male.
- `elig_M::Dict{CartesianIndex,<:Vector{<:Integer}}`: the indices of all the eligible males in each zone.
- `x_location_mother::Float32`: the x coordinate from which the males' distances are computed.
- `y_location_mother::Float32`: the y coordinate from which the males' distances are computed.
- `neighbourhood_size::Float32`: the distance cutoff for the search.
"""
function choose_closest_male(
	zones::Matrix{Population.Zone},
	zone_indices::Vector{CartesianIndex{2}},
	elig_M::Dict{CartesianIndex, <:Vector{<:Integer}},
	x_location_mother::Float32,
	y_location_mother::Float32,
	neighbourhood_size::Float32,
)
	shortest_distance = neighbourhood_size # males further than this distance are ignored
	output_male = -1
	output_zone = -1
	for zone_index in zone_indices # loop through the zones that are nearby

		# check if there are any remaining males that have not been passed over already
		if length(elig_M[zone_index]) == 0
			continue
		end

		# find the closest male in that zone to the female
		male_index = choose_closest_male_from_zone(
			elig_M[zone_index],
			zones[zone_index].x_locations_M,
			zones[zone_index].y_locations_M,
			x_location_mother,
			y_location_mother,
		)

		# calculate distance from the mother's location to the closest male
		male_distance = distance(
			zones[zone_index].x_locations_M[male_index],
			zones[zone_index].y_locations_M[male_index],
			x_location_mother,
			y_location_mother,
		)

		# check if the distance is smaller than the previous closest distance
		if male_distance < shortest_distance
			output_male = male_index
			output_zone = zone_index
			shortest_distance = male_distance
		end
	end

	return output_male, output_zone
end

"""
	choose_closest_male_from_zone(
		elig_M::Vector{<:Integer},
		x_locations_M::Vector{Float32},
		y_locations_M::Vector{Float32},
		x_location_mother::Float32,
		y_location_mother::Float32
	)

Find the eligible male closest to the given location within a single zone, and return his
index.

# Arguments
- `elig_M::Vector{<:Integer}`: the indices of all the eligible males.
- `x_locations_M::Vector{Float32}`: the x coordinates of all the males in the zone.
- `y_locations_M::Vector{Float32}`: the y coordinates of all the males in the zone.
- `x_location_mother::Float32`: the x coordinate from which the males' distances are computed.
- `y_location_mother::Float32`: the y coordinate from which the males' distances are computed.
"""
function choose_closest_male_from_zone(
	elig_M::Vector{<:Integer},
	x_locations_M::Vector{Float32},
	y_locations_M::Vector{Float32},
	x_location_mother::Float32,
	y_location_mother::Float32,
)
	return elig_M[argmin(
		Population.calc_squared_distances(
			x_locations_M[elig_M],
			y_locations_M[elig_M],
			x_location_mother,
			y_location_mother,
			-1,
		),
	)]
end

"""
	calc_match_strength(
		female_genotype::Matrix{<:Integer}, 
		male_genotype::Matrix{<:Integer}, 
		pref_SD::Float64, 
		female_mating_trait_loci, 
		male_mating_trait_loci
	)

Compute the probability that the female accepts the male (the match strength).

The female's preference and the male's cue are each the mean allele value across their
loci (additive effects). The match strength is a Gaussian function of the difference
between them, `exp(-(T_male - T_female)^2 / (2 pref_SD^2))`, so it lies between 0 and 1.

# Arguments
- `female_genotype::Matrix{<:Integer}`: the genotype of the focal female.
- `male_genotype::Matrix{<:Integer}`: the genotype of the focal male.
- `pref_SD::Float64`: width of the Gaussian acceptance curve.
- `female_mating_trait_loci`: the loci contributing to the female's mate preference.
- `male_mating_trait_loci`: the loci contributing to the male's mating cue.
"""
function calc_match_strength(
	female_genotype::Matrix{<:Integer},
	male_genotype::Matrix{<:Integer},
	pref_SD::Float64,
	female_mating_trait_loci,
	male_mating_trait_loci,
)
	# calculate the mean value of the male and female mating traits
	mating_trait_M = Population.genotype_mean(male_genotype, male_mating_trait_loci)
	mating_trait_F = Population.genotype_mean(female_genotype, female_mating_trait_loci)

	mating_trait_dif = mating_trait_M - mating_trait_F
	return exp((-(mating_trait_dif^2)) / (2 * (pref_SD^2)))
end

"""
	calc_match_strength_multivariate(
		female_genotype::Matrix{<:Integer}, 
		male_genotype::Matrix{<:Integer}, 
		pref_SD::Float64, 
		female_mating_trait_loci, 
		male_mating_trait_loci
	)

Compute the match strength when the mating trait loci act non-additively.

Like [`calc_match_strength`](@ref), except that the i-th female preference locus is compared
with the i-th male cue locus, rather than comparing mean values across all loci. With `d_i`
the difference between the mean allele values at the i-th pair of loci and `n` the number
of pairs, the match strength is `exp(-sum(d_i^2) / (2 n pref_SD^2))`, which lies between
0 and 1. The female and male must have the same number of mating trait loci.

# Arguments
- `female_genotype::Matrix{<:Integer}`: the genotype of the focal female.
- `male_genotype::Matrix{<:Integer}`: the genotype of the focal male.
- `pref_SD::Float64`: width of the Gaussian acceptance curve.
- `female_mating_trait_loci`: the loci contributing to the female's mate preference.
- `male_mating_trait_loci`: the loci contributing to the male's mating cue.
"""
function calc_match_strength_multivariate(
	female_genotype::Matrix{<:Integer},
	male_genotype::Matrix{<:Integer},
	pref_SD::Float64,
	female_mating_trait_loci,
	male_mating_trait_loci,
)

	function mean(X)
		return sum(X)/length(X)
	end

	# calculate the mean value of the male and female mating traits
	mating_trait_M = mapslices(mean, male_genotype[:, male_mating_trait_loci]; dims = 1)
	mating_trait_F = mapslices(mean, female_genotype[:, female_mating_trait_loci]; dims = 1)
	n = length(male_mating_trait_loci)

	mating_trait_dif = mating_trait_F .- mating_trait_M
	return exp((-(sum(mating_trait_dif .^ 2))) / (2 * (n*pref_SD^2)))
end

"""
	generate_offspring_genotype(
		mother_genotype::Matrix{<:Integer}, 
		father_genotype::Matrix{<:Integer}
	)::Matrix{<:Integer}

Generate the offspring genotype from the parent genotypes.

At each locus (column) the offspring receives one randomly chosen allele from each parent:
row 1 holds the allele from the mother and row 2 the allele from the father. Loci are
unlinked. Both parents must have the same number of loci.

# Example
```julia
julia> generate_offspring_genotype([0 0 0; 0 0 0], [1 1 1; 1 1 1])
2×3 Matrix{Integer}:
 0  0  0
 1  1  1
```
"""
function generate_offspring_genotype(
	mother_genotype::Matrix{<:Integer},
	father_genotype::Matrix{<:Integer},
)::Matrix{<:Integer}
	total_loci = size(mother_genotype, 2)
	kid_genotype = Matrix{Integer}(undef, 2, total_loci)
	for locus in 1:total_loci
		# pick a random allele from the mother
		kid_genotype[1, locus] = mother_genotype[rand([1 2]), locus]
		kid_genotype[2, locus] = father_genotype[rand([1 2]), locus]  # and from the father
	end

	return kid_genotype
end
end
