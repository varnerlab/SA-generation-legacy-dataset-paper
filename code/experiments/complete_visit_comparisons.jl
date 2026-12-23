# Reproduce the v2.3 longitudinal comparisons without changing the original saved cohorts.
# Run with Julia 1.12.7 and pass an output directory as described in the repository README.
using CSV, DataFrames, Distributions, HypothesisTests, LinearAlgebra, Random, Statistics, StatsBase

# Keep only patients with one record at each visit, in the original CSV order.
data = joinpath(@__DIR__, "..", "data")
out = only(ARGS)
mkpath(out)
all_visits = CSV.read(joinpath(data, "cleaned_full_data.csv"), DataFrame)
complete = Set(g.SubjectID[1] for g in groupby(all_visits, :SubjectID) if sort(g.Visit) == [1, 2, 3])
real = filter(r -> r.SubjectID in complete, all_visits)
sa = CSV.read(joinpath(data, "synthetic_full_longitudinal.csv"), DataFrame)
assays = setdiff(names(sa), ["Visit", "SyntheticID"])
@assert (length(complete), nrow(real), length(assays)) == (23, 69, 72)

# Concatenate the three visits for each patient in the order used for the Gaussian baseline.
function profiles(table, id, columns)

    # Put one patient's visits in consecutive 72-column blocks.
    rows = [vec(permutedims(Matrix(sort(g, :Visit)[:, columns]))) for g in groupby(table, id; sort=false)]
    return permutedims(reduce(hcat, rows))
end

# Recreate the 100 regularized Gaussian draws in validate_cross_visit_covariance.jl.
x = profiles(real, :SubjectID, assays)
s = profiles(sort(sa, :SyntheticID), :SyntheticID, assays)
mu = vec(mean(x, dims=1))
sigma = cov(x)
Random.seed!(42)
m = rand(MvNormal(mu, (sigma + sigma') / 2 + 1e-6 * I), 100)'
@assert size(m) == size(s) == (100, 216)

# Save visit-level Gaussian draws for the standardized projections in Supplementary Figure 8.
draws = DataFrame(permutedims(reshape(permutedims(m), length(assays), :)), assays)
draws.Visit = repeat(1:3, 100)
CSV.write(joinpath(out, "mvn_visits.csv"), draws)

# Follow the original convention of zero correlations for constant feature columns.
function safe_cor(table)

    # Constant features give undefined correlations in the sample matrix.
    matrix = cor(table)
    matrix[isnan.(matrix)] .= 0.0
    return matrix
end

# Verify the reference means, correlation distances and variance above the real sample rank.
for (label, values) in [("SA", s), ("MVN", m)]

    # Compute relative errors for all 216 feature means and the unscaled correlation distance.
    errors = abs.(vec(mean(values, dims=1)) ./ mu .- 1)
    distance = norm(safe_cor(values) - safe_cor(x))
    spectrum = eigvals(Symmetric(safe_cor(values)))
    tail = sum(spectrum[1:end-22]) / sum(spectrum) # exclude the 22 largest eigenvalues
    println(label, "  median error ", median(errors), "  distance ", distance, "  tail ", tail)
end

# Match the original visit subsampling rule and seed, stopping on any failed test.
function nondetection(reference, generated; repetitions=1000)

    # Reset the stream for each assay to reproduce the original sequence of sampled visits.
    rng = MersenneTwister(42)
    count_above = 0

    # Hold real visits fixed and draw the same number of synthetic visits without replacement.
    for trial in 1:repetitions

        # Count tests that detected no difference at the 0.05 significance level.
        indices = sample(rng, 1:length(generated), length(reference); replace=false)
        p = pvalue(MannWhitneyUTest(reference, generated[indices]))
        @assert isfinite(p)
        count_above += p > 0.05
    end
    return count_above / repetitions
end

# Use the original three 100-profile conditional cohorts and the same eight assays.
results = DataFrame(Group=String[], Assay=String[], Patients=Int[], Visits=Int[], MRE=Float64[], Fraction=Float64[])
groups = [("uncomplicated", real.DevelopedPE .!= "Yes", 18),
          ("pcos", real.PCOS .== "Yes", 3), ("developed_pe", real.DevelopedPE .== "Yes", 5)]

# Compare visits from complete records in each overlapping subgroup.
for (name, selected, n) in groups

    # Check the number of real patients and the number of generated visit rows.
    ref = real[selected, :]
    gen = CSV.read(joinpath(data, "synthetic_$(name)_cohort.csv"), DataFrame)
    @assert length(unique(ref.SubjectID)) == n && nrow(ref) == 3n && nrow(gen) == 300

    # Save each error and nondetection fraction at full precision for Figure 5 and Supplementary Table 10.
    for assay in ["VIII", "vWF", "IX", "V", "α2-AP", "VII", "Fbgn", "Plgn"]

        # Pool visits within a subgroup before computing the two descriptive summaries.
        a, b = ref[!, assay], gen[!, assay]
        push!(results, (name, assay, n, length(a), abs(mean(b) / mean(a) - 1), nondetection(a, b)))
    end
end

# Report the number of pairs at or above the threshold and the median across all 24 pairs.
CSV.write(joinpath(out, "complete_visit_subgroups.csv"), results)
println(count(>=(0.90), results.Fraction), " of ", nrow(results), "  median ", median(results.Fraction))
