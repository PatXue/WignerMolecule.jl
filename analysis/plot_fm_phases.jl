using CairoMakie, CarloAnalysis, JLD2, LinearAlgebra

jobs = joinpath(@__DIR__, "..", "dimer-jobs")
data = sort(JobResult(jobs, "fm-anneal").data, :T)
betamus = first(data.betamus)
@assert all(==(betamus), data.betamus)
order = [real(row[j]).val for j in eachindex(betamus), row in data.etak_corr_fm]
@assert all(isfinite, order)
couplings = load_object(joinpath(jobs, "all_params.jld2"))[(45, 5, 20, 9)]
temperatures = data.T .* (norm(couplings[1:8]) / 0.08617333262)

set_theme!(theme_latexfonts())
width = 8.5 * 96 / 2.54
fig = Figure(size=(width, 0.7width), figure_padding=2, fontsize=12)
ax = Axis(fig[1, 1], title="Ferromagnetic order", xlabel=L"\beta\mu",
    ylabel=L"$T$ (K)", xlabelpadding=0, ylabelpadding=1,
    xticksize=2, yticksize=2, xgridvisible=false, ygridvisible=false)
hm = heatmap!(ax, betamus, temperatures, order;
    colormap=[:white, Makie.wong_colors()[1]], colorrange=(0, maximum(order)))
Colorbar(fig[1, 2], hm; label="FM order", width=8)
colgap!(fig.layout, 6)
out = joinpath(@__DIR__, "dimer-plots", "fm_phases.pdf")
mkpath(dirname(out))
save(out, fig)
println(out)
