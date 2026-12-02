import Pkg
Pkg.activate(@__DIR__)

using CairoMakie
using Carlo.ResultTools
using CarloAnalysis
import ColorSchemes.viridis
using DataFrames
using JLD2
using LinearAlgebra
using NaturalNeighbours
using Statistics
set_theme!(theme_latexfonts())

inch = 96
pt = 4/3
cm = inch / 2.54
width = 8.5cm
kB = 8.617333262e-2

function linfit(xs, ys; weight=true)
    A = ones(length(xs), 2)
    A[:, 2] = xs
    if weight
        W = Diagonal(getfield.(ys, :err) .^ (-2))
    else
        W = Diagonal(ones(length(ys)))
    end
    return (A' * W * A) \ (A' * W * ys)
end
# Extrapolate to infinite system size
function extrapolate(Ls, ys)
    β = linfit(Ls .^ (-2), ys, weight=true)
    return β[1]
end

checkeq(x) = y -> x .== y

fig = Figure(size=(width, width), figure_padding=3, fontsize=9pt)
markersize = 0.15cm
linewidth = 0.75pt

subf = fig[1,1] = GridLayout()
ax = Axis(subf[1,1], title=L"\text{FM Phase Binder Ratio}",
    xlabel=L"T", ylabel=L"1-\langle(\eta^{zz}(\Gamma)^2\rangle/3\langle\eta^{zz}(\Gamma)\rangle^2",
    # limits=((0.0985, 0.105), (nothing, nothing)),
    # xgridvisible=false, ygridvisible=false,
    xticks = WilkinsonTicks(3), yticks = WilkinsonTicks(3),
    xlabelvisible=false,
    xlabelpadding=0, ylabelpadding=0,
    xticksize=2, yticksize=2,
)

results = JobResult("../jobs", "fm-crit")
df = results.data
sort!(df, [:Lx])
Ls = df[:, :Lx]
T0 = norm(load_object("params_interpolated_quarter.jld2")[(9,5)]) / kB
for i in 1:nrow(df)
    L = Int(df[i, :Lx])
    local Ts = df[i, :parallel_tempering]["values"] * T0
    idxs = 1:20
    kurts = df[i, :etak_kurt_fm][idxs]
    lines!(ax, Ts[idxs], kurts; label=L"L=%$L", linewidth)
    scatter!(ax, Ts[idxs], kurts; label=L"L=%$L", markersize)
    errorbars!(ax, Ts[idxs], getfield.(kurts, :val), getfield.(kurts, :err); label=L"L=%$L", linewidth)
end
Legend(
    subf[1,2], ax, merge=true,
    rowgap=3,
    padding=4,
    patchsize=(10,10)
)
colgap!(subf, 5)


subf = fig[2,1] = GridLayout()
# ax = Axis(subf[1,1], title=L"\text{AFM/AFE Energy Histogram}",
#     xlabel=L"E", ylabel=L"\text{\# of configs}",
#     limits=((nothing, nothing), (0, nothing)),
#     xgridvisible=false, ygridvisible=false,
#     xlabelpadding=0, ylabelpadding=0,
#     xticksize=2, yticksize=2,
# )
# results = JobResult("../jobs/backup", "afm-afe-crit-sing")
# mctimes = get_mctime_data(results, :Energy, :etak_corr_afm_afe)
# df = results.data
# binsize = 0.0002
# Ts = df[1, :parallel_tempering]["values"]
# ids = [5, 14, 20]
# labels = [L"T<T_c", L"T\approx T_c", L"T>T_c"]
# for i in eachindex(ids, labels)
#     Es = getindex.(mctimes[1][:, :Energy], ids[i])
#     T = round(Ts[ids[i]], sigdigits=5)
#     minE = minimum(Es)
#     maxE = maximum(Es)
#     bins = minE:binsize:maxE
#     hist!(ax, Es; bins, alpha=0.5, label=labels[i])
# end

ax = Axis(subf[1,1], title=L"\text{AFM/AFE Phase Binder Ratio}",
    xlabel=L"$T$ (K)", ylabel=L"1-\langle\eta^{+-}(M)^2\rangle/3\langle\eta^{+-}(M)\rangle^2",
    # limits=((nothing, nothing), (0, nothing)),
    xticks = WilkinsonTicks(3), yticks = WilkinsonTicks(3),
    xlabelpadding=0, ylabelpadding=0,
    xticksize=2, yticksize=2,
)
results = JobResult("../jobs/backup", "afm-afe-crit")
df = results.data
sort!(df, [:Lx])
Ls = df[:, :Lx]
T0 = norm(load_object("params_interpolated_quarter.jld2")[(7,11)]) / kB
for i in 1:nrow(df)
    L = Int(df[i, :Lx])
    local Ts = df[i, :parallel_tempering]["values"] * T0
    idxs = 10:40
    kurts = df[i, :etak_kurt_afm_afe][idxs]
    lines!(ax, Ts[idxs], kurts; label=L"L=%$L", linewidth)
    scatter!(ax, Ts[idxs], kurts; label=L"L=%$L", markersize)
    errorbars!(ax, Ts[idxs], getfield.(kurts, :val), getfield.(kurts, :err); label=L"L=%$L", linewidth)
end

Legend(
    subf[1,2], ax, merge=true,
    rowgap=3,
    padding=4,
    patchsize=(10,10)
)
colgap!(subf, 5)

rowgap!(fig.layout, 5)
colgap!(fig.layout, 5)
save("plots/crit_fig.pdf", fig)
fig