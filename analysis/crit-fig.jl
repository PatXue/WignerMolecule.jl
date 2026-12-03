import Pkg
Pkg.activate(@__DIR__)

using CairoMakie
using Carlo.ResultTools
using CarloAnalysis
import ColorSchemes.viridis
using DataFrames
using JLD2
using LinearAlgebra
using Measurements
using NaturalNeighbours
using Statistics
set_theme!(theme_latexfonts())

inch = 96
pt = 4/3
cm = inch / 2.54
width = 8.5cm
kB = 8.617333262e-2

# Quadratic expansion about minimum of (xs,ys)
function fitmin(xs, ys; r=2, cov=nothing)
    i = argmin(ys)
    mini = max(1, i-r)
    maxi = min(length(ys), i+r)
    xs = xs[mini:maxi] .- mean(xs)
    A = ones(length(xs), 3)
    A[:, 2] = xs
    A[:, 3] = xs .^ 2

    if isnothing(cov)
        W = Diagonal(getfield.(ys[mini:maxi], :err) .^ (-2))
    else
        W = cov[mini:maxi, mini:maxi]^(-1)
    end

    β = (A' * W * A) \ (A' * W * getfield.(ys[mini:maxi], :val))
    # βcov = (A' * W * A)^(-1)
    return β
    # return measurement.(β, sqrt.(diag(βcov)))
end
function expandmin(xs, ys; kwargs...)
    β = fitmin(xs, ys; kwargs...)
    return x -> sum([β[j] * (x-mean(xs))^(j-1) for j in eachindex(β)])
end

fig = Figure(size=(width, width), figure_padding=3, fontsize=9pt)
markersize = 0.1cm
linewidth = 0.75pt

subf = fig[1,1] = GridLayout()
ax = Axis(subf[1,1], title=L"\text{FM Phase Binder Ratio}",
    xlabel=L"T", ylabel=L"1-\langle(\eta^{zz}(\Gamma)^2\rangle/3\langle\eta^{zz}(\Gamma)\rangle^2",
    # limits=((0.0985, 0.105), (nothing, nothing)),
    # xgridvisible=false, ygridvisible=false,
    xticks = WilkinsonTicks(3), yticks = WilkinsonTicks(3),
    xlabelvisible=false,
    xlabelpadding=0, ylabelpadding=2,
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
    idxs = 1:12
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
ax = Axis(subf[1,1], title=L"\text{AFM/AFE Phase Binder Ratio}",
    xlabel=L"$T$ (K)", ylabel=L"1-\langle\eta^{+-}(M)^2\rangle/3\langle\eta^{+-}(M)\rangle^2",
    # limits=((nothing, nothing), (0, nothing)),
    xticks = WilkinsonTicks(3), yticks = WilkinsonTicks(3),
    xlabelpadding=0, ylabelpadding=2,
    xticksize=2, yticksize=2,
)
results = JobResult("../jobs/backup", "afm-afe-crit")
df = results.data
sort!(df, [:Lx])
Ls = df[:, :Lx]
T0 = norm(load_object("params_interpolated_quarter.jld2")[(7,11)]) / kB
for i in 1:nrow(df)
    L = Int(df[i, :Lx])
    idxs = 10:40
    local Ts = (df[i, :parallel_tempering]["values"] * T0)[idxs]
    kurts = df[i, :etak_kurt_afm_afe][idxs]
    lines!(ax, Ts, kurts; label=L"L=%$L", linewidth)
    # min_i = argmin(kurts)
    # f = expandmin(Ts, kurts, r=3)
    # lines!(ax, Ts[min_i-5]..Ts[min_i+5], f; label=L"L=%$L", linewidth)
    scatter!(ax, Ts, kurts; label=L"L=%$L", markersize)
    errorbars!(ax, Ts, getfield.(kurts, :val), getfield.(kurts, :err); label=L"L=%$L", linewidth)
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