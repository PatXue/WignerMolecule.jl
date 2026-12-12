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

checkeq(x) = y -> y .== x
selectamer(df, am, er) = subset(df, :am => checkeq(am), :er => checkeq(er))
getH0(am, er) = norm(load_object("params_interpolated_quarter.jld2")[(am, er)])

function getscorr(df, am, er, phase)
    df = selectamer(df, am, er)
    if phase == :stripe
        return sum(df[1, [:sk_corr_half_M, :sk_corr_half_M2, :sk_corr_half_M3]])
    elseif phase == :fm
        return df[1, :sk_corr_Γ]
    elseif phase == :afm_fe
        return sum(df[1, [:sk_corr_M, :sk_corr_M2, :sk_corr_M3]])
    elseif phase == :afm_afe
        return sum(df[1, [:sk_corr_part_K, :sk_corr_part_K2, :sk_corr_part_K3]])
    end
end
function getηcorr(df, am, er, phase)
    df = selectamer(df, am, er)
    return df[1, Symbol("etak_corr_$phase")]
end

function estTc(Ts, ords; thresh=0.1)
    ids = filter(i -> ords[i] >= thresh, 1:length(Ts))
    return length(ids) == 0 ? 0 : maximum([Ts[i] for i in ids])
end

fig = Figure(size=(2width, 0.7width), figure_padding=1, fontsize=9pt)

## Subplot of heatmaps
results = JobResult("../jobs", "full-diagram")
sort!(results.data, [:T])
ams = sort(unique(results.data[:, :am]))
ers = sort(unique(results.data[:, :er]))
params = Iterators.product(ams, ers)
Ts = unique(results.data[:, :T])
Ls = unique(results.data[:, :Lx])
phases = [:stripe, :fm, :afm_fe, :afm_afe]
thresh = 0.1

vars = [Symbol(:etak_corr_, phase) for phase in phases]
df_extrap = combine(
    groupby(results.data, [:am, :er, :T]),
    [[:Lx, x] => extrapolate => x for x in vars]...,
)

hm_subf = fig[1,1] = GridLayout()
ax_crit = Axis(
    hm_subf[1,2], title=L"Critical $T$",
    xlabel = L"$a_m$ (nm)", ylabel=L"\varepsilon_r",
    xlabelpadding=0, ylabelpadding=0,
    xticksize=2, yticksize=2,
    xticks = [5, 8, 11],
    ylabelvisible=false,
    yticksvisible=false, yticklabelsvisible=false
)
ax_therm = Axis(
    hm_subf[1,1], title=L"$ $Thermal Phase Diagram",
    xlabel = L"$a_m$ (nm)", ylabel=L"\varepsilon_r",
    xlabelpadding=0, ylabelpadding=0,
    xticksize=2, yticksize=2,
    xticks = [5, 8, 11],
    # ylabelvisible=false,
    # yticksvisible=false, yticklabelsvisible=false
)

Tcs = broadcast(((am, er),) -> begin
    data = selectamer(df_extrap, am, er)
    maxTc = 0.0
    for phase in phases
        corrname = Symbol(:etak_corr_, phase)
        Tc = estTc(data[:, :T], data[:, corrname]; thresh)
        H0 = getH0(am, er)
        maxTc = max(maxTc, H0 / kB * try
            Tc.val
        catch
            Tc
        end)
    end
    return maxTc == 0 ? -1 : maxTc
end, params)
hm = heatmap!(
    ax_crit, ams, ers, Tcs,
    lowclip=:snow3, #colorrange=(0, maximum(Tcs)),
)
Colorbar(
    hm_subf[1,3], hm,
    label=L"T_c\ (K)",
    halign=:left,
    ticks=[0, 30, 60],
    ticksize=2,
    tellwidth=true,
)

phasetonum = Dict(:none => NaN, :stripe => 1, :fm => 2, :afm_fe => 3, :afm_afe => 4)
dom_phases = broadcast(((am, er),) -> begin
    data = subset(selectamer(df_extrap, am, er))
    ground = [:none, 0.0]
    for phase in phases
        corrname = Symbol(:etak_corr_, phase)
        corr = maximum(data[:, corrname])
        if corr > thresh && corr > ground[2]
            ground[1] = phase
            ground[2] = corr
        end
    end
    return phasetonum[ground[1]]
end, params)
colormap = [Makie.wong_colors()[i] for i in 1:4]
hm = heatmap!(ax_therm, ams, ers, dom_phases; colormap, nan_color=:snow3)

axislegend(ax_therm,
    [PolyElement(; color) for color in colormap[1:4]],
    ["Stripe", "FM", "AFM-FE", "AFM-AFE"],
    labelsize=7pt, patchlabelgap=3,
    padding=(3pt, 3pt, 3pt, 3pt),
    position=:rt,
    patchsize=(5,5),
)

rowgap!(hm_subf, 5)
colgap!(hm_subf, 5)
# colsize!(hm_subf, 2, 1.1cm)


## Subplot of phase schematics
sch_subf = fig[1,2] = GridLayout()
cols = 2
markersize = 8pt
bondwidth = pt
pad = (0.1, 0.3)

oriented_disps = ([1,0], [-1,1], [0,-1])
idxtoreal(v) = v[1] * [1, 0] + v[2] * [1/2, √3/2]

L = 10
idx_lattice = [[i,j] for i in -L/2:L/2 for j in -L/2:L/2]
lattice = Tuple.(idxtoreal.(idx_lattice))
titles = [
    L"FM $\langle\eta^{zz}(\Gamma)\rangle$",
    L"Stripe $\langle\eta^{xx}(M')\rangle$",
    L"AFM-FE $\langle\eta^{+-}(\Gamma)\rangle$",
    L"AFM-AFE $\langle\eta^{yy}(M')\rangle$",
]

spins = [
    _ -> 1,
    pos -> (-1)^(div(pos[2], 2, RoundDown)),
    pos -> (-1)^(pos[2]),
    pos -> (-1)^(pos[1] + div(pos[2], 2, RoundDown)),
]
etasigns = [
    _ -> 1,
    pos -> (-1)^(pos[2]+1),
    _ -> 1,
    pos -> (-1)^(pos[2]+1),
]
etadirs = [
    [0, 0],
    [-1, 0],
    [-1, 0],
    [0, 1],
]

for i in 1:4
    local ax = Axis(
        sch_subf[mod1(i, cols), cld(i, cols)],
        title=titles[i],
        aspect=DataAspect(),
        limits=((-pad[1], L/2+pad[1]), (-pad[2]-0.2, 2√3+pad[2]))
    )
    # hidespines!(ax)
    hidedecorations!(ax)

    for pos in lattice, a in oriented_disps
        lines!([Tuple(pos), Tuple(pos .+ idxtoreal(a))]; linewidth=bondwidth, color=:snow2)
    end
    scatter!(ax, lattice; markersize, color=:black)
    scatter!(ax, lattice; markersize=0.8markersize, color=:white)
    downspins = spins[i].(idx_lattice) .== -1
    scatter!(ax, lattice[downspins]; marker=:xcross, markersize=0.5markersize, color=:black)

    if i == 1 # FM
        scatter!(ax, lattice; markersize=0.7markersize, color=:purple)
        scatter!(ax, lattice; markersize=0.6markersize, color=:white)
        scatter!(ax, lattice; markersize=0.4markersize, color=:purple)
    else
        signs = etasigns[i].(idx_lattice)
        etas = Ref(etadirs[i]) .* signs
        arrows2d!(
            ax, lattice, etas;
            color=:purple, lengthscale=0.7,
            shaftwidth=bondwidth,
            tiplength=3pt, tipwidth=3bondwidth,
        )
    end
end

rowgap!(sch_subf, 5)
colgap!(sch_subf, 5)

colgap!(fig.layout, 5)
colsize!(fig.layout, 1, 1.15width)
Label(hm_subf[1,1,TopLeft()], "(a)")
Label(hm_subf[1,2,TopLeft()], "(b)", tellwidth=false)
Label(fig[1,2,TopLeft()], "(c)", tellwidth=false)
save("plots/main_fig.pdf", fig)
fig