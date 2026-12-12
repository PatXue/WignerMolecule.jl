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

results = JobResult("../eta-jobs", "full-diagram")
# <chibar^2> = S_chi(Gamma)/N, extrapolated linearly in 1/L^2; its intercept is <chi>^2.
# Normalization: full-diagram predates commit 3df9d0c ("Correct normalization of chiks"), so there
# chik_corr_Γ is the structure factor S_chi(Gamma) and must be divided by L^2. Jobs run with the
# current code store <chibar^2> directly: set chik_is_structure_factor = false for those.
chik_is_structure_factor = true
df_extrap = combine(
    groupby(results.data, [:Jp, :Jz, :T]),
    [:Lx, :chik_corr_Γ] => ((L, chig) -> begin
        chig = real.(chig) .* (chik_is_structure_factor ? L .^ (-2) : 1)
        return extrapolate(L, chig)
    end) => :chik_corr_Γ,
    [:Lx, :sk_corr_fm] => extrapolate => :sk_corr_fm,
)
# df_extrap = results.data
Ts = unique(df_extrap[:,:T])
Jps = hcat([unique(df[:, :Jp]) for df in groupby(df_extrap, :Jz)]...)
Jzs = collect(hcat([unique(df_extrap[:, :Jz]) for _ in 1:size(Jps, 1)]...)')
coords = vec(collect(Iterators.zip(Jps, Jzs)))

bresults = JobResult("../eta-jobs", "full-diagram-broad")
bTs = unique(bresults.data[:,:T])
bJps = unique(bresults.data[:, :Jp])
bJzs = unique(bresults.data[:, :Jz])

fig = Figure(size=(2width, 0.87width), figure_padding=3, fontsize=9pt)

subf = fig[1,1] = GridLayout()
ax = Axis(subf[1,1], title=L"Order Param. Mag. $(T=0.8)$",
    aspect=DataAspect(),
    # xlabel=L"$J_+$", ylabel=L"$J_z$",
    # xlabelcolor=:white, ylabelcolor=:white,
    limits=((0,2), (0,2)),
    xgridvisible=false, ygridvisible=false,
    xlabelpadding=0, ylabelpadding=0,
    xticksize=2, yticksize=2,
    xticks = [0, 1, 2], yticks = [0, 1, 2],
    backgroundcolor=:snow3
)

phasetonum = Dict(:none => NaN, :stripe => 1, :fm => 2, :fe => 3)
phases = [:stripe, :fm, :fe]
for i in 1:3
    colormap = [Makie.wong_colors(0)[i], Makie.wong_colors(1)[i]]
    vals = broadcast(((Jp, Jz),) -> begin
        data = subset(bresults.data, :Jp => checkeq(Jp), :Jz => checkeq(Jz))
        return data[1, Symbol(:sk_corr_, phases[i])].val
    end, Iterators.product(bJps, bJzs))
    heatmap!(ax, bJps, bJzs, vals; colormap, colorrange=(0,1))
end
linesegments!(
    ax, [(0,1), (1,1), (1,0), (1,1), (1,1), (1.75,2)],
    linestyle=:dash, linewidth=0.5pt, color=:red
)

Legend(subf[2,1][1,1],
    [PolyElement(; color) for color in Makie.wong_colors()[1:3]],
    [L"Stripe $\langle\eta^{+-}(M)\rangle$",
    L"FM $\langle\eta^{zz}(\Gamma)\rangle$",
    L"FE $\langle\eta^{+-}(\Gamma)\rangle$"],
    colgap=5, patchsize=(5,5), #nbanks=2,
    # orientation=:horizontal,
    tellwidth=false, tellheight=true,
    halign=:left, valign=:bottom,
)

ax = Axis(subf[2,1][1,2], aspect=DataAspect())
hidespines!(ax)
hidedecorations!(ax)
poly!(
    ax, [(0,0), (1,0), (1.5, √3/2), (1, √3), (0, √3), (-0.5, √3/2)];
    color=Makie.wong_colors(0.5)[1]
)
points = [(0.5, √3/2), (1.25, √3/4), (0.5, √3), (-0.25, √3/4)]
names = [L"\Gamma", L"M", L"M'", L"M''"]
aligns = [(:left, :center), (:right, :center), (:center, :top), (:left, :center)]
offsets = [(2,0), (-3,0), (0,0), (2,0)]
scatter!(ax, points, markersize=2pt, color=:black)
text!(ax, points, text=names, align=aligns, offset=offsets)
Label(subf[2,1][1,2,TopLeft()], "(b)", tellwidth=false, padding=(20,0,0,0))

Label(fig[1,1,TopLeft()], "(a)")
Label(fig[1,1,TopLeft()], L"J_z", padding=(25,0,0,20), tellwidth=false, tellheight=false)
Label(subf[1,1,BottomRight()], L"J_+", padding=(0,20,-10,0), tellwidth=false, tellheight=false)
rowsize!(subf, 1, Relative(0.72))
rowgap!(subf, 5)

cols = 3
subf = fig[1,2] = GridLayout()
allchis = sqrt.(max.(0, getfield.(df_extrap[:, :chik_corr_Γ], :val)))
minchi = round(minimum(allchis), sigdigits=1)
maxchi = round(maximum(allchis), sigdigits=1)
chirange = maxchi - minchi
for i in 1:3
    pos = [cld(i, cols), mod1(i, cols)] + [0,1]
    T = Ts[i]
    ax1 = Axis(
        subf[pos...], title=L"T = %$T", aspect=DataAspect(),
        limits=((0,2), (0,2)),
        xgridvisible=false, ygridvisible=false,
        xlabel = L"J_+", ylabel=L"J_z",
        xlabelvisible=false, ylabelvisible=pos[2] == 2,
        xticksvisible=false, xticklabelsvisible=false,
        yticksvisible=pos[2] == 2, yticklabelsvisible=pos[2] == 2,
        xlabelpadding=0, ylabelpadding=0,
        xticks=[0,1,2], yticks=[1,2],
        xticksize=2, yticksize=2,
    )
    ax2 = Axis(
        subf[pos+[1,0]...], aspect=DataAspect(),
        limits=((0,2), (0,2)),
        xgridvisible=false, ygridvisible=false,
        xlabel = L"J_+", ylabel=L"J_z",
        xlabelvisible=true, ylabelvisible=pos[2] == 2,
        yticksvisible=pos[2] == 1, yticklabelsvisible=pos[2] == 2,
        xlabelpadding=0, ylabelpadding=0,
        xticks=pos == [1,2] ? [0,1,2] : [1,2], yticks=[0,1,2],
        xticksize=2, yticksize=2,
    )

    eq = setX -> (x -> x .≈ setX)
    chis = broadcast((Jp, Jz) -> begin
        df = subset(df_extrap, :T => checkeq(Ts[i]), :Jz => checkeq(Jz), :Jp => checkeq(Jp))
        return sqrt(max(0, getfield(df[1, :chik_corr_Γ], :val)))
    end, Jps, Jzs)
    fms = broadcast((Jp, Jz) -> begin
        df = subset(df_extrap, :T => checkeq(Ts[i]), :Jz => checkeq(Jz), :Jp => checkeq(Jp))
        return max(0, getfield(df[1, :sk_corr_fm], :val))
    end, Jps, Jzs)

    # Many contour levels, so the bands read as a smooth gradient. Each map is drawn twice:
    # the background shows through as hairline seams along the antialiased edges between
    # adjacent bands, and an identical second layer covers most of it.
    nlevels = 100
    chilevels = range(minchi+0.15chirange, 0.031, nlevels)
    fmlevels = range(0, 1, nlevels)
    hm1 = contourf!(ax1, Jps, Jzs, chis, levels=chilevels, extendlow=:auto)
    contourf!(ax1, Jps, Jzs, chis, levels=chilevels, extendlow=:auto)
    hm2 = contourf!(ax2, Jps, Jzs, fms, levels=fmlevels)
    contourf!(ax2, Jps, Jzs, fms, levels=fmlevels)
    linesegments!(
        ax1, [(0,1), (1,1), (1,0), (1,1), (1,1), (1.75,2)],
        linestyle=:dash, linewidth=0.5pt, color=:red
    )
    linesegments!(
        ax2, [(0,1), (1,1), (1,0), (1,1), (1,1), (1.75,2)],
        linestyle=:dash, linewidth=0.5pt, color=:red
    )
    tightlimits!(ax1)
    tightlimits!(ax2)

    if i == cols
        Colorbar(
            subf[1, cols+2], hm1,
            label=L"\sqrt{\left\langle\chi_\Gamma^2\right\rangle}",
            tellheight=false,
            halign=:left,
            ticks=[0, 0.01, 0.02, 0.03],
            ticksize=2, labelpadding=1,
            size = 8, height=0.35width
        )
        Colorbar(
            subf[2, cols+2], hm2,
            label=L"FM Order $\langle\eta^{zz}(\Gamma)\rangle$",
            tellheight=false,
            halign=:left,
            ticksize=2, labelpadding=1,
            size = 8, height=0.35width
        )
        rowgap!(subf, 5)
        colgap!(subf, 5)
    end
end

Label(subf[:,1,Top()], "(c)")
colsize!(subf, 1, 0.1pt)

rowgap!(fig.layout, 5)
colgap!(fig.layout, 5)
colsize!(fig.layout, 1, 0.6width)
save("eta-plots/main_fig.pdf", fig)
fig