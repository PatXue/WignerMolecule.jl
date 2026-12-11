# Phase diagrams in (βμ, T) for the four dimer-model phases, following the
# "VBS/AFM-AFE Phases" cell of dimer-model.ipynb (cell 21, which saves
# dimer-plots/vbs_phases.pdf). Writes new files only:
#   dimer-plots/phase_diagram_{vbs,fm,stripe,afm_fe}.pdf
# Run from anywhere:  julia --project=<this dir> dimer_phase_diagrams.jl

import Pkg
Pkg.activate(@__DIR__)

using CairoMakie
using CarloAnalysis
using DataFrames
using JLD2
using LinearAlgebra
set_theme!(theme_latexfonts())

const kB = 8.617333262e-2          # meV/K, as in the notebook
inch = 96; pt = 4/3; cm = inch / 2.54
width = 8.5cm

jobs = joinpath(@__DIR__, "..", "dimer-jobs")
all_params = load_object(joinpath(jobs, "all_params.jld2"))

etapar(eta) = real(eta[1,1] + eta[2,2])
# Same VBS η order parameter as the notebook: 2 * η∥ summed over the three 3K/4 points
vbs_order(row) = 2etapar.(eachslice(sum(row[[:etak_corr_part_K, :etak_corr_part_K2, :etak_corr_part_K3]]), dims=3))
scalar(col) = row -> real.(row[col])

"""
    phase_plot(job, paramkey, layers; title, outname, Tmin=0)

`layers` is a vector of (label, wong-colour index, row -> vector over βμ).
Each layer is drawn as a transparent→opaque heatmap on top of the previous ones,
exactly like the notebook figure.
"""
function phase_plot(job, paramkey, layers; title, outname, Tmin=0.0)
    results = JobResult(jobs, job)
    sort!(results.data, [:T])
    subset!(results.data, :T => T -> T .>= Tmin)
    df = results.data

    H0 = norm(all_params[paramkey])
    Ts = H0 * df[:, :T] / kB
    betamus = df[1, :betamus]
    @assert all(==(betamus), df[:, :betamus])

    fig = Figure(size=(width, 0.7width), figure_padding=1, fontsize=9pt)
    ax = Axis(
        fig[1,1], title=title,
        xlabel=L"\beta\mu", ylabel=L"$T$ (K)",
        xlabelpadding=0, ylabelpadding=1,
        xticksize=2, yticksize=2,
        backgroundcolor=:snow3,
        xgridvisible=false, ygridvisible=false,
    )
    for (_, c, f) in layers
        vals = reduce(hcat, [map(x -> x.val, f(df[i, :])) for i in 1:nrow(df)])  # (nβμ, nT)
        colormap = [Makie.wong_colors(0)[c], Makie.wong_colors(1)[c]]
        heatmap!(ax, betamus, Ts, vals; colormap)
    end
    Legend(fig[1,2],
        [PolyElement(color=Makie.wong_colors()[c]) for (_, c, _) in layers],
        [l for (l, _, _) in layers],
        halign=:left, tellwidth=true, patchsize=(5,5),
    )
    colgap!(fig.layout, 5)
    out = joinpath(@__DIR__, "dimer-plots", outname)
    mkpath(dirname(out))
    isfile(out) && error("$out exists; refusing to overwrite")
    save(out, fig)
    println("wrote ", out)
    return fig
end

# 1. VBS / AFM-AFE  (identical to notebook cell 21; job "vbs", WignerParams(10, 7))
phase_plot("vbs", (45, 10, 20, 7), [
        ("AFM-AFE", 2, scalar(:etak_corr_afm_afe)),
        ("VBS",     1, vbs_order),
    ]; title=L"$ $VBS/AFM-AFE Phases", outname="phase_diagram_vbs.pdf", Tmin=0.01)

# 2. FM  (job "fm-anneal", WignerParams(5, 9)). The dimer-rich side shows no
#    order of any kind measured (VBS ≲ 0.04, others ≲ 0.02), so one layer only.
phase_plot("fm-anneal", (45, 5, 20, 9), [
        ("FM", 3, scalar(:etak_corr_fm)),
    ]; title=L"$ $FM Phase", outname="phase_diagram_fm.pdf")

# 3. Stripe  (job "stripe-anneal", WignerParams(5, 6)); likewise nothing ordered on the dimer side.
phase_plot("stripe-anneal", (45, 5, 20, 6), [
        ("Stripe", 4, scalar(:etak_corr_stripe)),
    ]; title=L"$ $Stripe Phase", outname="phase_diagram_stripe.pdf")

# 4. AFM-FE  (WignerParams(11, 10)). afm-fe-anneal has no results file, so this
#    uses afm-fe-zigzag (same couplings and grid). On the dimer side the η order
#    there is a partial stripe signal (~0.2), shown as the second layer.
phase_plot("afm-fe-zigzag", (45, 11, 20, 10), [
        ("Stripe", 4, scalar(:etak_corr_stripe)),
        ("AFM-FE", 6, scalar(:etak_corr_afm_fe)),
    ]; title=L"$ $AFM-FE/Stripe Phases", outname="phase_diagram_afm_fe.pdf")
