# Plot every snapshot written by anneal.jl (dimers/monomers + η arrows), plus
# the diagnostic time series from the matching .log.csv.
# Usage:  julia plot_snapshots.jl out/*.h5        (uses the analysis/ environment)
import Pkg
Pkg.activate(joinpath(@__DIR__, "..", "analysis"); io=devnull)
using CairoMakie, HDF5, Printf

idxtoreal(v) = Point2f(v[1] + v[2] / 2, v[2] * √3 / 2)
const disps6 = ((1, 0), (-1, 1), (0, -1), (-1, 0), (1, -1), (0, 1))

function draw_snapshot(g, title)
    rawspins = map(t -> [t[:data][1], t[:data][2]], read(g, "spins"))
    etas = map(t -> (t[:data][1], t[:data][2], t[:data][3]), read(g, "etas"))
    Lx, Ly = size(rawspins)
    mod_equiv(a, b) = all((a .- b) .% (Lx, Ly) .== (0, 0))   # as in dimer-snapshot.jl

    segs = Point2f[]; monos = Point2f[]; pts = Point2f[]; dirs = Vec2f[]; cz = Float32[]
    for I in CartesianIndices(rawspins)
        pos = [I[1], I[2]]
        disp = rawspins[I] - pos
        for a in disps6
            if mod_equiv(a, disp)
                push!(segs, idxtoreal(pos), idxtoreal(pos .+ a))
            end
        end
        mod_equiv((0, 0), disp) && push!(monos, idxtoreal(pos))
        e = etas[I]
        push!(pts, idxtoreal(pos)); push!(dirs, Vec2f(e[1], e[2])); push!(cz, e[3])
    end

    fig = Figure(size=(1400, 650))
    Label(fig[0, 1:3], title, fontsize=14)
    axd = Axis(fig[1, 1], title="dimers (purple), monomers (orange)", aspect=DataAspect())
    axe = Axis(fig[1, 2], title="η (in-plane arrows, colour = η_z)", aspect=DataAspect())
    linesegments!(axd, segs, color=:purple, linewidth=1)
    isempty(monos) || scatter!(axd, monos, color=:orange, markersize=5)
    arrows2d!(axe, pts, dirs; lengthscale=0.45, align=:center, color=cz,
              colormap=:balance, colorrange=(-1, 1))
    Colorbar(fig[1, 3], colormap=:balance, colorrange=(-1, 1), label="η_z")
    hidedecorations!(axd); hidedecorations!(axe)
    return fig
end

function plot_log(csvpath, outpath)
    lines_ = readlines(csvpath)
    hdr = split(lines_[1], ",")
    rows = [split(l, ",") for l in lines_[2:end]]
    col(name) = parse.(Float64, getindex.(rows, findfirst(==(name), hdr)))
    sw = col("sweep")
    fig = Figure(size=(1100, 800))
    for (k, (name, lab)) in enumerate([("E_per_site", "E / site"), ("n_monomer", "n_monomer"),
            ("vbs_dimer", "VBS dimer order"), ("eta_stripe", "η stripe"),
            ("eta_afm_fe", "η AFM-FE"), ("eta_afm_afe", "η AFM-AFE")])
        ax = Axis(fig[cld(k, 2), mod1(k, 2)], xlabel="sweep", ylabel=lab)
        y = col(name); ok = .!isnan.(y)
        lines!(ax, sw[ok], y[ok])
        for s in unique(getindex.(rows, 2))      # mark stage boundaries
            i = findfirst(r -> r[2] == s, rows)
            vlines!(ax, sw[i], color=:gray, linestyle=:dash)
        end
    end
    save(outpath, fig)
end

for h5path in ARGS
    label = splitext(basename(h5path))[1]
    plotdir = joinpath(dirname(h5path), "plots", label)
    mkpath(plotdir)
    h5open(h5path, "r") do f
        A = HDF5.attributes(f)
        for name in sort(keys(f["snapshots"]))
            g = f["snapshots"][name]
            a = HDF5.attributes(g)
            title = @sprintf("%s  |  snapshot %s, sweep %d (%s)  |  T = %.2f K, βμ = %.2f  |  E/site = %.5f, n_mono = %.4f",
                             label, name, read(a["sweep"]), read(a["stage"]), read(a["T_K"]),
                             read(a["betamu"]), read(a["energy_per_site"]), read(a["n_monomer"]))
            fig = draw_snapshot(g, title)
            save(joinpath(plotdir, @sprintf("%s_%s_sweep%07d.pdf", label, name, read(a["sweep"]))), fig)
        end
    end
    csv = joinpath(dirname(h5path), "$label.log.csv")
    isfile(csv) && plot_log(csv, joinpath(plotdir, "$(label)_timeseries.pdf"))
    println("plotted $label -> $plotdir")
end
