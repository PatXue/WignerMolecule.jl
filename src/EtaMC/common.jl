# Initialize the WignerMC spins
function Carlo.init!(mc::EtaMC, ctx::Carlo.MCContext, params::AbstractDict)
    init_type::Symbol = get(params, :init_type, :rand)

    rand!(ctx.rng, mc.spins)
    if init_type == :fm
        for I in eachindex(mc.spins)
            mc.spins[I] = SpinVector(0, 0, 1)
        end
    elseif init_type == :fe
        for I in eachindex(mc.spins)
            mc.spins[I] = SpinVector(0, 1, 0)
        end
    elseif init_type == :stripe
        for I in eachindex(mc.spins)
            _, y = Tuple(I)
            mc.spins[I] = SpinVector((-1)^y, 0, 0)
        end
    elseif init_type == :afm
        for I in eachindex(mc.spins)
            x, _ = Tuple(I)
            mc.spins[I] = SpinVector(0, 0, (-1)^x)
        end
    end

    update_fourier!(mc)
    return nothing
end

function Carlo.measure!(mc::EtaMC, ctx::Carlo.MCContext)
    Lx, Ly = size(mc.spins)
    N = Lx * Ly
    # Site spin expectations
    mag_v = sum(mc.spins) ./ N
    measure!(ctx, :sk_corr_fe, abs2(mag_v[1]) + abs2(mag_v[2]))
    measure!(ctx, :sk_quar_fe, (abs2(mag_v[1]) + abs2(mag_v[2]))^2)
    measure!(ctx, :sk_corr_fm, abs2(mag_v[3]))
    measure!(ctx, :sk_quar_fm, abs2(mag_v[3])^2)
    measure!(ctx, :Magx, mag_v[1])
    measure!(ctx, :Magy, mag_v[2])
    measure!(ctx, :Magz, mag_v[3])

    # Energy per lattice site
    E = total_energy(mc) / N
    measure!(ctx, :Energy, E)
    measure!(ctx, :Energy2, E^2)
    measure!(ctx, :Energy4, E^4)

    vec_chi = [zeros(3) for _ in 1:3]
    for I in eachindex(IndexCartesian(), mc.spins)
        x, y = Tuple(I)
        mc.chis[I] = chirality(mc.spins, x, y)
        vec_chi[1] += mc.spins[x,y] × mc.spins[x+1,y]
        vec_chi[2] += mc.spins[x,y] × mc.spins[x-1,y+1]
        vec_chi[3] += mc.spins[x,y] × mc.spins[x,y-1]
    end
    for i in 1:3
        measure!(ctx, Symbol(:vec_chi, i), vec_chi[i] * vec_chi[i]')
    end
    measure!(ctx, :chi2avg, sum(abs2, mc.chis) / N)
    update_fourier!(mc)
    mc.chis .= abs2.(mc.chis)

    Ms = [mc.spinks[f(Lx, Ly)..., :] for f in [M2, M3, M]]
    xhat = SVector(1,0,0)
    stripe = sum(i -> abs2((C3^(i-1) * xhat)' * Ms[i]), 1:3)
    measure!(ctx, :sk_corr_stripe, stripe)
    measure!(ctx, :sk_quar_stripe, stripe^2)

    for f in corr_posns
        pos = f(Lx, Ly)
        if mc.corr_rad != 0
            x, y = pos[1], pos[2]
            r = mc.corr_rad
            scorr = sum(sk -> sk * sk', eachslice(mc.spinks[x-r:x+r, y-r:y+r, :], dims=(1,2)))
        else
            sk = mc.spinks[pos..., :]
            scorr = sk * sk'
        end
        measure!(ctx, Symbol("sk_corr_", f), scorr)
    end
    measure!(ctx, Symbol("chik_corr_Γ"), mc.chis[1,1])

    ifft!(mc.chis)
    avgcorrs = zeros(div(Lx, 2))
    for a in disps
        avgcorrs += [mc.chis[mod1.([1,1] + i*a, (Lx, Ly))...] for i in 0:(div(Lx,2)-1)]
    end
    avgcorrs /= 6
    measure!(ctx, :realcorrs, avgcorrs)

    return nothing
end

function Carlo.register_evaluables(::Type{EtaMC}, eval::AbstractEvaluator,
                                   params::AbstractDict)
    T = params[:T]
    N = params[:Lx] * params[:Ly]
    evaluate!(eval, :HeatCap, (:Energy2, :Energy)) do E2, E
        return N * (E2 - E^2) / T^2
    end
    return nothing
end

function Carlo.write_checkpoint(mc::EtaMC, out::HDF5.Group)
    out["spins"] = mc.spins
    return nothing
end
function Carlo.read_checkpoint!(mc::EtaMC, in::HDF5.Group)
    raw_spins = read(in, "spins")
    mc.spins .= map(v -> SVector(v[:data][1], v[:data][2], v[:data][3]), raw_spins)
    update_fourier!(mc)
    return nothing
end
