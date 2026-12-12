function sample(rng, as, Zs)
    Z = sum(Zs)
    prob = rand(rng)
    for i in eachindex(Zs, as)
        prob -= Zs[i] / Z
        if prob <= 0
            return as[i]
        end
    end
    return last(as)
end

"""
    worm_dimer!(mc::DimerMC{:Worm}, ctx::Carlo.MCContext)

Compute a worm/loop update starting at the dimer'd site `init_pos`. Can
end by forming a full loop, or by meeting a monomer site.
"""
function worm_dimer!(mc::DimerMC{:Worm}, init_pos, T, rng)
    steps = 0
    changes = 0

    pos = init_pos # Current worm head position
    posf = mc.spins[pos...] # Partner of init_pos, termination point
    # Store old config along worm path
    fill!(mc.worm, -1)
    mc.worm[postoint(pos, mc)+1] = postoint(posf, mc)
    mc.worm[postoint(posf, mc)+1] = postoint(pos, mc)
    while true
        Zs = zeros(6)
        for i in 1:6
            posj = pos + disps[i]
            d = Dimer(pos, posj)
            if !ismonomer(posj, mc)
                Zs[i] = exp(-dimer_energy_s(mc, d) / T)
            else
                ΔE = dimer_energy_s(mc, d) - site_energy_s(mc, posj, mc.monospins[posj...])
                Zs[i] = exp(-ΔE / T)
            end
        end

        a = sample(rng, collect(disps), Zs)
        posj = pos + a
        if !mod_equiv(mc.spins[pos...], posj, mc)
            changes += 1
        end
        mc.spins[pos...] = posj
        if ismonomer(posj, mc)              # Terminate at monomer
            delmonomer!(posj, mc)
            addmonomer!(posf, rand(rng, SpinVector), mc)
            mc.spins[posj...] = pos
            break
        elseif mod_equiv(posj, posf, mc)    # Terminate as loop
            mc.spins[posj...] = pos
            break
        end
        if mc.worm[postoint(posj, mc)+1] == -1
            nj = postoint(posj, mc)
            nk = postoint(mc.spins[posj...], mc)
            mc.worm[nj+1] = nk
            mc.worm[nk+1] = nj
        end
        pos, mc.spins[posj...] = mc.spins[posj...], pos
        steps += 1

        if steps > 100 * length(mc.spins) # Retry after loop exceeds 100N
            for i in 1:length(mc.worm)
                if mc.worm[i] != -1
                    pos = inttopos(i-1, mc)
                    posj = inttopos(mc.worm[i], mc)
                    mc.spins[pos...] = posj
                end
            end
            return -1
        end
    end
    return changes
end

"""
    worm_mono!(mc::DimerMC{:Worm}, init_pos, ctx::Carlo.MCContext)

Compute a worm/loop update starting at the monomer site `init_pos`. Can
terminate at any point, forming a monomer at the head
"""
function worm_mono!(mc::DimerMC{:Worm}, init_pos, T, rng)
    steps = 0
    changes = 0

    pos = init_pos # Current worm head position
    new_s = rand(rng, SpinVector)
    # Store old config along worm path
    fill!(mc.worm, -1)
    mc.worm[postoint(pos, mc)+1] = postoint(pos, mc)
    while true
        Zs = zeros(7)
        for i in 1:6
            posj = pos + disps[i]
            if !ismonomer(posj, mc)
                d = Dimer(pos, posj)
                Zs[i] = exp(-dimer_energy_s(mc, d) / T)
            end
        end
        if sum(Zs) == 0.0
            break
        end
        Zs[7] = exp(-site_energy_s(mc, pos, new_s) / T)

        i = sample(rng, 1:7, Zs)
        if i == 7
            delmonomer!(init_pos, mc)
            addmonomer!(pos, new_s, mc)
            break
        end
        posj = pos + disps[i]
        if !mod_equiv(mc.spins[pos...], posj, mc)
            changes += 1
        end
        if mc.worm[postoint(posj, mc)+1] == -1
            nj = postoint(posj, mc)
            nk = postoint(mc.spins[posj...], mc)
            mc.worm[nj+1] = nk
            mc.worm[nk+1] = nj
        end
        mc.spins[pos...] = posj
        pos, mc.spins[posj...] = mc.spins[posj...], pos
        steps += 1

        if steps > 100 * length(mc.spins) # Retry after loop exceeds 100N
            for i in 1:length(mc.worm)
                if mc.worm[i] != -1
                    pos = inttopos(i-1, mc)
                    posj = inttopos(mc.worm[i], mc)
                    mc.spins[pos...] = posj
                end
            end
            return -1
        end
    end
    return changes
end

function Carlo.sweep!(mc::DimerMC{:Worm}, ctx::Carlo.MCContext)
    Lx, Ly = size(mc.spins)
    N = Lx * Ly
    T = calc_temp(mc, ctx)
    rng = ctx.rng
    sweep_dimer!(mc, T, rng)
    # Cap on worms per sweep.  Default (maxworms = 0) keeps the original cap Lx;
    # maxworms > 0 lets short low-T worms run ~N/<worm size> times per sweep.
    wormcap = mc.maxworms > 0 ? mc.maxworms : Lx

    if !is_thermalized(ctx)
        tot_changes = 0
        worms = 0
        while tot_changes < N && worms < wormcap
            pos = SVector(rand(rng, 1:Lx), rand(rng, 1:Ly))
            if ismonomer(pos, mc)
                changes = worm_mono!(mc, pos, T, rng)
            else
                changes = worm_dimer!(mc, pos, T, rng)
            end
            changes = max(1, changes)
            tot_changes += 2 * changes
            mc.Nw[] = addsample(mc.Nw[], 2 * changes)
            worms += 1
        end

    else
        tot_changes = 0
        tot_retries = 0
        worms = min(cld(N, (mc.Nw[]).val), wormcap)
        for _ in 1:worms
            retries = 0
            pos = SVector(rand(rng, 1:Lx), rand(rng, 1:Ly))
            if ismonomer(pos, mc)
                changes = worm_mono!(mc, pos, T, rng)
            else
                changes = worm_dimer!(mc, pos, T, rng)
            end
            if changes == -1
                retries += 1
            end
            changes = max(0, changes)
            tot_changes += changes
            tot_retries += retries
        end
        measure!(ctx, :WormChanges, tot_changes / worms)
        measure!(ctx, :WormRetries, tot_retries / worms)
    end

    sweep_monomer!(mc, T, ctx.rng)
    sweep_η!(mc, T, rng)
end
