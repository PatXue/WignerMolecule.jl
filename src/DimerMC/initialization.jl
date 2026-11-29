# Initialize the DimerMC spins/etas
const unitcellspins = [(0,1) (0,-1); (1,-1) (-1,1)]
function init_vbs_s!(mc::DimerMC)
    for I in eachindex(IndexCartesian(), mc.spins)
        x, y = Tuple(I)
        # Shift x,y to be inside unit cell
        while y > 2
            x += 1
            y -= 2
        end
        x = mod1(x, 2)
        mc.spins[I] = SVector((Tuple(I) .+ unitcellspins[x,y])...)
    end
end
const unitcelletas = [(-0.81,0.31,0) (0.52,-0.61,0); (0.49,0.61,0) (-0.78,-0.34,0)]
function init_vbs_eta!(mc::DimerMC)
    for I in eachindex(IndexCartesian(), mc.ηs)
        x, y = Tuple(I)
        # Shift x,y to be inside unit cell
        while y > 2
            x += 1
            y -= 2
        end
        x = mod1(x, 2)
        eta = unitcelletas[x,y] ./ norm(unitcelletas[x,y])
        mc.ηs[I] = SVector(eta...)
    end
end

function init_nematic_s!(mc::DimerMC)
    for I in eachindex(IndexCartesian(), mc.spins)
        _, y = Tuple(I)
        mc.spins[I] = Tuple(I) .+ [0,(-1)^y]
    end
end
function init_nematic_s2!(mc::DimerMC)
    for I in eachindex(IndexCartesian(), mc.spins)
        x, y = Tuple(I)
        mc.spins[I] = Tuple(I) .+ [0,(-1)^(x+y)]
    end
end
function init_nematic_eta!(mc::DimerMC)
    for I in eachindex(IndexCartesian(), mc.ηs)
        _, y = Tuple(I)
        if y%2 == 1
            mc.ηs[I] = SVector(0.0,1,0)
        else
            mc.ηs[I] = SVector(1.0,0,0)
        end
    end
end
function init_nematic_eta2!(mc::DimerMC)
    for I in eachindex(IndexCartesian(), mc.ηs)
        x, y = Tuple(I)
        if (x+y)%2 == 0
            mc.ηs[I] = SVector(1.0,0,0)
        else
            mc.ηs[I] = SVector(0.0,1,0)
        end
    end
end

function init_zigzag_s!(mc::DimerMC)
    for I in eachindex(IndexCartesian(), mc.spins)
        _, y = Tuple(I)
        disps = [[0,1], [0,-1], [-1,1], [1,-1]]
        mc.spins[I] = Tuple(I) .+ disps[mod1(y, 4)]
    end
end
function init_zigzag_eta!(mc::DimerMC)
    for I in eachindex(IndexCartesian(), mc.spins)
        _, y = Tuple(I)
        etas = [[1,0,0], [0,1,0], [1,0,0], [0,-1,0]]
        mc.ηs[I] = etas[mod1(y, 4)]
    end
end

function init_rand_dimer!(mc::DimerMC, rng)
    fill!(mc.monospins, SpinVector(0,0,0))
    for I in eachindex(IndexCartesian(), mc.spins)
        x, y = Tuple(I)
        mc.spins[I] = [x, y]
    end

    unvisited = BitSet(0:length(mc.spins)-1)
    while length(unvisited) > 0
        i = rand(rng, unvisited)
        pop!(unvisited, i)
        pos = inttopos(i, mc)
        if !ismonomer(pos, mc)
            continue
        end

        posjs = [pos + a for a in disps]
        while length(posjs) > 0
            j = rand(rng, eachindex(posjs))
            posj = posjs[j]
            deleteat!(posjs, j)
            if ismonomer(posj, mc)
                mc.spins[pos...] = posj
                mc.spins[posj...] = pos
                break
            end
        end

        if ismonomer(pos, mc)
            addmonomer!(pos, rand(rng, SpinVector), mc)
        end
    end

    validate_mc(mc)
end

function Carlo.init!(mc::DimerMC, ctx::Carlo.MCContext, params::AbstractDict)
    init_type = get(params, :init_type, :vbs)
    allmonomers = true
    empty!(mc.monomers)
    if init_type == :vbs
        init_vbs_s!(mc)
        init_vbs_eta!(mc)
        allmonomers = false
    elseif init_type == :vbs_spin
        init_vbs_s!(mc)
        allmonomers = false
    elseif init_type == :nematic
        init_nematic_s!(mc)
        init_nematic_eta!(mc)
        allmonomers = false
    elseif init_type == :nematic2
        init_nematic_s2!(mc)
        init_nematic_eta2!(mc)
        allmonomers = false
    elseif init_type == :zigzag
        init_zigzag_s!(mc)
        init_zigzag_eta!(mc)
        allmonomers = false
    elseif init_type == :vbs_eta
        rand!(ctx.rng, mc.monospins)
        init_vbs_eta!(mc)
    elseif init_type == :rand
        rand!(ctx.rng, mc.monospins)
        rand!(ctx.rng, mc.ηs)
    elseif init_type == :rand_dimer
        init_rand_dimer!(mc, ctx.rng)
        rand!(ctx.rng, mc.ηs)
        allmonomers = false
    elseif init_type == :fm
        for I in eachindex(mc.spins)
            addmonomer!(convert(SVector, I), SVector(0,0,1), mc)
            mc.ηs[I] = SVector(0,0,1)
        end
    elseif init_type == :stripe
        init_stripe!(mc.monospins, mc.ηs)
    elseif init_type == :afm_fe
        init_afm_fe!(mc.monospins, mc.ηs)
    elseif init_type == :afm_afe
        init_afm_afe!(mc.monospins, mc.ηs)
    end

    if allmonomers
        for I in eachindex(mc.spins)
            addmonomer!(convert(SVector, I), mc.monospins[I], mc)
        end
    end
    update_fourier!(mc)
    return nothing
end
