mutable struct DimerMC{AlgType} <: AbstractMC
    T::Float64          # Temperature
    init_T::Float64     # Initial temperature (for thermalization)
    H0::Float64
    params::WignerParams
    fug::Float64        # Fugacity of a dimer

    spins::PeriodicMatrix{SVector{2,Int}}   # Matrix holding position (x,y) of entangled partner
    monospins::PeriodicMatrix{SpinVector}
    ηs::PeriodicMatrix{SpinVector}
    monomers::BitSet
    worm::Vector{Int}                       # Store previous config along worm path

    sks::PeriodicArray{ComplexF64, 3}
    ηks::PeriodicArray{ComplexF64, 3}       # Fourier transformed ηs
    corr_rad::Int                           # Radius around which to sum correlations
    Nw::Ref{Expectation}                    # Average size of worm
    realcorrs::Bool
    maxworms::Int       # cap on worms per sweep (:Worm); 0 = default cap Lx
end

function DimerMC(; T=0, init_T=0, wigparams=default_params,
    fug=1.0, Lx=48, Ly=48, algtype=:Heatbath, corr_rad=0, realcorrs=false, maxworms=0)
    init_ss = fill(zeros(SVector{2,Int}), (Lx, Ly))
    init_ssmono = fill(zeros(SpinVector), (Lx, Ly))
    init_ηs = fill(zeros(SpinVector), (Lx, Ly))
    H0 = norm(wigparams)
    Nw = Ref{Expectation}(Expectation(Lx, 0))

    if algtype == :Worm
        worm = fill(-1, Lx * Ly)
    else
        worm = []
    end

    return DimerMC{algtype}(
        T, init_T, H0, wigparams, fug,
        init_ss, init_ssmono, init_ηs,
        BitSet(0:Lx*Ly-1), worm,
        Array{ComplexF64}(undef, (Lx, Ly, 4)),
        Array{ComplexF64}(undef, (Lx, Ly, 3)),
        corr_rad, Nw, realcorrs, maxworms
    )
end

function DimerMC(params::AbstractDict)
    Lx, Ly = params[:Lx], params[:Ly]
    T = params[:T]
    init_T = get(params, :init_T, T)
    wigparams = params[:wigparams]
    fug = try
        params[:fug]
    catch
        exp(-params[:mu] / T)
    end
    algtype = get(params, :algtype, :Heatbath)
    corr_rad = get(params, :corr_rad, 0)
    realcorrs = get(params, :realcorrs, false)
    maxworms = get(params, :maxworms, 0)

    return DimerMC(; T, init_T, wigparams, fug, Lx, Ly, algtype, corr_rad, realcorrs, maxworms)
end
