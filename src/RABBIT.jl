module RABBIT
using IMAS
import Libdl

Base.@kwdef struct RabbitParams
    # output_settings
    nrhoout::Int = 20             # Number of radial points of the output grid
    # numerics
    norbits::Int = 40             # Number of orbits for the orbit average (per beam energy component)
    distfun_nv::Int = 200         # Velocity points of the distribution function (0 = no distribution function and no neutron rate)
    nLeg::Int = 2                 # Highest Legendre term of the pitch-angle expansion
    orbit_dt_fac::Float64 = 1.56  # Orbit integration time step = orbit_dt_fac / v
    vchangecor::Bool = false      # Correction for the velocity change along the orbit
    # physics
    jumpcor::Int = 2              # Smoothing of the deposition profile in the plasma centre (0 = off)
    Elimitfac::Float64 = 0.0      # Energy limit factor
    cxloss::Bool = false          # Charge-exchange losses of the fast ions
    flast::Float64 = 10.0         # Fudge factor of the colrad model to increase the loss of the highest state
    nmax::Int = 2                 # Number of hydrogen atomic states
    table_path::String = joinpath(dirname(@__DIR__), "tables_highRes")  # Atomic tables
    table_imp_z::Vector{Int} = [4, 5, 6, 28]                # Impurities with a table in table_path (nuclear charge)
    table_imp_a::Vector{Float64} = [9.0, 11.0, 12.0, 59.0]  # and their atomic mass
    # time stepping
    dt::Float64 = 2.0             # Time step [s] of each of the two RABBIT calls: long against the slowing-down time
    verbose::Bool = false         # Show the RABBIT output
end

"""
    run_rabbit(dd::IMAS.dd, rabbit_params::RabbitParams)

Runs RABBIT for all units of `dd.nbi` at `dd.global_time`, equivalent to the RABBIT IMAS actor
(`rabbit/imas/src/rabbit_ids.f90`) on a single time slice.

RABBIT dilutes the thermal ions with the fast-ion density of its previous call, so it is called twice
on the same time slice and the second (steady-state) result is kept.

Outputs are stored in the `distributions`, `distribution_sources` and `core_sources` IDSs.

The RABBIT shared library is loaded from `\$RABBIT_DIR/lib/librabbit.so` (`RABBIT_DIR` defaults to `/usr`).
"""
function run_rabbit(dd::IMAS.dd, rabbit_params::RabbitParams)
    nbeams = length(dd.nbi.unit)
    if nbeams < 1
        return nbeams
    end

    eqt = dd.equilibrium.time_slice[]
    eqt1d = eqt.profiles_1d
    eqt2d = IMAS.findfirst(:rectangular, eqt.profiles_2d)
    cp1d = dd.core_profiles.profiles_1d[]
    nrhoout = rabbit_params.nrhoout

    # PLASMA SPECIES: hydrogen isotopes are the plasma species, the other ions are represented by
    # the impurity table closest to their average charge (densities on axis)
    hydrogenic = [ion for ion in cp1d.ion if ion.element[1].z_n == 1]
    impurities = [ion for ion in cp1d.ion if ion.element[1].z_n != 1]
    aplasma = Float64[ion.element[1].a for ion in hydrogenic]
    zplasma = Float64[ion.element[1].z_n for ion in hydrogenic]
    nsp_plasma = length(hydrogenic)
    sp_plasma_ratio = Float64[IMAS.trapz(cp1d.grid.volume, ion.density_thermal) for ion in hydrogenic]
    sp_plasma_ratio ./= sum(sp_plasma_ratio)
    z_imp_avg = sum(ion.density_thermal[1] * ion.element[1].z_n for ion in impurities) / sum(ion.density_thermal[1] for ion in impurities)
    iimp = argmin(abs.(rabbit_params.table_imp_z .- z_imp_avg))
    aimp = rabbit_params.table_imp_a[iimp]
    zimp = Float64(rabbit_params.table_imp_z[iimp])

    # BEAMS
    if length(dd.pulse_schedule.nbi.unit) != nbeams
        error("pulse_schedule.nbi has $(length(dd.pulse_schedule.nbi.unit)) units, nbi has $nbeams")
    end
    abeam = Float64[nbu.species.a for nbu in dd.nbi.unit]
    zbeam = Float64[nbu.species.z_n for nbu in dd.nbi.unit]
    xstart, xvec, beamwidthpoly = beam_geometry(dd.nbi)
    pinj = Float64[max(0.0, @ddtime(ps.power.reference)) for ps in dd.pulse_schedule.nbi.unit]
    einj = Float64[@ddtime(ps.energy.reference) for ps in dd.pulse_schedule.nbi.unit]
    specmix = reduce(hcat, [current_fractions(nbu) for nbu in dd.nbi.unit]) # (nv, nbeams)
    nv = size(specmix, 1)
    distfun_vmax = 1.25 * sqrt(2.0 * maximum(einj ./ abeam) * IMAS.mks.e / IMAS.mks.m_p)

    # EQUILIBRIUM: dd is in COCOS 11, where psi / 2pi is RABBIT's COCOS 5 flux (as for DD 3 in rabbit_ids.f90)
    R = Vector{Float64}(eqt2d.grid.dim1)
    Z = Vector{Float64}(eqt2d.grid.dim2)
    m = length(R)
    n = length(Z)
    psi2d = Matrix{Float64}(eqt2d.psi ./ 2π)
    psi1d = eqt1d.psi ./ 2π
    l = length(psi1d)
    psi_axis = psi1d[1]
    psi_sep = psi1d[end]
    psi1d_n = (psi1d .- psi_axis) ./ (psi_sep - psi_axis)
    vol = Vector{Float64}(eqt1d.volume)
    area = Vector{Float64}(eqt1d.area)
    rhotor1d = Vector{Float64}(eqt1d.rho_tor_norm)
    rhotor1d[1] = 0.0
    iota = -1.0 ./ eqt1d.q
    F = Vector{Float64}(eqt1d.f)
    rmag = eqt.global_quantities.magnetic_axis.r
    zmag = eqt.global_quantities.magnetic_axis.z

    # LIMITER: the flux surface through (Rlim, Zlim) is RABBIT's orbit-loss boundary
    wall = IMAS.first_wall(dd.wall)
    rlim = outboard_midplane(wall.r, wall.z, zmag)
    rlimarr = Vector{Float64}(wall.r)
    zlimarr = Vector{Float64}(wall.z)

    # KINETIC PROFILES
    rho = Vector{Float64}(cp1d.grid.rho_tor_norm)
    p = length(rho)
    ne = Vector{Float64}(cp1d.electrons.density)
    te = Vector{Float64}(cp1d.electrons.temperature)
    ti = Vector{Float64}(cp1d.t_i_average)
    zeff = Vector{Float64}(cp1d.zeff)
    if ismissing(cp1d, :rotation_frequency_tor_sonic)
        wtor = zeros(p)
    else
        wtor = Vector{Float64}(cp1d.rotation_frequency_tor_sonic)
    end

    # Allocate output arrays
    powe, powi, press, bdep, bdens, jfi, jnbcd, torqe, torqi, torqjxb, torqth, torqthcxloss, torqdepo = (zeros(nrhoout, nbeams) for _ in 1:13)
    nrate, rhoout, bdens_in, dV, dArea = (zeros(nrhoout) for _ in 1:5)
    powe_tot, powi_tot, pshine, prot, porbloss, pcxloss, inbcd = (zeros(nbeams) for _ in 1:7)
    wfi_par, wfi_perp, wfi_par_lab = (zeros(nrhoout, nbeams) for _ in 1:3)
    ierr_init = zeros(Int32, nbeams)
    ierr_step = zeros(Int32, nbeams)
    ierr_deinit = zeros(Int32, nbeams)
    dt = rabbit_params.dt
    output_timing = 1.0

    # CALL RABBIT
    function invoke_ccall(namelist::String)
        # The library keeps its state in (OpenMP thread-private) module variables between these calls
        librabbit = Libdl.dlopen(joinpath(get(ENV, "RABBIT_DIR", "/usr"), "lib", "librabbit.so"))
        ccall(
            Libdl.dlsym(librabbit, :rabbit_lib_init),
            Cvoid,
            (Ptr{Float64}, Ptr{Float64}, Ref{Float64}, Ref{Float64}, Ref{Int32}, # plasma species
                Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ref{Int32}, Ref{Int32}, # beams
                Ref{Int32}, Ptr{Float64}, Ptr{Float64}, Ref{Int32}, Ref{Int32}, Ref{Int32}, Ref{Int32}, # grids
                Ptr{UInt8}, Ref{Int32}, Ptr{Int32}), # namelist, ierr
            aplasma, zplasma, aimp, zimp, nsp_plasma,
            abeam, zbeam, xstart, xvec, beamwidthpoly, nv, nbeams,
            nrhoout, R, Z, m, n, l, p,
            namelist, ncodeunits(namelist), ierr_init
        )
        ccall(Libdl.dlsym(librabbit, :rabbit_lib_set_sp_plasma_ratio), Cvoid, (Ptr{Float64}, Ref{Int32}), sp_plasma_ratio, nsp_plasma)
        ccall(Libdl.dlsym(librabbit, :rabbit_lib_set_limiter_polygon), Cvoid, (Ptr{Float64}, Ptr{Float64}, Ref{Int32}), rlimarr, zlimarr, length(rlimarr))

        # 1st call without, 2nd call with the fast-ion dilution
        for _ in 1:2
            ccall(
                Libdl.dlsym(librabbit, :rabbit_lib_step),
                Cvoid,
                (Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ref{Int32}, # kinetic profiles
                    Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, # equilibrium
                    Ref{Float64}, Ref{Float64}, Ref{Float64}, Ref{Float64}, Ref{Int32}, Ref{Int32}, Ref{Int32},
                    Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ref{Int32}, Ref{Int32}, # beams
                    Ptr{Float64}, Ref{Float64}, Ref{Float64}, # bdens_in, dt, output_timing
                    Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, # profiles
                    Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64},
                    Ptr{Float64}, Ptr{Float64}, Ref{Int32},
                    Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, # scalars
                    Ptr{Int32}, Ptr{Cvoid}), # ierr, rhotor2 (not present)
                rho, ne, te, ti, zeff, wtor, p,
                psi2d, psi1d_n, vol, area, rhotor1d, iota, F,
                psi_sep, psi_axis, rmag, zmag, m, n, l,
                pinj, einj, specmix, nv, nbeams,
                bdens_in, dt, output_timing,
                powe, powi, press, bdep, bdens, jfi, jnbcd,
                torqe, torqi, torqjxb, torqth, torqthcxloss, torqdepo,
                nrate, rhoout, nrhoout,
                powe_tot, powi_tot, pshine, prot, porbloss, pcxloss, inbcd,
                ierr_step, C_NULL
            )
            bdens_in .= vec(sum(bdens; dims=2))
        end

        ccall(Libdl.dlsym(librabbit, :rabbit_lib_get_dV_dArea), Cvoid, (Ptr{Float64}, Ptr{Float64}, Ref{Int32}), dV, dArea, nrhoout)
        ccall(Libdl.dlsym(librabbit, :rabbit_lib_get_wfi), Cvoid, (Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ref{Int32}, Ref{Int32}),
            wfi_par, wfi_perp, wfi_par_lab, nbeams, nrhoout)
        return ccall(Libdl.dlsym(librabbit, :rabbit_lib_deinit), Cvoid, (Ref{Int32}, Ptr{Int32}), nbeams, ierr_deinit)
    end

    mktempdir() do run_dir
        namelist = joinpath(run_dir, "options.nml")
        write_namelist(namelist, rabbit_params, R[1], R[end], rlim, zmag, distfun_vmax)
        if rabbit_params.verbose
            invoke_ccall(namelist)
        else
            redirect_stdout(devnull) do
                redirect_stderr(devnull) do
                    return invoke_ccall(namelist)
                end
            end
        end
    end
    for (stage, ierr) in (("rabbit_lib_init", ierr_init), ("rabbit_lib_step", ierr_step), ("rabbit_lib_deinit", ierr_deinit))
        if any(!=(0), ierr)
            error("$stage failed with error codes $ierr for the beams $([nbu.name for nbu in dd.nbi.unit])")
        end
    end

    # ---------------------------------------------------------
    # SAVE RESULTS INTO DISTRIBUTIONS AND DISTRIBUTION_SOURCES
    # ---------------------------------------------------------
    volume = IMAS.interp1d(eqt1d.rho_tor_norm, eqt1d.volume).(rhoout)
    area_out = IMAS.interp1d(eqt1d.rho_tor_norm, eqt1d.area).(rhoout)
    dd.distributions.code.name = "RABBIT"
    dd.distribution_sources.code.name = "RABBIT"
    resize!(dd.distributions.distribution, nbeams)
    resize!(dd.distribution_sources.source, nbeams)
    # core_sources: RABBIT grid extended to the axis and the edge, so that the linear interpolation
    # does not extrapolate in weird ways
    rho_cs = [0.0; rhoout; 1.0]
    volume_cs = IMAS.interp1d(eqt1d.rho_tor_norm, eqt1d.volume).(rho_cs)
    area_cs = IMAS.interp1d(eqt1d.rho_tor_norm, eqt1d.area).(rho_cs)
    extend(x) = [x[1]; x; x[end]]
    for (ibeam, nbu) in enumerate(dd.nbi.unit)
        dist = dd.distributions.distribution[ibeam]
        dist.species.type.index = 2 # ion
        dist.species.type.name = "ion"
        dist.species.ion.z_ion = nbu.species.z_n
        element = resize!(dist.species.ion.element, 1)[1]
        element.a = nbu.species.a
        element.z_n = nbu.species.z_n
        set_nbi_process!(resize!(dist.process, 1)[1])

        dist1d = resize!(dist.profiles_1d) # global_time
        dist1d.grid.rho_tor_norm = rhoout
        dist1d.grid.volume = volume
        dist1d.grid.area = area_out
        dist1d.density_fast = bdens[:, ibeam]
        dist1d.pressure_fast = press[:, ibeam]
        dist1d.pressure_fast_parallel = 2.0 .* wfi_par[:, ibeam]
        dist1d.current_tor = jnbcd[:, ibeam]
        dist1d.current_fast_tor = jfi[:, ibeam]
        dist1d.torque_tor_j_radial = torqjxb[:, ibeam]
        dist1d.thermalisation.momentum_tor = torqth[:, ibeam]
        dist1d.collisions.electrons.power_thermal = powe[:, ibeam]
        dist1d.collisions.electrons.torque_thermal_tor = torqe[:, ibeam]
        collision_ion = resize!(dist1d.collisions.ion, 1)[1]
        collision_ion.label = ("H", "D", "T")[round(Int, nbu.species.a)]
        collision_ion.z_ion = nbu.species.z_n
        element = resize!(collision_ion.element, 1)[1]
        element.a = nbu.species.a
        element.z_n = nbu.species.z_n
        collision_ion.power_thermal = powi[:, ibeam]
        collision_ion.torque_thermal_tor = torqi[:, ibeam]
        dist_source = resize!(dist1d.source, 1)[1]
        dist_source.particles = bdep[:, ibeam]
        dist_source.momentum_tor = torqdepo[:, ibeam]

        distg = resize!(dist.global_quantities) # global_time
        distg.collisions.electrons.power_thermal = powe_tot[ibeam]
        resize!(distg.collisions.ion, 1)[1].power_thermal = powi_tot[ibeam]
        distg.current_tor = inbcd[ibeam]

        src = dd.distribution_sources.source[ibeam]
        set_nbi_process!(resize!(src.process, 1)[1])
        src1d = resize!(src.profiles_1d) # global_time
        src1d.grid.rho_tor_norm = rhoout
        src1d.particles = bdep[:, ibeam]
        srcg = resize!(src.global_quantities) # global_time
        srcg.power = powe_tot[ibeam] + powi_tot[ibeam]
        srcg.particles = sum(bdep[:, ibeam] .* dV)
        srcg.shinethrough.power = pshine[ibeam]
        srcg.shinethrough.particles = 0.0

        source = resize!(dd.core_sources.source, :nbi, "identifier.name" => nbu.name; wipe=false)
        IMAS.new_source(
            source,
            source.identifier.index,
            nbu.name,
            rho_cs,
            volume_cs,
            area_cs;
            electrons_energy=extend(powe[:, ibeam]),
            total_ion_energy=extend(powi[:, ibeam]),
            electrons_particles=extend(bdep[:, ibeam]),
            j_parallel=extend(jnbcd[:, ibeam]),
            momentum_tor=extend(torqdepo[:, ibeam]))

        # NBI fast-ion particle source
        source1d = source.profiles_1d[]
        ion = resize!(source1d.ion, 1)[1]
        IMAS.ion_element!(ion, 1, nbu.species.a; fast=true)
        ion.particles = source1d.electrons.particles
        ion.particles_inside = source1d.electrons.particles_inside
        ion.energy = source1d.total_ion_energy
        ion.power_inside = source1d.total_ion_power_inside
        ion.fast_particles_energy = einj[ibeam]
    end

    return nbeams
end

"""
    beam_geometry(nbi::IMAS.nbi)

Start positions, unit vectors and width polynomials (3, nbeams) of the beams, averaged over the
beamlets groups of each unit (`nbigeom_imas2rabbit` of `rabbit_ids.f90`)
"""
function beam_geometry(nbi::IMAS.nbi)
    nbeams = length(nbi.unit)
    xstart = zeros(3, nbeams)
    xvec = zeros(3, nbeams)
    beamwidthpoly = zeros(3, nbeams)
    for (ibeam, nbu) in enumerate(nbi.unit)
        groups = nbu.beamlets_group
        if any(!isempty(group.tilting) for group in groups)
            error("nbi.unit[$ibeam]: time-dependent beam tilting is not supported by RABBIT")
        end
        ngroups = length(groups)
        r_start = sum(group.position.r for group in groups) / ngroups
        z_start = sum(group.position.z for group in groups) / ngroups
        phi_start = sum(group.position.phi for group in groups) / ngroups
        r_tan = sum(group.tangency_radius for group in groups) / ngroups
        angle = sum(group.angle for group in groups) / ngroups

        xstart[:, ibeam] .= (r_start * cos(phi_start), r_start * sin(phi_start), z_start)
        l2d = sqrt(r_start^2 - r_tan^2)
        phi_tan = phi_start + atan(l2d, r_tan) * groups[1].direction
        xtan = [r_tan * cos(phi_tan), r_tan * sin(phi_tan), z_start + tan(angle) * l2d]
        xvec[:, ibeam] .= (xtan .- xstart[:, ibeam]) ./ sqrt(sum(abs2, xtan .- xstart[:, ibeam]))

        beamwidthpoly[2, ibeam] = sum(divergence_sigma(group.divergence_component[1]) for group in groups) / ngroups
    end
    return xstart, xvec, beamwidthpoly
end

"""
    divergence_sigma(divergence_component)

Gaussian width [rad] of RABBIT, exp(-θ²/(2σ²)), from the 1/e half-angles of the data dictionary,
exp(-(θ/div)²): σ = div / √2, horizontal and vertical averaged in quadrature
"""
function divergence_sigma(divergence_component)
    divergences = Float64[]
    for field in (:horizontal, :vertical)
        if !ismissing(divergence_component, field) && getproperty(divergence_component, field) > 0.0
            push!(divergences, getproperty(divergence_component, field))
        end
    end
    if isempty(divergences)
        error("nbi: no positive divergence_component[1].horizontal/vertical")
    end
    return sqrt(sum(abs2, divergences) / length(divergences)) / sqrt(2.0)
end

"""
    current_fractions(nbu::IMAS.nbi__unit)

Particle fractions of the full/half/third... energy components at `dd.global_time`, from
`beam_current_fraction` or else converted from `beam_power_fraction`
"""
function current_fractions(nbu::IMAS.nbi__unit)
    if !ismissing(nbu.beam_current_fraction, :data)
        fractions = Vector{Float64}(@ddtime(nbu.beam_current_fraction.data))
    else
        power_fractions = @ddtime(nbu.beam_power_fraction.data)
        fractions = power_fractions .* (1:length(power_fractions))
    end
    return fractions ./ sum(fractions)
end

"""
    outboard_midplane(r::AbstractVector, z::AbstractVector, z0::Real)

Largest major radius at which the closed polygon (r, z) crosses z = z0
"""
function outboard_midplane(r::AbstractVector, z::AbstractVector, z0::Real)
    r0 = -Inf
    for k in 1:length(r)-1
        if z[k] != z[k+1] && (z[k] - z0) * (z[k+1] - z0) <= 0.0
            r0 = max(r0, r[k] + (z0 - z[k]) * (r[k+1] - r[k]) / (z[k+1] - z[k]))
        end
    end
    if r0 == -Inf
        error("The first wall does not cross the midplane z = $z0")
    end
    return r0
end

function set_nbi_process!(process)
    process.type.name = "NBI"
    process.type.description = "NBI"
    process.type.index = 1
    return process
end

fortran(x::Bool) = x ? ".true." : ".false."
fortran(x::Real) = string(x)
fortran(x::AbstractString) = "'$x'"

"""
    write_namelist(filename::AbstractString, rabbit_params::RabbitParams, rmin, rmax, rlim, zlim, distfun_vmax)

Writes the options namelist read by `rabbit_lib_init` (`generate_namelist` of `rabbit_ids.f90`).
Species and limiter polygon are passed to the library directly.
"""
function write_namelist(filename::AbstractString, rabbit_params::RabbitParams, rmin::Real, rmax::Real, rlim::Real, zlim::Real, distfun_vmax::Real)
    groups = (
        species=(),
        output_settings=(nrhoout=rabbit_params.nrhoout, output_timing=1.0, it_orbout=-1),
        numerics=(
            norbits=rabbit_params.norbits,
            distfun_nv=rabbit_params.distfun_nv,
            distfun_vmax=distfun_vmax,
            nLeg=rabbit_params.nLeg,
            orbit_dt_fac=rabbit_params.orbit_dt_fac,
            depo_nxi=0,
            vchangecor=rabbit_params.vchangecor,
            force_dt=-1.0,
            nlospts=0),
        physics=(
            jumpcor=rabbit_params.jumpcor,
            Elimitfac=rabbit_params.Elimitfac,
            table_path=rabbit_params.table_path,
            cxloss=rabbit_params.cxloss,
            flast=rabbit_params.flast,
            Rmax=rmax,
            Rmin=rmin,
            Rlim=rlim,
            Zlim=zlim,
            nmax=rabbit_params.nmax)
    )
    open(filename, "w") do io
        for (group, entries) in pairs(groups)
            println(io, " &$group")
            for (name, value) in pairs(entries)
                println(io, "  $name = $(fortran(value))")
            end
            println(io, " /")
        end
    end
    return filename
end

const document = Dict()
document[Symbol(@__MODULE__)] = [name for name in Base.names(@__MODULE__; all=false, imported=false) if name != Symbol(@__MODULE__)]

end
