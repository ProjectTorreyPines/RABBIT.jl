# RABBIT.jl

Run the RABBIT neutral beam injection code from Julia

Reference: M. Weiland et al., Nuclear Fusion (2018), https://doi.org/10.1088/1741-4326/aabf0f

This package calls the RABBIT library API (`rabbit_lib_init`, `rabbit_lib_step`, ...) directly, like the
RABBIT IMAS actor (`imas/src/rabbit_ids.f90` of the RABBIT repository).

The function `run_rabbit` runs RABBIT for all units of `dd.nbi` at `dd.global_time`. RABBIT is called twice on
the same time slice, so that the second (steady-state) result includes the dilution of the thermal ions by the
fast ions.

Inputs are read from `equilibrium`, `core_profiles`, `nbi`, `pulse_schedule.nbi` (power and energy) and `wall`.
Outputs are stored in the `distributions`, `distribution_sources` and `core_sources` IDSs.

## RabbitParams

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

## Installation

1. Request access to the RABBIT source code on Gitlab and clone it: `git clone git@gitlab.mpcdf.mpg.de:markusw/rabbit.git`
2. Build the shared library `librabbit.so` with cmake, e.g.
   `cmake -B build -DCMAKE_BUILD_TYPE=release -DCMAKE_Fortran_COMPILER=gfortran -DNETCDF_HOME=/opt/local -DOpenMP_Fortran_FLAGS=-fopenmp && cmake --build build`
   (see the RABBIT readme for NetCDF).
3. RABBIT.jl loads `$RABBIT_DIR/lib/librabbit.so`, with `RABBIT_DIR=/usr` if it is not set (the `make install` location).

## Online documentation
For more details, see the [online documentation](https://projecttorreypines.github.io/RABBIT.jl/dev).

![Docs](https://github.com/ProjectTorreyPines/RABBIT.jl/actions/workflows/make_docs.yml/badge.svg)
