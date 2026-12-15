# simulateDiscreteHFGT.jl
# Discrete-time HFGT simulation (Algorithm 1 of the paper), spin-up and checks
# Author: Megan S. Harris
# Date: March 2025; revised December 2026
#
# Each time step:
#   1. prescribed inputs (exogenous constraints, Eq. 14d)
#   2. water transport firings from the outflow law (Eq. 14e)
#   3. nitrogen transport firings from mixing (Eqs. 14f-14h); mixing firings are zero
#   4. QB[k+1] = QB[k] + (M⁺ U⁺ − M⁻ U⁻) ΔT, with U⁺ = U⁻ (zero durations)
#   5. stop if a storage or firing is negative, or a buffer falls below its threshold
#      volume (Eq. 14i). No value is clipped, capped or reset.

using SparseArrays, LinearAlgebra

include("loadDeviceModelsDiscrete.jl")

"""
Warn if ΔT is longer than the shortest response time of any buffer that drains
(paper, Algorithm 1). ΔT ≤ τ is sufficient, not necessary, for every storage to stay at
or above its threshold, so a longer ΔT is a warning, not an error; simulate_hfgt checks
every time step for an actual violation. Returns that shortest response time (s).
"""
function check_time_step(myLFES)
    _, τ = response_times(myLFES)
    τmin = minimum(τ)
    if myLFES.deltaT > τmin
        @warn "ΔT = $(myLFES.deltaT) s is longer than the shortest response time " *
              "τ = $(round(τmin, digits = 1)) s. Storages may fall below their thresholds."
    end
    return τmin
end

"""
Simulate numOptTimeSteps steps from the initial storages QB0.

With strict = true (default) the run stops at the first step that violates Eq. 14i or
draws a buffer below its threshold volume. With strict = false it runs to the end and
reports the violation, which verify.jl uses to show what happens when ΔT > τ.

Returns a named tuple with QB, UEMinus, UEPlus, the smallest depth above each outlet
(min_depth, m, for the rows in drains) and the first violating step (0 if none).
"""
function simulate_hfgt(myLFES, QB0; strict = true)
    all(iszero, myLFES.durations) ||
        error("This simulation assumes zero durations (U⁺ = U⁻); see the paper, Section 3.")

    nQ, K, Ψ, ΔT = length(QB0), myLFES.numOptTimeSteps, myLFES.numCapabilities, myLFES.deltaT
    QB      = zeros(nQ, K + 1)
    UEMinus = zeros(Ψ, K)
    UEPlus  = zeros(Ψ, K)

    exo    = findall(!iszero, diag(myLFES.DUMinus))      # prescribed inputs
    dU     = Float64.(diag(myLFES.DUMinus)[exo])
    res    = resistance_caps(myLFES)
    pairs  = transport_pairs(myLFES)
    mixing = mixing_caps(myLFES)
    drains = draining_rows(myLFES)

    min_depth = fill(Inf, length(drains))
    first_violation = 0
    QB[:, 1] .= QB0

    for k in 1:K
        U = zeros(Ψ)
        U[exo] .= Vector(myLFES.CUMinus[exo, k]) ./ dU               # Eq. 14d
        U[res] .= compute_resistance_flow(myLFES, QB[:, k])[res]     # Eq. 14e
        compute_transport_flow!(U, myLFES, QB[:, k], pairs)          # Eqs. 14f-14h
        U[mixing] .= 0.0                                              # mixing moves no operand

        UEMinus[:, k] .= U
        UEPlus[:, k]  .= U
        QB[:, k + 1] .= QB[:, k] .+ (myLFES.incMatPlus * U .- myLFES.incMatMinus * U) .* ΔT

        depth = (QB[drains, k + 1] .- myLFES.QBminFlow[drains]) ./ myLFES.area[drains]
        min_depth .= min.(min_depth, depth)

        violated = !all(isfinite, QB[:, k + 1]) || minimum(QB[:, k + 1]) < -1e-6 ||
                   minimum(U) < -1e-12 || minimum(depth) < -1e-9
        if violated && first_violation == 0
            first_violation = k
            if strict
                error("Time step $k: a storage or firing is negative, or a buffer fell below its " *
                      "threshold volume (Eq. 14i). ΔT is too long or an input is negative.")
            end
        end
    end
    return (QB = QB, UEMinus = UEMinus, UEPlus = UEPlus, min_depth = min_depth,
            drains = drains, first_violation = first_violation)
end

"""
Spin-up (paper, Section 5.1): repeat the annual inputs until the storages at the start of
the year change by less than rtol between successive years. The receiving water has no
outflow and only accumulates, so it is reset to its initial value each year and excluded
from the test. With nitrogen = false only the water storages must converge (Examples 1
and 2 have no nitrogen input, so their nitrogen is set afterwards).
Returns the initial storages and the number of years.
"""
function spin_up(myLFES, QB0; rtol = 1e-3, max_years = 100, nitrogen = true)
    nb    = myLFES.numBuffers
    sinks = sink_rows(myLFES)
    rows  = setdiff(nitrogen ? (1:length(QB0)) : (1:nb), sinks)
    Q = Float64.(QB0)
    for year in 1:max_years
        Q[sinks] .= QB0[sinks]
        Qend = simulate_hfgt(myLFES, Q).QB[:, end]
        change = maximum(abs.(Qend[rows] .- Q[rows]) ./ max.(abs.(Q[rows]), 1.0))
        Q = Qend
        if change < rtol
            Q[sinks] .= QB0[sinks]
            return Q, year
        end
    end
    error("Spin-up did not converge within $max_years years.")
end

"""
Examples 1 and 2: give every buffer that drains the nitrogen concentration of the XML
initial condition (Lakes 1-3: 1.2, 0.9 and 0.6 mg/L) at its spun-up volume.
"""
function set_initial_concentrations(myLFES, Q, QB_xml)
    nb = myLFES.numBuffers
    Q = copy(Q)
    for i in draining_rows(myLFES)
        Q[nb + i] = Q[i] * QB_xml[nb + i] / QB_xml[i]
    end
    return Q
end

"""True if any prescribed input adds nitrogen (Example 3)."""
function has_nitrogen_input(myLFES)
    nb = myLFES.numBuffers
    return any(ψ -> destination_row(myLFES, ψ) > nb, findall(!iszero, diag(myLFES.DUMinus)))
end
