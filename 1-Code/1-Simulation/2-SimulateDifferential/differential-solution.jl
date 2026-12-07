# differential-solution.jl
# Continuous-time reference solution for any of the three examples
# Author: Megan S. Harris
# Date: October 2026; revised December 2026 (all examples, linear-reservoir law)
#
# The equations are written element by element, as a hydrologist would write them
# (paper, Eq. 1): for every transport from buffer o to buffer d
#
#     q = ρ g / (R A_o) (V_o − V_o,min)      (linear reservoir)
#     n = m_o / V_o · q                       (complete mixing)
#     dV_o/dt −= q,  dV_d/dt += q,  dm_o/dt −= n,  dm_d/dt += n
#
# plus the prescribed inputs. Origins, destinations and parameters come from the same
# model object as the discrete simulation, so both describe the same system, but the
# right-hand side does not use the incidence-matrix product or the time step. Solved
# with an adaptive Runge-Kutta method at tight tolerances, it measures the
# time-discretization error of the HFGT simulation.

using DifferentialEquations, LinearAlgebra

function simulate_ode(myLFES, QB0; reltol = 1e-9, abstol = 1e-6)
    nb = myLFES.numBuffers
    ΔT, K = myLFES.deltaT, myLFES.numOptTimeSteps

    # Transports governed by the outflow law: (origin, destination, ρg/(R A_o), V_o,min)
    edges = Tuple{Int,Int,Float64,Float64}[]
    for w in resistance_caps(myLFES)
        o, d = origin_row(myLFES, w), destination_row(myLFES, w)
        push!(edges, (o, d, RHO_G * myLFES.reciprocalResistance[w, w] / myLFES.area[o],
                      myLFES.QBminFlow[o]))
    end

    # Prescribed inputs: destination row and piecewise-constant series (per time step)
    exo    = findall(!iszero, diag(myLFES.DUMinus))
    dest   = [destination_row(myLFES, ψ) for ψ in exo]
    inputs = Matrix(myLFES.CUMinus[exo, :]) ./ Float64.(diag(myLFES.DUMinus)[exo])

    function rhs!(du, u, p, t)
        fill!(du, 0.0)
        k = clamp(floor(Int, t / ΔT) + 1, 1, K)
        for j in eachindex(dest)
            du[dest[j]] += inputs[j, k]
        end
        for (o, d, c, vmin) in edges
            q = c * (u[o] - vmin)
            n = (q > 0 && u[o] > 0) ? u[o + nb] / u[o] * q : 0.0
            du[o]      -= q
            du[d]      += q
            du[o + nb] -= n
            du[d + nb] += n
        end
    end

    T      = K * ΔT
    season = (K ÷ 4) * ΔT                               # inputs change every season
    stops  = collect(season:season:T)
    prob   = ODEProblem(rhs!, Float64.(QB0), (0.0, Float64(T)))
    sol    = solve(prob, Tsit5(); saveat = 0.0:ΔT:T, tstops = stops,
                   reltol = reltol, abstol = abstol)
    return reduce(hcat, sol.u)                          # rows = QB rows, columns = time steps
end
