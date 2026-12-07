# loadDeviceModelsDiscrete.jl
# Device models for the discrete-time HFGT simulation
# Author: Megan S. Harris
# Date: May 2025; revised December 2026 (linear-reservoir outflow law)
#
# Outflow law (paper, Eq. 14e), one linear equation for every water transport capability:
#
#     U_TranspH2O = ρ g R⁻¹ (M⁻_TranspH2O)ᵀ A⁻¹ (Q_H2O − Q_H2O,min)
#
#   A⁻¹ (Q − Q_min)   depth of water above the outlet of every buffer (m)
#   (M⁻)ᵀ             selects, for each capability, the buffer it draws from
#   ρ g R⁻¹           converts that depth into a volumetric flow (m³/s)
#
# Each draining buffer is therefore a linear reservoir with response time
# τ = R A / (ρ g). There is no maximum, minimum or elevation in the law.
#
# Mixing (Eqs. 14f-14h): a nitrogen transport firing equals the water firing of the
# same transport times the nitrogen concentration in the origin buffer.

using SparseArrays, LinearAlgebra

const RHO_G = 1000.0 * 9.81    # ρ g, pressure per metre of water (Pa/m)

# Row of QB that capability ψ draws from / injects into (nothing if none)
origin_row(myLFES, ψ)      = findfirst(!iszero, myLFES.incMatMinus[:, ψ])
destination_row(myLFES, ψ) = findfirst(!iszero, myLFES.incMatPlus[:, ψ])

# Water transport capabilities governed by the outflow law (hasResistance = true in the XML)
resistance_caps(myLFES) = findall(!iszero, diag(myLFES.hasResistance))

# Mixing capabilities: they pull and inject the same operands at the same buffer, so their
# columns of the net incidence matrix M = M⁺ − M⁻ are zero.
function mixing_caps(myLFES)
    net = myLFES.incMatPlus - myLFES.incMatMinus
    return [ψ for ψ in 1:myLFES.numCapabilities
            if all(iszero, net[:, ψ]) && !all(iszero, myLFES.incMatPlus[:, ψ])]
end

"""Water rows of the buffers that drain through the outflow law."""
draining_rows(myLFES) = unique([origin_row(myLFES, ψ) for ψ in resistance_caps(myLFES)])

"""Rows of QB with no outflow (the receiving water): no negative entry in the net incidence matrix."""
function sink_rows(myLFES)
    net = myLFES.incMatPlus - myLFES.incMatMinus
    return [i for i in 1:size(net, 1) if all(x -> x >= 0, net[i, :])]
end

"""Response time τ = R A / (ρ g) (s) of every capability governed by the outflow law."""
function response_times(myLFES)
    caps = resistance_caps(myLFES)
    R = [1.0 / myLFES.reciprocalResistance[ψ, ψ] for ψ in caps]
    A = [myLFES.area[origin_row(myLFES, ψ)] for ψ in caps]
    return caps, R .* A ./ RHO_G
end

"""Outflow law (Eq. 14e): firings of the water transport capabilities; zero elsewhere."""
function compute_resistance_flow(myLFES, QB_k)
    invA  = [a > 0 ? 1.0 / a : 0.0 for a in myLFES.area]
    depth = invA .* (QB_k .- myLFES.QBminFlow)          # depth above each outlet (m)
    return myLFES.hasResistance * (myLFES.reciprocalResistance *
           (RHO_G .* (transpose(myLFES.incMatMinus) * depth)))
end

"""
Pairs (water capability, nitrogen capability, origin row) that move water and nitrogen
between the same two buffers. Nitrogen rows of QB follow the water rows (row + numBuffers).
"""
function transport_pairs(myLFES)
    nb = myLFES.numBuffers
    mix = mixing_caps(myLFES)
    pairs = Tuple{Int,Int,Int}[]
    for w in resistance_caps(myLFES)
        o, d = origin_row(myLFES, w), destination_row(myLFES, w)
        for ψ in 1:myLFES.numCapabilities
            ψ in mix && continue
            if origin_row(myLFES, ψ) == o + nb && destination_row(myLFES, ψ) == d + nb
                push!(pairs, (w, ψ, o))
            end
        end
    end
    length(pairs) == length(resistance_caps(myLFES)) ||
        error("Every water transport capability needs a matching nitrogen transport capability.")
    return pairs
end

"""Mixing (Eqs. 14f-14h): nitrogen firing = water firing × N/V of the origin buffer."""
function compute_transport_flow!(U, myLFES, QB_k, pairs)
    nb = myLFES.numBuffers
    for (w, n, o) in pairs
        U[n] = (U[w] > 0 && QB_k[o] > 0) ? U[w] * QB_k[o + nb] / QB_k[o] : 0.0
    end
    return U
end
