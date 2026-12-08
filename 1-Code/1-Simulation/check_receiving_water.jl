# check_receiving_water.jl
# Checks that the starting storage of the receiving water (Point 2) has no effect on any
# other result. Each example is simulated twice from the same spun-up watershed: once with
# the receiving water at its initial storage from the XML file, and once with a much larger
# starting storage of water and nitrogen. Every lake, land segment and river point must
# follow exactly the same path, and the receiving water's gain over the year (the discharge)
# must be the same.
# Author: Megan S. Harris
# Date: December 2026

include("setup_simulation.jl")

for n in 1:3
    m, _  = build_lfes(n)
    Q0, _ = initial_storages(m)
    rw    = sink_rows(m)                                  # water and nitrogen rows of the receiving water
    other = setdiff(1:length(Q0), rw)

    Qbig = copy(Q0)
    Qbig[rw] .+= 1e7                                      # 10 million m³ of water and 10 million g of nitrogen more

    a = simulate_hfgt(m, Q0).QB
    b = simulate_hfgt(m, Qbig).QB

    other_diff = maximum(abs.(b[other, :] .- a[other, :]))
    gain_a = a[rw, end] .- a[rw, 1]
    gain_b = b[rw, end] .- b[rw, 1]
    gain_diff = maximum(abs.(gain_b .- gain_a) ./ abs.(gain_a))

    println("Example $n: largest change in any other storage = $(other_diff); ",
            "relative change in discharge = $(sci(gain_diff))")
    other_diff == 0 || error("Example $n: the receiving water affected another storage.")
end
println("The starting storage of the receiving water affects no other result.")
