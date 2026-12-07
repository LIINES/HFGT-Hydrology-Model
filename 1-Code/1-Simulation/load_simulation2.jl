# load_simulation2.jl
# Example 2: three lakes joined by four river segments and two points.
# Author: Megan S. Harris
# Date: May 2025; revised December 2026

include("setup_simulation.jl")

res = run_example(2)
report(res)
write_parameters(res)
save_incidence_matrices(res)

m, QB = res.myLFES, res.hfgt.QB
nb    = m.numBuffers
lakes = [row_of(res.names, "Lake $i") for i in 1:3]
lake_depth = QB[lakes, :] ./ m.area[lakes]
lake_tn    = QB[nb .+ lakes, :] ./ QB[lakes, :]

fig2 = plot_network(weeks(m), lake_depth, lake_tn,
                    joinpath(REPO_ROOT, "0-Data/2-FinalData/LakeConcentrations/sim2_results"))
display(fig2)
