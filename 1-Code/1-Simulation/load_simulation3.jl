# load_simulation3.jl
# Example 3: Example 2 plus three agricultural land segments with nitrogen loads.
# Author: Megan S. Harris
# Date: May 2025; revised December 2026

include("setup_simulation.jl")

res = run_example(3)
report(res)
write_parameters(res)
save_incidence_matrices(res)

m, QB = res.myLFES, res.hfgt.QB
nb    = m.numBuffers
lakes = [row_of(res.names, "Lake $i") for i in 1:3]
lands = [row_of(res.names, "Land $i") for i in 1:3]
lake_depth = QB[lakes, :] ./ m.area[lakes]
lake_tn    = QB[nb .+ lakes, :] ./ QB[lakes, :]
land_n_kg_ha = QB[nb .+ lands, :] ./ 1000 ./ (m.area[lands] ./ 1e4)   # g -> kg, m^2 -> ha

fig3 = plot_network(weeks(m), lake_depth, lake_tn,
                    joinpath(REPO_ROOT, "0-Data/2-FinalData/LakeConcentrations/sim3_results");
                    land_n_kg_ha = land_n_kg_ha,
                    land_labels = ["Land 1 (soybeans)", "Land 2 (other crops)", "Land 3 (pasture)"])
display(fig3)
