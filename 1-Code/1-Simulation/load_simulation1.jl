# load_simulation1.jl
# Example 1: one lake (Lake 1 -> River Segment 1 -> Point 1 -> River Segment 2 -> Point 2),
# compared with the continuous-time reference solution.
# Author: Megan S. Harris
# Date: May 2025; revised December 2026

include("setup_simulation.jl")

res = run_example(1)
report(res)
write_parameters(res)
save_incidence_matrices(res)

m, QB, ODE = res.myLFES, res.hfgt.QB, res.ode
nb   = m.numBuffers
lake = row_of(res.names, "Lake 1")
depth_hfgt = QB[lake, :]  ./ m.area[lake]
depth_ref  = ODE[lake, :] ./ m.area[lake]
tn_hfgt    = QB[nb + lake, :]  ./ QB[lake, :]
tn_ref     = ODE[nb + lake, :] ./ ODE[lake, :]

fig1 = plot_simulation1(weeks(m), depth_hfgt, depth_ref, tn_hfgt, tn_ref,
                        joinpath(REPO_ROOT, "0-Data/2-FinalData/LakeConcentrations/sim1_results"))
display(fig1)
