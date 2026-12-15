# verify.jl
# Numerical verification (paper, Table "Verification"): every example is run with
# ΔT = 24, 6, 1 and 0.25 h from the same spun-up initial state and compared with the
# continuous-time reference solution. ΔT longer than the shortest response time gives a
# warning, and violations are reported rather than stopping the run (strict = false), so
# the table shows what happens at each time step.
# Author: Megan S. Harris
# Date: December 2026

include("setup_simulation.jl")

timesteps = [86400, 21600, 3600, 900]
rows = String[]
for n in 1:3
    m1, _ = build_lfes(n)                       # spin-up at the default 1 h time step
    Q0, years = initial_storages(m1)
    for dT in timesteps
        m, _ = build_lfes(n; deltaT = dT)
        τmin = check_time_step(m)
        runtime = @elapsed r = simulate_hfgt(m, Q0; strict = false)
        ode = simulate_ode(m, Q0)
        stable = all(isfinite, r.QB) && maximum(abs, r.QB) < 1e15
        if stable
            rW, rN = balance_residuals(m, r.QB)
            c = compare_with_reference(m, r.QB, ode)
            vals = [sci(c.depth_cm), sci(c.tn_pct), sci(c.outlet_pct), sci(rW), sci(rN),
                    fmt(100 * minimum(r.min_depth), 2)]
        else
            vals = fill("unstable", 6)
        end
        line = join([string(n), fmt(dT / 3600, 2), fmt(dT / τmin, 2), string(r.first_violation),
                     vals..., string(m.numBuffers), string(m.numCapabilities),
                     string(m.numOptTimeSteps), sci(runtime), string(years)], ",")
        push!(rows, line)
        println(line)
    end
end

path = joinpath(results_dir(), "verification.csv")
open(path, "w") do io
    println(io, "example,dt_h,dt_over_tau_min,first_violating_step,max_depth_diff_cm,max_TN_diff_pct," *
                "outlet_discharge_diff_pct,water_residual,N_residual,min_depth_above_outlet_cm," *
                "buffers,capabilities,time_steps,runtime_s,spinup_years")
    foreach(l -> println(io, l), rows)
end
println("Saved ", path)
