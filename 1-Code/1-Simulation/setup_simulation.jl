# setup_simulation.jl
# Shared code for the three illustrative examples: build the model from the HFGT
# toolbox output, spin up, simulate, compare with the continuous reference, report.
# Author: Megan S. Harris
# Date: December 2026

using HDF5, SparseArrays, XLSX, LinearAlgebra

# Repository root, so the scripts run from any working directory
REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))

include("0-ProcessRaw/data_processing/load_hdf5.jl")
include("0-ProcessRaw/exogenous_flows/generate_time_series.jl")
include("0-ProcessRaw/matrix_construction/extract_coo_matrix.jl")
include("0-ProcessRaw/matrix_construction/define_buffer_parameters.jl")
include("0-ProcessRaw/matrix_construction/define_process_parameters.jl")
include("0-ProcessRaw/lfes_model/initialize_lfes.jl")
include("0-ProcessRaw/utils/print_system_concept.jl")
include("1-SimulateDiscrete/simulateDiscreteHFGT.jl")
include("2-SimulateDifferential/differential-solution.jl")
include("../2-Visualization/plot_results.jl")

YEAR_SECONDS = 364 * 86400          # 52 weeks
DEFAULT_DT   = 3600                 # 1 h; must not exceed the shortest response time

hdf5_path(n) = joinpath(REPO_ROOT, "0-Data/1-IntermediateData/HDF5s/myLFES-Full-Simulation $n-Default-Base-2.hdf5")
results_dir() = mkpath(joinpath(REPO_ROOT, "0-Data/2-FinalData/Results"))

buffer_keys() = ["hasQBinitCond", "hasQBfinalCond", "hasQBCapacityConstraint",
                 "QBinitCond", "QBfinalCond", "QBmax", "costCoeffQB", "QBminFlow",
                 "area", "elevation"]
process_keys() = ["hasResistance", "hasUEMinusExoConstraint", "hasUEPlusExoConstraint",
                  "hasUEMinusCapacityConstraint", "hasUEPlusCapacityConstraint",
                  "hasQEinitCond", "hasQEfinalCond", "hasQECapacityConstraint",
                  "UEMinusMax", "UEPlusMax", "resistance", "QEinitCond",
                  "QEfinalCond", "QEmax", "costCoeffQE", "duration", "CUMinus", "CUPlus"]

"""Names of the buffers, in the order of the rows of QB (water rows)."""
function buffer_names(hdf5_file)
    g  = hdf5_file["outputData/value/buffer/value/name/value"]
    ks = sort(filter(x -> x != "dims", collect(keys(g))), by = x -> parse(Int, x[2:end]))
    return [String(vec(Char.(read(g[k]["value"])))) for k in ks]
end

"""Build the model of Example n with time step deltaT (s) over 52 weeks."""
function build_lfes(n; deltaT = DEFAULT_DT)
    YEAR_SECONDS % deltaT == 0 || error("ΔT must divide 52 weeks exactly.")
    file_path = hdf5_path(n)
    hdf5_file, _ = load_hdf5(file_path)

    parameters = Dict(
        "verboseMode"     => String(vec(Char.(read(hdf5_file["outputData/value/verboseMode/value/_0/value"])))),
        "numOperands"     => read(hdf5_file["outputData/value/operand/value/number"])["value"],
        "numResources"    => read(hdf5_file["outputData/value/physicalResource/value/number"])["value"],
        "numBuffers"      => read(hdf5_file["outputData/value/buffer/value/number"])["value"],
        "numProcesses"    => read(hdf5_file["outputData/value/systemProcess/value/number"])["value"],
        "numCapabilities" => length(keys(read(hdf5_file["/outputData/value/systemConcept/value/name/value"]))) - 1,
        "trackCapabilities" => 0,
        "simulationDuration" => YEAR_SECONDS,
        "deltaT"          => deltaT,
        "numOptTimeSteps" => YEAR_SECONDS ÷ deltaT,
        "hasOperandNet"   => 0,
        "hasDeviceModels" => 1,
        "tol"             => 0.001,
    )

    buffer_params  = define_buffer_parameters(buffer_keys(), Int8(parameters["numOperands"]), hdf5_file)
    process_params = define_process_parameters(process_keys(), hdf5_file)
    coo = extract_coo_matrix(file_path)
    incMat = Dict("incMatPlus"  => coo_to_sparse(coo["MRho2Pos"]),
                  "incMatMinus" => coo_to_sparse(coo["MRho2Neg"]))

    for key in ["CUMinus", "CUPlus"]
        process_params[key] = [generate_time_series(code_word, parameters, cap_index;
                                   buffer_params = buffer_params, incMatMatrices = incMat)
                               for (cap_index, code_word) in enumerate(process_params[key])]
    end

    myLFES = initialize_lfes(parameters, incMat, buffer_params, process_params)
    names  = buffer_names(hdf5_file)
    close(hdf5_file)
    length(names) == myLFES.numBuffers || error("Buffer names do not match the number of buffers.")
    return myLFES, names
end

"""Spun-up initial storages of Example n (computed with the default 1 h time step)."""
function initial_storages(myLFES)
    QB_xml = Float64.(myLFES.QBinitCond)
    with_N = has_nitrogen_input(myLFES)
    Q0, years = spin_up(myLFES, QB_xml; nitrogen = with_N)
    with_N || (Q0 = set_initial_concentrations(myLFES, Q0, QB_xml))
    return Q0, years
end

"""Example n end to end: build, spin up, simulate (HFGT and continuous reference)."""
function run_example(n; deltaT = DEFAULT_DT)
    myLFES, names = build_lfes(n; deltaT = deltaT)
    τmin = check_time_step(myLFES)
    Q0, years = initial_storages(myLFES)
    runtime = @elapsed hfgt = simulate_hfgt(myLFES, Q0)
    ode = simulate_ode(myLFES, Q0)
    return (n = n, myLFES = myLFES, names = names, Q0 = Q0, spinup_years = years,
            τmin = τmin, hfgt = hfgt, ode = ode, runtime = runtime)
end

weeks(myLFES) = collect(0:myLFES.numOptTimeSteps) .* (myLFES.deltaT / 604800)
row_of(names, name) = findfirst(==(name), names)

"""Total prescribed water (m³) and nitrogen (g) input over the simulation."""
function input_totals(myLFES)
    nb = myLFES.numBuffers
    W_in, N_in = 0.0, 0.0
    for ψ in findall(!iszero, diag(myLFES.DUMinus))
        total = sum(myLFES.CUMinus[ψ, :]) * myLFES.deltaT / myLFES.DUMinus[ψ, ψ]
        if destination_row(myLFES, ψ) <= nb
            W_in += total
        else
            N_in += total
        end
    end
    return W_in, N_in
end

"""Water and nitrogen balance residuals: |input − change in total storage| / input."""
function balance_residuals(myLFES, QB)
    nb = myLFES.numBuffers
    W_in, N_in = input_totals(myLFES)
    dW = sum(QB[1:nb, end]) - sum(QB[1:nb, 1])
    dN = sum(QB[nb+1:2nb, end]) - sum(QB[nb+1:2nb, 1])
    return abs(W_in - dW) / W_in, abs(N_in - dN) / max(N_in, sum(QB[nb+1:2nb, 1]))
end

fmt(x, d = 2) = string(round(x, digits = d))
sci(x) = string(round(x, sigdigits = 2))

"""Agreement between the discrete HFGT simulation and the continuous reference."""
function compare_with_reference(myLFES, QB, ODE)
    nb     = myLFES.numBuffers
    drains = draining_rows(myLFES)
    sink   = first(sink_rows(myLFES))                   # water row of the receiving water
    depth_cm = maximum(maximum(abs.(QB[i, :] .- ODE[i, :])) / myLFES.area[i] for i in drains) * 100
    tn_pct   = maximum(maximum(abs.(QB[nb+i, :] ./ QB[i, :] .- ODE[nb+i, :] ./ ODE[i, :])) /
                       maximum(ODE[nb+i, :] ./ ODE[i, :]) for i in drains) * 100
    out_h    = QB[sink, end] - QB[sink, 1]
    out_o    = ODE[sink, end] - ODE[sink, 1]
    return (depth_cm = depth_cm, tn_pct = tn_pct, outlet_pct = 100 * abs(out_h - out_o) / out_o)
end

"""Print the checks of one example and write its time series to CSV."""
function report(res)
    m, QB, ODE = res.myLFES, res.hfgt.QB, res.ode
    nb    = m.numBuffers
    sink  = first(sink_rows(m))                          # water row of the receiving water
    keep  = setdiff(1:nb, sink_rows(m))                  # every buffer except the receiving water
    rW, rN = balance_residuals(m, QB)
    cmp    = compare_with_reference(m, QB, ODE)
    W_in, N_in = input_totals(m)

    println("\n===== Example $(res.n): ΔT = $(m.deltaT / 3600) h, $(m.numOptTimeSteps) steps =====")
    println("Buffers $nb, capabilities $(m.numCapabilities), run time $(sci(res.runtime)) s")
    println("Spin-up: $(res.spinup_years) years; shortest response time $(fmt(res.τmin / 3600)) h")
    println("Water balance residual $(sci(rW)), nitrogen balance residual $(sci(rN))")
    println("Smallest depth above any outlet: $(fmt(100 * minimum(res.hfgt.min_depth), 1)) cm")
    println("HFGT vs continuous reference: max depth difference $(sci(cmp.depth_cm)) cm, ",
            "max TN difference $(sci(cmp.tn_pct)) %, outlet discharge difference $(sci(cmp.outlet_pct)) %")
    println("Water reaching the receiving water / net water input: ",
            fmt((QB[sink, end] - QB[sink, 1]) / W_in, 3))
    for i in draining_rows(m)
        d  = QB[i, :] ./ m.area[i]
        h0 = m.QBminFlow[i] / m.area[i]
        c  = QB[nb+i, :] ./ QB[i, :]
        println("  ", rpad(res.names[i], 8), " depth ", fmt(minimum(d)), "-", fmt(maximum(d)),
                " m (above outlet ", fmt(minimum(d) - h0), "-", fmt(maximum(d) - h0), " m), TN ",
                fmt(minimum(c)), "-", fmt(maximum(c)), " mg/L")
    end
    if N_in > 0
        N_out = QB[nb+sink, end] - QB[nb+sink, 1]
        println("Nitrogen: input $(fmt(N_in / 1000, 1)) kg, export to receiving water ",
                "$(fmt(N_out / 1000, 1)) kg ($(fmt(100 * N_out / N_in, 1)) %)")
    end

    # Time series of every buffer except the receiving water:
    # depth (m) and TN (mg/L), HFGT and continuous reference ("_ref")
    path = joinpath(results_dir(), "simulation$(res.n)_timeseries.csv")
    open(path, "w") do io
        cols = ["week"]
        for i in keep
            nm = replace(res.names[i], " " => "")
            append!(cols, ["$(nm)_depth_m", "$(nm)_TN_mgL", "$(nm)_depth_m_ref", "$(nm)_TN_mgL_ref"])
        end
        println(io, join(cols, ","))
        t = weeks(m)
        for k in eachindex(t)
            vals = [t[k]]
            for i in keep
                append!(vals, [QB[i, k] / m.area[i], QB[nb+i, k] / QB[i, k],
                               ODE[i, k] / m.area[i], ODE[nb+i, k] / ODE[i, k]])
            end
            println(io, join(string.(round.(vals, sigdigits = 8)), ","))
        end
    end
    println("Saved ", path)
    return merge((rW = rW, rN = rN), cmp)
end

"""Parameter table (paper, Table 1) of Example n, read from the model built from the XML."""
function write_parameters(res)
    m = res.myLFES
    _, τ = response_times(m)
    caps = resistance_caps(m)
    path = joinpath(results_dir(), "simulation$(res.n)_parameters.csv")
    open(path, "w") do io
        println(io, "element,area_ha,threshold_depth_m,response_time_days,resistance_Pa_s_m3")
        for i in 1:m.numBuffers
            j = findfirst(ψ -> origin_row(m, ψ) == i, caps)
            a = m.area[i]
            if isnothing(j)
                println(io, "$(res.names[i]),--,--,--,--")
            else
                println(io, join([res.names[i], fmt(a / 1e4, 1), fmt(m.QBminFlow[i] / a),
                                  fmt(τ[j] / 86400, 3),
                                  fmt(1 / m.reciprocalResistance[caps[j], caps[j]], 0)], ","))
            end
        end
    end
    println("Saved ", path)
end

"""Save M⁺, M⁻ and M of Example n to Excel (as before)."""
function save_incidence_matrices(res)
    file_name = joinpath(REPO_ROOT, "0-Data/1-IntermediateData/IncidenceTensors/simulation$(res.n)_incidence_matrices.xlsx")
    mkpath(dirname(file_name))
    P, N = Matrix(res.myLFES.incMatPlus), Matrix(res.myLFES.incMatMinus)
    XLSX.openxlsx(file_name, mode = "w") do xf
        for (sheetname, A) in (("incMat", P - N), ("incMatPlus", P), ("incMatMinus", N))
            sh = XLSX.addsheet!(xf, sheetname)
            for r in axes(A, 1), c in axes(A, 2)
                sh[XLSX.CellRef(r, c)] = A[r, c]
            end
        end
    end
    println("Incidence matrices saved to $file_name")
end
