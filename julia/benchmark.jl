#!/usr/bin/env julia
#
# benchmark.jl -- simulation benchmark of ssemQr, BSSM and BL for one marker
# density K.
#
# For every sample size N and replicate r it
#   1. simulates the dataset with ssemQr::randomeQTLdata (seed 100000*i + r),
#   2. fits ssemQr, BSSM (GRN.jl, spike-and-slab) and BL (GRN.jl, Laplace),
#   3. evaluates Lambda_1 ("B") and Lambda_2 ("F") against the truth, and
#   4. rewrites the result workbooks after every replicate.
#
# Usage (from the reproducibility/ folder; see README.md):
#   julia --project=. --threads=1 julia/benchmark.jl --markers 250
#   julia --project=. --threads=4 julia/benchmark.jl --markers 250 --methods BSSM,BL
#
# Output (in --outdir), named as expected by analyisis/*.R:
#   1 thread : data/benchmark_results_combined_<K>.xlsx          (ssemQr + BSSM)
#              data/benchmark_results_combined_Laplace_<K>.xlsx  (BL)
#   >1 thread: data_multithread/benchmark_results_combined_multithread_<K>.xlsx
#              (BSSM + BL; used only for the run-time comparison)
#   simulated_data/K<K>/data_Sample_Size_<N>_rep<r>.rds
#   ssemqr_estimates/K<K>/ssemqr{B,F}_Sample_Size_<N>_rep<r>.txt

include(joinpath(@__DIR__, "BenchmarkCommon.jl"))
using .BenchmarkCommon
using DataFrames

const DEFAULTS = Dict(
    "markers"      => "250",
    "sample-sizes" => join(MAIN_N, ","),
    "replicates"   => "10",
    "methods"      => "ssemQr,BSSM,BL",
    "outdir"       => joinpath(dirname(@__DIR__), "results"),
    "keep-mcmc"    => "false",   # keep GRN.jl MCMC sample files (large)
    "no-resume"    => "false",   # recompute runs already in the workbooks
)

function main(args)
    opt      = parse_cli(args, DEFAULTS)
    K        = parse(Int, opt["markers"])
    Ns       = parse_int_list(opt["sample-sizes"])
    nrepl    = parse(Int, opt["replicates"])
    methods  = parse_string_list(opt["methods"])
    outdir   = abspath(opt["outdir"])
    keep     = opt["keep-mcmc"] == "true"
    resume   = opt["no-resume"] != "true"
    nthreads = Threads.nthreads()

    unknown = setdiff(methods, ["ssemQr", "BSSM", "BL"])
    isempty(unknown) || error("Unknown method(s): $(join(unknown, ", "))")
    if nthreads > 1 && "ssemQr" in methods
        println("[NOTE] ssemQr is single-threaded and is not run in a ",
                "$(nthreads)-thread benchmark; running BSSM/BL only.")
        filter!(!=("ssemQr"), methods)
    end
    isempty(methods) && error("No method to run.")

    data_dir   = joinpath(outdir, "simulated_data", "K$(K)")
    ssemqr_dir = joinpath(outdir, "ssemqr_estimates", "K$(K)")
    work_root  = joinpath(outdir, "work", "K$(K)_T$(nthreads)")

    # Workbook paths (names expected by the R analysis scripts).
    if nthreads == 1
        wb_main = joinpath(outdir, "data", "benchmark_results_combined_$(K).xlsx")
        wb_bl   = joinpath(outdir, "data", "benchmark_results_combined_Laplace_$(K).xlsx")
    else
        wb_main = joinpath(outdir, "data_multithread",
                           "benchmark_results_combined_multithread_$(K).xlsx")
        wb_bl   = wb_main
    end
    res_main = load_results(wb_main; resume)
    res_bl   = wb_bl == wb_main ? res_main : load_results(wb_bl; resume)

    banner("Benchmark K = $K | N = $(join(Ns, ", ")) | $nrepl replicates | " *
           "methods: $(join(methods, ", ")) | Julia threads: $nthreads")

    for N in Ns, r in 1:nrepl
        todo = filter(m -> !has_rows(m == "BL" ? res_bl : res_main,
                                     Dict("ssemQr" => "ssemQr", "BSSM" => "GRN",
                                          "BL" => "GRN_Laplace")[m], N, r),
                      methods)
        if isempty(todo)
            println("K = $K, N = $N, replicate $r: already complete, skipped.")
            continue
        end
        println("\n--- K = $K | N = $N | replicate $r | running: $(join(todo, ", ")) ---")

        # ssemQr must run right after the simulation so that R's RNG (used by
        # its cross-validation) is in the same state as in the original runs.
        sim = prepare_data(K, N, r; data_dir, simulate = "ssemQr" in todo)

        if "ssemQr" in todo
            println("ssemQr ...")
            append!(res_main, run_ssemqr(sim; outdir = ssemqr_dir); cols = :union, promote = true)
            save_results!(wb_main, res_main)
        end
        if "BSSM" in todo
            println("BSSM (GRN.jl) ...")
            t, post = run_bssm(sim; workdir = joinpath(work_root, "$(scenario_name(N))_rep$(lpad(r, 2, '0'))_BSSM"),
                               keep_mcmc = keep)
            append!(res_main, evaluate_bssm(sim, post, t); cols = :union, promote = true)
            save_results!(wb_main, res_main)
        end
        if "BL" in todo
            println("BL (GRN.jl, Laplace priors) ...")
            t, post = run_bl(sim; workdir = joinpath(work_root, "$(scenario_name(N))_rep$(lpad(r, 2, '0'))_BL"),
                             keep_mcmc = keep)
            append!(res_bl, evaluate_bl(sim, post, t); cols = :union, promote = true)
            save_results!(wb_bl, res_bl)
        end
    end
    println("\nFinished. Results: $(wb_main)", wb_bl == wb_main ? "" : " and $(wb_bl)")
end

main(ARGS)
