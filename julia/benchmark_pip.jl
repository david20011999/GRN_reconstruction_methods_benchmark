#!/usr/bin/env julia
#
# benchmark_pip.jl -- sensitivity of BSSM to the posterior inclusion
# probability (PIP) threshold.
#
# For every sample size N and replicate r, BSSM is fitted once and the same
# posterior is evaluated at each PIP threshold (an effect is kept when its PIP
# is >= threshold). The design covers the main sample sizes (N = 10 to 5,000;
# same datasets as benchmark.jl, re-used from simulated_data/ when present)
# and the extended sample sizes N = 10,000 to 500,000, which are simulated
# here.
#
# Usage (from the reproducibility/ folder; see README.md):
#   julia --project=. --threads=1 julia/benchmark_pip.jl --markers 250
#
# Output (in --outdir):
#   data_PIP/benchmark_results_combined_PIP_<K>.xlsx
#   simulated_data/K<K>/data_Sample_Size_<N>_rep<r>.rds
#
# Note: N = 500,000 requires a large amount of memory and run time.

include(joinpath(@__DIR__, "BenchmarkCommon.jl"))
using .BenchmarkCommon
using DataFrames

const DEFAULTS = Dict(
    "markers"      => "250",
    "sample-sizes" => join(vcat(MAIN_N, EXTENDED_N), ","),
    "thresholds"   => "0.5,0.7,0.9,0.95,0.99,0.999",
    "replicates"   => "10",
    "outdir"       => joinpath(dirname(@__DIR__), "results"),
    "keep-mcmc"    => "false",
    "no-resume"    => "false",
)

function main(args)
    opt        = parse_cli(args, DEFAULTS)
    K          = parse(Int, opt["markers"])
    Ns         = parse_int_list(opt["sample-sizes"])
    thresholds = parse_float_list(opt["thresholds"])
    nrepl      = parse(Int, opt["replicates"])
    outdir     = abspath(opt["outdir"])
    keep       = opt["keep-mcmc"] == "true"
    resume     = opt["no-resume"] != "true"
    all(0 .< thresholds .<= 1) || error("PIP thresholds must lie in (0, 1].")

    data_dir  = joinpath(outdir, "simulated_data", "K$(K)")
    work_root = joinpath(outdir, "work", "PIP_K$(K)_T$(Threads.nthreads())")
    wb        = joinpath(outdir, "data_PIP", "benchmark_results_combined_PIP_$(K).xlsx")
    results   = load_results(wb; resume)

    banner("PIP study K = $K | N = $(join(Ns, ", ")) | $nrepl replicates | " *
           "PIP thresholds: $(join(thresholds, ", "))")

    for N in Ns, r in 1:nrepl
        todo = filter(t -> !has_rows(results, "GRN", N, r; pip_threshold = t), thresholds)
        if isempty(todo)
            println("K = $K, N = $N, replicate $r: already complete, skipped.")
            continue
        end
        println("\n--- K = $K | N = $N | replicate $r | BSSM, $(length(todo)) PIP thresholds ---")

        # Datasets are deterministic functions of (K, N, r): re-use the file
        # written by benchmark.jl when it exists, otherwise simulate it.
        sim = prepare_data(K, N, r; data_dir, simulate = false)
        t, post = run_bssm(sim; workdir = joinpath(work_root, "$(scenario_name(N))_rep$(lpad(r, 2, '0'))_BSSM"),
                           keep_mcmc = keep)
        for thr in todo
            append!(results, evaluate_bssm(sim, post, t; threshold = thr);
                    cols = :union, promote = true)
        end
        save_results!(wb, results)
    end
    println("\nFinished. Results: $wb")
end

main(ARGS)
