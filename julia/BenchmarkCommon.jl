# BenchmarkCommon.jl
#
# Shared code for the simulation benchmark of GRN.jl (BSSM, BL) against
# ssemQr. Included by benchmark.jl and benchmark_pip.jl; not meant to be run
# directly.
#
# Contents
#   * design constants and seeds (identical to those used for the paper)
#   * data simulation with ssemQr::randomeQTLdata (via RCall)
#   * model fitting: ssemQr, BSSM and BL (GRN.jl)
#   * evaluation metrics (all metrics stored in the result workbooks)
#   * workbook I/O with resume support
#   * a minimal command-line parser

module BenchmarkCommon

using RCall
using DataFrames
using XLSX
using Statistics
using LinearAlgebra
using Random
using Printf
using DelimitedFiles
using GRN

export MAIN_N, EXTENDED_N, ZERO_THRESHOLD, MCMC_RANGE, PIP_THRESHOLD,
       BL_TOP_QUANTILE, scenario_name, data_seed, sqtl_for_markers,
       prepare_data, run_ssemqr, run_bssm, run_bl, evaluate_bssm,
       evaluate_bl, add_metadata!, load_results, save_results!,
       has_rows, parse_cli, parse_int_list, parse_float_list,
       parse_string_list, banner

# ==============================================================================
# Design constants (do not change if the paper's results are to be reproduced)
# ==============================================================================

# Sample sizes of the main factorial design and of the extended PIP study.
# The position of N within its block defines the data seed (see data_seed).
const MAIN_N     = [10, 100, 500, 1000, 5000]
const EXTENDED_N = [10000, 50000, 100000, 500000]

const ZERO_THRESHOLD  = 1e-8              # |entry| > 1e-8 counts as non-zero
const MCMC_RANGE      = 10000:10:50000    # burn-in 10,000; thin 10; 50,000 iter.
const PIP_THRESHOLD   = 0.90              # BSSM selection: PIP >= 0.90
const BL_TOP_QUANTILE = 0.90              # BL selection: top 10% |posterior mean|

# Number of simulated genes (Q) and causal eQTL (k) passed to randomeQTLdata.
const Q_GENES = 20
const K_QTL   = 60

scenario_name(N::Integer) = "Sample_Size_$(N)"

"""
    data_seed(N, replicate)

Seed used both for `set.seed()` before simulating a dataset and for
`Random.seed!()` before each GRN.jl fit. It equals 100000 * i + replicate,
where i is the position of N in MAIN_N (main design) or in EXTENDED_N
(extended PIP study, N >= 10,000). These are the seeds of the original runs.
"""
function data_seed(N::Integer, replicate::Integer)
    i = findfirst(==(N), MAIN_N)
    i === nothing && (i = findfirst(==(N), EXTENDED_N))
    i === nothing && error("Sample size N = $N is not part of the design " *
                           "(MAIN_N = $MAIN_N, EXTENDED_N = $EXTENDED_N). " *
                           "Add it to one of these vectors to define its seed.")
    return 100000 * i + replicate
end

"""
    sqtl_for_markers(K)

cis-eQTL sparsity passed to randomeQTLdata. With Q = 20 genes and 3 causal
markers per gene, randomeQTLdata simulates K = Q * 3 / sqtl markers, i.e.
sqtl = 60 / K (0.24, 0.12, 0.075, 0.06 and 0.012 for K = 250, 500, 800,
1,000 and 5,000).
"""
sqtl_for_markers(K::Integer) = K_QTL / K

banner(msg) = println("\n", "="^72, "\n", msg, "\n", "="^72)

# ==============================================================================
# Data simulation (ssemQr::randomeQTLdata)
# ==============================================================================

data_file(data_dir, N, replicate) =
    joinpath(data_dir, "data_$(scenario_name(N))_rep$(replicate).rds")

"""
    prepare_data(K, N, replicate; data_dir, simulate)

Returns the true matrices, the data in GRN.jl orientation and metadata.
If `simulate` is true, or the .rds file does not exist, the dataset is
simulated (and saved); otherwise it is read from disk. Simulation leaves the
embedded R session's RNG in exactly the state of the original runs, which
matters for ssemQr's cross-validation: run ssemQr immediately after a
simulation to reproduce its results bit for bit.
"""
function prepare_data(K::Integer, N::Integer, replicate::Integer;
                      data_dir::AbstractString, simulate::Bool)
    mkpath(data_dir)
    seed = data_seed(N, replicate)
    rds  = data_file(data_dir, N, replicate)
    sqtl = sqtl_for_markers(K)

    if simulate || !isfile(rds)
        R"""
        suppressPackageStartupMessages({
            library(ssemQr); library(fssemR); library(network)
            library(ggnetwork); library(igraph); library(Matrix)
        })
        set.seed($seed)
        data <- randomeQTLdata(n = $N, p = 20, k = 60, sparse = 1.5,
                               sqtl = $sqtl, intercept = 1, sigma2 = 0.10,
                               esize = c(0.15, 0.30), coefs = c(0.15, 0.30),
                               type = "DG", dag = TRUE, overlap = "strong",
                               span = TRUE, qdist = 5, noqtl = TRUE,
                               rmv = 0.05)
        saveRDS(data, file = $rds)
        """
    else
        R"data <- readRDS(file = $rds)"
    end

    out = rcopy(R"""
        rownames(data$Vars$B) <- colnames(data$Vars$B) <-
            rownames(data$Vars$F) <- rownames(data$Data$Y)
        colnames(data$Vars$F) <- rownames(data$Data$X)
        list(B = as.matrix(data$Vars$B), F = as.matrix(data$Vars$F),
             X = as.matrix(data$Data$X), Y = as.matrix(data$Data$Y))
    """)
    Btrue = Matrix{Float64}(out[:B])
    Ftrue = Matrix{Float64}(out[:F])
    size(out[:X], 1) == K ||
        error("randomeQTLdata returned $(size(out[:X], 1)) markers, expected $K.")
    # randomeQTLdata stores genes/markers in rows; GRN.jl expects individuals in rows.
    Yobs = Matrix{Float64}(out[:Y]')
    Xobs = Matrix{Float64}(out[:X]')
    return (Btrue = Btrue, Ftrue = Ftrue, Xobs = Xobs, Yobs = Yobs,
            rds_path = rds, seed = seed, N = N, K = K, replicate = replicate)
end

# ==============================================================================
# Evaluation metrics
# (identical definitions to the runs reported in the paper; the R analysis
#  script selects the metrics that are reported)
# ==============================================================================

summary_vector_to_matrix(v, dims) = permutedims(reshape(v, reverse(dims)))

function safe_cor(x, y; nonzero::Symbol = :none)
    valid = .!ismissing.(x) .& .!ismissing.(y)
    xv = Float64.(x[valid]); yv = Float64.(y[valid])
    if nonzero == :both
        m = (xv .!= 0) .& (yv .!= 0); xv, yv = xv[m], yv[m]
    elseif nonzero == :either
        m = (xv .!= 0) .| (yv .!= 0); xv, yv = xv[m], yv[m]
    elseif nonzero == :true_only
        m = xv .!= 0; xv, yv = xv[m], yv[m]
    end
    length(xv) < 2 && return NaN
    sx, sy = std(xv), std(yv)
    (!isfinite(sx) || !isfinite(sy) || sx == 0 || sy == 0) && return NaN
    return cor(xv, yv)
end

function auprc(trueM, scoreM; threshold = ZERO_THRESHOLD)
    y_true = abs.(vec(trueM)) .> threshold
    scores = Float64.(vec(scoreM))
    keep = isfinite.(scores)
    y_true, scores = y_true[keep], scores[keep]
    npos = sum(y_true)
    (isempty(y_true) || npos == 0 || npos == length(y_true)) && return NaN
    y_sorted = y_true[sortperm(scores; rev = true)]
    tp = cumsum(y_sorted)
    precision = vcat(1.0, tp ./ collect(1:length(y_sorted)))
    recall    = vcat(0.0, tp ./ npos)
    return sum((recall[i] - recall[i-1]) * (precision[i] + precision[i-1]) / 2
               for i in 2:length(recall))
end

# Structural Hamming distance for square (gene-gene) matrices; a reversed
# edge counts as one error.
function calculate_shd(trueM, estM; threshold = ZERO_THRESHOLD)
    size(trueM, 1) != size(trueM, 2) && return NaN
    t = abs.(trueM) .> threshold
    e = abs.(estM) .> threshold
    shd = 0
    n = size(t, 1)
    for i in 1:n, j in (i+1):n
        if t[i, j] == e[i, j] && t[j, i] == e[j, i]
            continue
        elseif (t[i, j] && !t[j, i] && !e[i, j] && e[j, i]) ||
               (!t[i, j] && t[j, i] && e[i, j] && !e[j, i])
            shd += 1
        else
            shd += abs(t[i, j] - e[i, j]) + abs(t[j, i] - e[j, i])
        end
    end
    return Float64(shd)
end

function classification_metrics(trueM, estM; threshold = ZERO_THRESHOLD)
    tb = abs.(vec(trueM)) .> threshold
    eb = abs.(vec(estM)) .> threshold
    TP = sum(eb .& tb);  TN = sum(.!eb .& .!tb)
    FP = sum(eb .& .!tb); FN = sum(.!eb .& tb)
    ratio(a, b) = b > 0 ? a / b : NaN
    denom = sqrt(Float64(TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
    return (TP = TP, TN = TN, FP = FP, FN = FN,
            sensitivity = ratio(TP, TP + FN), specificity = ratio(TN, TN + FP),
            precision = ratio(TP, TP + FP), F1 = ratio(2TP, 2TP + FP + FN),
            FPR = ratio(FP, FP + TN), FNR = ratio(FN, FN + TP),
            accuracy = ratio(TP + TN, TP + TN + FP + FN),
            # MCC is left NaN when its denominator is zero; the R analysis
            # sets it to 0 (Chicco & Jurman 2020).
            MCC = denom > 0 ? (TP * TN - FP * FN) / denom : NaN)
end

function estimation_metrics(trueM, estM; zero_threshold = ZERO_THRESHOLD)
    tv = Float64.(vec(trueM)); ev = Float64.(vec(estM))
    err = ev .- tv
    r_all = safe_cor(tv, ev; nonzero = :none)
    nz = abs.(tv) .> zero_threshold
    if sum(nz) > 1
        e = err[nz]
        rmse_nz, mae_nz, bias_nz = sqrt(mean(e .^ 2)), mean(abs.(e)), mean(e)
    else
        rmse_nz, mae_nz, bias_nz = NaN, NaN, NaN
    end
    r_nz   = safe_cor(tv, ev; nonzero = :true_only)
    r_both = safe_cor(tv, ev; nonzero = :both)
    sq(r) = isfinite(r) ? r^2 : NaN
    return (RMSE = sqrt(mean(err .^ 2)), MAE = mean(abs.(err)), Bias = mean(err),
            Correlation = r_all, R2 = sq(r_all),
            RMSE_nonzero = rmse_nz, MAE_nonzero = mae_nz, Bias_nonzero = bias_nz,
            Correlation_nonzero = r_nz, R2_nonzero = sq(r_nz),
            Correlation_both_nonzero = r_both, R2_both_nonzero = sq(r_both))
end

function evaluate_method(trueM, estM; N, replicate, method, matrix_name,
                         elapsed_time_sec = NaN)
    c = classification_metrics(trueM, estM)
    e = estimation_metrics(trueM, estM)
    return DataFrame(
        scenario = [scenario_name(N)], replicate = [Int(replicate)],
        method = [String(method)], matrix = [String(matrix_name)],
        elapsed_time_sec = [Float64(elapsed_time_sec)],
        TP = [c.TP], TN = [c.TN], FP = [c.FP], FN = [c.FN],
        Sensitivity = [c.sensitivity], Specificity = [c.specificity],
        Precision = [c.precision], F1 = [c.F1], FPR = [c.FPR], FNR = [c.FNR],
        Accuracy = [c.accuracy], MCC = [c.MCC],
        AUPRC = [auprc(trueM, abs.(estM))], SHD = [calculate_shd(trueM, estM)],
        RMSE = [e.RMSE], MAE = [e.MAE], Bias = [e.Bias],
        Correlation = [e.Correlation], R2 = [e.R2],
        RMSE_nonzero = [e.RMSE_nonzero], MAE_nonzero = [e.MAE_nonzero],
        Bias_nonzero = [e.Bias_nonzero],
        Correlation_nonzero = [e.Correlation_nonzero], R2_nonzero = [e.R2_nonzero],
        Correlation_both_nonzero = [e.Correlation_both_nonzero],
        R2_both_nonzero = [e.R2_both_nonzero])
end

# Row for a failed fit: same columns, every metric NaN.
function failed_method(; N, replicate, method, matrix_name)
    df = evaluate_method(zeros(2, 2), zeros(2, 2); N, replicate, method,
                         matrix_name)
    for col in names(df)[5:end]
        df[!, col] = [NaN]
    end
    return df
end

"""
    add_metadata!(df; method, sim, pip_threshold = missing)

Adds prior, MCMC, seed, input-file and run-environment columns. Method labels
follow the original workbooks: "GRN" = BSSM, "GRN_Laplace" = BL, "ssemQr".
"""
function add_metadata!(df; method, sim, pip_threshold = missing)
    n = nrow(df)
    is_grn = method in ("GRN", "GRN_Laplace")
    prior  = method == "GRN" ? "package_default" :
             method == "GRN_Laplace" ? "Laplace" : "N/A"
    df[!, :prior_id]      = fill(is_grn ? (method == "GRN" ? "default" : "laplace") : "N/A", n)
    df[!, :Gprior]        = fill(prior, n)
    df[!, :Qprior]        = fill(prior, n)
    df[!, :Gpi]           = fill(missing, n)
    df[!, :Qpi]           = fill(missing, n)
    df[!, :Rvar]          = fill(missing, n)
    df[!, :PIP_threshold] = Union{Missing,Float64}[pip_threshold for _ in 1:n]
    df[!, :MCMC_start]    = Union{Missing,Int}[is_grn ? first(MCMC_RANGE) : missing for _ in 1:n]
    df[!, :MCMC_step]     = Union{Missing,Int}[is_grn ? step(MCMC_RANGE) : missing for _ in 1:n]
    df[!, :MCMC_end]      = Union{Missing,Int}[is_grn ? last(MCMC_RANGE) : missing for _ in 1:n]
    df[!, :seed]          = fill(sim.seed, n)
    df[!, :input_file]    = fill(basename(sim.rds_path), n)
    df[!, :selection_rule] = fill(method == "GRN" ? "PIP >= threshold" :
                                  method == "GRN_Laplace" ? "top 10% |posterior mean|" :
                                  "ssemQr estimate != 0", n)
    df[!, :n_markers]     = fill(sim.K, n)
    df[!, :julia_threads] = fill(is_grn ? Threads.nthreads() : 1, n)
    return df
end

# ==============================================================================
# Model fitting
# ==============================================================================

"""
    run_ssemqr(sim; outdir)

Fits ssemQr with the pipeline recommended by its authors (ridge start with
10-fold CV over 10 penalties, (lambda, rho) selection over a 10 x 10 grid,
adaptive-lasso fit with at most 1,000 iterations). Errors (e.g. the
non-convergence at N = 10) are caught and reported as NaN rows. Memory
exhaustion at K = 5,000 typically kills the process instead; run_all.sh
therefore does not run ssemQr above SSEMQR_MAX_MARKERS.
"""
function run_ssemqr(sim; outdir::AbstractString)
    mkpath(outdir)
    tag = "$(scenario_name(sim.N))_rep$(sim.replicate)"
    out_B = joinpath(outdir, "ssemqrB_$(tag).txt")
    out_F = joinpath(outdir, "ssemqrF_$(tag).txt")
    rds = sim.rds_path
    res = try
        elapsed = @elapsed begin
            R"""
            library(ssemQr)
            data <- readRDS(file = $rds)
            X <- data$Data$X; Y <- data$Data$Y
            p <- data$Vars$p; q <- data$Vars$q; Sk <- rep(list(1:q), p)
            gamma <- cv.ridgeRegression(X, Y, Sk, ngamma = 10, nfold = 10,
                                        data$Vars$n, data$Vars$p, data$Vars$q)
            fit0 <- ridgeRegression(X, Y, Sk, gamma[1], gamma[2], data$Vars$n,
                                    data$Vars$p, data$Vars$q, trans = FALSE,
                                    sparse = FALSE)
            fitOpt <- opt.SSEMiPALM(X = X, Y = Y, B = fit0$B, F = fit0$F, Sk = Sk,
                                    sigma2 = fit0$sigma2, nlambda = 10, nrho = 10,
                                    p = data$Vars$p, wt = TRUE)
            fitQtl <- SSEMiPALM(X = X, Y = Y, B = fit0$B, F = fit0$F, Sk = Sk,
                                sigma2 = fit0$sigma2, lambda = fitOpt$lambda,
                                rho = fitOpt$rho, Wb = 1 / abs(fit0$B),
                                Wf = 1 / abs(fit0$F), p = data$Vars$p,
                                maxit = 1000, trans = TRUE, strict = TRUE)
            write.table(as.matrix(fitQtl$B), file = $out_B, col.names = FALSE,
                        row.names = FALSE, quote = FALSE)
            write.table(as.matrix(fitQtl$F), file = $out_F, col.names = FALSE,
                        row.names = FALSE, quote = FALSE)
            """
        end
        estB = Array{Float64,2}(readdlm(out_B))
        estF = Array{Float64,2}(readdlm(out_F))
        resB = evaluate_method(sim.Btrue, estB; N = sim.N, replicate = sim.replicate,
                               method = "ssemQr", matrix_name = "B",
                               elapsed_time_sec = elapsed)
        resF = evaluate_method(sim.Ftrue, estF; N = sim.N, replicate = sim.replicate,
                               method = "ssemQr", matrix_name = "F",
                               elapsed_time_sec = elapsed)
        vcat(resB, resF)
    catch err
        println(stderr, "[WARNING] ssemQr failed for $(tag): ",
                sprint(showerror, err), "\nRecording NaN metrics and continuing.")
        vcat(failed_method(; N = sim.N, replicate = sim.replicate,
                                 method = "ssemQr", matrix_name = "B"),
                   failed_method(; N = sim.N, replicate = sim.replicate,
                                 method = "ssemQr", matrix_name = "F"))
    end
    return add_metadata!(res; method = "ssemQr", sim)
end

"""
    read_effects(outdir, file, dims) -> (mean, pip)

Posterior mean and posterior inclusion probability (PIP) of every effect in
a GRN.jl effects file, as matrices with the dimensions of the true matrix.
GRN.jl does not write the spike-and-slab indicators: an effect that is
excluded in an iteration is stored as exactly 0, so the PIP is the share of
retained iterations with a non-zero effect. The PIP has no meaning for BL,
whose effects are never exactly zero.
"""
function read_effects(outdir, file, dims)
    post = GRN.preliminary_posterior(joinpath(outdir, file))
    post.iterations == length(MCMC_RANGE) ||
        error("$(file) holds $(post.iterations) iterations, expected " *
              "$(length(MCMC_RANGE)).")
    return (mean = round.(summary_vector_to_matrix(post.mean, dims), digits = 6),
            pip  = summary_vector_to_matrix(post.pip, dims))
end

# Output is written as uncompressed text (compress = false), as in the paper's
# runs; GRN.jl compresses its output by default, which would add to the run time.
function fit_grn(sim, workdir::AbstractString; laplace::Bool)
    ispath(workdir) && rm(workdir; force = true, recursive = true)
    mkpath(workdir)
    Random.seed!(sim.seed)
    elapsed = @elapsed cd(workdir) do
        if laplace
            GRN.grn(sim.Yobs, sim.Xobs, MCMC_RANGE; outpath = "grn_output",
                    compress = false,
                    priors = (Gprior = GRN.Laplace(), Qprior = GRN.Laplace()))
        else
            GRN.grn(sim.Yobs, sim.Xobs, MCMC_RANGE; outpath = "grn_output",
                    compress = false)
        end
    end
    return elapsed, joinpath(workdir, "grn_output")
end

"""
    run_bssm(sim; workdir) -> (elapsed, posterior)

Fits the Bayesian spike-and-slab model (GRN.jl default priors) and returns
the run time, the posterior means of the effects and the inclusion
probabilities (PIPs) for Lambda_1 (B) and Lambda_2 (F).
"""
function run_bssm(sim; workdir::AbstractString, keep_mcmc::Bool = false)
    elapsed, out = fit_grn(sim, workdir; laplace = false)
    B = read_effects(out, "G_effects.tsv", size(sim.Btrue))
    F = read_effects(out, "Q_effects.tsv", size(sim.Ftrue))
    post = (effB = B.mean, pipB = B.pip, effF = F.mean, pipF = F.pip)
    keep_mcmc || rm(workdir; force = true, recursive = true)
    return elapsed, post
end

"BSSM evaluation at one PIP threshold: effects with PIP < threshold are set to 0."
function evaluate_bssm(sim, post, elapsed; threshold = PIP_THRESHOLD)
    estB = post.effB .* (post.pipB .>= threshold)
    estF = post.effF .* (post.pipF .>= threshold)
    res = vcat(evaluate_method(sim.Btrue, estB; N = sim.N, replicate = sim.replicate,
                               method = "GRN", matrix_name = "B", elapsed_time_sec = elapsed),
               evaluate_method(sim.Ftrue, estF; N = sim.N, replicate = sim.replicate,
                               method = "GRN", matrix_name = "F", elapsed_time_sec = elapsed))
    return add_metadata!(res; method = "GRN", sim, pip_threshold = threshold)
end

"""
    run_bl(sim; workdir) -> (elapsed, posterior)

Fits the Bayesian Lasso (Laplace priors on Lambda_1 and Lambda_2).
"""
function run_bl(sim; workdir::AbstractString, keep_mcmc::Bool = false)
    elapsed, out = fit_grn(sim, workdir; laplace = true)
    post = (effB = read_effects(out, "G_effects.tsv", size(sim.Btrue)).mean,
            effF = read_effects(out, "Q_effects.tsv", size(sim.Ftrue)).mean)
    keep_mcmc || rm(workdir; force = true, recursive = true)
    return elapsed, post
end

"BL evaluation: only entries at or above the 90th percentile of |posterior mean| are kept."
function evaluate_bl(sim, post, elapsed)
    top(M) = M .* (abs.(M) .>= quantile(vec(abs.(M)), BL_TOP_QUANTILE))
    res = vcat(evaluate_method(sim.Btrue, top(post.effB); N = sim.N, replicate = sim.replicate,
                               method = "GRN_Laplace", matrix_name = "B",
                               elapsed_time_sec = elapsed),
               evaluate_method(sim.Ftrue, top(post.effF); N = sim.N, replicate = sim.replicate,
                               method = "GRN_Laplace", matrix_name = "F",
                               elapsed_time_sec = elapsed))
    return add_metadata!(res; method = "GRN_Laplace", sim)
end

# ==============================================================================
# Result workbooks (one sheet, rewritten after every replicate)
# ==============================================================================

const SHEET = "Resultados"   # sheet name of the original workbooks

function load_results(path::AbstractString; resume::Bool)
    (resume && isfile(path)) || return DataFrame()
    df = DataFrame(XLSX.readtable(path, SHEET))
    println("Resuming from $(path): $(nrow(df)) existing rows.")
    return df
end

function save_results!(path::AbstractString, df::DataFrame)
    mkpath(dirname(path))
    XLSX.writetable(path, df; overwrite = true, sheetname = SHEET)
end

"""
    has_rows(df, method, N, replicate; pip_threshold = nothing)

True if `df` already holds the B and F rows of this run (used to resume).
"""
function has_rows(df::DataFrame, method, N, replicate; pip_threshold = nothing)
    nrow(df) == 0 && return false
    m = (string.(df.method) .== method) .&
        (string.(df.scenario) .== scenario_name(N)) .&
        (string.(df.replicate) .== string(replicate))
    if pip_threshold !== nothing
        thr = [ismissing(x) ? NaN : parse(Float64, string(x)) for x in df.PIP_threshold]
        m = m .& isapprox.(thr, pip_threshold)
    end
    return sum(m) >= 2
end

# ==============================================================================
# Command line
# ==============================================================================

"""
    parse_cli(args, defaults) -> Dict{String,String}

Parses `--key value` pairs and `--flag` switches. Keys must be present in
`defaults`; switches take the value "true".
"""
function parse_cli(args::Vector{String}, defaults::Dict{String,String})
    opts = copy(defaults)
    i = 1
    while i <= length(args)
        a = args[i]
        startswith(a, "--") || error("Unexpected argument: $a")
        key = a[3:end]
        if key == "help"
            println("Options (default values):")
            for k in sort(collect(keys(defaults)))
                println("  --$k  [$(defaults[k])]")
            end
            exit(0)
        end
        haskey(defaults, key) || error("Unknown option --$key. Use --help.")
        if i < length(args) && !startswith(args[i+1], "--")
            opts[key] = args[i+1]; i += 2
        else
            opts[key] = "true"; i += 1
        end
    end
    return opts
end

parse_int_list(s)    = [parse(Int, strip(x)) for x in split(s, ",") if !isempty(strip(x))]
parse_float_list(s)  = [parse(Float64, strip(x)) for x in split(s, ",") if !isempty(strip(x))]
parse_string_list(s) = [String(strip(x)) for x in split(s, ",") if !isempty(strip(x))]

end # module
