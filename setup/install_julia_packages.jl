#!/usr/bin/env julia
#
# Creates the Julia environment of the pipeline in reproducibility/
# (Project.toml + Manifest.toml).
#
#   GRN_JL_SOURCE=<git URL or local path of GRN.jl> [GRN_JL_REV=<tag/commit>] \
#       julia setup/install_julia_packages.jl
#
# RCall needs R: if it is not found automatically, set R_HOME to the R
# installation (R.home() in R) before running this script.
#
# After a successful installation, keep the generated Manifest.toml together
# with the results: it pins the exact version of every Julia package.

using Pkg

const PROJECT_DIR = dirname(@__DIR__)
Pkg.activate(PROJECT_DIR)

Pkg.add(["RCall", "DataFrames", "XLSX", "DelimitedFiles", "Statistics",
         "LinearAlgebra", "Random", "Printf"])

src = get(ENV, "GRN_JL_SOURCE", "")
if isempty(src)
    error("Set GRN_JL_SOURCE to the git URL or local path of GRN.jl " *
          "(optionally GRN_JL_REV to the tag/commit used for the paper).")
end
rev = get(ENV, "GRN_JL_REV", "")
if isdir(src)
    Pkg.develop(path = src)
elseif isempty(rev)
    Pkg.add(url = src)
else
    Pkg.add(url = src, rev = rev)
end

Pkg.instantiate()
Pkg.precompile()
Pkg.status()
println("\nJulia environment ready in $(PROJECT_DIR).")
