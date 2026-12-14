#!/usr/bin/env julia
#
# Creates the Julia environment of the pipeline in reproducibility/
# (Project.toml + Manifest.toml).
#
#   julia setup/install_julia_packages.jl
#
# GRN.jl is installed from https://github.com/BgroveP/GRN (main branch).
# Optional environment variables:
#   GRN_JL_REV     tag, branch or commit to install instead of main
#   GRN_JL_SOURCE  other git URL, or local path of a GRN.jl clone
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

src = get(ENV, "GRN_JL_SOURCE", "https://github.com/BgroveP/GRN")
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
