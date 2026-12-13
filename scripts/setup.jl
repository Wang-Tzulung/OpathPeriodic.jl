# Resolve the unregistered dependency from a local checkout, even on Julia 1.10.
using Pkg
using TOML

length(ARGS) <= 1 || error("Usage: julia scripts/setup.jl [path/to/Opath.jl]")
periodic = dirname(@__DIR__)
root = isempty(ARGS) ? joinpath(dirname(periodic), "Opath.jl") : abspath(only(ARGS))
project = joinpath(root, "Project.toml")
isfile(project) || error("Missing $project. Supply the standalone Opath.jl checkout.")
expected = TOML.parsefile(joinpath(periodic, "Project.toml"))["deps"]["Opath"]
metadata = TOML.parsefile(project)
get(metadata, "uuid", nothing) == expected ||
    error("Expected standalone Opath UUID $expected at $root")
Pkg.activate(periodic)
Pkg.develop(path=root)
Pkg.instantiate()
