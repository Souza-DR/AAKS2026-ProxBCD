# Local preview of the documentation, rebuilt whenever a page or a docstring changes.
#
# Once, install LiveServer in a shared environment (keeps it out of docs/Project.toml):
#
#   julia -e 'using Pkg; Pkg.activate("liveserver"; shared=true); Pkg.add("LiveServer")'
#
# Then, from the repository root:
#
#   julia --project=docs -e 'using Pkg; Pkg.instantiate()'
#   julia --project=docs docs/serve.jl
#
# and open http://localhost:8000/ . Stop with Ctrl+C.

push!(LOAD_PATH, "@liveserver")
using LiveServer

root = dirname(@__DIR__)
cd(root)
servedocs(;
    foldername = "docs",
    include_dirs = [joinpath(root, "src")],                       # docstrings
    skip_files = [joinpath(root, "docs", "src", "results.md"),  # written by make.jl itself
                  joinpath(root, "docs", "src", "assets", "trajectories.svg")],
    launch_browser = false,
    port = 8000,
)
