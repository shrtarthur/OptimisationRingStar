depotTemp = /tmp/julia_depot_e12202370_ringStarProblem
runUniv = JULIA_DEPOT_PATH=$(depotTemp) GKSwstype=100 julia
main = optimisationAnneauEtoile.jl

all: setupUniv runUniv clearUniv

setupUniv:
	$(runUniv) -e 'using Pkg; \
	Pkg.add(name="GR", version="0.66"); \
	Pkg.pin("GR"); \
	Pkg.add(name="Plots", version="1.32"); \
	Pkg.add(["JuMP", "GLPK", "BenchmarkTools", "MathOptInterface"]); \
	Pkg.precompile()'

setup:
	julia -e 'using Pkg; \
	Pkg.add(["JuMP", "GLPK", "Plots", "BenchmarkTools", "MathOptInterface"]); \
	Pkg.precompile()'

runUniv:
	$(runUniv) $(main)

run:
	julia $(main)

clearUniv:
	rm -rf $(depotTemp)
