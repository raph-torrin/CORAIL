import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using CORAIL
using Rasters

const NAME_A = length(ARGS) >= 1 ? ARGS[1] : "D"
const NAME_B = length(ARGS) >= 2 ? ARGS[2] : "F"

env, ray_cfg, _ = CORAIL.load_config()

println("Chargement du MNT")
bathy_grid = Raster(env.grd_path)

CORAIL.plot_eigenray(bathy_grid, env, ray_cfg, NAME_A, NAME_B)