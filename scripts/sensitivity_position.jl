import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using CORAIL
using Rasters

env, ray_base, _, _ = CORAIL.load_config()

N_SIM    = 150
RADIUS_M = 15.0

ray_fast = RayConfig(nbeams = 500)

println("Chargement du MNT")
@time bathy_grid = read(Raster(env.grd_path))

CORAIL.monte_carlo_position(
    bathy_grid, env, ray_fast,
    N_SIM, RADIUS_M
)