import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using CORAIL
using Rasters

env, ray_base, _, networks_dict = CORAIL.load_config()

DO_PLOT      = true
EPS_RANGE    = range(0.0, 0.0147, length=150)
Z_MEAN       = 2550.0
CONST_DC_DZ  = 2 * 1500 / 1300 * (1 - exp(-2 * (Z_MEAN - 1300) / 1300))

out_data_path = joinpath(env.root_dir, "data", "network_ssp_stability.txt")
out_fig_path  = joinpath(env.root_dir, "figures", "network_ssp_stability.pdf")

println("Chargement du MNT")
@time bathy_grid = read(Raster(env.grd_path))

CORAIL.ssp_stability(
    bathy_grid, networks_dict, env.root_dir,
    EPS_RANGE, Z_MEAN, CONST_DC_DZ,
    out_data_path, out_fig_path;
    do_plot = DO_PLOT
)