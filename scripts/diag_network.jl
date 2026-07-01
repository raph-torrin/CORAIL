import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
include(joinpath(@__DIR__, "..", "src", "EPR_Geodesy.jl"))
using .EPR_Geodesy
using Rasters

"""
Prend en entrée un fichier MNT et un fichier txt contenant les positions d'un réseau de balises (id lat lon).
Calcule les eigenrays qui relient effectivement les balises du réseau sans être bloqués par le fond océanique.
Le calcul de rayon acoustique ne sera pas effectué pour les balises espacées de plus de dmax.
Renvoie 4 matrices qui caractérisent le réseau :
        - D      : matrice des distances inter-balises.
        - A      : matrice de connectivité (1 si liaison établie, 0 sinon).
        - TL     : matrice de Transmission Loss (Inf si pas de liaison).
        - T_ray  : matrice des temps de parcours de l'eigenray.
Renvoie également un fichier .gmt listant les paires communicantes pour plot_map.sh.
"""

env, ray, phys, _ = EPR_Geodesy.load_config()

bathy_grid = Raster(env.grd_path)

# Exécution
@time D, TL, A, T_ray = EPR_Geodesy.compute_network_visibility(
    bathy_grid, env.network_file_in, env.out_dir, ray)