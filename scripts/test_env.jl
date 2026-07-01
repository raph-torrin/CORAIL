import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using NCDatasets
using DelimitedFiles
"""
Executer pour creer un faux MNT et un fichier de réseau
 de balises simples pour verifier que l'outil fonctionne.
"""
println("Création de l'environnement de test")

root_dir = normpath(joinpath(@__DIR__, ".."))
source_dir = joinpath(root_dir, "data", "source")
network_dir = joinpath(root_dir, "data", "network", "SquareFlat", "in")

mkpath(source_dir)
mkpath(network_dir)

nc_path = joinpath(source_dir, "bathy_flat_2500.nc")
balise_path = joinpath(network_dir, "balise_square.txt")

# --- Bathymétrie Plane ---
# création du cadre
lons = collect(range(0, 0.2, length=100))
lats = collect(range(0, 0.2, length=100))

# Matrice remplie de -2500.0
bathy_data = fill(-2500.0, length(lons), length(lats)) 

# Écriture du fichier NetCDF
ds = NCDataset(nc_path, "c")
defDim(ds, "lon", length(lons))
defDim(ds, "lat", length(lats))

v_lon = defVar(ds, "lon", Float64, ("lon",))
v_lat = defVar(ds, "lat", Float64, ("lat",))
v_z   = defVar(ds, "z", Float64, ("lon", "lat")) 
v_lon[:] = lons
v_lat[:] = lats
v_z[:, :] = bathy_data
close(ds)

# --- Génération du Réseau "SquareFlat" ---
lat0, lon0 = 0.1, 0.1
d = 0.01

# Matrice: [ID, Latitude, Longitude]
balises = [
    A  (lat0 - d)  (lon0 - d); 
    B  (lat0 + d)  (lon0 - d); 
    C  (lat0 + d)  (lon0 + d); 
    D4  (lat0 - d)  (lon0 + d)
]

open(balise_path, "w") do io
    writedlm(io, balises)
end
println(" Fichier créé : data/network/SquareFlat/in/balise_square.txt")