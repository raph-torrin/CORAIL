# scripts/ray_on_bathy.jl
# scripts/ray_on_bathy.jl
import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "..", "src", "EPR_Geodesy.jl"))
using .EPR_Geodesy
using DataInterpolations
using CairoMakie
using DelimitedFiles
using Rasters

const NAME_A = length(ARGS) >= 1 ? ARGS[1] : "D"
const NAME_B = length(ARGS) >= 2 ? ARGS[2] : "F"

env, ray_cfg, phys, _ = EPR_Geodesy.load_config()
raw = readdlm(env.network_file_in)
beacon_names = String.(raw[:, 1])
beacon_lats  = Float64.(raw[:, 2])
beacon_lons  = Float64.(raw[:, 3])

function find_beacon(name::String)
    idx = findfirst(==(name), beacon_names)
    isnothing(idx) && error(
        "Balise \"$name\" introuvable dans $(env.network_file_in).\n" *
        "Noms disponibles : $(join(beacon_names, ", "))"
    )
    return beacon_lats[idx], beacon_lons[idx]
end

latA, lonA = find_beacon(NAME_A)
latB, lonB = find_beacon(NAME_B)
println("Balise $NAME_A : lat = $latA, lon = $lonA")
println("Balise $NAME_B : lat = $latB, lon = $lonB")

bathy_grid = Raster(env.grd_path)
x_raw, topo_raw, lons, lats = EPR_Geodesy.extract_topo_profile(bathy_grid, lonA, latA, lonB, latB)
dist_total = x_raw[end]
n_fine     = 10 * length(x_raw)
x_fine     = collect(range(minimum(x_raw), maximum(x_raw); length = n_fine))
itp_cubic  = DataInterpolations.CubicSpline(topo_raw, x_raw)
topo_cubic = itp_cubic.(x_fine)
x_fine_km  = x_fine ./ 1000
zA         = abs(topo_raw[1])   - ray_cfg.h_trep
zB         = abs(topo_raw[end]) - ray_cfg.h_trep
rays, ssp  = EPR_Geodesy.compute_eigenrays(dist_total, zA, zB, ray_cfg)

isempty(rays) && error("Aucun eigenray trouvé entre $NAME_A et $NAME_B.")

ray        = rays[1]
ymin       = minimum(topo_cubic) - 50
ymax       = maximum(topo_cubic) + 50

# Tracé
fig = Figure(size = (1000, 600), fontsize = 16)

ax = Axis(fig[1, 1],
    xlabel = "Distance (km)",
    ylabel = "Profondeur (m)",
    title  = "Eigenray $NAME_A → $NAME_B",
    limits = ( -0.1, dist_total / 1000 + 0.1, ymin, ymax )
)

# 1. Remplissage de la bathymétrie
band!(ax, x_fine_km, fill(ymin, length(x_fine_km)), topo_cubic,
      color = (:saddlebrown, 0.6))

# Ligne noire au-dessus de la bathymétrie
lines!(ax, x_fine_km, topo_cubic,
       color = :black, linewidth = 1, label = "Bathymétrie (Cubique)")

# 2. Eigenray
r_km = [pt.x / 1000 for pt in ray.path]
z_m  = [pt.z for pt in ray.path]
lines!(ax, r_km, z_m,
       color = :firebrick, linewidth = 1.5, label = "Eigenray")

# 3. Balises
scatter!(ax, [0.0], [-zA],
         marker = :star5, markersize = 16, color = :red, label = "Balise $NAME_A")

scatter!(ax, [dist_total / 1000], [-zB],
         marker = :diamond, markersize = 14, color = :darkgreen, label = "Balise $NAME_B")

# Légende
axislegend(ax, position = :rt)

# Sauvegarde
fig_path = joinpath(@__DIR__, "..", "figures", "ray_bathy_$(NAME_A)_$(NAME_B).png")
mkpath(dirname(fig_path))
save(fig_path, fig, px_per_unit = 2)

println("Figure sauvegardée dans : $fig_path")

# Validation intersection
x_min, x_max = minimum(x_raw), maximum(x_raw)
itp_linear   = DataInterpolations.LinearInterpolation(topo_raw, x_raw)

if EPR_Geodesy.check_ray_topo_intersection(ray, itp_linear, x_min, x_max)
    println("Le rayon acoustique est bloqué par la topographie ($NAME_A → $NAME_B).")
else
    println("Le rayon acoustique n'est pas obstrué par la topographie ($NAME_A → $NAME_B).")
end