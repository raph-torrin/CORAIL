module EPR_Geodesy

using AcousticRayTracers
using DataInterpolations
using Extents
using NCDatasets
using Rasters
using UnderwaterAcoustics
using DelimitedFiles
using Plots, Plots.PlotMeasures
using Base: @kwdef 
using TOML
using PyCall

const PROJECT_ROOT = normpath(joinpath(@__DIR__, ".."))

@kwdef struct RayConfig
    ssp                  = EPR_Geodesy.MunkSSP() 
    f::Float64           = 20000.0
    h_trep::Float64      = 3.5
    dmax::Float64        = 5000.0
    nbeams::Int          = 2000
    ds::Float64          = 5.0
    ocean_depth::Float64 = 4000.0
    max_angle::Float64   = deg2rad(25) 
    atol::Float64        = 1e-7
end

# On met le réseau "SquareFlat" par défaut, avec la bathy plate
@kwdef struct EnvConfig
    n_bal::Int = 0
    network_name::String    = "SquareFlat"
    network_filename::String = "network_square.txt"
    root_dir::String        = PROJECT_ROOT
    
    grd_path::String        = joinpath(root_dir, "data", "source", "bathy_flat_2500.nc")
    network_file_in::String  = joinpath(root_dir, "data", "network", network_name, "in", network_filename)
    out_dir::String         = joinpath(root_dir, "data", "network", network_name, "out")
end

"""
Lit le fichier config.toml et retourne les trois objets de configuration, 
ainsi que le dictionnaire complet des réseaux.
"""
function load_config(toml_path::String = joinpath(PROJECT_ROOT, "config.toml"))
    if !isfile(toml_path)
        @warn "Fichier $toml_path introuvable. Utilisation de l'environnement de test (SquareFlat)."
        return EnvConfig(), RayConfig(), Dict{Int, NamedTuple}()
    end

    parsed = TOML.parsefile(toml_path)
    
    # Dictionnaire des réseaux
    networks_dict = Dict{Int, NamedTuple}()
    if haskey(parsed, "Networks")
        for (k, v) in parsed["Networks"]
            id = parse(Int, k)
            networks_dict[id] = (name = v["name"], network = v["network"])
        end
    else
        error("La section [Networks] est absente du fichier config.toml.")
    end

    # EnvConfig
    env_dict = get(parsed, "Environment", Dict())
    # Si le TOML n'a pas n_bal, on bascule sur l'environnement de test (ex: 0)
    n_bal_user = get(env_dict, "n_bal", 0) 
    
    if !haskey(networks_dict, n_bal_user) && n_bal_user != 0
        error("Le réseau n_bal=$n_bal_user demandé dans [Environment] n'existe pas dans [Networks].")
    end
    
    if n_bal_user == 0
        # Réseau de secours statique si le TOML pointe sur 0
        net_name = "SquareFlat"
        net_network = "network_square.txt"
    else
        net_name = networks_dict[n_bal_user].name
        net_network = networks_dict[n_bal_user].network
    end
    
    grd_path_user = get(env_dict, "grd_path", "")
    
    # Si l'utilisateur a laissé vide, on prend la bathy plate par défaut.
    final_grd_path = isempty(grd_path_user) ? joinpath(PROJECT_ROOT, "data", "source", "bathy_flat_2500.nc") : grd_path_user
    
    env = EnvConfig(
        n_bal = n_bal_user,
        network_name = net_name,
        network_filename = net_network,
        grd_path = final_grd_path,
        network_file_in = joinpath(PROJECT_ROOT, "data", "network", net_name, "in", net_network),
        out_dir = joinpath(PROJECT_ROOT, "data", "network", net_name, "out")
    )
    
    # 3. Construction de RayConfig et ModelConfig
    ac_dict = get(parsed, "Acoustics", Dict())
    ray = RayConfig(
        f         = get(ac_dict, "f", 20000.0),
        h_trep    = get(ac_dict, "h_trep", 3.5),
        dmax      = get(ac_dict, "dmax", 5000.0),
        nbeams    = get(ac_dict, "nbeams", 2000),
        ds        = get(ac_dict, "ds", 5.0),
        max_angle = deg2rad(get(ac_dict, "max_angle_deg", 25.0))
    )
    
    return env, ray, networks_dict
end

export haversine_dist, spherical_to_cartesian, cartesian_to_spherical 
export extract_topo_profile
export MunkSSP, compute_eigenrays, check_ray_topo_intersection, compute_link, compute_network_visibility
export highlight_cells, perturb_positions, check_link_fast
export export_gmt_segments
export ModelConfig, RayConfig, EnvConfig
export load_config

include("other.jl")
include("acoustics.jl")
end