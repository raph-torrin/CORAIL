module CORAIL

using AcousticRayTracers
using DataInterpolations
using NCDatasets
using Rasters
using UnderwaterAcoustics
using DelimitedFiles
using Plots, Plots.PlotMeasures
using Base: @kwdef 
using TOML

const PROJECT_ROOT = normpath(joinpath(@__DIR__, ".."))

@kwdef struct RayConfig
    ssp                  = MunkSSP()
    f::Float64           = 20000.0
    h_trep::Float64      = 3.5
    dmax::Float64        = 5000.0
    nbeams::Int          = 2000
    ds::Float64          = 5.0
    ocean_depth::Float64 = 4000.0
    max_angle::Float64   = deg2rad(25.0)
    atol::Float64        = 1e-7
end

@kwdef struct EnvConfig
    n_bal::Int               = 0
    network_name::String     = "SquareFlat"
    network_filename::String = "network_square.txt"
    root_dir::String         = PROJECT_ROOT
    grd_path::String         = joinpath(root_dir, "data", "source", "bathy_flat_2500.nc")
    network_file_in::String  = joinpath(root_dir, "data", "network", network_name, "in", network_filename)
    out_dir::String          = joinpath(root_dir, "data", "network", network_name, "out")

    lat0::Float64  = 0.0
    lon0::Float64  = 0.0
    h0::Float64    = 0.0
    alpha::Float64 = 0.0
end

"""
Lit le fichier config.toml et retourne les objets de configuration,
ainsi que le dictionnaire complet des réseaux.
"""
function load_config(toml_path::String = joinpath(PROJECT_ROOT, "config.toml"))
    if !isfile(toml_path)
        @warn "Fichier $toml_path introuvable. Utilisation de l'environnement de test."
        return EnvConfig(), RayConfig(), Dict{Int, NamedTuple}()
    end

    parsed = TOML.parsefile(toml_path)

    # --- Réseaux ---
    haskey(parsed, "Networks") || error("La section [Networks] est absente du fichier config.toml.")
    networks_dict = Dict{Int, NamedTuple}(
        parse(Int, k) => (name = v["name"], network = v["network"])
        for (k, v) in parsed["Networks"]
    )

    # --- EnvConfig ---
    env_dict  = get(parsed, "Environment", Dict())
    n_bal     = get(env_dict, "n_bal", 0)

    if n_bal != 0 && !haskey(networks_dict, n_bal)
        error("Le réseau n_bal=$n_bal demandé dans [Environment] n'existe pas dans [Networks].")
    end

    net_name, net_file = if n_bal == 0
        "SquareFlat", "network_square.txt"
    else
        networks_dict[n_bal].name, networks_dict[n_bal].network
    end

    grd_path_raw = get(env_dict, "grd_path", "")
    grd_path     = isempty(grd_path_raw) ?
        joinpath(PROJECT_ROOT, "data", "source", "bathy_flat_2500.nc") :
        grd_path_raw

    _ref = EnvConfig()
    env = EnvConfig(
        n_bal            = n_bal,
        network_name     = net_name,
        network_filename = net_file,
        grd_path         = grd_path,
        network_file_in  = joinpath(PROJECT_ROOT, "data", "network", net_name, "in", net_file),
        out_dir          = joinpath(PROJECT_ROOT, "data", "network", net_name, "out"),
        lat0             = get(env_dict, "lat0",  _ref.lat0),
        lon0             = get(env_dict, "lon0",  _ref.lon0),
        h0               = get(env_dict, "h0",    _ref.h0),
        alpha            = get(env_dict, "alpha", _ref.alpha),
    )

    # --- RayConfig ---
    ac_dict = get(parsed, "Acoustics", Dict())
    _rref   = RayConfig()
    ray = RayConfig(
        f         = get(ac_dict, "f",             _rref.f),
        h_trep    = get(ac_dict, "h_trep",        _rref.h_trep),
        dmax      = get(ac_dict, "dmax",          _rref.dmax),
        nbeams    = get(ac_dict, "nbeams",        _rref.nbeams),
        ds        = get(ac_dict, "ds",            _rref.ds),
        max_angle = deg2rad(get(ac_dict, "max_angle_deg", rad2deg(_rref.max_angle))),
    )

    return env, ray, networks_dict
end

export haversine_dist, spherical_to_cartesian, cartesian_to_spherical 
export extract_topo_profile, plot_eigenray
export MunkSSP, compute_eigenrays, check_ray_topo_intersection
export compute_link, compute_network_visibility
export perturb_positions, check_link_fast, monte_carlo_position, ssp_stability
export export_gmt_segments
export RayConfig, EnvConfig, load_config 

include("other.jl")
include("sensitivity_test.jl")
include("acoustics.jl")
end