# scripts/run_monte_carlo_heatmap.jl

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using NCDatasets, Rasters, DelimitedFiles
using DataInterpolations
using CairoMakie
using Printf

include(joinpath(@__DIR__, "..", "src", "EPR_Geodesy.jl"))
using .EPR_Geodesy

@time begin
    println("Chargement de la configuration...")
    env, ray, phys, _ = EPR_Geodesy.load_config()
    
    ray_fast = EPR_Geodesy.RayConfig(
        ssp         = ray.ssp,
        f           = ray.f,
        h_trep      = ray.h_trep,
        dmax        = ray.dmax,
        nbeams      = 500,
        ds          = ray.ds,
        ocean_depth = ray.ocean_depth,
        max_angle   = ray.max_angle,
        atol        = ray.atol
    )

    N_sim    = 150
    radius_m = 15.0

    root_dir        = env.root_dir
    grd_path        = env.grd_path
    network_file_in = env.network_file_in
    network_name    = env.network_name

    # --- CHARGEMENT ---
    println("Chargement du Raster...")
    bathy_grid = read(Raster(grd_path))

    data      = readdlm(network_file_in)
    ids       = data[:,1]
    ids_str   = string.(ids)
    lats_init = Float64.(data[:, 2])
    lons_init = Float64.(data[:, 3])
    n         = length(lats_init)
    pairs     = [(i, j) for i in 1:n for j in (i+1):n]

    # --- ÉCHAUFFEMENT DU COMPILATEUR ---
    println("Préparation du compilateur...")
    EPR_Geodesy.compute_eigenrays(100.0, ray_fast.h_trep, ray_fast.h_trep, ray_fast)
    EPR_Geodesy.check_link_fast(lons_init[1], lats_init[1], lons_init[2], lats_init[2], bathy_grid, ray_fast)
    
    # --- RÉSEAU DE RÉFÉRENCE ---
    println("Calcul du réseau de référence (initial)...")
    A_ref = falses(n, n)
    for (i, j) in pairs
        if EPR_Geodesy.check_link_fast(lons_init[i], lats_init[i], lons_init[j], lats_init[j], bathy_grid, ray_fast)
            A_ref[i, j] = true
            A_ref[j, i] = true
        end
    end

    # matrice de stockage : N_balises x N_balises x N_sim
    A_results = falses(n, n, N_sim)

    # --- MONTE CARLO ---
    println("Démarrage de $N_sim simulations Monte Carlo sur $(Threads.nthreads()) threads...")
    time_mc = @elapsed begin
        Threads.@threads :dynamic for sim in 1:N_sim
            
            # Le thread génère son propre réseau modifié
            lats_p, lons_p = EPR_Geodesy.perturb_positions(lats_init, lons_init, radius_m)
            
            # Calcul de la connectivité pour ce réseau
            for (i, j) in pairs
                valid = EPR_Geodesy.check_link_fast(lons_p[i], lats_p[i], lons_p[j], lats_p[j], bathy_grid, ray_fast)
                if valid
                    A_results[i, j, sim] = true
                    A_results[j, i, sim] = true # Matrice symétrique
                end
            end
        end
    end
    println("Monte Carlo terminé en $(round(time_mc, digits=2)) secondes.")

    # --- ANALYSE DES RÉSULTATS ---
    prob_A = dropdims(sum(A_results, dims=3), dims=3) ./ N_sim

    # --- TRACÉ CAIROMAKIE ---
    println("Génération du graphique...")
    fig = Figure(size = (900, 750), fontsize = 16)

    ax = Axis(fig[1, 1],
        title              = "Robustesse des liaisons acoustiques\n(Probabilité de visibilité pour des positions \nde balises tirées aléatoirement à $(Int(radius_m))m près)",
        xlabel             = "ID balise B",
        ylabel             = "ID balise A",
        aspect             = DataAspect(), 
        yreversed          = true,        
        xticks             = (1:n, ids_str),
        yticks             = (1:n, ids_str),
        xticklabelrotation = π/4
    )
    cmap = cgrad([:white, :blue, :black], [0.0, 0.5, 1.0])

    hm = heatmap!(ax, 1:n, 1:n, prob_A, 
                  colormap = cmap, 
                  colorrange = (0.0, 1.0))

    Colorbar(fig[1, 2], hm, label = "Probabilité")

    # Surbrillance des liens initiaux (cases rouges)
    ϵ = 0.04

    for i in 1:n, j in 1:n
        if A_ref[i, j]
            x0 = j - 0.5 + ϵ
            x1 = j + 0.5 - ϵ
            y0 = i - 0.5 + ϵ
            y1 = i + 0.5 - ϵ

            lines!(ax,
                [x0, x1, x1, x0, x0],
                [y0, y0, y1, y1, y0],
                color = :red,
                linewidth = 2.0)
        end
    end

    # --- SAUVEGARDE ---
    out_dir_1 = joinpath(root_dir, "figures", network_name)
    out_dir_2= joinpath(root_dir, "data", "network", network_name, "out")
    mkpath(out_dir_1)
    mkpath(out_dir_2)

    out_img_path = joinpath(out_dir_1, "heatmap_position.png")
    save(out_img_path, fig, px_per_unit = 2)
    println("Graphique sauvegardé dans : ", out_img_path)

    out_txt_path = joinpath(out_dir_2, "prob_A_matrix.txt")
    
    export_matrix = Matrix{Any}(undef, n + 1, n + 1)
    export_matrix[1, 1] = "ID_Balise"
    export_matrix[1, 2:end] = permutedims(ids)
    export_matrix[2:end, 1] = ids      
    export_matrix[2:end, 2:end] = round.(prob_A, digits=6) 
    
    writedlm(out_txt_path, export_matrix, '\t')
    println("Matrice de probabilités sauvegardée dans : ", out_txt_path)
end