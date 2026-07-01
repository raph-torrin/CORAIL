import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using NCDatasets, Rasters, DelimitedFiles
include(joinpath(@__DIR__, "..", "src", "EPR_Geodesy.jl"))
using .EPR_Geodesy

using DataInterpolations
using CairoMakie
using LaTeXStrings
using Printf

env, ray_base, _, networks_dict = EPR_Geodesy.load_config()

DO_PLOT = true

eps_range      = range(0.0, 0.0147, length=150)
z_mean         = 2550.0
const_dc_dz    = 2 * 1500 / 1300 * (1 - exp(-2 * (z_mean - 1300) / 1300))
root_dir       = env.root_dir
grd_path       = env.grd_path
out_data_path  = joinpath(root_dir, "data", "network_ssp_stability.txt")

println("Chargement du MNT")
@time bathy_grid = read(Raster(grd_path))

# =========================================================
# INITIALISATION FIGURE 1 (AVEC BRISURE D'AXE)
# =========================================================
fig_network = Figure(size = (800, 600), fontsize = 16)

if DO_PLOT
    gl = fig_network[1, 1] = GridLayout()
    
    # Axe du haut (0.4 à 1.0)
    ax_top = Axis(gl[1, 1],
        title = "Robustesse des liaisons acoustiques au gradient de vitesse du son",
        bottomspinevisible = false,
        xticksvisible = false,
        xticklabelsvisible = false,
        yticks = 0.4:0.1:1.0,
        xautolimitmargin = (0.0f0, 0.05f0) # Force l'axe Y à coller au minimum X
    )
    
    # Axe du bas (autour de 0)
    ax_bot = Axis(gl[2, 1],
        xlabel = L"\frac{\partial c}{\partial z}\ \mathrm{[s^{-1}]}",
        topspinevisible = false,
        yticks = [0.0],
        xautolimitmargin = (0.0f0, 0.05f0) # Pareil en bas
    )
    
    Label(gl[1:2, 0], "Proportion de liaisons effectives", rotation = π/2)
    
    linkxaxes!(ax_top, ax_bot)
    
    rowsize!(gl, 1, Relative(0.85))
    rowgap!(gl, 12)
end

# =========================================================
# CALCULS
# =========================================================
open(out_data_path, "w") do io
    println(io, "eps\tdc_dz\tnetwork_name\tlink_count_normalized")

    println("Préparation du compilateur")
    ray = EPR_Geodesy.RayConfig(nbeams = 500)
    EPR_Geodesy.compute_eigenrays(100.0, ray.h_trep, ray.h_trep, ray)

    colors = Makie.wong_colors()

    for (idx, n_b) in enumerate(sort(collect(keys(networks_dict))))
        cfg = networks_dict[n_b]
        println("\nTraitement du réseau : $(cfg.name)")

        network_file_in = joinpath(root_dir, "data", "network", cfg.name, "in", cfg.network)
        if !isfile(network_file_in)
            @warn "Fichier balise introuvable pour $(cfg.name), réseau ignoré."
            continue
        end

        data  = readdlm(network_file_in)
        lats  = Float64.(data[:, 2])
        lons  = Float64.(data[:, 3])
        n     = length(lats)
        pairs = [(i, j) for i in 1:n for j in (i+1):n]

        link_count = zeros(Float64, length(eps_range))

        Threads.@threads :dynamic for n_eps in 1:length(eps_range)
            eps       = eps_range[n_eps]
            local_ray = EPR_Geodesy.RayConfig(ssp = EPR_Geodesy.MunkSSP(e = eps), nbeams = 500)

            local_count = 0
            for (i, j) in pairs
                if EPR_Geodesy.check_link_fast(lons[i], lats[i], lons[j], lats[j], bathy_grid, local_ray)
                    local_count += 1
                end
            end
            link_count[n_eps] = local_count
        end

        max_val = maximum(link_count)
        if max_val > 0
            link_count ./= max_val
        end

        for (n_eps, eps) in enumerate(eps_range)
            dc_dz_approx = eps * const_dc_dz
            @printf(io, "%.6f\t%.6f\t%s\t%.4f\n", eps, dc_dz_approx, cfg.name, link_count[n_eps])
        end

        if DO_PLOT
            c = colors[mod1(idx, length(colors))]
            x_vals = eps_range .* const_dc_dz
            
            lines!(ax_top, x_vals, link_count, label = "Réseau : $(cfg.name)", linewidth = 2.5, color = c)
            lines!(ax_bot, x_vals, link_count, linewidth = 2.5, color = c)
        end
    end
end

println("\nDonnées sauvegardées dans : ", out_data_path)

# =========================================================
# FINALISATION FIGURE 1 (LIGNES VERTICALES ET LIMITES)
# =========================================================
if DO_PLOT
    v1_x = 0.00737 * const_dc_dz
    vlines!(ax_top, [v1_x], color = :red, linestyle = :dash, label = L"\varepsilon_\mathrm{Munk} = 0.00737")
    vlines!(ax_bot, [v1_x], color = :red, linestyle = :dash)

    v2_x = 0.00812 * const_dc_dz
    vlines!(ax_top, [v2_x], color = :orange, linestyle = :dashdot, label = "Gradient local mesuré à l'EPR")
    vlines!(ax_bot, [v2_x], color = :orange, linestyle = :dashdot)

    ylims!(ax_top, 0.4, 1.05)
    ylims!(ax_bot, -0.05, 0.05) 

    axislegend(ax_top, position = :rt)

    # --- Ajout des symboles de brisure propres ---
    
    ax_top.scene.theme[:clip] = false
    ax_bot.scene.theme[:clip] = false

    # Grâce au xautolimitmargin, le point 0 est exactement sur l'axe Y
    x_min = 0.0 
    
    y_top_border = 0.4
    y_bot_border = 0.05
    
    # Brisure sur l'axe du haut (en bas à gauche)
    text!(ax_top, x_min, y_top_border, 
          text = "//", 
          align = (:center, :center), 
          fontsize = 22, 
          font = :bold)

    # Brisure sur l'axe du bas (en haut à gauche)
    text!(ax_bot, x_min, y_bot_border, 
          text = "//", 
          align = (:center, :center), 
          fontsize = 22, 
          font = :bold)

    out_network_path = joinpath(root_dir, "figures", "network_ssp_stability.png")
    mkpath(dirname(out_network_path))
    save(out_network_path, fig_network, px_per_unit = 2)
end