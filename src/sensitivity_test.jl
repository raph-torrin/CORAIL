# Dans src/EPR_Geodesy.jl

export check_networks_ssp_stability

"""
Calcule la proportion de liaisons effectives pour tous les réseaux configurés 
en fonction du gradient de vitesse du son, puis génère le graphique réseau 
et le graphique du profil SSP (données mesurées vs Munk).
"""
function check_networks_ssp_stability(
    networks_dict, eps_range, z_mean, const_dc_dz, 
    grd_path, csv_path, out_data_path, out_network_fig, out_ssp_fig; 
    do_plot=true
)
    # PLOT 1 : STABILITÉ DES RÉSEAUX
    bathy_grid = read(Raster(grd_path))

    p_network = do_plot ? plot(
        xlabel        = L"\frac{\partial c}{\partial z}\ \mathrm{[s^{-1}]}",
        ylabel        = "Proportion de liaisons effectives",
        title         = "Robustesse des liaisons acoustiques",
        legend        = :topright,
        grid          = true,
        size          = (800, 600),
        left_margin   = 8mm,
        right_margin  = 8mm,
        top_margin    = 12mm,
        bottom_margin = 6mm,
        dpi           = 200
    ) : nothing

    open(out_data_path, "w") do io
        println(io, "eps\tdc_dz\tnetwork_name\tlink_count_normalized")

        ray_dummy = RayConfig(nbeams = 500)
        compute_eigenrays(100.0, ray_dummy.h_trep, ray_dummy.h_trep, ray_dummy)

        for n_b in sort(collect(keys(networks_dict)))
            cfg = networks_dict[n_b]
            println("\nTraitement du réseau : $(cfg.name)")

            network_file_in = cfg.network_path 

            data  = readdlm(network_file_in)
            lats  = Float64.(data[:, 2])
            lons  = Float64.(data[:, 3])
            n     = length(lats)
            pairs = [(i, j) for i in 1:n for j in (i+1):n]

            link_count = zeros(Float64, length(eps_range))

            Threads.@threads :dynamic for n_eps in eachindex(eps_range)
                eps       = eps_range[n_eps]
                local_ray = RayConfig(ssp = MunkSSP(e = eps), nbeams = 500)

                local_count = 0
                for (i, j) in pairs
                    if check_link_fast(lons[i], lats[i], lons[j], lats[j], bathy_grid, local_ray)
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

            if do_plot
                plot!(p_network, eps_range .* const_dc_dz, link_count,
                      label = "Réseau : $(cfg.name)", linewidth = 2)
            end
        end
    end
    println("\nDonnées sauvegardées dans : ", out_data_path)

    if do_plot
        vline!(p_network, [0.00737 * const_dc_dz], color = :red, linestyle = :dash, label = L"\varepsilon_\mathrm{Munk} = 0.00737")
        vline!(p_network, [0.00812 * const_dc_dz], color = :orange, linestyle = :dashdot, label = "Gradient local mesuré à l'EPR")

        mkpath(dirname(out_network_fig))
        savefig(p_network, out_network_fig)
        println("Figure réseau sauvegardée dans : ", out_network_fig)
    end

    # PLOT 2 : PROFILS MUNK vs RÉEL
    if do_plot
        z_min    = 0.0
        z_max    = z_mean + 200.0
        z_depths = range(z_min, z_max, length=500)

        c_min_reel = 1500.0
        z_min_reel = 1300.0
        z_reel     = Float64[]
        c_reel     = Float64[]

        data_ssp_reel  = readdlm(csv_path, ',', Float64, '\n', skipstart=1)
        n_points_total = size(data_ssp_reel, 1)
        step_size      = max(1, div(n_points_total, 2000))
        
        z_reel = data_ssp_reel[1:step_size:end, 1]
        c_reel = (data_ssp_reel[1:step_size:end, 2] .+ data_ssp_reel[1:step_size:end, 3]) ./ 2
        
        c_min_reel, idx_min = findmin(c_reel)
        z_min_reel = z_reel[idx_min]
        
        println("Minimum mesuré : c = $(round(c_min_reel, digits=2)) m/s à z = $(round(z_min_reel, digits=2)) m")


        # 2. Modèle de Munk tweaké
        ssp_model = MunkSSP(
            e  = 0.00812, 
            c1 = c_min_reel - 2.65, 
            z1 = z_min_reel
        )
        c_vals = [ssp_model((z = -z,)) for z in z_depths]

        # 3. Tracé
        p_ssp = plot(
            title         = "SSP",
            xlabel        = L"c\ \mathrm{[m\,s^{-1}]}",
            ylabel        = "Profondeur [m]",
            yflip         = true,
            ylims         = (z_min, z_max),
            legend        = :topright,
            grid          = true,
            size          = (600, 700),
            left_margin   = 12mm,
            right_margin  = 8mm,
            top_margin    = 8mm,
            bottom_margin = 4mm,
            dpi           = 150
        )

        # Tracé du profil mesuré
        plot!(
            p_ssp,
            c_reel,
            z_reel,
            label     = "SSP mesuré (réel)",
            color     = :black,
            linewidth = 2
        )

        # Tracé du profil Munk
        plot!(
            p_ssp,
            c_vals,
            collect(z_depths),
            label     = L"\varepsilon = 0.00812\ \mathrm{(Gradient\ observé)}",
            color     = :orange,
            linestyle = :dash,
            linewidth = 2,
            alpha     = 0.8
        )

        # Lignes pour la zone d'étude
        hline!(
            p_ssp, [z_mean + 50],
            color = :gray, linestyle = :dot, linewidth = 1,
            label = L"Zone d'étude"
        )
        hline!(
            p_ssp, [z_mean - 50],
            color = :gray, linestyle = :dot, linewidth = 1,
            label = "" # Label vide pour ne pas faire doublon dans la légende
        )

        mkpath(dirname(out_ssp_fig))
        savefig(p_ssp, out_ssp_fig)
        println("Figure SSP sauvegardée dans : ", out_ssp_fig)
    end

    return nothing
end


"""
Effectue une analyse de robustesse d'un réseau acoustique par la méthode de Monte Carlo,
en perturbant les positions des balises et en vérifiant la stabilité des liaisons.
Exporte une heatmap de probabilité et la matrice associée.
"""
function run_monte_carlo_robustness(
    grd_path, network_file_in, out_dir, ray_fast, N_sim, radius_m
)
    # --- CHARGEMENT ---
    bathy_grid = read(Raster(grd_path))

    data = readdlm(network_file_in)
    ids = data[:, 1]
    lats_init = Float64.(data[:, 2])
    lons_init = Float64.(data[:, 3])
    n = length(lats_init)
    pairs = [(i, j) for i in 1:n for j in (i+1):n]

    # --- ÉCHAUFFEMENT DU COMPILATEUR ---
    compute_eigenrays(100.0, ray_fast.h_trep, ray_fast.h_trep, ray_fast)
    check_link_fast(lons_init[1], lats_init[1], lons_init[2], lats_init[2], bathy_grid, ray_fast)
    
    # --- RÉSEAU DE RÉFÉRENCE ---
    A_ref = falses(n, n)
    for (i, j) in pairs
        if check_link_fast(lons_init[i], lats_init[i], lons_init[j], lats_init[j], bathy_grid, ray_fast)
            A_ref[i, j] = true
            A_ref[j, i] = true
        end
    end

    # Matrice de stockage : N_balises x N_balises x N_sim
    A_results = falses(n, n, N_sim)

    # --- BOUCLE DE MONTE CARLO EN PARALLÈLE ---
    println("Démarrage de $N_sim simulations Monte Carlo sur $(Threads.nthreads()) threads...")
    time_mc = @elapsed begin
        Threads.@threads :dynamic for sim in 1:N_sim
            # Le thread génère son propre réseau modifié
            lats_p, lons_p = perturb_positions(lats_init, lons_init, radius_m)
            
            # Calcul de la connectivité pour ce réseau
            for (i, j) in pairs
                valid = check_link_fast(lons_p[i], lats_p[i], lons_p[j], lats_p[j], bathy_grid, ray_fast)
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
    ids_str = string.(ids)

    # --- TRACÉ DE LA HEATMAP ---
    p = heatmap(
        1:n, 1:n, prob_A,
        color          = :managua,
        clims          = (0.0, 1.0),
        aspect_ratio   = :equal,
        yflip          = true,
        title          = "Robustesse des liaisons acoustiques\n(Probabilité de visibilité pour des positions \nde balises tirées aléatoirement à $(Int(radius_m))m près)",
        xlabel         = "ID balise B",
        ylabel         = "ID balise A",
        xticks         = (1:n, ids_str),
        yticks         = (1:n, ids_str),
        xrotation      = 45,
        colorbar_title = "Probabilité",
        framestyle     = :box,
        size           = (900, 750),
        dpi            = 300,
        top_margin     = 10mm,
        bottom_margin  = 12mm,
        left_margin    = 12mm,
        right_margin   = 14mm,
        titlefont      = font(16),
        guidefont      = font(12),
        tickfont       = font(10),
        colorbar_titlefont = font(11),
    )

    # Surbrillance des liens initiaux
    x_ref = Int[]
    y_ref = Int[]
    for i in 1:n, j in 1:n
        if A_ref[i, j]
            push!(x_ref, j)
            push!(y_ref, i)
        end
    end
    highlight_cells(p, x_ref, y_ref; color=:red, linewidth=1.0, offset=0.47)

    # --- SAUVEGARDES ---
    mkpath(out_dir)

    out_img_path = joinpath(out_dir, "heatmap_position.png")
    savefig(p, out_img_path)
    println("Graphique sauvegardé dans : ", out_img_path)

    out_txt_path = joinpath(out_dir, "prob_A_matrix.txt")
    export_matrix = Matrix{Any}(undef, n + 1, n + 1)
    export_matrix[1, 1] = "ID_Balise"
    export_matrix[1, 2:end] = permutedims(ids)
    export_matrix[2:end, 1] = ids      
    export_matrix[2:end, 2:end] = round.(prob_A, digits=4) 
    
    writedlm(out_txt_path, export_matrix, '\t')
    println("Matrice de probabilités sauvegardée dans : ", out_txt_path)

    return nothing
end