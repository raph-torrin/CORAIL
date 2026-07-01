# Dans src/EPR_Geodesy.jl

export check_networks_ssp_stability

"""
Calcule la proportion de liaisons effectives pour tous les réseaux configurés 
en fonction du gradient de vitesse du son, puis génère le graphique réseau 
et le graphique du profil SSP (données mesurées vs Munk).
"""
function ssp_stability(
    bathy_grid, networks_dict, root_dir,
    eps_range, z_mean, const_dc_dz,
    out_data_path, out_fig_path;
    do_plot::Bool = true
)
    # --- INITIALISATION FIGURE ---
    fig_network = Figure(size = (800, 600), fontsize = 16)

    if do_plot
        gl = fig_network[1, 1] = GridLayout()

        ax_top = Axis(gl[1, 1],
            title                = "Robustesse des liaisons acoustiques au gradient de vitesse du son",
            bottomspinevisible   = false,
            xticksvisible        = false,
            xticklabelsvisible   = false,
            yticks               = 0.4:0.1:1.0,
            xautolimitmargin     = (0.0f0, 0.05f0)
        )
        ax_bot = Axis(gl[2, 1],
            xlabel           = L"\frac{\partial c}{\partial z}\ \mathrm{[s^{-1}]}",
            topspinevisible  = false,
            yticks           = [0.0],
            xautolimitmargin = (0.0f0, 0.05f0)
        )
        Label(gl[1:2, 0], "Proportion de liaisons effectives", rotation = π/2)
        linkxaxes!(ax_top, ax_bot)
        rowsize!(gl, 1, Relative(0.85))
        rowgap!(gl, 12)
    end

    # --- CALCULS ---
    open(out_data_path, "w") do io
        println(io, "eps\tdc_dz\tnetwork_name\tlink_count_normalized")

        println("Préparation du compilateur")
        ray_warmup = RayConfig(nbeams = 500)
        compute_eigenrays(100.0, ray_warmup.h_trep, ray_warmup.h_trep, ray_warmup)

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
            max_val > 0 && (link_count ./= max_val)

            for (n_eps, eps) in enumerate(eps_range)
                @printf(io, "%.6f\t%.6f\t%s\t%.4f\n", eps, eps * const_dc_dz, cfg.name, link_count[n_eps])
            end

            if do_plot
                c      = colors[mod1(idx, length(colors))]
                x_vals = eps_range .* const_dc_dz
                lines!(ax_top, x_vals, link_count, label = "Réseau : $(cfg.name)", linewidth = 2.5, color = c)
                lines!(ax_bot, x_vals, link_count, linewidth = 2.5, color = c)
            end
        end
    end
    println("\nDonnées sauvegardées dans : ", out_data_path)

    # --- FINALISATION FIGURE ---
    if do_plot
        v1_x = 0.00737 * const_dc_dz
        v2_x = 0.00812 * const_dc_dz

        vlines!(ax_top, [v1_x], color = :red,    linestyle = :dash,    label = L"\varepsilon_\mathrm{Munk} = 0.00737")
        vlines!(ax_bot, [v1_x], color = :red,    linestyle = :dash)
        vlines!(ax_top, [v2_x], color = :orange, linestyle = :dashdot, label = "Gradient local mesuré à l'EPR")
        vlines!(ax_bot, [v2_x], color = :orange, linestyle = :dashdot)

        ylims!(ax_top, 0.4, 1.05)
        ylims!(ax_bot, -0.05, 0.05)
        axislegend(ax_top, position = :rt)

        mkpath(dirname(out_fig_path))
        save(out_fig_path, fig_network, px_per_unit = 2)
        println("Figure sauvegardée dans : ", out_fig_path)
    end

    return nothing
end


"""
Effectue une analyse de robustesse d'un réseau acoustique par la méthode de Monte Carlo,
en perturbant les positions des balises et en vérifiant la stabilité des liaisons.
Exporte une heatmap de probabilité et la matrice associée.
"""

function monte_carlo_position(
    bathy_grid, env::EnvConfig, ray_fast::RayConfig,
    N_sim::Int, radius_m::Float64
)
    network_file_in = env.network_file_in
    root_dir        = env.root_dir
    network_name    = env.network_name

    # --- CHARGEMENT ---
    data      = readdlm(network_file_in)
    ids       = data[:, 1]
    ids_str   = string.(ids)
    lats_init = Float64.(data[:, 2])
    lons_init = Float64.(data[:, 3])
    n         = length(lats_init)
    pairs     = [(i, j) for i in 1:n for j in (i+1):n]

    # --- ÉCHAUFFEMENT ---
    println("Préparation du compilateur...")
    compute_eigenrays(100.0, ray_fast.h_trep, ray_fast.h_trep, ray_fast)
    check_link_fast(lons_init[1], lats_init[1], lons_init[2], lats_init[2], bathy_grid, ray_fast)

    # --- RÉSEAU DE RÉFÉRENCE ---
    println("Calcul du réseau de référence...")
    A_ref = falses(n, n)
    for (i, j) in pairs
        if check_link_fast(lons_init[i], lats_init[i], lons_init[j], lats_init[j], bathy_grid, ray_fast)
            A_ref[i, j] = A_ref[j, i] = true
        end
    end

    # --- MONTE CARLO ---
    A_results = falses(n, n, N_sim)
    println("Démarrage de $N_sim simulations Monte Carlo sur $(Threads.nthreads()) threads...")
    time_mc = @elapsed begin
        Threads.@threads :dynamic for sim in 1:N_sim
            lats_p, lons_p = perturb_positions(lats_init, lons_init, radius_m)
            for (i, j) in pairs
                if check_link_fast(lons_p[i], lats_p[i], lons_p[j], lats_p[j], bathy_grid, ray_fast)
                    A_results[i, j, sim] = A_results[j, i, sim] = true
                end
            end
        end
    end
    println("Monte Carlo terminé en $(round(time_mc, digits=2)) secondes.")

    # --- ANALYSE ---
    prob_A = dropdims(sum(A_results, dims=3), dims=3) ./ N_sim

    # --- FIGURE ---
    println("Génération du graphique...")
    fig = Figure(size = (900, 750), fontsize = 16)

    ax = Axis(fig[1, 1],
        title              = "Robustesse des liaisons acoustiques\n(Probabilité de visibilité pour des positions\nde balises tirées aléatoirement à $(Int(radius_m)) m près)",
        xlabel             = "ID balise B",
        ylabel             = "ID balise A",
        aspect             = DataAspect(),
        yreversed          = true,
        xticks             = (1:n, ids_str),
        yticks             = (1:n, ids_str),
        xticklabelrotation = π/4
    )

    cmap = cgrad([:white, :blue, :black], [0.0, 0.5, 1.0])
    hm   = heatmap!(ax, 1:n, 1:n, prob_A, colormap = cmap, colorrange = (0.0, 1.0))
    Colorbar(fig[1, 2], hm, label = "Probabilité")

    # Surbrillance des liens de référence
    ϵ = 0.04
    for i in 1:n, j in 1:n
        if A_ref[i, j]
            x0, x1 = j - 0.5 + ϵ, j + 0.5 - ϵ
            y0, y1 = i - 0.5 + ϵ, i + 0.5 - ϵ
            lines!(ax, [x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color = :red, linewidth = 2.0)
        end
    end

    # --- SAUVEGARDE ---
    out_fig_dir  = joinpath(root_dir, "figures", network_name)
    out_data_dir = joinpath(root_dir, "data", "network", network_name, "out")
    mkpath(out_fig_dir)
    mkpath(out_data_dir)

    out_img_path = joinpath(out_fig_dir, "heatmap_position.png")
    save(out_img_path, fig, px_per_unit = 2)
    println("Graphique sauvegardé dans : ", out_img_path)

    export_matrix = Matrix{Any}(undef, n + 1, n + 1)
    export_matrix[1, 1]       = "ID_Balise"
    export_matrix[1, 2:end]   = permutedims(ids)
    export_matrix[2:end, 1]   = ids
    export_matrix[2:end, 2:end] = round.(prob_A, digits=6)

    out_txt_path = joinpath(out_data_dir, "prob_A_matrix.txt")
    writedlm(out_txt_path, export_matrix, '\t')
    println("Matrice de probabilités sauvegardée dans : ", out_txt_path)

    return nothing
end

using DataInterpolations
using CairoMakie

export plot_eigenray

function plot_eigenray(bathy_grid, env::EnvConfig, ray_cfg::RayConfig, name_A::String, name_B::String)

    # --- CHARGEMENT RÉSEAU ---
    raw          = readdlm(env.network_file_in)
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

    latA, lonA = find_beacon(name_A)
    latB, lonB = find_beacon(name_B)
    println("Balise $name_A : lat = $latA, lon = $lonA")
    println("Balise $name_B : lat = $latB, lon = $lonB")

    # --- EXTRACTION BATHY + RAY TRACING ---
    x_raw, topo_raw, _, _ = extract_topo_profile(bathy_grid, lonA, latA, lonB, latB)
    dist_total = x_raw[end]

    x_fine     = range(x_raw[1], x_raw[end]; length = 10 * length(x_raw))
    topo_cubic = DataInterpolations.CubicSpline(topo_raw, x_raw).(x_fine)
    x_fine_km  = collect(x_fine) ./ 1000

    zA = abs(topo_raw[1])   - ray_cfg.h_trep
    zB = abs(topo_raw[end]) - ray_cfg.h_trep

    rays, _ = compute_eigenrays(dist_total, zA, zB, ray_cfg)
    isempty(rays) && error("Aucun eigenray trouvé entre $name_A et $name_B.")
    ray = rays[1]

    # --- FIGURE ---
    ymin = minimum(topo_cubic) - 50
    ymax = maximum(topo_cubic) + 50

    fig = Figure(size = (1000, 600), fontsize = 16)
    ax  = Axis(fig[1, 1],
        xlabel = "Distance (km)",
        ylabel = "Profondeur (m)",
        title  = "Eigenray $name_A → $name_B",
        limits = (-0.1, dist_total / 1000 + 0.1, ymin, ymax)
    )

    band!(ax, x_fine_km, fill(ymin, length(x_fine_km)), topo_cubic, color = (:saddlebrown, 0.6))
    lines!(ax, x_fine_km, topo_cubic, color = :black, linewidth = 1,   label = "Bathymétrie (Cubique)")

    r_km = [pt.x / 1000 for pt in ray.path]
    z_m  = [pt.z        for pt in ray.path]
    lines!(ax, r_km, z_m, color = :firebrick, linewidth = 1.5, label = "Eigenray")

    scatter!(ax, [0.0],                [- zA], marker = :star5,   markersize = 16, color = :red,       label = "Balise $name_A")
    scatter!(ax, [dist_total / 1000],  [- zB], marker = :diamond, markersize = 14, color = :darkgreen, label = "Balise $name_B")

    axislegend(ax, position = :rt)

    # --- SAUVEGARDE ---
    fig_path = joinpath(env.root_dir, "figures", "ray_bathy_$(name_A)_$(name_B).png")
    mkpath(dirname(fig_path))
    save(fig_path, fig, px_per_unit = 2)
    println("Figure sauvegardée dans : $fig_path")

    # --- VALIDATION INTERSECTION ---
    itp_linear = DataInterpolations.LinearInterpolation(topo_raw, x_raw)
    if check_ray_topo_intersection(ray, itp_linear, x_raw[1], x_raw[end])
        println("Le rayon acoustique est bloqué par la topographie ($name_A → $name_B).")
    else
        println("Le rayon acoustique n'est pas obstrué par la topographie ($name_A → $name_B).")
    end

    return fig
end