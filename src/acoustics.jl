"""
Profil de vitesse du son de Munk pour un milieu océanique stratifié.

Ce type représente un profil de célérité dépendant uniquement de la profondeur,
implémenté comme une structure sans champ afin de pouvoir être remplacé plus tard
par d'autres modèles de SSP (Sound Speed Profile).
"""
Base.@kwdef struct MunkSSP <: UnderwaterAcoustics.DepthDependent 
    e::Float64  = 0.00737
    c1::Float64 = 1500.0
    z1::Float64 = 1300.0
    B::Float64  = 1300.0
end

function (ssp::MunkSSP)(pos)
    eta = 2.0 * (-pos.z - ssp.z1) / ssp.B
    return ssp.c1 * (1.0 + ssp.e * (eta - 1.0 + exp(-eta)))
end
"""
Calcul les eigenrays entre deux posistions séparées par une distance horizontale d donnée.

Construit l'environnement océanique à partir d'un profil de célérité,
de la bathymétrie fournie par `config`, 
et d'un fond marin paramétré (pas important, dans tous les cas on veut pas que le rai touche le sol).
Lance ensuite le solveur de rayons pour déterminer les trajets reliant la source au récepteur.

Renvoie uniquement le rayon direct, c'est-à-dire celui sans réflexion de surface
ni interaction avec le fond, ainsi que le profil de célérité utilisé.
"""
function compute_eigenrays(d, zA, zB, config::RayConfig)
    ssp = config.ssp
    env = UnderwaterEnvironment(
        soundspeed=ssp,
        bathymetry=config.ocean_depth, 
        seabed=SandyClay
        )   
    tx = AcousticSource(0.0, -zA, config.f)
    rx = AcousticReceiver(d, -zB)
    pm = RaySolver(env; nbeams=config.nbeams, ds=config.ds, atol = config.atol, min_angle = -config.max_angle, max_angle = config.max_angle)

    rays = arrivals(pm, tx, rx) 
    return filter(r -> r.ns == 0 && r.nb == 0, rays), ssp
end

"""
Teste si un rayon acoustique intersecte ou traverse le relief bathymétrique.

La trajectoire du rayon est parcourue point par point. À chaque point
la profondeur du rayon est comparée à la bathymétrie interpolée. 
La fonction retourne `true` dès qu'un recouvrement
rayon-topographie est détecté, et `false` sinon.
"""
function check_ray_topo_intersection(ray, itp_topo, x_min, x_max)
    for pt in ray.path

        if pt.x < x_min || pt.x > x_max
            continue
        end
        
        z_topo = itp_topo(pt.x)
        if pt.z <= z_topo
            return true
        end
    end
    return false
end


"""
Calcule la liaison acoustique entre deux balises identifiées par `i` et `j`.

La fonction extrait d'abord un profil bathymétrique entre les deux positions,
puis estime la profondeur des extrémités de liaison, la distance 3D, et la
possibilité d'obtenir un eigenray direct. Si la liaison dépasse la portée maximale
autorisée, elle est immédiatement rejetée.

En sortie, la fonction retourne une structure résumant l'état du lien :
distance, présence d'un rayon, obstruction éventuelle,
perte de transmission, temps de trajet et trajectoire du rayon.
"""
function compute_link(i, j, lons, lats, bathy_grid, config::RayConfig)
    
    x_raw, topo_raw, _, _ = EPR_Geodesy.extract_topo_profile(
        bathy_grid, lons[i], lats[i], lons[j], lats[j]
    )

    dist_horiz_m = x_raw[end]
    zA = abs(topo_raw[1]) - config.h_trep
    zB = abs(topo_raw[end]) - config.h_trep
    
    d_3d = sqrt(dist_horiz_m^2 + (zB - zA)^2)

    default_ret = (i=i, j=j, d_m=d_3d, rejected=true, has_ray=false, blocked=false, 
                   tl_db=Inf, t_ray=NaN, min_clearance=NaN, 
                   ray_x=Float64[], ray_z=Float64[])

    if d_3d > config.dmax
        return default_ret
    end

    itp_linear = DataInterpolations.LinearInterpolation(topo_raw, x_raw)
    rays, _ = compute_eigenrays(dist_horiz_m, zA, zB, config)
    
    if isempty(rays)
        return default_ret
    end
    
    ray = rays[1] 
    x_min, x_max = x_raw[1], x_raw[end]
    is_blocked = check_ray_topo_intersection(ray, itp_linear, x_min, x_max)
    tl_val = is_blocked ? Inf : 20.0 * log10(dist_horiz_m)

    min_clearance = Inf
    if !is_blocked
        for pt in ray.path
            if x_min <= pt.x <= x_max
                z_topo = itp_linear(pt.x)
                dz = pt.z - z_topo
                if dz < min_clearance
                    min_clearance = dz
                end
            end
        end
    end

    return ( 
        i = i, j = j, d_m = d_3d, rejected = false, has_ray = true, 
        blocked = is_blocked, tl_db = tl_val, t_ray = ray.time, min_clearance = min_clearance,
        ray_x = [pt.x for pt in ray.path], ray_z = [pt.z for pt in ray.path]
    )
end

"""
Construit la matrice de connectivité acoustique d'un réseau de balises à partir
d'un MNT bathymétrique et d'un fichier de positions géographiques.

Pour chaque paire de balises, la fonction calcule la distance géométrique,
évalue la possibilité d'une propagation acoustique directe, détecte les
obstructions topographiques, et assemble les matrices de sortie associées :
distances, pertes de transmission, temps de trajet et matrice booléenne de
connectivité.

Les résultats sont exportés vers des fichiers texte et un fichier GMT pour la
visualisation cartographique.
"""

function compute_network_visibility(bathy_grid, network_file::String, out_dir::String, config::RayConfig)
    mkpath(out_dir)

    dist_file      = joinpath(out_dir, "output_dist.txt")
    tl_file        = joinpath(out_dir, "output_tl.txt")
    com_file       = joinpath(out_dir, "output_com.txt")
    tray_file      = joinpath(out_dir, "output_tray.txt")
    clearance_file = joinpath(out_dir, "output_clearance.txt")
    gmt_file       = joinpath(out_dir, "links.gmt")

    data = readdlm(network_file)
    n = size(data, 1)
    lats = Float64.(data[:, 2])
    lons = Float64.(data[:, 3])

    println("\n===== Synthèse =====")

    Link = NamedTuple{(:i, :j, :d_m, :rejected, :has_ray, :blocked, :tl_db, :t_ray, :min_clearance, :ray_x, :ray_z), 
                      Tuple{Int, Int, Float64, Bool, Bool, Bool, Float64, Float64, Float64, Vector{Float64}, Vector{Float64}}}  
    
    pairs = [(i, j) for i in 1:n for j in (i+1):n]
    n_pairs = length(pairs)
    
    links = Vector{Link}(undef, n_pairs)
    
    # Échauffement du compilateur
    _ = compute_link(pairs[1][1], pairs[1][2], lons, lats, bathy_grid, config)
    
    # Exécution multithreadée
    @time begin
        Threads.@threads for k in 1:n_pairs
            i, j = pairs[k]
            links[k] = compute_link(i, j, lons, lats, bathy_grid, config)
        end
    end

    n_rejected = count(link -> link.rejected, links)
    n_rays     = count(link -> link.has_ray, links)
    n_free     = count(link -> link.has_ray && !link.blocked, links)
    n_blocked  = count(link -> link.has_ray && link.blocked, links)

    println("\nNombre de balises détectées : $n")
    println("Baselines excédant la portée : $n_rejected")
    println("Rais acoustiques modélisés : $n_rays")
    println("Communications établies : $n_free")
    println("Liaisons bloquées : $n_blocked")

    # Matrices de sortie
    D         = zeros(Float64, n, n)
    TL        = fill(Inf, n, n)
    T_ray     = fill(NaN, n, n)
    Clearance = fill(NaN, n, n)
    A         = falses(n, n)

    for i in 1:n
        TL[i, i] = 0.0
        A[i, i]  = true
    end

    for link in links
        i, j = link.i, link.j
        D[i, j] = D[j, i] = link.d_m

        if link.has_ray && !link.blocked
            TL[i, j]        = TL[j, i]        = round(link.tl_db, sigdigits = 3)
            T_ray[i, j]     = T_ray[j, i]     = link.t_ray
            Clearance[i, j] = Clearance[j, i] = round(link.min_clearance, digits = 3)
            A[i, j]         = A[j, i]         = true
        end
    end

    # Sauvegardes
    writedlm(dist_file, D)
    writedlm(tl_file, TL)
    writedlm(com_file, Int.(A))
    writedlm(tray_file, T_ray)
    writedlm(clearance_file, Clearance)

    export_gmt_segments(network_file, com_file, gmt_file)
    
    return D, TL, A, T_ray 
end
"""
Évalue rapidement si la communication passe (true) ou est bloquée (false).
"""
function check_link_fast(lonA, latA, lonB, latB, bathy_grid, config::RayConfig)
    # Extraction bathymétrique
    x_raw, topo_raw, _, _ = EPR_Geodesy.extract_topo_profile(bathy_grid, lonA, latA, lonB, latB)
    
    dist_horiz_m = x_raw[end]
    if dist_horiz_m > config.dmax
        return false
    end
    
    zA = abs(topo_raw[1]) - config.h_trep
    zB = abs(topo_raw[end]) - config.h_trep
    
    # Ray tracing
    rays, _ = EPR_Geodesy.compute_eigenrays(dist_horiz_m, zA, zB, config)
    if isempty(rays)
        return false
    end
    
    # Test d'intersection
    idx_unique = unique(k -> x_raw[k], 1:length(x_raw))
    itp = DataInterpolations.LinearInterpolation(topo_raw[idx_unique], x_raw[idx_unique])
    is_blocked = EPR_Geodesy.check_ray_topo_intersection(rays[1], itp, x_raw[1], x_raw[end])
    
    return !is_blocked
end

"""
Perturbe aléatoirement les positions dans un rayon donné.
"""
function perturb_positions(lats::Vector{Float64}, lons::Vector{Float64}, radius_m::Float64)
    n = length(lats)
    lats_p = similar(lats)
    lons_p = similar(lons)
    
    for i in 1:n
        # Tirage aléatoire uniforme dans un disque de rayon `radius_m`
        r = sqrt(rand()) * radius_m 
        theta = rand() * 2π
        dx_m = r * cos(theta)
        dy_m = r * sin(theta)
        
        # Conversion m -> deg
        dlat = dy_m / 111320.0
        dlon = dx_m / (111320.0 * cos(deg2rad(lats[i])))
        
        lats_p[i] = lats[i] + dlat
        lons_p[i] = lons[i] + dlon
    end
    return lats_p, lons_p
end

"""
Ajoute des contours sur la heatmap de sensibility_position.jl
"""
function highlight_cells(p, x_centers, y_centers; color=:red, linewidth=1.0, offset=0.4)
    rectangle(x, y) = Shape(
        x .+ [-offset, offset, offset, -offset, -offset], 
        y .+ [-offset, -offset, offset, offset, -offset]
    )

    for (cx, cy) in zip(x_centers, y_centers)
        plot!(p, rectangle(cx, cy), 
              fillalpha=0.0,       
              linecolor=color,     
              linewidth=linewidth,
              label=nothing)       
    end
    return p
end