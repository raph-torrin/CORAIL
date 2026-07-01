
#-----------------------
# FONCTIONS GÉODÉSIQUES
#-----------------------
function haversine_dist(lat1, lon1, lat2, lon2)
    R = 6371000.0
    
    dlat = lat2 - lat1
    dlon = lon2 - lon1
    
    # Formule de Haversine
    a = sind(dlat / 2)^2 + cosd(lat1) * cosd(lat2) * sind(dlon / 2)^2
    c = 2 * atan(sqrt(a), sqrt(1 - a))
    
    return R * c
end

"""
Convertit des coordonnées (lat, lon, z) vers un repère cartésien local (x1, x2, x3) NED.
"""
function spherical_to_cartesian(lat, lon, z, config::ModelConfig; degrees=true)
    R_EARTH = 6371000.0

    lat0 = config.lat0
    lon0 = config.lon0
    alpha = config.alpha
    if degrees
        lat   = deg2rad(lat)
        lon   = deg2rad(lon)
        lat0  = deg2rad(lat0)
        lon0  = deg2rad(lon0)
        alpha = deg2rad(alpha)
    end

    dlat = lat - lat0
    dlon = lon - lon0

    s_alpha, c_alpha = sincos(alpha)

    E = R_EARTH * cos(lat0) * dlon
    N = R_EARTH * dlat
    D = z - config.h0

    x1 = N * c_alpha + E * s_alpha
    x2 = -N * s_alpha + E * c_alpha
    x3 = D
    return (x1, x2, x3)
end

"""
Convertit des coordonnées cartésiennes (x1, x2, x3) vers (lat, lon, z).
"""
function cartesian_to_spherical(x1, x2, x3, config::ModelConfig; degrees=true)
    R_EARTH = 6371000.0
    lat0 = config.lat0
    lon0 = config.lon0
    alpha = config.alpha

    if degrees
        lat0  = deg2rad(config.lat0)
        lon0  = deg2rad(config.lon0)
        alpha = deg2rad(config.alpha)
    end

    s_alpha, c_alpha = sincos(alpha)

    E = x1 * s_alpha + x2 * c_alpha
    N = x1 * c_alpha - x2 * s_alpha
    D = x3

    lat = lat0 + N / R_EARTH
    lon = lon0 + E / (R_EARTH * cos(lat0))
    z = config.h0 + D

    if degrees
        return (rad2deg(lat), rad2deg(lon), z)
    end

    return (lat, lon, z)
end

#-----------------------
# FONCTION POUR PLOT SUR GMT
#-----------------------
function export_gmt_segments(balise_file, com_file, output_gmt_file)
    # Chargement des coordonnées et de la matrice
    data = readdlm(balise_file)
    lons = Float64.(data[:, 2])
    lats = Float64.(data[:, 3])
    A = readdlm(com_file, Bool)
    n = length(lons)
    
    # Écriture au format multi-segments GMT
    open(output_gmt_file, "w") do f
        for i in 1:n
            for j in (i+1):n
                if A[i, j]
                    write(f, ">\n")
                    write(f, "$(lons[i]) $(lats[i])\n")
                    write(f, "$(lons[j]) $(lats[j])\n")
                end
            end
        end
    end
end


#-----------------------------------
# EXTRACTION DE PROFIL BATHYMETRIQUE
#-----------------------------------
"""
Extrait un profil topographique ou bathymétrique entre deux points géographiques
à partir d'une grille raster au format NetCDF.

La fonction charge la grille `grd_path`, vérifie que les deux points extrêmes
appartiennent bien à l'emprise spatiale du raster, puis échantillonne la ligne
joignant `(lonA, latA)` à `(lonB, latB)` par voisin le plus proche. Elle retourne
les valeurs de relief associées ainsi que la distance cumulée le long du profil,
calculée par incréments successifs avec la formule de Haversine.
"""

function extract_topo_profile(bathy_grid, lonA, latA, lonB, latB)

    ras = bathy_grid
    ext = Extents.extent(ras)
    
    # Verif que le transect est inclus dans la grille
    if !(ext.X[1] <= lonA <= ext.X[2] && ext.Y[1] <= latA <= ext.Y[2])
        error("Le point A est hors du domaine.")
    end
    if !(ext.X[1] <= lonB <= ext.X[2] && ext.Y[1] <= latB <= ext.Y[2])
        error("Le point B est hors du domaine.")
    end

    # Détermination du pas d'échantillonnage
    dx = abs(step(dims(ras, X)))
    dy = abs(step(dims(ras, Y)))
    spanx = abs(lonB - lonA) 
    spany = abs(latB - latA)
    npts = ceil(Int, max(spanx / dx, spany / dy)) + 1

    # Discrétisation spatiale en vecteurs
    lons = range(lonA, lonB; length=npts)
    lats = range(latA, latB; length=npts)

    x_out   = zeros(Float64, npts)
    z_out   = zeros(Float64, npts)
    lon_out = zeros(Float64, npts)
    lat_out = zeros(Float64, npts)
    
    valid_count = 0
    cumul_dist = 0.0
    
    # Dernières coordonnées valides pour l'incrémentation de la distance
    last_lon, last_lat = nothing, nothing

    for i in 1:npts
        lon, lat = lons[i], lats[i]
        val = ras[X(Near(lon)), Y(Near(lat))]

        if !ismissing(val)
            valid_count += 1
            
            # Calcul cumulatif de la distance Haversine
            if last_lon !== nothing
                delta_d = EPR_Geodesy.haversine_dist(last_lat, last_lon, lat, lon)
                cumul_dist += delta_d
            end
            
            last_lon, last_lat = lon, lat
            lon_out[valid_count] = lon
            lat_out[valid_count] = lat
            z_out[valid_count]   = Float64(val)
            x_out[valid_count]   = cumul_dist
        end
    end

    if valid_count < npts
        return x_out[1:valid_count], z_out[1:valid_count], lon_out[1:valid_count], lat_out[1:valid_count]
    end

    return x_out, z_out, lon_out, lat_out
end