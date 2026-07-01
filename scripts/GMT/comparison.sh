#!/usr/bin/env bash
set -euo pipefail

# comparison.sh
# Carte GMT des variations de longueur de baselines
# à partir du réseau actif défini dans config.toml
#
# Modifications intégrées :
# - lecture robuste du TOML
# - d_seuil lu en mètres puis converti en cm pour la CPT
# - liaisons ΔL <= 1 mm tracées en pointillés

# Paramètres par défaut

KEEP_TMP="${KEEP_TMP:-0}"
COL_D="${COL_D:-6}"
LINE_WIDTH="${LINE_WIDTH:-1p}"
CPT_NAME="${CPT_NAME:-vik}"
NBINS="${NBINS:-64}"
CENTER_ON_ZERO="${CENTER_ON_ZERO:-1}"

# Seuil de style en mm : les liaisons sous ce seuil seront en pointillés
D_LSTYLE_MM="${D_LSTYLE_MM:-1.0}"

TMP_DIR=""

cleanup() {
    local rc=$?
    if [[ "${KEEP_TMP}" == "1" ]]; then
        [[ -n "${TMP_DIR:-}" && -d "${TMP_DIR}" ]] && \
            echo "Fichiers temporaires conservés dans : ${TMP_DIR}" >&2
    else
        [[ -n "${TMP_DIR:-}" && -d "${TMP_DIR}" ]] && rm -rf -- "${TMP_DIR}"
    fi
    exit "$rc"
}
trap cleanup EXIT INT TERM HUP

TMP_DIR="$(mktemp -d "${TMPDIR:-/tmp}/plot_comparison.XXXXXX")"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
CONFIG_FILE="$ROOT_DIR/config.toml"

# Vérification config

[[ -f "$CONFIG_FILE" ]] || {
    echo "Erreur : fichier de configuration introuvable : $CONFIG_FILE" >&2
    exit 1
}

# Fonction de lecture TOML
# Usage :
#   toml_get "Environment" "n_bal"
#   toml_get "Networks.1" "name"

toml_get() {
    local section="$1"
    local key="$2"

    awk -F '=' -v section="$section" -v key="$key" '
    BEGIN { in_section = 0 }

    $0 ~ "^[[:space:]]*\\[" section "\\][[:space:]]*$" {
        in_section = 1
        next
    }

    in_section && $0 ~ "^[[:space:]]*\\[.*\\][[:space:]]*$" {
        in_section = 0
    }

    in_section && $1 ~ ("^[[:space:]]*" key "[[:space:]]*$") {
        val = $2
        sub(/^[[:space:]]+/, "", val)
        sub(/[[:space:]]+$/, "", val)
        gsub(/^"/, "", val)
        gsub(/"$/, "", val)
        print val
        exit
    }
    ' "$CONFIG_FILE"
}

# Lecture de la configuration

N_BAL="$(toml_get "Environment" "n_bal")"

if [[ -z "${N_BAL:-}" ]]; then
    echo "Erreur : impossible de lire n_bal dans [Environment] de $CONFIG_FILE" >&2
    exit 1
fi

D_SEUIL_M="$(toml_get "Geodesy" "d_seuil")"

if [[ -z "${D_SEUIL_M:-}" ]]; then
    D_SEUIL_M="0.0075"
    echo "Info : d_seuil non trouvé dans [Geodesy], utilisation de la valeur par défaut : ${D_SEUIL_M} m"
else
    echo "Seuil de déformation lu : D_SEUIL = ${D_SEUIL_M} m"
fi

# Conversion m -> cm pour cohérence avec les ΔL convertis en cm plus bas
D_SEUIL_CM="$(awk -v x="$D_SEUIL_M" 'BEGIN { print 100 * (x + 0) }')"
echo "Seuil utilisé pour la CPT : ${D_SEUIL_CM} cm"

# Seuil d'affichage pointillé : 1 mm = 0.1 cm par défaut
D_LSTYLE_CM="$(awk -v x="$D_LSTYLE_MM" 'BEGIN { print x / 10.0 }')"
echo "Seuil de style (pointillé) : ${D_LSTYLE_MM} mm = ${D_LSTYLE_CM} cm"

NETWORK_NAME="$(toml_get "Networks.$N_BAL" "name")"
NETWORK_FILE="$(toml_get "Networks.$N_BAL" "network")"

if [[ -z "${NETWORK_NAME:-}" ]] || [[ -z "${NETWORK_FILE:-}" ]]; then
    echo "Erreur : réseau n_bal=$N_BAL introuvable ou mal configuré dans $CONFIG_FILE" >&2
    exit 1
fi

echo "Configuration chargée : Réseau = $NETWORK_NAME | Fichier = $NETWORK_FILE"

# Ajustement de la région

if [[ "$NETWORK_NAME" == "2D" ]]; then
    REGION="-R-104:19.6/-104:15/9:50/9:53"
else
    REGION="-R-104:19.6/-104:15/9:50/9:52"
fi

PROJ="-JM15c"

# Définition des chemins

GRID="$ROOT_DIR/data/source/AUV_Bathymetry_EPR_Wu2022G3_low1.nc"
BALISES="$ROOT_DIR/data/network/$NETWORK_NAME/in/$NETWORK_FILE"
LIAISON_FILE="$ROOT_DIR/data/network/$NETWORK_NAME/def/evaluation_liaisons.txt"

OUT_DIR="$ROOT_DIR/figures/$NETWORK_NAME/deformation"
OUT_FIG="$OUT_DIR/network_map_def"
mkdir -p "$OUT_DIR"

for file in "$GRID" "$BALISES" "$LIAISON_FILE"; do
    [[ -f "$file" ]] || {
        echo "Erreur : fichier introuvable : $file" >&2
        exit 1
    }
done

# Fichiers temporaires

VALS_FILE="$TMP_DIR/delta_values.txt"
SEGMENTS_FILE="$TMP_DIR/liaisons_segments.gmt"
RAW_CPT="$TMP_DIR/raw.cpt"
CPT_FILE="$TMP_DIR/deltaL.cpt"

# Extraction des valeurs
# On convertit ici les variations de m -> cm

awk -v col="$COL_D" '
NR == 1 { next }
NF >= col {
    v = 100 * ($col + 0)
    if (v == v) print v
}
' "$LIAISON_FILE" > "$VALS_FILE"

[[ -s "$VALS_FILE" ]] || {
    echo "Erreur : aucune valeur extraite depuis $LIAISON_FILE" >&2
    exit 1
}

DMIN="$(sort -g "$VALS_FILE" | head -n 1)"
DMAX="$(sort -g "$VALS_FILE" | tail -n 1)"

# Construction de la CPT
# Unités ici : cm

if [[ "$CENTER_ON_ZERO" == "1" ]]; then
    MAXABS="$(awk '
    BEGIN { m = 0 }
    {
        a = ($1 < 0 ? -$1 : $1)
        if (a > m) m = a
    }
    END {
        if (m == 0) m = 1e-6
        print m
    }' "$VALS_FILE")"

    INC="$(awk -v m="$MAXABS" -v n="$NBINS" 'BEGIN {
        d = (2 * m) / n
        if (d <= 0) d = 1e-6
        print d
    }')"

    gmt makecpt -C"$CPT_NAME" -T-"$MAXABS"/"$MAXABS"/"$INC" > "$RAW_CPT"
else
    if awk -v mn="$DMIN" -v mx="$DMAX" 'BEGIN { exit !(mx > mn) }'; then
        INC="$(awk -v mn="$DMIN" -v mx="$DMAX" -v n="$NBINS" 'BEGIN {
            d = (mx - mn) / n
            if (d <= 0) d = 1e-6
            print d
        }')"
        gmt makecpt -C"$CPT_NAME" -T"$DMIN"/"$DMAX"/"$INC" > "$RAW_CPT"
    else
        EPS=1e-6
        TMIN="$(awk -v v="$DMIN" -v e="$EPS" 'BEGIN { print v - e }')"
        TMAX="$(awk -v v="$DMIN" -v e="$EPS" 'BEGIN { print v + e }')"
        gmt makecpt -C"$CPT_NAME" -T"$TMIN"/"$TMAX"/"$EPS" > "$RAW_CPT"
    fi
fi

# Application du seuil blanc
# D_SEUIL_CM est en cm
#
# Cas gérés :
# - CPT RGB complète : z1 r1 g1 b1 z2 r2 g2 b2
# - CPT compacte    : z1 color1 z2 color2

awk -v seuil="$D_SEUIL_CM" '
{
    if ($0 ~ /^[[:space:]]*#/ || $1 ~ /^[BFN]$/) {
        print
    }
    else if (NF >= 8) {
        z1 = $1 + 0
        z2 = $5 + 0

        if (z1 >= -seuil && z2 <= seuil) {
            printf "%s\t255/255/255\t%s\t255/255/255\n", $1, $5
        } else {
            print
        }
    }
    else if (NF >= 4) {
        z1 = $1 + 0
        z2 = $3 + 0

        if (z1 >= -seuil && z2 <= seuil) {
            printf "%s\twhite\t%s\twhite\n", $1, $3
        } else {
            print
        }
    }
    else {
        print
    }
}
' "$RAW_CPT" > "$CPT_FILE"

# Construction des segments GMT
# Hypothèse BALISES : id lat lon
#
# val est en cm
# - |val| <= D_LSTYLE_CM  -> pointillé
# - sinon                 -> trait plein
#
# On encode dans chaque header multisegment :
#   -Z pour la couleur via CPT
#   -W pour le style de plume
# GMT accepte explicitement ces options dans les headers. 

awk -v col="$COL_D" -v w="$LINE_WIDTH" -v seuil_style="$D_LSTYLE_CM" '
FNR == NR {
    if (NF >= 3) {
        id = $1
        lat[id] = $2 + 0
        lon[id] = $3 + 0
    }
    next
}
FNR == 1 { next }
NF >= col {
    id1 = $1
    id2 = $2
    val = 100 * ($col + 0)   # m -> cm
    absval = (val < 0 ? -val : val)

    if ((id1 in lon) && (id2 in lon)) {
        if (absval <= seuil_style) {
            # pointillé : style "."
            print "> -Z" val " -W" w ",."
        } else {
            # plein
            print "> -Z" val " -W" w
        }
        print lon[id1], lat[id1]
        print lon[id2], lat[id2]
    }
}
' "$BALISES" "$LIAISON_FILE" > "$SEGMENTS_FILE"

[[ -s "$SEGMENTS_FILE" ]] || {
    echo "Erreur : aucun segment GMT généré." >&2
    exit 1
}

# Création de la figure
# Note :
# - la couleur de la ligne est pilotée par -Z + CPT
# - le style/épaisseur sont pilotés par -W dans les headers
# On garde seulement -W+cl au niveau global.

gmt begin "$OUT_FIG" png
    gmt set MAP_FRAME_TYPE plain \
            MAP_FRAME_PEN 1p,black \
            MAP_TICK_PEN_PRIMARY 1p,black \
            MAP_TICK_LENGTH_PRIMARY 0.12c \
            FONT_ANNOT_PRIMARY 8p,Helvetica-Bold,black \
            FONT_LABEL 10p,Helvetica,black \
            FONT_TITLE 12p,Helvetica-Bold,black \
            MAP_TITLE_OFFSET 0.25c

    gmt grd2cpt "$GRID" -Cgeo
    gmt grdimage "$GRID" $REGION $PROJ -I+d

    gmt plot "$SEGMENTS_FILE" $REGION $PROJ -C"$CPT_FILE" -W+cl
    gmt plot "$BALISES" $REGION $PROJ -i2,1 -Sd0.22c -Gdodgerblue -W0.25p,black

    awk '{print $3, $2, $1}' "$BALISES" | \
        gmt text $REGION $PROJ -F+f7p,Helvetica-Bold,white+jBL -D0.15c/0.15c

    gmt basemap $REGION $PROJ -Baf -BWSne+t"Geodetic Network Configuration: $NETWORK_NAME"

    gmt basemap $REGION $PROJ \
        -LjBR+c9:51N+w1k+f+l"1 km"+o1.0c/1.6c \
        --MAP_TICK_PEN_PRIMARY=1p,white \
        --FONT_LABEL=12p,Helvetica-Bold,white \
        --FONT_ANNOT_PRIMARY=12p,Helvetica-Bold,white

    gmt colorbar -C"$CPT_FILE" \
                 -Bxa+l"Difference de longueur des baselines (cm)" \
                 -DJBC+w12c/0.35c+o0/0.9c+h \
                 --FONT_ANNOT_PRIMARY=10p,Helvetica-Bold,black \
                 --FONT_LABEL=11p,Helvetica-Bold,black
gmt end

echo "Figure générée : $OUT_FIG.png"