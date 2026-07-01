#!/usr/bin/env bash
set -euo pipefail

KEEP_TMP="${KEEP_TMP:-0}"

TMP_DIR="$(mktemp -d "${TMPDIR:-/tmp}/plot_comparison.XXXXXX")"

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

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
CONFIG_FILE="$ROOT_DIR/config.toml"

# Vérification config
[[ -f "$CONFIG_FILE" ]] || {
    echo "Erreur : fichier de configuration introuvable : $CONFIG_FILE" >&2
    exit 1
}

# Fonction de lecture TOML
toml_get() {
    local section="$1"
    local key="$2"

    awk -F '=' -v section="$section" -v key="$key" '
    BEGIN { in_section = 0 }
    $0 ~ "^[[:space:]]*\\[" section "\\][[:space:]]*$" { in_section = 1; next }
    in_section && $0 ~ "^[[:space:]]*\\[.*\\][[:space:]]*$" { in_section = 0 }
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

# Forçage du chemin de sortie
OUT_DIR="$ROOT_DIR/figures/East"
OUT_FIG="$OUT_DIR/network_map_def"
mkdir -p "$OUT_DIR"

for file in "$GRID" "$BALISES" "$LIAISON_FILE"; do
    [[ -f "$file" ]] || {
        echo "Erreur : fichier introuvable : $file" >&2
        exit 1
    }
done

# Fichier temporaire pour les segments
SEGMENTS_FILE="$TMP_DIR/liaisons_segments.gmt"

# Construction des segments GMT simples
awk '
FNR == NR {
    if (NF >= 3) {
        id = $1
        lat[id] = $2 + 0
        lon[id] = $3 + 0
    }
    next
}
FNR == 1 { next }
NF >= 2 {
    id1 = $1
    id2 = $2
    if ((id1 in lon) && (id2 in lon)) {
        print ">"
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
gmt begin "$OUT_FIG" png
    gmt set MAP_FRAME_TYPE plain \
            MAP_FRAME_PEN 1p,black \
            MAP_TICK_PEN_PRIMARY 1p,black \
            MAP_TICK_LENGTH_PRIMARY 0.12c \
            FONT_ANNOT_PRIMARY 8p,Helvetica-Bold,black \
            FONT_LABEL 10p,Helvetica,black \
            FONT_TITLE 12p,Helvetica-Bold,black \
            MAP_TITLE_OFFSET 0.25c

    gmt grd2cpt "$GRID" -Cgeo -Z
    gmt grdimage "$GRID" $REGION $PROJ -I+d

    # Tracé des liaisons en rouge avec ligne plus fine (0.6p au lieu de 1.2p)
    gmt plot "$SEGMENTS_FILE" $REGION $PROJ -W0.6p,red

    # Tracé des balises
    gmt plot "$BALISES" $REGION $PROJ -i2,1 -Sd0.22c -Gdodgerblue -W0.25p,black

    # Labels
    awk '{print $3, $2, $1}' "$BALISES" | \
        gmt text $REGION $PROJ -F+f7p,Helvetica-Bold,white+jBL -D0.15c/0.15c

    # Cadres et échelles
    gmt basemap $REGION $PROJ -Baf -BWSne+t"Geodetic Network Configuration: $NETWORK_NAME"

    # Echelle de distance 1 km
    gmt basemap $REGION $PROJ \
        -LjBR+c9:51N+w1k+f+l"1 km"+o1.0c/1.6c \
        --MAP_TICK_PEN_PRIMARY=1p,white \
        --FONT_LABEL=12p,Helvetica-Bold,white \
        --FONT_ANNOT_PRIMARY=12p,Helvetica-Bold,white

    # Echelle bathymetrique
    # L'option -D JBC (Justify Bottom Center) place la barre horizontalement en dessous. 
    # w12c/0.35c donne sa taille, et +o0/1.2c definit son decalage vers le bas par rapport au cadre
    gmt colorbar -Baf+l"Depth (m)" -DJBC+w12c/0.35c+o0/1.2c+h
gmt end

echo "Figure générée : $OUT_FIG.png"