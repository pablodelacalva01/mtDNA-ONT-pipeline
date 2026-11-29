
#!/usr/bin/env bash
# --------------------------------------------------------------------------------------------
# Autor:   Pablo de la Calva Castineira
# Fecha:   05/05/2026
# Titulo:  "Analisis bioinformatico y su implementacion en la practica clinica
#           diaria de datos de NGS de lecturas largas mediante tecnologia Nanopore"
# Version: 1.1
# Descripcion: Script de instalacion y actualizacion del entorno de anotacion (ont_annot)
#              Parte 4: Setup de HaploGrep3 y bases de datos de anotacion mtDNA
#
# Nomenclatura canonica mtDNA del Pipeline ONT:
#   NC_012920.1 (rCRS, RefSeq)
#
# Las bases de datos se normalizan a NC_012920.1.
# Las conversiones a MT o chrM necesarias para herramientas externas se realizan
# temporalmente en annot_script.sh.
#
# Metodo de uso:
#   Instalacion completa:
#     bash annot_setup.sh
#   Actualizacion de bases de datos:
#     bash annot_setup.sh --update
#
# Requisitos:
#   - Entorno conda ont_annot creado y activo.
#   - bcftools, wget, java, bgzip y unzip disponibles.
# --------------------------------------------------------------------------------------------

set -euo pipefail

# --------------------------------------------------------------------------------------------
# 0. CONFIGURACION DE ENTORNO
# --------------------------------------------------------------------------------------------

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd -- "${SCRIPT_DIR}/.." && pwd)"

DB_DIR="${PROJECT_DIR}/Data/Annotation_DBs"
TOOLS_DIR="${PROJECT_DIR}/Tools"
HAPLOGREP_DIR="${TOOLS_DIR}/haplogrep3"
SCRIPTS_DIR="${PROJECT_DIR}/Scripts"
LOG_DIR="${PROJECT_DIR}/Data/Processed/logs"
DB_VERSION_LOG="${DB_DIR}/db_versions.log"
TIMESTAMP=$(date +"%Y_%m_%d_%H:%M:%S")

# Identificador canonico del mtDNA en Pipeline ONT
CONTIG="NC_012920.1"

# Comprobar entorno Conda activo
CONDA_PREFIX="${CONDA_PREFIX:-}"
if [[ -z "${CONDA_PREFIX}" ]]; then
    echo "[ERROR] No hay un entorno Conda activo. Activa ont_annot antes de ejecutar el setup." >&2
    exit 1
fi

CONDA_BIN="${CONDA_PREFIX}/bin"

# Modo de ejecucion
UPDATE_ONLY=false
if [[ "${1:-}" == "--update" ]]; then
    UPDATE_ONLY=true
fi

# --------------------------------------------------------------------------------------------
# 0.1. FUNCIONES AUXILIARES
# --------------------------------------------------------------------------------------------

log() {
    echo "[$(date '+%H:%M:%S')] $*"
}

err() {
    echo "[ERROR] $*" >&2
    exit 1
}

# 0.1.1. Verificacion de comandos
require() {
    command -v "$1" &>/dev/null \
        || err "Comando no encontrado: '$1'. Comprueba el entorno ont_annot."
}

# 0.1.2. Descarga de archivos
download() {
    local URL="$1"
    local DEST="$2"

    log "Descargando: $(basename "${DEST}")"

    wget \
        --quiet \
        --show-progress \
        --tries=3 \
        --timeout=60 \
        -O "${DEST}" \
        "${URL}" \
        || err "Fallo en la descarga: ${URL}"

    [[ -s "${DEST}" ]] || err "El archivo descargado está vacío: ${DEST}"
}

# 0.1.3. Detectar el nombre del contig mitocondrial de un VCF indexado
# Busca los identificadores habituales:
#   NC_012920.1
#   MT
#   chrM
detect_mt_contig() {
    local INPUT="$1"
    local CANDIDATE

    for CANDIDATE in NC_012920.1 MT chrM; do

        if bcftools index -s "${INPUT}" \
            | awk -v contig="${CANDIDATE}" \
                '$1 == contig && $3 > 0 {found=1} END {exit !found}'; then

            echo "${CANDIDATE}"
            return 0

        fi

    done

    return 1
}

# 0.1.4. Renombrar un contig de un VCF comprimido e indexarlo
#
# Entrada:
#   INPUT: VCF.gz / VCF.bgz indexado
#   OUTPUT: VCF.gz de salida
#   SOURCE_CONTIG: nombre del contig de entrada
#   TARGET_CONTIG: nombre del contig de salida
#
# Ejemplos:
#   chrM         -> NC_012920.1
#   MT           -> NC_012920.1
#   NC_012920.1  -> MT
#

rename_contig() {

    local INPUT="$1"
    local OUTPUT="$2"
    local SOURCE_CONTIG="$3"
    local TARGET_CONTIG="$4"

    local RENAME_TMP="${DB_DIR}/rename_contig_${BASHPID}.txt"
    local OUTPUT_TMP="${OUTPUT}.tmp.vcf.gz"
    local N_VARIANTS

    [[ -s "${INPUT}" ]] || err "No existe el VCF de entrada: ${INPUT}"

    log "Renombrando contig: ${SOURCE_CONTIG} -> ${TARGET_CONTIG}"

    if ! bcftools index -s "${INPUT}" \
        | awk -v contig="${SOURCE_CONTIG}" \
            '$1 == contig && $3 > 0 {found=1} END {exit !found}'; then

        err "El contig ${SOURCE_CONTIG} no contiene variantes en ${INPUT}"

    fi

    # Eliminar solamente temporales anteriores
    rm -f "${OUTPUT_TMP}" "${OUTPUT_TMP}.tbi" "${OUTPUT_TMP}.csi"

    if [[ "${SOURCE_CONTIG}" == "${TARGET_CONTIG}" ]]; then

        bcftools view \
            -Oz \
            -o "${OUTPUT_TMP}" \
            "${INPUT}"

    else

        printf "%s %s\n" \
            "${SOURCE_CONTIG}" \
            "${TARGET_CONTIG}" > "${RENAME_TMP}"

        bcftools annotate \
            --rename-chrs "${RENAME_TMP}" \
            "${INPUT}" \
            -Oz \
            -o "${OUTPUT_TMP}"

        rm -f "${RENAME_TMP}"

    fi

    bcftools index --tbi --force "${OUTPUT_TMP}"

    N_VARIANTS=$(bcftools index -n "${OUTPUT_TMP}")

    if [[ "${N_VARIANTS}" -eq 0 ]]; then
        err "El VCF generado está vacío: ${OUTPUT_TMP}"
    fi

    if ! bcftools index -s "${OUTPUT_TMP}" \
        | awk -v contig="${TARGET_CONTIG}" \
            '$1 == contig && $3 > 0 {found=1} END {exit !found}'; then

        err "No se encuentran variantes en ${TARGET_CONTIG} después del renombrado."

    fi

    # Sustituir la versión anterior únicamente tras validar la nueva
    mv -f "${OUTPUT_TMP}" "${OUTPUT}"
    mv -f "${OUTPUT_TMP}.tbi" "${OUTPUT}.tbi"

    rm -f "${OUTPUT}.csi"

    log "Renombrado correcto: ${SOURCE_CONTIG} -> ${TARGET_CONTIG}"
    log "Registros en el VCF final: ${N_VARIANTS}"

}

# 0.1.5. Registro de fecha y version de bases de datos
log_db_version() {

    local DB_NAME="$1"
    local VERSION="$2"
    local SOURCE="$3"

    printf "%-20s %-30s %-50s %s\n" \
        "${DB_NAME}" \
        "${VERSION}" \
        "${SOURCE}" \
        "$(date '+%Y-%m-%d %H:%M:%S')" \
        >> "${DB_VERSION_LOG}"

}

# --------------------------------------------------------------------------------------------
# 1. VERIFICACIONES
# --------------------------------------------------------------------------------------------

log "--------------------------------------------------------------------------------------------"

if [[ "${UPDATE_ONLY}" == true ]]; then
    log "Modo: ACTUALIZACIÓN de bases de datos (--update)"
else
    log "Modo: INSTALACIÓN COMPLETA"
fi

log "Contig canonico mtDNA: ${CONTIG}"
log "Entorno Conda: ${CONDA_PREFIX}"
log "--------------------------------------------------------------------------------------------"

require bcftools
require wget
require java
require bgzip
require unzip

mkdir -p "${DB_DIR}" "${TOOLS_DIR}" "${LOG_DIR}"

# Inicializar log de versiones
if [[ ! -f "${DB_VERSION_LOG}" ]]; then

    printf "%-20s %-30s %-50s %s\n" \
        "BASE_DE_DATOS" \
        "VERSION" \
        "FUENTE" \
        "FECHA_DESCARGA" \
        > "${DB_VERSION_LOG}"

    printf "%s\n" "$(printf '%.0s-' {1..110})" \
        >> "${DB_VERSION_LOG}"

fi

# --------------------------------------------------------------------------------------------
# 2. HAPLOGREP3 (INSTALACION COMPLETA)
# --------------------------------------------------------------------------------------------

if [[ "${UPDATE_ONLY}" == false ]]; then

    log "-------------------------- Descargando Haplogrep3 --------------------------"

    mkdir -p "${HAPLOGREP_DIR}"

    HAPLOGREP_VERSION_TAG="v3.2.2"
    HAPLOGREP_ZIP="haplogrep3-3.2.2-linux.zip"

    HAPLOGREP_URL="https://github.com/genepi/haplogrep3/releases/download/${HAPLOGREP_VERSION_TAG}/${HAPLOGREP_ZIP}"

    HAPLOGREP_JAR="${HAPLOGREP_DIR}/haplogrep3"
    HAPLOGREP_ZIP_PATH="${HAPLOGREP_DIR}/${HAPLOGREP_ZIP}"

    download "${HAPLOGREP_URL}" "${HAPLOGREP_ZIP_PATH}"

    unzip -q "${HAPLOGREP_ZIP_PATH}" -d "${HAPLOGREP_DIR}"

    rm -f "${HAPLOGREP_ZIP_PATH}"

    # Enlace simbolico en el entorno Conda
    SYMLINK="${CONDA_BIN}/haplogrep3"

    [[ -L "${SYMLINK}.jar" ]] && rm -f "${SYMLINK}.jar"

    ln -s "${HAPLOGREP_JAR}.jar" "${SYMLINK}.jar"

    # Comprobar instalacion
    [[ -s "${HAPLOGREP_JAR}.jar" ]] \
        || err "No se encuentra el JAR de HaploGrep3."

    HP_VERSION=$(java -jar "${HAPLOGREP_JAR}.jar" 2>&1 | head -2 || true)

    log_db_version "HaploGrep3" "${HP_VERSION}" "${HAPLOGREP_URL}"

    log "HaploGrep3 instalado correctamente: ${HP_VERSION}"

fi

# --------------------------------------------------------------------------------------------
# 3. BASE DE DATOS ClinVar (mtDNA, GRCh38)
# --------------------------------------------------------------------------------------------

log "-------------------------- Descargando ClinVar --------------------------"

CLINVAR_RAW="${DB_DIR}/clinvar_raw.vcf.gz"
CLINVAR_TMP="${DB_DIR}/clinvar_mt_raw.vcf.gz"
CLINVAR_OUT="${DB_DIR}/clinvar_mt_rCRS.vcf.gz"

# VCF oficial GRCh38 de ClinVar.
# NCBI actualiza los ficheros VCF semanalmente.
CLINVAR_URL="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
CLINVAR_TBI_URL="${CLINVAR_URL}.tbi"

# --------------------------------------------------------------------------------------------
# 3.1. Descarga y validacion
# --------------------------------------------------------------------------------------------

download "${CLINVAR_URL}" "${CLINVAR_RAW}"
download "${CLINVAR_TBI_URL}" "${CLINVAR_RAW}.tbi"

log "Comprobando integridad del VCF ClinVar..."

gzip -t "${CLINVAR_RAW}" \
    || err "El VCF descargado de ClinVar está corrupto."

bcftools view -h "${CLINVAR_RAW}" >/dev/null \
    || err "bcftools no puede leer la cabecera del VCF ClinVar."

log "Descarga de ClinVar validada."

# --------------------------------------------------------------------------------------------
# 3.2. Identificar contig mitocondrial
# --------------------------------------------------------------------------------------------

log "Identificando el contig mitocondrial de ClinVar..."

CLINVAR_CONTIG=$(detect_mt_contig "${CLINVAR_RAW}") \
    || {

        log "Contigs con variantes disponibles en ClinVar:"
        bcftools index -s "${CLINVAR_RAW}" || true

        err "No se ha encontrado un contig mitocondrial con variantes en ClinVar."

    }

log "Contig mitocondrial detectado en ClinVar: ${CLINVAR_CONTIG}"

# --------------------------------------------------------------------------------------------
# 3.3. Extraer exclusivamente las variantes mitocondriales
# --------------------------------------------------------------------------------------------

log "Extrayendo variantes mitocondriales de ClinVar..."

rm -f "${CLINVAR_TMP}" "${CLINVAR_TMP}.tbi" "${CLINVAR_TMP}.csi"

bcftools view \
    -r "${CLINVAR_CONTIG}" \
    -Oz \
    -o "${CLINVAR_TMP}" \
    "${CLINVAR_RAW}"

bcftools index --tbi --force "${CLINVAR_TMP}"

N_CLINVAR_RAW=$(bcftools index -n "${CLINVAR_TMP}")

if [[ "${N_CLINVAR_RAW}" -eq 0 ]]; then
    err "La extracción mitocondrial de ClinVar está vacía."
fi

log "Variantes mitocondriales extraídas: ${N_CLINVAR_RAW}"

# --------------------------------------------------------------------------------------------
# 3.4. Normalizar ClinVar a NC_012920.1
# --------------------------------------------------------------------------------------------

log "Normalizando ClinVar a ${CONTIG}..."

rename_contig \
    "${CLINVAR_TMP}" \
    "${CLINVAR_OUT}" \
    "${CLINVAR_CONTIG}" \
    "${CONTIG}"

# --------------------------------------------------------------------------------------------
# 3.5. Comprobar campos INFO necesarios
# --------------------------------------------------------------------------------------------

CLINVAR_HEADER=$(bcftools view -h "${CLINVAR_OUT}")

for FIELD in ALLELEID CLNSIG CLNDN; do

    if ! grep -Fq "##INFO=<ID=${FIELD}," <<< "${CLINVAR_HEADER}"; then
        err "Falta el campo INFO/${FIELD} en ClinVar."
    fi

done

# --------------------------------------------------------------------------------------------
# 3.6. Registrar version y estadisticas
# --------------------------------------------------------------------------------------------

CLINVAR_DATE=$(bcftools view -h "${CLINVAR_OUT}" \
    | grep "^##fileDate=" \
    | head -1 \
    | cut -d= -f2 || echo "desconocida")

N_CLINVAR_FINAL=$(bcftools index -n "${CLINVAR_OUT}")

log_db_version "ClinVar_mt" "${CLINVAR_DATE}" "${CLINVAR_URL}"

log "ClinVar procesado correctamente."
log "Fecha de la base: ${CLINVAR_DATE}"
log "Contig de origen: ${CLINVAR_CONTIG}"
log "Contig canonico: ${CONTIG}"
log "Variantes mitocondriales: ${N_CLINVAR_FINAL}"

# --------------------------------------------------------------------------------------------
# 3.7. Limpiar intermedios de ClinVar
# --------------------------------------------------------------------------------------------

rm -f \
    "${CLINVAR_RAW}" \
    "${CLINVAR_RAW}.tbi" \
    "${CLINVAR_TMP}" \
    "${CLINVAR_TMP}.tbi"

log "ClinVar disponible: ${CLINVAR_OUT}"

# --------------------------------------------------------------------------------------------
# 4. BASE DE DATOS gnomAD MITOCONDRIAL v3.1
# --------------------------------------------------------------------------------------------

log "-------------------------- Descargando gnomAD mitocondrial --------------------------"

GNOMAD_RAW="${DB_DIR}/gnomad_mt_raw.vcf.bgz"
GNOMAD_OUT="${DB_DIR}/gnomad_mt_rCRS.vcf.gz"

GNOMAD_URL="https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1/vcf/genomes/gnomad.genomes.v3.1.sites.chrM.vcf.bgz"

# --------------------------------------------------------------------------------------------
# 4.1. Descarga y validacion
# --------------------------------------------------------------------------------------------

download "${GNOMAD_URL}" "${GNOMAD_RAW}"

log "Comprobando integridad del VCF gnomAD..."

gzip -t "${GNOMAD_RAW}" \
    || err "El VCF descargado de gnomAD está corrupto."

bcftools view -h "${GNOMAD_RAW}" >/dev/null \
    || err "bcftools no puede leer la cabecera del VCF gnomAD."

# Eliminar cualquier indice remoto o anterior.
# Se generara un indice nuevo con la version local de bcftools.
rm -f "${GNOMAD_RAW}.tbi" "${GNOMAD_RAW}.csi"

log "Generando indice TBI local para gnomAD..."

bcftools index \
    --tbi \
    --force \
    "${GNOMAD_RAW}" \
    || err "No se ha podido generar el indice TBI de gnomAD."

[[ -s "${GNOMAD_RAW}.tbi" ]] \
    || err "No se ha generado el indice TBI de gnomAD."

# Comprobar que el indice contiene los metadatos necesarios.
log "Comprobando indice de gnomAD..."

bcftools index -s "${GNOMAD_RAW}" \
    || err "El indice local de gnomAD no contiene metadatos de recuento."

log "Descarga e indexacion de gnomAD validadas."
# --------------------------------------------------------------------------------------------
# 4.2. Detectar contig mitocondrial
# --------------------------------------------------------------------------------------------

GNOMAD_CONTIG=$(detect_mt_contig "${GNOMAD_RAW}") \
    || {

        log "Contigs con variantes disponibles en gnomAD:"
        bcftools index -s "${GNOMAD_RAW}" || true

        err "No se ha encontrado un contig mitocondrial con variantes en gnomAD."

    }

log "Contig mitocondrial detectado en gnomAD: ${GNOMAD_CONTIG}"

# --------------------------------------------------------------------------------------------
# 4.3. Normalizar gnomAD a NC_012920.1
# --------------------------------------------------------------------------------------------

rename_contig \
    "${GNOMAD_RAW}" \
    "${GNOMAD_OUT}" \
    "${GNOMAD_CONTIG}" \
    "${CONTIG}"

N_GNOMAD=$(bcftools index -n "${GNOMAD_OUT}")

log_db_version "gnomAD_mt" "v3.1" "${GNOMAD_URL}"

log "gnomAD procesado correctamente."
log "Contig de origen: ${GNOMAD_CONTIG}"
log "Contig canonico: ${CONTIG}"
log "Variantes mitocondriales: ${N_GNOMAD}"

# --------------------------------------------------------------------------------------------
# 4.4. Limpiar intermedios de gnomAD
# --------------------------------------------------------------------------------------------

rm -f \
    "${GNOMAD_RAW}" \
    "${GNOMAD_RAW}.tbi" \
    "${GNOMAD_OUT}.csi"

log "gnomAD disponible: ${GNOMAD_OUT}"

# --------------------------------------------------------------------------------------------
# 5. RESUMEN FINAL Y VALIDACION
# --------------------------------------------------------------------------------------------

log "Comprobacion final de las bases de datos..."

for DB in "${CLINVAR_OUT}" "${GNOMAD_OUT}"; do

    [[ -s "${DB}" ]] || err "No existe la base de datos: ${DB}"
    [[ -s "${DB}.tbi" ]] || err "No existe el indice TBI: ${DB}.tbi"

    FINAL_CONTIGS=$(bcftools index -s "${DB}" \
        | awk '{print $1}')

    if ! grep -Fxq "${CONTIG}" <<< "${FINAL_CONTIGS}"; then
        err "La base ${DB} no utiliza el contig canonico ${CONTIG}."
    fi

done

{
    echo ""
    echo "--------------------------------------------------------------------------------------------"

    if [[ "${UPDATE_ONLY}" == true ]]; then
        echo "  ACTUALIZACIÓN COMPLETADA — $(date)"
    else
        echo "  INSTALACIÓN COMPLETADA — $(date)"
    fi

    echo "--------------------------------------------------------------------------------------------"
    echo ""
    echo "  Bases de datos instaladas en: ${DB_DIR}"
    echo ""
    printf "  %-30s %s\n" "Contig canonico:" "${CONTIG}"
    printf "  %-30s %s\n" "ClinVar mtDNA:" "${CLINVAR_OUT}"
    printf "  %-30s %s\n" "gnomAD mt v3.1:" "${GNOMAD_OUT}"

    if [[ "${UPDATE_ONLY}" == false ]]; then
        printf "  %-30s %s\n" "HaploGrep3:" "${HAPLOGREP_DIR}/haplogrep3.jar"
    fi

    echo ""
    echo "  Variantes ClinVar: ${N_CLINVAR_FINAL}"
    echo "  Variantes gnomAD:  ${N_GNOMAD}"
    echo ""
    echo "  Log de versiones: ${DB_VERSION_LOG}"
    echo ""
    echo "  Siguiente paso:"
    echo "    bash ${SCRIPTS_DIR}/annot_script.sh"
    echo ""
    echo "--------------------------------------------------------------------------------------------"

} | tee -a "${LOG_DIR}/setup_${TIMESTAMP}.log"

log "Setup finalizado correctamente."
