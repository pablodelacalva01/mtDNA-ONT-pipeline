#!/usr/bin/env bash
# --------------------------------------------------------------------------------------------
# Autor:   Pablo de la Calva Castineira
# Fecha:   20/11/2026
# Titulo:  "Analisis bioinformatico y su implementacion en la practica clinica
#           diaria de datos de NGS de lecturas largas mediante tecnologia Nanopore"
# Version: 1.0
# Descripcion: Transformacion de TSV anotado en archivos excel
#              para obtener datos crudos ordenados para el analisis estadistico 
#
# Input:   TSV anotado final de cada muestra (pipeline_ONT/Results/TSV/barcodeXX_annotated.tsv)
#
# Pipeline:
#   1. Configuracion del entorno de trabajo
#   2. Comprobaciones Deteccion automatica del directorio de trabajo
#   3. Comprobaciones: Deteccion TSV, python3 y librerias
#   4. Comprobaciones: Directorios de entrada y salida de archivos
#   5. Procesamiento (python):
#       5.1. Argumentos
#       5.2. Identicacion de muestra y lectura del TSV
#       5.3. Funciones de transformacion
#       5.4. Construccion del excel - Data
#       5.5. Extraccion de haplogrupos
#       5.6. Construccion del excel - Metadata
#       5.7. Organizacion hojas excel
#       5.8. Exportar excel - Data
#       5.9. Exportar excel - Metadata
#       5.10. Resumen de la ejecucion
# Entorno conda: ont_annot
# Prerequisitos: parte4_setup.sh ejecutado (HaploGrep3 + DBs instalados)
# --------------------------------------------------------------------------------------------
set -euo pipefail

# --------------------------------------------------------------------------------------------
# 1. CONFIGURACION
# --------------------------------------------------------------------------------------------
SCRIPT_NAME="$(basename "$0")"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"

# ----------------------------------------------------------------------------------------------
# 2. DETECCION AUTOMATICA DEL DIRECTORIO DEL PIPELINE
# ----------------------------------------------------------------------------------------------
error() {
    echo ""
    echo "[ERROR] $1" >&2
    exit 1
}

find_pipeline_root() {

    local start_dir="$1"
    local current_dir

    [[ -d "$start_dir" ]] || return 1

    current_dir="$(cd "$start_dir" && pwd -P)"

    while true; do

        if [[ -d "$current_dir/Results/Haplogroups" ]]; then
            printf '%s\n' "$current_dir"
            return 0
        fi

        if [[ "$current_dir" == "/" ]]; then
            break
        fi

        current_dir="$(dirname "$current_dir")"

    done

    return 1
}

# ----------------------------------------------------------------------------------------------
# 3. COMPROBACIONES INICIALES Y DETECCION DEL PIPELINE
# ----------------------------------------------------------------------------------------------
command -v python3 >/dev/null 2>&1 || error "Python 3 no está instalado."

python3 -c "import openpyxl" 2>/dev/null || error \
    "No se encuentra openpyxl. Instálalo mediante: pip install openpyxl"

# Buscar el directorio raíz del pipeline desde distintas ubicaciones
# Buscar el directorio raíz del pipeline desde la ubicación del script

PIPELINE_DIR=""

if PIPELINE_DIR="$(find_pipeline_root "$SCRIPT_DIR")"; then
    :
else
    error "No se ha podido localizar el directorio del pipeline.

Se necesita encontrar la estructura:
Results/Haplogroups/"
fi
[[ -n "$PIPELINE_DIR" ]] || error \
    "No se ha podido localizar el directorio del pipeline.

Se necesita encontrar la estructura:
Results/Haplogroups/

Comprueba que el TSV y el script se encuentran dentro del proyecto
o en alguno de sus subdirectorios."

# ----------------------------------------------------------------------------------------------
# 4. DIRECTORIOS DE ENTRADA Y SALIDA
# ----------------------------------------------------------------------------------------------
HAPLOGROUP_DIR="$PIPELINE_DIR/Results/Haplogroups"
TSV_DIR="$PIPELINE_DIR/Results/TSV"

[[ -d "$TSV_DIR" ]] || error \
    "No existe el directorio de entrada TSV: $TSV_DIR"

shopt -s nullglob
TSV_FILES=("$TSV_DIR"/*.tsv)

(( ${#TSV_FILES[@]} > 0 )) || error \
    "No se han encontrado archivos TSV en: $TSV_DIR"

RESULTS_DIR="$PIPELINE_DIR/Results/"
mkdir -p "$RESULTS_DIR"/Rstudio_data

OUTPUT_DIR="$PIPELINE_DIR/Results/Rstudio_data"

DATA_DIR="$OUTPUT_DIR/Data"
METADATA_DIR="$OUTPUT_DIR/Metadata"

# Crear estructura de salida

mkdir -p "$DATA_DIR"
mkdir -p "$METADATA_DIR"

echo ""
echo "----------------------------------------------------------------------------------------------"
echo " CONVERSION DE TSV A EXCEL"
echo "----------------------------------------------------------------------------------------------"
echo ""
echo "[INFO] Directorio TSV:  $TSV_DIR"
echo "[INFO] TSV encontrados: ${#TSV_FILES[@]}"
echo "[INFO] Pipeline:        $PIPELINE_DIR"
echo "[INFO] Haplogrupos:     $HAPLOGROUP_DIR"
echo "[INFO] Salida DATA:     $DATA_DIR"
echo "[INFO] Salida METADATA: $METADATA_DIR"
echo ""

# ----------------------------------------------------------------------------------------------
# 5. PROCESAMIENTO MEDIANTE PYTHON
# ----------------------------------------------------------------------------------------------
for TSV_INPUT in "${TSV_FILES[@]}"; do
    python3 - "$TSV_INPUT" "$HAPLOGROUP_DIR" "$DATA_DIR" "$METADATA_DIR" <<'PYTHON'

import sys
import os
import csv
import re

from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter


# ----------------------------------------------------------------------------------------------
# 1. ARGUMENTOS
# ----------------------------------------------------------------------------------------------

input_tsv = sys.argv[1]
haplogroup_dir = sys.argv[2]
data_dir = sys.argv[3]
metadata_dir = sys.argv[4]


def log(message):
    print(f"[INFO] {message}")


def warning(message):
    print(f"[AVISO] {message}")


def fail(message):
    print(f"\n[ERROR] {message}", file=sys.stderr)
    sys.exit(1)


# ----------------------------------------------------------------------------------------------
# 2. IDENTIFICACION DE LA MUESTRA Y LECTURA DEL TSV
# ----------------------------------------------------------------------------------------------

log("Leyendo archivo TSV...")

try:

    with open(input_tsv, "r", encoding="utf-8-sig") as file:
        lines = file.readlines()

except Exception as exc:

    fail(f"No se puede leer el TSV: {exc}")


# ----------------------------------------------------------------------------------------------
# 2.1. IDENTIFICACION DE LA MUESTRA
# ----------------------------------------------------------------------------------------------

sample = None

for line in lines:

    match = re.search(
        r"Muestra\s*:\s*(barcode[\w-]+)",
        line,
        re.IGNORECASE
    )

    if match:
        sample = match.group(1)
        break


# Si no aparece en la leyenda, utilizar el nombre del archivo

if not sample:

    match = re.search(
        r"(barcode[\w-]+)",
        os.path.basename(input_tsv),
        re.IGNORECASE
    )

    if match:
        sample = match.group(1)


if not sample:
    fail("No se ha podido identificar la muestra en el TSV.")


log(f"Muestra identificada: {sample}")


# ----------------------------------------------------------------------------------------------
# 2.2. DETECCION DE LA CABECERA REAL
# ----------------------------------------------------------------------------------------------

header_index = None

for i, line in enumerate(lines):

    stripped = line.strip().lstrip("\ufeff")

    if stripped.startswith("#"):
        continue

    if not stripped:
        continue

    fields = [
        field.strip()
        for field in stripped.split("\t")
    ]

    normalized_fields = [
        field.upper()
        for field in fields
    ]

    if all(
        column in normalized_fields
        for column in ("CHROM", "POS", "REF", "ALT")
    ):

        header_index = i
        break


if header_index is None:
    fail("No se ha encontrado la cabecera de columnas del TSV.")


# ----------------------------------------------------------------------------------------------
# 2.3. LECTURA DE LAS FILAS
# ----------------------------------------------------------------------------------------------

data_lines = [
    line for line in lines[header_index:]
    if line.strip() and not line.lstrip().startswith("#")
]

reader = csv.DictReader(
    data_lines,
    delimiter="\t"
)

if not reader.fieldnames:
    fail("No se han podido interpretar las columnas del TSV.")


# Normalizar nombres de columnas

reader.fieldnames = [
    name.strip()
    for name in reader.fieldnames
]

column_map = {
    name.upper(): name
    for name in reader.fieldnames
}


def get_value(row, column):

    original = column_map.get(column.upper())

    if original is None:
        return "."

    value = row.get(original)

    if value is None or str(value).strip() == "":
        return "."

    return str(value).strip()


# ----------------------------------------------------------------------------------------------
# 2.4. COMPROBACION DE COLUMNAS OBLIGATORIAS
# ----------------------------------------------------------------------------------------------

required_columns = [

    "CHROM", "POS", "REF", "ALT",
    "VAR_TYPE", "AF_ALT", "COVERAGE", "AD",
    "N_SUPPORT", "CROSS_CALLER", "AF_SOURCE",

    "AF_MINIMAP2", "DP_MINIMAP2", "AD_MINIMAP2",

    "AF_NGMLR", "DP_NGMLR", "AD_NGMLR",

    "GENE", "EFFECT", "IMPACT", "HGVS_C", "HGVS_P",

    "CLINVAR_ID", "CLNSIG", "CLNDN",

    "AF_HOM", "AF_HET", "AC_HOM", "AC_HET"

]


missing_columns = [
    col for col in required_columns
    if col not in column_map
]

if missing_columns:

    fail(
        "Faltan las siguientes columnas obligatorias:\n"
        + ", ".join(missing_columns)
    )


rows = list(reader)

log(f"Variantes encontradas: {len(rows)}")


# ----------------------------------------------------------------------------------------------
# 3. FUNCIONES DE TRANSFORMACION
# ----------------------------------------------------------------------------------------------

def split_ad(value):

    """
    Separa AD en dos valores: referencia y alternativo.

    Ejemplo:
        4,188 -> 4 / 188
    """

    if value in (None, "", "."):
        return ".", "."

    parts = str(value).strip().split(",")

    if len(parts) != 2:

        warning(f"Valor AD inesperado: {value}")

        return ".", "."

    return parts[0].strip(), parts[1].strip()


def excel_value(value):

    """
    Convierte valores numéricos a números de Excel.
    Conserva los puntos y los valores no numéricos.
    """

    if value is None or value == "":
        return "."

    if value == ".":
        return "."

    try:

        number = float(value)

        if number.is_integer():
            return int(number)

        return number

    except (ValueError, TypeError):

        return value


def split_row_ad(row, column):

    return split_ad(get_value(row, column))


# ----------------------------------------------------------------------------------------------
# 4. CONSTRUCCION DEL EXCEL DATA
# ----------------------------------------------------------------------------------------------

log("Construyendo archivo DATA...")

data_headers = [

    "SAMPLE",
    "CHROM",
    "POS",
    "REF",
    "ALT",
    "VAR_TYPE",
    "AF_ALT",
    "COVERAGE",
    "AD_REF",
    "AD_ALT",
    "N_SUPPORT",
    "CROSS_CALLER",
    "AF_SOURCE",
    "AF_MINIMAP2",
    "DP_MINIMAP2",
    "AD_REF_MINIMAP2",
    "AD_ALT_MINIMAP2",
    "AF_NGMLR",
    "DP_NGMLR",
    "AD_REF_NGMLR",
    "AD_ALT_NGMLR"

]


data_rows = []

for row in rows:

    ad_ref, ad_alt = split_row_ad(row, "AD")

    ad_ref_mm, ad_alt_mm = split_row_ad(
        row, "AD_MINIMAP2"
    )

    ad_ref_ng, ad_alt_ng = split_row_ad(
        row, "AD_NGMLR"
    )


    values = [

        sample,
        get_value(row, "CHROM"),
        get_value(row, "POS"),
        get_value(row, "REF"),
        get_value(row, "ALT"),
        get_value(row, "VAR_TYPE"),
        get_value(row, "AF_ALT"),
        get_value(row, "COVERAGE"),

        ad_ref,
        ad_alt,

        get_value(row, "N_SUPPORT"),
        get_value(row, "CROSS_CALLER"),
        get_value(row, "AF_SOURCE"),

        get_value(row, "AF_MINIMAP2"),
        get_value(row, "DP_MINIMAP2"),

        ad_ref_mm,
        ad_alt_mm,

        get_value(row, "AF_NGMLR"),
        get_value(row, "DP_NGMLR"),

        ad_ref_ng,
        ad_alt_ng

    ]

    data_rows.append([
        excel_value(value) for value in values
    ])


# ----------------------------------------------------------------------------------------------
# 5. EXTRACCION DEL HAPLOGRUPO
# ----------------------------------------------------------------------------------------------

log("Buscando información del haplogrupo...")

haplogroup_file = os.path.join(
    haplogroup_dir,
    f"{sample}_haplogroup.txt"
)

if not os.path.isfile(haplogroup_file):

    fail(
        f"No se encuentra el archivo HaploGrep3:\n"
        f"{haplogroup_file}"
    )


haplogroup = None
quality = None

try:

    with open(
        haplogroup_file,
        "r",
        encoding="utf-8-sig",
        newline=""
    ) as file:

        reader_haplo = csv.DictReader(
            file,
            delimiter="\t",
            quotechar='"'
        )

        if not reader_haplo.fieldnames:
            fail("El archivo HaploGrep3 no contiene cabecera.")

        haplo_columns = {
            name.strip().upper(): name
            for name in reader_haplo.fieldnames
        }

        required_haplo_columns = [
            "SAMPLEID",
            "HAPLOGROUP",
            "QUALITY"
        ]

        missing_haplo_columns = [
            col for col in required_haplo_columns
            if col not in haplo_columns
        ]

        if missing_haplo_columns:

            fail(
                "Faltan columnas obligatorias en HaploGrep3: "
                + ", ".join(missing_haplo_columns)
            )


        for haplo_row in reader_haplo:

            sample_id = haplo_row.get(
                haplo_columns["SAMPLEID"], ""
            ).strip()

            if sample_id.casefold() == sample.casefold():

                haplogroup = haplo_row[
                    haplo_columns["HAPLOGROUP"]
                ].strip()

                quality = haplo_row[
                    haplo_columns["QUALITY"]
                ].strip()

                break


except Exception as exc:

    fail(f"Error leyendo el archivo HaploGrep3: {exc}")


if not haplogroup or not quality:

    fail(
        f"No se ha encontrado una clasificación HaploGrep3 "
        f"válida para {sample}."
    )


log(f"Haplogrupo: {haplogroup}")
log(f"Calidad HaploGrep3: {quality}")


# ----------------------------------------------------------------------------------------------
# 6. CONSTRUCCION DEL EXCEL METADATA
# ----------------------------------------------------------------------------------------------

log("Construyendo archivo METADATA...")


metadata_headers = [

    "SAMPLE",
    "CHROM",
    "POS",
    "REF",
    "ALT",
    "GENE",
    "AFFECT",
    "IMPACT",
    "HGVS_C",
    "HGVS_P",
    "CLINVAR_ID",
    "CLNSIG",
    "CLNDN",
    "AF_HOM",
    "AF_HET",
    "AC_HOM",
    "AC_HET"

]


metadata_rows = []

for row in rows:

    values = [

        sample,
        get_value(row, "CHROM"),
        get_value(row, "POS"),
        get_value(row, "REF"),
        get_value(row, "ALT"),
        get_value(row, "GENE"),

        # EFFECT se transforma en AFFECT
        get_value(row, "EFFECT"),

        get_value(row, "IMPACT"),
        get_value(row, "HGVS_C"),
        get_value(row, "HGVS_P"),
        get_value(row, "CLINVAR_ID"),
        get_value(row, "CLNSIG"),
        get_value(row, "CLNDN"),

        get_value(row, "AF_HOM"),
        get_value(row, "AF_HET"),
        get_value(row, "AC_HOM"),
        get_value(row, "AC_HET")

    ]

    metadata_rows.append([
        excel_value(value) for value in values
    ])


# ----------------------------------------------------------------------------------------------
# 7. FORMATO DE LAS HOJAS EXCEL
# ----------------------------------------------------------------------------------------------

def format_sheet(ws):

    header_fill = PatternFill(
        fill_type="solid",
        fgColor="1F4E78"
    )

    header_font = Font(
        name="Arial",
        size=10,
        bold=True,
        color="FFFFFF"
    )

    body_font = Font(
        name="Arial",
        size=10
    )

    thin_gray = Side(
        style="thin",
        color="D9E1F2"
    )

    for cell in ws[1]:

        cell.fill = header_fill
        cell.font = header_font

        cell.alignment = Alignment(
            horizontal="center",
            vertical="center"
        )

        cell.border = Border(
            bottom=thin_gray
        )

    ws.row_dimensions[1].height = 25

    for row in ws.iter_rows(min_row=2):

        for cell in row:

            cell.font = body_font

            cell.alignment = Alignment(
                vertical="center"
            )

    ws.freeze_panes = "A2"

    if ws.max_column > 0:
        ws.auto_filter.ref = ws.dimensions

    for column in ws.columns:

        max_length = 0

        column_letter = get_column_letter(
            column[0].column
        )

        for cell in column:

            if cell.value is not None:

                max_length = max(
                    max_length,
                    len(str(cell.value))
                )

        ws.column_dimensions[column_letter].width = min(
            max(max_length + 3, 12),
            45
        )


# ----------------------------------------------------------------------------------------------
# 8. EXPORTACION DEL EXCEL DATA
# ----------------------------------------------------------------------------------------------

data_output = os.path.join(
    data_dir,
    f"{sample}_data.xlsx"
)

wb_data = Workbook()

ws_data = wb_data.active
ws_data.title = "data"

ws_data.append(data_headers)

for row in data_rows:
    ws_data.append(row)

format_sheet(ws_data)

wb_data.save(data_output)

log(f"Archivo DATA generado: {data_output}")


# ----------------------------------------------------------------------------------------------
# 9. EXPORTACION DEL EXCEL METADATA
# ----------------------------------------------------------------------------------------------

metadata_output = os.path.join(
    metadata_dir,
    f"{sample}_metadata.xlsx"
)

wb_metadata = Workbook()

ws_metadata = wb_metadata.active
ws_metadata.title = "metadata"

ws_metadata.append(metadata_headers)

for row in metadata_rows:
    ws_metadata.append(row)

format_sheet(ws_metadata)


# ----------------------------------------------------------------------------------------------
# 9.1. HOJA HAPLOGROUP
# ----------------------------------------------------------------------------------------------

ws_haplo = wb_metadata.create_sheet(
    title="haplogroup"
)

haplogroup_headers = [

    "SAMPLE",
    "HAPLOGROUP",
    "Q_HAPLOGROUP"

]

ws_haplo.append(haplogroup_headers)

ws_haplo.append([

    sample,
    haplogroup,
    excel_value(quality)

])

format_sheet(ws_haplo)


wb_metadata.save(metadata_output)

log(f"Archivo METADATA generado: {metadata_output}")


# ----------------------------------------------------------------------------------------------
# 10. RESUMEN FINAL
# ----------------------------------------------------------------------------------------------

print("")
print("=" * 65)
print(" CONVERSION COMPLETADA")
print("=" * 65)

print(f"Muestra:                  {sample}")
print(f"Variantes procesadas:     {len(rows)}")
print(f"Haplogrupo:               {haplogroup}")
print(f"Calidad HaploGrep3:       {quality}")

print("")
print("Archivos generados:")

print(f"  DATA:      {data_output}")
print(f"  METADATA:  {metadata_output}")

print("")
print("Hojas Excel:")

print("  DATA:")
print("    - data")

print("  METADATA:")
print("    - metadata")
print("    - haplogroup")

print("=" * 65)
print("")

PYTHON
done 

echo "[INFO] Proceso finalizado."