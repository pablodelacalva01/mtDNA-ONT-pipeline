# ------------------------------------------------------------
# Dockerfile: 04.ANNOT
# Creado por: Pablo de la Calva Castiñeira
# Proyecto: pipeline_ONT_v1
# Entorno: ont_annot
# ------------------------------------------------------------

FROM condaforge/miniforge3:latest

LABEL module="ANNOTATION"
LABEL project="pipeline_ONT_v1"
LABEL version="0.1.0"
LABEL description="Mitochondrial variant annotation with SnpEff and HaploGrep3"

WORKDIR /opt/ont_annot

# Copiar entorno Conda original
COPY Code/ont_annot.yml /tmp/ont_annot.yml

# Crear entorno de anotación
RUN conda env create -f /tmp/ont_annot.yml && \
    conda clean -afy

# Utilidades adicionales requeridas por annot_setup.sh
RUN conda install -n base -c conda-forge wget unzip -y && \
    conda clean -afy

# Variables de entorno
ENV CONDA_PREFIX=/opt/conda/envs/ont_annot
ENV JAVA_HOME=/opt/conda/envs/ont_annot
ENV PATH="/opt/conda/envs/ont_annot/bin:${PATH}"

ENV PYTHONUNBUFFERED=1

# Download SnpEff GRCh38.99 database
RUN SNPEFF_DIR="${CONDA_PREFIX}/share/snpeff-5.2-3" && \
    mkdir -p "${SNPEFF_DIR}/data" && \
    java -jar "${SNPEFF_DIR}/snpEff.jar" \
        download \
        -v \
        -c "${SNPEFF_DIR}/snpEff.config" \
        -dataDir "${SNPEFF_DIR}/data" \
        GRCh38.99

WORKDIR /data

CMD ["bash"]
