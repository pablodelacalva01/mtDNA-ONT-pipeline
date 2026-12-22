
# ------------------------------------------------------------
# Dockerfile: 02.ALIGNMENT
# Creado por: Pablo de la Calva Castiñeira
# Proyecto: pipeline_ONT_v1
# Entorno: ont_align
# ------------------------------------------------------------

FROM condaforge/miniforge3:latest

LABEL module="ALIGNMENT"
LABEL project="pipeline_ONT_v1"
LABEL version="0.1.0"
LABEL description="Nanopore read alignment and BAM processing"

# Directorio de instalación
WORKDIR /opt/ont_align

# Copiar YAML desde Code/
COPY Code/ont_align.yml /tmp/ont_align.yml

# Crear entorno Conda
RUN conda env create -f /tmp/ont_align.yml && \
    conda clean -afy

# Incorporar entorno Conda al PATH
ENV PATH="/opt/conda/envs/ont_align/bin:${PATH}"

# Configurar Java
ENV JAVA_HOME="/opt/conda/envs/ont_align"
ENV PATH="${JAVA_HOME}/bin:${PATH}"

# Directorio de trabajo
WORKDIR /data

CMD ["bash"]
