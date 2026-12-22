
# ------------------------------------------------------------
# Dockerfile: 01.QC
# Creado por: Pablo de la Calva Castiñeira
# Proyecto: pipeline_ONT_v1
# Entorno: ont_qc
# ------------------------------------------------------------

FROM condaforge/miniforge3:latest

LABEL module="QC"
LABEL project="pipeline_ONT_v1"
LABEL version="0.1.0"

WORKDIR /opt/ont_qc

# Copiar YAML desde Code/
COPY Code/ont_qc.yml /tmp/ont_qc.yml

# Crear entorno Conda
RUN conda env create -f /tmp/ont_qc.yml && \
    conda clean -afy

# Incorporar entorno al PATH
ENV PATH="/opt/conda/envs/ont_qc/bin:${PATH}"

# Directorio de trabajo
WORKDIR /data

CMD ["bash"]
