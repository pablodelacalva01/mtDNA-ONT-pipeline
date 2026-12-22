# ------------------------------------------------------------
# Dockerfile: 03.VC
# Creado por: Pablo de la Calva Castiñeira
# Proyecto: pipeline_ONT_v1
# Entorno: ont_vc
# ------------------------------------------------------------
FROM condaforge/miniforge3:latest

LABEL module="VC"
LABEL project="pipeline_ONT_v1"
LABEL version="0.1.0"
LABEL description="Nanopore mitochondrial variant calling with Clair3 and Mutserve2"

# Directorio de trabajo
WORKDIR /opt/ont_vc

# Copiar el entorno Conda original
COPY Code/ont_vc.yml /tmp/ont_vc.yml

# Crear entorno Conda
RUN conda env create -f /tmp/ont_vc.yml && \
    conda clean -afy

# Instalar uv en el entorno base para gestionar paquetes
# dentro del entorno ont_vc
RUN conda install -n base -c conda-forge uv -y && \
    conda clean -afy

# Diagnóstico de posibles conflictos con PyTorch
RUN echo "===== PAQUETES TORCH EN CONDA =====" && \
    conda list -n ont_vc | grep -Ei 'torch|pytorch|clair3' || true && \
    echo "===== ESTRUCTURA DE TORCH =====" && \
    ls -ld /opt/conda/envs/ont_vc/lib/python3.11/site-packages/torch* 2>/dev/null || true && \
    ls -ld /opt/conda/envs/ont_vc/lib/python3.11/site-packages/torch/include/torch 2>/dev/null || true

# Instalar PyTorch para CPU y dependencias adicionales de Clair3
	# Limpiar posibles restos de instalaciones previas de PyTorch
RUN rm -rf \
    /opt/conda/envs/ont_vc/lib/python3.11/site-packages/torch \
    /opt/conda/envs/ont_vc/lib/python3.11/site-packages/torch-*.dist-info \
    /opt/conda/envs/ont_vc/lib/python3.11/site-packages/torchvision \
    /opt/conda/envs/ont_vc/lib/python3.11/site-packages/torchvision-*.dist-info

# Instalar PyTorch para CPU
RUN uv pip install \
    --python /opt/conda/envs/ont_vc/bin/python \
    torch torchvision \
    --index-url https://download.pytorch.org/whl/cpu

RUN uv pip install \
    --python /opt/conda/envs/ont_vc/bin/python \
    numpy h5py hdf5plugin numexpr tqdm cffi torchmetrics

# Variables de entorno necesarias para vc_script.sh
ENV CONDA_PREFIX=/opt/conda/envs/ont_vc
ENV JAVA_HOME=/opt/conda/envs/ont_vc
ENV PATH="/opt/conda/envs/ont_vc/bin:${PATH}"

ENV PYTHONUNBUFFERED=1

# Directorio de trabajo por defecto
WORKDIR /data

CMD ["bash"]
