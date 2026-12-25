FROM mambaorg/micromamba:1.5.10
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -a -y
COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/larry-qc-nf
ARG MAMBA_DOCKERFILE_ACTIVATE=1
RUN pip install --no-deps --no-cache-dir /opt/larry-qc-nf
USER root
# procps gives "ps", which Nextflow uses to record task resources
RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER
ENV PATH=/opt/conda/bin:$PATH MPLCONFIGDIR=/tmp/matplotlib
