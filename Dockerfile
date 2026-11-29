FROM mambaorg/micromamba:2.3.0

LABEL org.opencontainers.image.title="PlasmaSentinel"
LABEL org.opencontainers.image.version="1.0.1"
LABEL org.opencontainers.image.authors="Kizito Ibeojo Sylvester-Ali"
LABEL org.opencontainers.image.description="Reproducible long-read metagenomic pathogen detection benchmark"

COPY --chown=$MAMBA_USER:$MAMBA_USER \
    environment.yml /tmp/environment.yml

RUN micromamba config set remote_connect_timeout_secs 60 \
    && micromamba config set remote_read_timeout_secs 300 \
    && micromamba config set remote_max_retries 5 \
    && micromamba config set download_threads 2 \
    && micromamba install \
        --yes \
        --name base \
        --file /tmp/environment.yml \
        --strict-channel-priority \
    && micromamba clean --all --yes

ENV PATH="/opt/conda/bin:${PATH}"
ENV PYTHONUNBUFFERED=1
ENV MPLBACKEND=Agg


# System utilities required for Nextflow task monitoring
USER root

RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

USER $MAMBA_USER

WORKDIR /workspace
