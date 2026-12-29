FROM mambaorg/micromamba:2.10.0

RUN micromamba install --yes --name base --override-channels \
        --strict-channel-priority --channel conda-forge --channel bioconda \
        'python=3.12' 'orthofinder==3.2' && \
    micromamba clean --all --yes

# Activate the environment for the build-time CLI and dependency checks.
ARG MAMBA_DOCKERFILE_ACTIVATE=1
RUN orthofinder --version && \
    command -v diamond && \
    command -v mcl && \
    command -v famsa && \
    command -v fasttree

WORKDIR /work

ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "orthofinder"]
CMD ["--help"]
