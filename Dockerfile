# StressAxis analysis environment: the pinned stressaxis-ngs environment (envs/ngs.lock.yml).
# Build:  docker build -t stressaxis .
# Run:    docker run --rm -v "$PWD":/work -w /work stressaxis python workflow/scripts/benchmark.py
FROM mambaorg/micromamba:1.5.10
COPY --chown=$MAMBA_USER:$MAMBA_USER envs/ngs.lock.yml /tmp/env.yml
RUN micromamba install -y -n base -f /tmp/env.yml && micromamba clean --all --yes
ARG MAMBA_DOCKERFILE_ACTIVATE=1
WORKDIR /work
CMD ["pytest", "-q", "tests"]
