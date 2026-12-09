# CLIPs4U container
#   docker build -t clips4u .
#   docker run --rm -v $PWD:/data -w /data clips4u \
#       snakemake --snakefile /opt/CLIPs4U/workflow/Snakefile --cores 8 --configfile config.yaml
#
# The image contains the code of the checkout it was built from (previously the
# Dockerfile cloned GitHub main at build time, so the image did not match the
# local code) and uses Miniforge (Mambaforge is deprecated).
FROM condaforge/miniforge3:24.11.3-2

LABEL org.opencontainers.image.title="CLIPs4U" \
      org.opencontainers.image.description="Snakemake workflow for PAR-CLIP data analysis" \
      org.opencontainers.image.source="https://github.com/mukherjeelab/CLIPs4U" \
      org.opencontainers.image.licenses="MIT"

COPY env.yml /tmp/env.yml
RUN mamba env create -n clips4u -f /tmp/env.yml && mamba clean -afy

COPY . /opt/CLIPs4U
ENV PATH=/opt/conda/envs/clips4u/bin:$PATH
WORKDIR /data
CMD ["snakemake", "--help"]
