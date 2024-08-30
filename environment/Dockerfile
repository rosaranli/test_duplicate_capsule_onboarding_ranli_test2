# hash:sha256:e2f054cb0272c70498b17c3d71fe867a5e470a1a52c78b6edd707ff93151aaac
ARG REGISTRY_HOST
FROM $REGISTRY_HOST/codeocean/py-r:python3.10.12-R4.2.3-IRkernel-ubuntu22.04

ARG DEBIAN_FRONTEND=noninteractive
ARG AWS_ACCESS_KEY_ID
ARG AWS_DEFAULT_REGION
ARG AWS_SECRET_ACCESS_KEY

ARG GIT_ASKPASS
ARG GIT_ACCESS_TOKEN
COPY git-askpass /

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        openssl=3.0.2-0ubuntu1.17 \
    && rm -rf /var/lib/apt/lists/*

RUN mamba install -y --channel=conda-forge --channel=bioconda \
        'adjusttext 0.7.3.1' \
        boto3==1.34.34 \
        fastparquet==2024.5.0 \
        matplotlib==3.7.2 \
        numpy==1.25.1 \
        openpyxl==3.1.5 \
        pandas==2.0.3 \
        pyarrow==17.0.0 \
        r-aws.s3==0.3.22 \
        s3fs==2023.12.2 \
        scikit-learn==1.3.0 \
        scipy==1.11.1 \
        seaborn==0.12.2 \
        statsmodels==0.14.0 \
        umap-learn==0.5.6 \
    && mamba clean -ya

RUN pip3 install -U --no-cache-dir \
    inmoose==0.7.1

ARG RCACHE_OPTIONS
RUN echo $RCACHE_OPTIONS >> $(Rscript -e 'cat(R.home())')/etc/Rprofile.site
RUN Rscript -e 'remotes::install_version("Hmisc", "5.1-3")' \
    && Rscript -e 'remotes::install_version("arrow", "14.0.0.2")' \
    && Rscript -e 'remotes::install_version("cowplot", "1.1.3")' \
    && Rscript -e 'remotes::install_version("ggplot2", "3.5.1")' \
    && Rscript -e 'remotes::install_version("ggrepel", "0.9.5")' \
    && Rscript -e 'remotes::install_version("pwr", "1.3-0")' \
    && Rscript -e 'remotes::install_version("statmod", "1.5.0")' \
    && Rscript -e 'remotes::install_version("tidyverse", "2.0.0")'

RUN Rscript -e 'options(warn=2); install.packages("BiocManager")'
RUN Rscript -e 'options(warn=2); BiocManager::install(c( \
        "DESeq2", \
        "WGCNA", \
        "edgeR", \
        "fgsea", \
        "genefilter", \
        "limma", \
        "sva" \
    ))' # Original versions: 1.42.1 1.72-5 4.0.16 1.28.0 1.84.0 3.58.1 3.50.0
