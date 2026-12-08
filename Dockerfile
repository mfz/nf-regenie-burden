FROM ubuntu:22.04


# Install software
RUN apt-get update && \
    apt-get install -y gfortran \
    python3 \
    zlib1g-dev \
    libgomp1 \
    procps \
    libx11-6 \
    wget \
    curl \
    unzip \
    tabix
RUN apt-get clean && rm -rf /var/lib/apt/lists/*


# Install regenie (not as conda package available)
WORKDIR "/opt"
ENV REGENIE_VERSION="v4.1.3"
RUN mkdir regenie && cd regenie && \
    wget https://github.com/rgcgithub/regenie/releases/download/${REGENIE_VERSION}/regenie_${REGENIE_VERSION}.gz_x86_64_Linux_mkl.zip && \
    unzip -q regenie_${REGENIE_VERSION}.gz_x86_64_Linux_mkl.zip && \
    rm regenie_${REGENIE_VERSION}.gz_x86_64_Linux_mkl.zip && \
    mv regenie_${REGENIE_VERSION}.gz_x86_64_Linux_mkl regenie && \
    chmod +x regenie

ENV PATH="/opt/regenie/:${PATH}"

RUN curl "https://awscli.amazonaws.com/awscli-exe-linux-x86_64.zip" -o "awscliv2.zip" && \
    unzip awscliv2.zip && \
    ./aws/install --bin-dir /usr/local/bin --install-dir /usr/local/aws-cli --update

# Install Google Cloud SDK
# is this needed, or does nextflow work without?
RUN apt-get update -y \
 && apt-get install apt-transport-https ca-certificates gnupg2  -y

RUN echo "deb [signed-by=/usr/share/keyrings/cloud.google.gpg] https://packages.cloud.google.com/apt cloud-sdk main" \
  | tee -a /etc/apt/sources.list.d/google-cloud-sdk.list \
 && curl https://packages.cloud.google.com/apt/doc/apt-key.gpg \
  | gpg --dearmor -o /usr/share/keyrings/cloud.google.gpg \
 && apt-get update -y \
 && apt-get install google-cloud-cli -y

 RUN apt-get clean && rm -rf /var/lib/apt/lists/*
