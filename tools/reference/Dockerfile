# Environment for the digitising scripts in this directory (see README.md).
# Build: docker build -t co2-reference-tools tools/reference
FROM python:3.13-slim@sha256:168d3a5d10f2152f8e8d77b6843ac82c22a846cfefeef7afdf9aa630404e82a7

RUN apt-get update \
    && apt-get install -y --no-install-recommends poppler-utils \
    && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir numpy==2.5.3 scipy==1.18.1 Pillow==12.3.0

WORKDIR /work
