# Environment for the figure scripts in this directory (see README.md).
# Build: docker build -t co2-figure-tools tools/figures
FROM python:3.13-slim@sha256:168d3a5d10f2152f8e8d77b6843ac82c22a846cfefeef7afdf9aa630404e82a7

# git: figure_sources.txt records the script's commit.
RUN apt-get update \
    && apt-get install -y --no-install-recommends git \
    && rm -rf /var/lib/apt/lists/*
# matplotlib and every package it pulls in, pinned (resolved for Python 3.13 on 2026-12-28).
RUN pip install --no-cache-dir numpy==2.5.3 matplotlib==3.11.2 contourpy==1.4.0 cycler==0.12.1 \
    fonttools==4.69.1 kiwisolver==1.5.1 packaging==26.4 Pillow==12.3.0 pyparsing==3.3.3 \
    python-dateutil==4.0.0 tzdata==2026.6

WORKDIR /work
