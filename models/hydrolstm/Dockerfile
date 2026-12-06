# CANDIDATE FOR REVIEW: validate independently before submitting as a PR.
# Build-time network only. Pinned upstream Git blobs are verified before
# loading a checkpoint pickle in a disposable exporter stage.
# Pretrained weight redistribution and downstream image licensing still
# require maintainer review. No pre-generated NPZ is committed to Git.

# This exact base digest is used by HydroTuring's existing hymod Dockerfile.
FROM python:3.11-slim@sha256:9534e5a8e315485d4061ed659af0fd78a284c015f9b73661b41d6bab25604534 AS exporter
ENV PIP_DISABLE_PIP_VERSION_CHECK=1 PIP_NO_CACHE_DIR=1
RUN pip install --no-cache-dir torch==2.5.1 --index-url https://download.pytorch.org/whl/cpu \
 && pip install --no-cache-dir numpy==2.2.6 pandas==2.3.3
WORKDIR /build
COPY build_assets.py /build/build_assets.py
RUN python /build/build_assets.py --fetch --out-dir /build/assets

FROM python:3.11-slim@sha256:9534e5a8e315485d4061ed659af0fd78a284c015f9b73661b41d6bab25604534
ENV PYTHONUNBUFFERED=1 PIP_DISABLE_PIP_VERSION_CHECK=1 PIP_NO_CACHE_DIR=1
RUN pip install --no-cache-dir numpy==2.2.6
WORKDIR /model
COPY ht_adapter.py /model/ht_adapter.py
COPY --from=exporter /build/assets/member6_runtime.npz /model/local_assets/member6_runtime.npz
COPY --from=exporter /build/assets/manifest.json /model/local_assets/manifest.json
ENTRYPOINT []
