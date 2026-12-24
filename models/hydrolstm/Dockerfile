# Local evaluation only. Keep the checkpoint and derived image private.
# The fetch stage verifies the source files. Only the offline exporter opens pickle.
FROM python:3.11-slim@sha256:9534e5a8e315485d4061ed659af0fd78a284c015f9b73661b41d6bab25604534 AS exporter
ENV PIP_DISABLE_PIP_VERSION_CHECK=1 PIP_NO_CACHE_DIR=1
RUN pip install --no-deps --only-binary=:all: torch==2.5.1+cpu --index-url https://download.pytorch.org/whl/cpu \
 && pip install --no-deps --only-binary=:all: numpy==2.2.6 pandas==2.3.3 \
    filelock==3.16.1 typing-extensions==4.12.2 networkx==3.4.2 jinja2==3.1.6 \
    fsspec==2024.10.0 sympy==1.13.1 mpmath==1.3.0 MarkupSafe==3.0.2 \
    python-dateutil==2.9.0.post0 pytz==2025.2 tzdata==2025.2 six==1.17.0 \
 && pip check
WORKDIR /build
COPY build_assets.py /build/build_assets.py
RUN python -c "from build_assets import Path, retrieve; retrieve(Path('/build/source'), fetch=True)"
RUN --network=none python /build/build_assets.py --source-dir /build/source --out-dir /build/assets

FROM python:3.11-slim@sha256:9534e5a8e315485d4061ed659af0fd78a284c015f9b73661b41d6bab25604534
ENV PYTHONUNBUFFERED=1 PIP_DISABLE_PIP_VERSION_CHECK=1 PIP_NO_CACHE_DIR=1
RUN pip install --no-deps --only-binary=:all: numpy==2.2.6 && pip check
LABEL org.opencontainers.image.version="0.1.0-5b753b6.m6.1" \
      org.opencontainers.image.description="HydroLSTM member 6. de la Fuente et al. (2024), doi:10.5194/hess-28-945-2024. Source MIT. Weight redistribution unconfirmed."
WORKDIR /model
COPY ht_adapter.py /model/ht_adapter.py
COPY --from=exporter /build/assets/member6_runtime.npz /model/local_assets/member6_runtime.npz
COPY --from=exporter /build/assets/manifest.json /model/local_assets/manifest.json
COPY --from=exporter /build/assets/LICENSE /model/LICENSE
ENTRYPOINT []
