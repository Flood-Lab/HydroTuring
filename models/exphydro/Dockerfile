# Network is used at build time only.
FROM python:3.11-slim@sha256:9534e5a8e315485d4061ed659af0fd78a284c015f9b73661b41d6bab25604534 AS source
RUN apt-get update && apt-get install -y --no-install-recommends git ca-certificates
RUN git clone -q https://github.com/sopanpatil/exp-hydro.git /src \
 && git -C /src checkout -q b4d29bf557f6e2a1866da7b7b324806803486ef3

FROM python:3.11-slim@sha256:9534e5a8e315485d4061ed659af0fd78a284c015f9b73661b41d6bab25604534
RUN pip install --no-cache-dir numpy==1.26.4 scipy==1.11.4
COPY --from=source /src/exphydro /opt/exphydro/exphydro
COPY --from=source /src/hydroutils /opt/exphydro/hydroutils
COPY --from=source /src/LICENSE /opt/exphydro/LICENSE
ENV PYTHONPATH=/opt/exphydro PYTHONDONTWRITEBYTECODE=1
WORKDIR /model
COPY ht_adapter.py /model/ht_adapter.py
ENTRYPOINT []
