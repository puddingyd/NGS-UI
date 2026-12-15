# NGS-UI runtime image (draft for B200). Runtime only: the code, data and
# reference stay on the datalake / host and are bind-mounted at the same
# paths as on DGM and DGX, so every host runs the same repo checkout.
#
# Build from this folder (Dockerfile, requirements.lock, entrypoint.sh):
#   docker build -t ngs-ui-runtime:1 .
#
# Nextflow for the secondary/tertiary pipelines is added by the pipeline
# maintainer; this file covers the platform only.

FROM ubuntu:24.04

# Same apptainer version as DGM (2026-12-15).
ARG APPTAINER_VERSION=1.5.5
ENV DEBIAN_FRONTEND=noninteractive \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    TZ=Asia/Taipei

# System tools the platform calls directly: tmux (secondary launch),
# gzip/pigz/gawk, bcftools/samtools/tabix/bgzip, java (Exomiser, LIRICAL),
# redis-server (job queue for Exomiser/LIRICAL), git (code version).
RUN apt-get update \
 && apt-get install -y --no-install-recommends \
        ca-certificates curl tzdata tini procps util-linux \
        python3 python3-venv \
        tmux git gzip pigz gawk \
        bcftools samtools tabix \
        openjdk-21-jre-headless \
        redis-server \
        squashfuse fuse2fs uidmap \
 && curl -fsSL -o /tmp/apptainer.deb \
        "https://github.com/apptainer/apptainer/releases/download/v${APPTAINER_VERSION}/apptainer_${APPTAINER_VERSION}_amd64.deb" \
 && apt-get install -y --no-install-recommends /tmp/apptainer.deb \
 && rm -f /tmp/apptainer.deb \
 && rm -rf /var/lib/apt/lists/*

# Platform Python packages, same versions as the DGM venv.
COPY requirements.lock /opt/ngs_ui/requirements.lock
RUN python3 -m venv /opt/ngs_ui/venv \
 && /opt/ngs_ui/venv/bin/pip install --no-cache-dir --upgrade pip \
 && /opt/ngs_ui/venv/bin/pip install --no-cache-dir -r /opt/ngs_ui/requirements.lock

COPY entrypoint.sh /opt/ngs_ui/entrypoint.sh
RUN chmod 755 /opt/ngs_ui/entrypoint.sh

# The run user must exist in /etc/passwd: apptainer refuses an unknown uid.
# Same uid as DGM/DGX (n102968 = 1006); set NGS_GID to the gid of the shared
# group dgm_nckuh (1002 on DGM and DGX) so datalake files stay group-writable.
ARG NGS_USER=n102968
ARG NGS_UID=1006
ARG NGS_GROUP=dgm_nckuh
ARG NGS_GID=1002
RUN (getent group "${NGS_GID}" >/dev/null || groupadd -g "${NGS_GID}" "${NGS_GROUP}") \
 && (getent passwd "${NGS_UID}" >/dev/null || useradd -u "${NGS_UID}" -g "${NGS_GID}" -m -s /bin/bash "${NGS_USER}")
USER ${NGS_UID}:${NGS_GID}

ENV PATH=/opt/ngs_ui/venv/bin:$PATH \
    JAVA_BIN=/usr/bin/java \
    NGS_UI_VENV_PYTHON=/opt/ngs_ui/venv/bin/python \
    NGS_UI_HOME=/datalake_Intermediate/pipeline/NGS_UI \
    NGS_UI_HOST=b200 \
    NGS_UI_PORT=8765

EXPOSE 8765
ENTRYPOINT ["/usr/bin/tini", "--", "/opt/ngs_ui/entrypoint.sh"]
