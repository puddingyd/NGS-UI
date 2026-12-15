# NGS-UI runtime image (draft for B200). Runtime only: the code, data and
# reference stay on the datalake / host and are bind-mounted at the same
# paths as on DGM and DGX, so every host runs the same repo checkout.
#
#   docker build -t ngs-ui-runtime:1 -f deploy/docker/Dockerfile .
#
# See docs/ops/RUNTIME_INVENTORY.md for what each package is for and for the
# docker run options (user, mounts, apptainer, GPU).

FROM ubuntu:24.04

# Same versions as DGM (scripts/runtime_inventory.sh, 2026-12-15).
ARG APPTAINER_VERSION=1.5.5
ARG NEXTFLOW_VERSION=25.04.3
ENV DEBIAN_FRONTEND=noninteractive \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    TZ=Asia/Taipei

# System tools the platform calls directly (shutil.which / subprocess):
# tmux (secondary launch), ssh (DGM->DGX only), rsync (reference sync),
# gzip/pigz/gawk, bcftools/samtools/tabix/bgzip, java (Exomiser, LIRICAL,
# Nextflow), redis-server (RQ queue for Exomiser/LIRICAL).
RUN apt-get update \
 && apt-get install -y --no-install-recommends \
        ca-certificates curl tzdata tini procps util-linux \
        python3 python3-venv \
        tmux openssh-client rsync git gzip pigz gawk sqlite3 \
        bcftools samtools tabix \
        openjdk-21-jre-headless \
        redis-server \
        squashfuse fuse2fs uidmap \
 && curl -fsSL -o /tmp/apptainer.deb \
        "https://github.com/apptainer/apptainer/releases/download/v${APPTAINER_VERSION}/apptainer_${APPTAINER_VERSION}_amd64.deb" \
 && apt-get install -y --no-install-recommends /tmp/apptainer.deb \
 && rm -f /tmp/apptainer.deb \
 && rm -rf /var/lib/apt/lists/*

# Nextflow (self-contained dist; tertiary pipeline and PRS pgsc_calc).
RUN mkdir -p /opt/nextflow \
 && curl -fsSL -o /opt/nextflow/nextflow \
        "https://github.com/nextflow-io/nextflow/releases/download/v${NEXTFLOW_VERSION}/nextflow-${NEXTFLOW_VERSION}-dist" \
 && chmod 755 /opt/nextflow/nextflow

# Platform Python packages, pinned to the DGM venv (requirements.lock).
COPY deploy/docker/requirements.lock /opt/ngs_ui/requirements.lock
RUN python3 -m venv /opt/ngs_ui/venv \
 && /opt/ngs_ui/venv/bin/pip install --no-cache-dir --upgrade pip \
 && /opt/ngs_ui/venv/bin/pip install --no-cache-dir -r /opt/ngs_ui/requirements.lock

COPY deploy/docker/entrypoint.sh /opt/ngs_ui/entrypoint.sh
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

ENV PATH=/opt/ngs_ui/venv/bin:/opt/nextflow:$PATH \
    JAVA_BIN=/usr/bin/java \
    NGS_UI_VENV_PYTHON=/opt/ngs_ui/venv/bin/python \
    NGS_UI_HOME=/datalake_Intermediate/pipeline/NGS_UI \
    NGS_UI_HOST=b200 \
    NGS_UI_PORT=8765

EXPOSE 8765
ENTRYPOINT ["/usr/bin/tini", "--", "/opt/ngs_ui/entrypoint.sh"]
