# NGS-UI 平台執行環境與 B200 Docker 映像（2026-12-15）

這份文件是給 B200 Docker 映像製作者的需求說明：NGS-UI 平台（三級分析網頁、三級後處理與其他平台功能）在 B200 上執行需要哪些套件與工具，以及容器啟動時要怎麼把平台啟動起來。附錄有我們在測試機上試做成功的檔案，可直接使用或參考。

**範圍**：
- 只涵蓋平台本身。
- 二級、三級 pipeline（Nextflow 與 pipeline 的容器）由 pipeline 負責人另外提供。
- B200 不跑 PRS，所以 PRS 用的工具不列入。

**做法**：image 只放執行環境（Python 套件與系統程式）。平台程式、資料、reference 都放在 datalake 或主機上，以原本的路徑掛載進容器。這樣 B200 與 DGM、DGX 執行的是同一份程式與資料，平台更新時也不必重做 image。

## 1. 現有兩台主機

| | DGM | DGX |
|---|---|---|
| 作業系統 | Ubuntu 24.04.5 | Ubuntu 22.04.2 |
| glibc | 2.39 | 2.35 |
| 帳號 | n102968，uid 1006；群組 dgm_nckuh，gid 1002 | 同左 |
| 平台 Python | 3.12.3（系統內建） | 3.12.16（另外安裝的獨立版） |
| 服務 | 網頁、背景工作、Redis | 同左 |

## 2. 來源分類

| 類別 | 意思 |
|---|---|
| **P** | 原本二級／三級 pipeline 就在用的，平台沿用 |
| **S** | 作業系統或管理者原本就裝好的，平台只是呼叫 |
| **N** | 做平台（含三級後處理）時新裝的 |

## 3. Python 套件（N）

平台需要 Python 3.12 以上（numpy 2.5 的要求）。兩台的套件版本完全相同，共 30 個：

| 套件 | 版本 | 用途 |
|---|---|---|
| fastapi | 0.115.5 | 網頁 API |
| starlette | 0.41.3 | fastapi 依賴 |
| uvicorn[standard] | 0.32.1 | 網頁伺服器 |
| uvloop／httptools／websockets／watchfiles／python-dotenv／h11 | 0.22.1／0.7.1／16.0／1.1.1／1.2.2／0.16.0 | uvicorn 附帶 |
| anyio／idna／click | 4.13.0／3.13／8.3.3 | 依賴 |
| pydantic／pydantic_core／annotated-types／typing_extensions | 2.10.3／2.27.1／0.7.0／4.15.0 | 資料驗證 |
| redis | 5.2.0 | 背景工作佇列 |
| rq | 1.16.2 | 背景工作（Exomiser、LIRICAL） |
| PyYAML | 6.0.2 | Exomiser／LIRICAL 設定檔 |
| bcrypt | 5.0.0 | 登入密碼 |
| itsdangerous | 2.2.0 | 登入狀態 |
| python-multipart | 0.0.20 | 上傳檔案 |
| python-docx／lxml | 1.1.2／6.1.0 | 報告 Word 檔 |
| openpyxl／et_xmlfile | 3.1.5／2.0.0 | 讀寫 Excel |
| Pillow | 10.4.0 | 病歷附件圖片預覽 |
| polars／polars-runtime-32 | 1.42.1 | GPN-Star 分數查詢 |
| numpy | 2.5.5 | 表型引擎（HPO 知識庫、HPO 預測、表型排序分數） |

pip 安裝用的完整清單在附錄 B。

## 4. 平台直接呼叫的系統程式

| 程式 | DGM | DGX | B200 建議 | 類別 | 用途 |
|---|---|---|---|---|---|
| bash、flock | 5.2.21、2.39.3 | 5.1.16、2.37.2 | Ubuntu 24.04 內建 | S | 後處理 shell、檔案鎖 |
| gzip | 1.12 | 1.10 | 1.12 | S | 大檔解壓 |
| pigz | 2.8 | 沒有 | 2.8 | S | 解壓較快（選用，沒有就用 gzip） |
| gawk | 5.2.1 | 5.1.0 | 5.2.1 | S | 擷取 ClinVar 資料 |
| git | 2.43.0 | 2.34.1 | 2.43.0 | S | 讀取程式版本 |
| tmux | 3.4 | 3.2a | 3.4 | S | 網頁啟動二級分析 |
| apptainer | 1.5.5 | 1.4.5 | 1.5.5 | S | 執行第 5 節的容器 |
| Java | 21.0.7 | 17.0.17 | 21 | S／N | Exomiser、LIRICAL |
| bcftools／samtools／htslib（tabix、bgzip） | 1.19／1.19.2／1.19 | 1.23.1（以容器包裝） | 1.19 | S（DGM）／N（DGX） | 院內頻率、GIAB、SpliceAI 查表、IGV、ACMG 參考表 |
| redis-server | 7.0.15 | 7.4（以容器執行） | 7.0.15 | S（DGM）／N（DGX） | 背景工作佇列 |

## 5. 平台呼叫的容器與 Java 工具

這些都放在 datalake 或平台 reference 目錄，**不用放進 image**，只要掛載進容器，平台會用 image 裡的 apptainer 或 Java 執行。

| 名稱 | 類別 | 用途 |
|---|---|---|
| `vep_115.sif` | P | Somatic 分析的變異註解 |
| `annotsv_3.5.10.sif` | P | DRAGEN CNV 註解 |
| `automap_1.3.sif` | P | Research-only 時補算 ROH |
| `bcftools_1.23.1.sif`、`samtools_1.23.1.sif` | P | flank rescue、IGV、Somatic |
| `gatk_4.6.2.0.sif` | P | flank rescue、Somatic |
| `pharmcat_3.2.0.sif` | P | PGx 人工採用後重新註解 |
| `deepvariant_1.6.1.sif` | N | flank rescue |
| Exomiser 14.1.0（資料 2508） | N | 依表型排序變異 |
| LIRICAL 2.2.1 | N | 依表型排序變異 |

## 6. 對映像內容的需求

### 6.1 要裝進 image 的東西

| 項目 | 需求 | 說明 |
|---|---|---|
| 作業系統 | Ubuntu 24.04（建議，與 DGM 相同） | 22.04 也可以（DGX 是 22.04） |
| Python | 3.12 以上 | 建議用 venv，裝附錄 B 的 30 個套件（`pip install -r requirements.lock`），版本照清單固定 |
| 系統程式 | 第 4 節「B200 建議」欄 | bash、flock（util-linux）、gzip、pigz、gawk、git、tmux、bcftools、samtools、tabix、bgzip |
| Java | 21（只要 JRE） | Exomiser、LIRICAL 使用 |
| Redis | redis-server 7 | 平台背景工作的佇列，只在容器內使用 |
| apptainer | 1.5.5（與 DGM 相同） | 平台要在容器裡執行第 5 節的容器；需一併裝 squashfuse、fuse2fs、uidmap |
| init 程式 | tini 或同類 | 當 PID 1，回收平台背景工作結束的程序，並把停止訊號傳給所有程序 |
| 時區、語系 | Asia/Taipei、UTF-8 | 報告與紀錄的時間 |

**不用放進 image**：平台程式碼、資料、reference、第 5 節的容器、Exomiser／LIRICAL。這些都從 datalake 或主機掛載。

### 6.2 執行帳號

- image 內要建立使用者 n102968（uid 1006）與群組 dgm_nckuh（gid 1002），容器以這個身分執行（Dockerfile 的 `USER 1006:1002` 或 `docker run --user 1006:1002`）。
  - 理由一：apptainer 拒絕執行 `/etc/passwd` 裡沒有的 uid，只用 `--user` 給號碼而沒有建帳號，平台的容器會跑不起來。
  - 理由二：DGM、DGX 都用這組 uid／gid 寫 datalake。號碼相同，三台才能互相修改同一批檔案。
  - B200 上這個帳號的號碼若不同，請用 B200 實際的號碼。
- 這個帳號的 HOME 要可寫（沒有的話啟動時給一個暫存目錄）。

## 7. 容器啟動時要做的事（啟動平台）

在 DGM、DGX 上，平台是三個 systemd 服務：Redis、背景工作、網頁。在容器裡，改由啟動腳本（entrypoint）依序做下面的事。附錄 A 是我們寫好並在測試機上驗證過的腳本，可以直接放進 image 當 entrypoint。

1. **設定環境**
   - `NGS_UI_HOME=/datalake_Intermediate/pipeline/NGS_UI`、`NGS_UI_HOST=b200`。
   - 讀入平台設定檔 `$NGS_UI_HOME/hosts/b200.env`（`set -a; . 檔案; set +a`）。這個檔由我們在 datalake 上準備，內有 B200 的路徑、不連網等設定，也有帳號密碼，**不要把內容印到 log**。讀完後把 image 自己的 PATH 放在最前面。
   - `NGS_UI_VENV_PYTHON` 設為 image 裡 Python 的路徑；`PYTHONPATH=$NGS_UI_HOME/NGS-UI/backend`。
   - `umask 0002`：新建的檔案群組可寫，DGM、DGX 才能修改。
   - 工作目錄切到 `$NGS_UI_HOME/NGS-UI`（平台程式碼，在 datalake 上）。
2. **啟動 Redis（背景）**
   `redis-server --bind 127.0.0.1 --port 6379 --dir $NGS_UI_HOME/hosts/b200-redis`
   只聽容器內部，不對外開放。
3. **啟動背景工作（背景）**
   `rq worker --url redis://127.0.0.1:6379/0 ngs-ui`
   處理 Exomiser、LIRICAL 分析。
4. **啟動網頁（前景，容器的主程序）**
   `python -m uvicorn app.main:app --host 0.0.0.0 --port 8765`
   網頁停止時容器也跟著停止，Docker 會依重啟設定再把容器開起來。

**確認平台已啟動**：`curl http://localhost:8765/api/healthz` 回傳 `{"ok":true}`。可以設成 Docker 的 HEALTHCHECK。

三級分析、Somatic 等長時間工作是網頁另外開的程序，也在這個容器裡。

## 8. 執行容器時的需求

參考指令：

```bash
docker run -d --name ngs-ui --hostname b200 --restart unless-stopped \
  --user 1006:1002 -p 8765:8765 \
  -e NGS_UI_HOST=b200 -e NGS_UI_HOME=/datalake_Intermediate/pipeline/NGS_UI \
  -v /datalake_Intermediate:/datalake_Intermediate \
  -v /datalake_Raw:/datalake_Raw \
  -v <B200 本機 reference>:<同一路徑> \
  -v <B200 Nextflow 工作目錄>:<同一路徑> \
  --security-opt seccomp=unconfined --security-opt apparmor=unconfined \
  --security-opt systempaths=unconfined --device /dev/fuse \
  --gpus all \
  <image 名稱>
```

| 需求 | 理由 |
|---|---|
| datalake 以原路徑掛載（`/datalake_Intermediate`、`/datalake_Raw`） | 平台程式碼、個案資料都在這裡，個案紀錄存的也是這個路徑 |
| 本機 reference 與 Nextflow 工作目錄以原路徑掛載 | 平台與 pipeline 依設定的路徑讀寫，路徑要和主機上一樣 |
| 三個 `--security-opt` 與 `--device /dev/fuse` | 平台要在容器裡再執行 apptainer 容器，Docker 預設的限制不允許；`/dev/fuse` 是 apptainer 讀取映像檔用的 |
| `--hostname b200` 固定 | 平台以主機名稱記錄哪一台在服務，每次換名字會被當成另一台機器 |
| `--restart unless-stopped` | 主機開機、容器當掉時自動把平台開起來。容器由 Docker（主機的系統服務）管理，**不需要 linger** |
| `-p 8765:8765` | 使用者用瀏覽器連這個埠 |
| `--gpus all` | 給二級、三級 pipeline 使用，平台本身不用 GPU |

**使用上的注意**：
- 停止或重開容器會中斷正在跑的三級分析與 Somatic 分析。更新 image、重開容器前請先確認沒有工作在跑。
- 平台程式更新只要更新 datalake 上的程式碼再重開容器，不必重做 image；只有套件版本改變時才要重做 image。
- 網頁的部分元件（IGV、PDF 匯出、字型）由使用者的瀏覽器從 cdn.jsdelivr.net 下載。B200 本身不需要連網，但使用者的電腦要能連到這個網址。

### 8.1 實測結果（2026-12-15，雲端測試機）

我們用附錄的三個檔案試做過：
- image 約 1.35 GB。以 uid 1006、gid 1002 啟動後，網頁、Redis、背景工作都正常，`/api/healthz` 正常回應。
- Docker 預設權限下 apptainer 無法執行；加上上面三個 `--security-opt` 後可以，讀取 `.sif` 映像還需要 `--device /dev/fuse`。
- 未測試：GPU 與二級、三級 pipeline。

## 9. 需要 B200 管理者協助的事項

平台帳號沒有 sudo，下列事情要請管理者處理：

1. **建立帳號 n102968（uid 1006）與群組 dgm_nckuh（gid 1002），並讓這個帳號能讀寫 datalake 上的平台資料夾。**
   理由：DGM、DGX 都用這個帳號寫檔。號碼一樣，三台才能互相修改同一批檔案，不會出現「權限不足」。

2. **把 datalake 掛在 `/datalake_Intermediate` 與 `/datalake_Raw`（和 DGX 相同位置）。**
   理由：平台在個案紀錄裡存的是這個路徑。掛在別處的話，B200 會找不到這些檔案。

3. **用第 8 節的參數啟動容器，並允許容器使用 `/dev/fuse` 與放寬 seccomp、apparmor。**
   理由：啟動 Docker 需要管理者權限；放寬的原因見第 8 節。主機上的 `/dev/fuse` 要讓一般使用者可讀寫（Ubuntu 預設就是）。

4. **讓容器開機自動啟動（`--restart unless-stopped`），並固定主機名稱為 b200。**
   理由：平台帳號沒辦法自己設定開機啟動，需要由 Docker 負責。用一般 Docker 時不需要另外開 linger；若用的是 rootless Docker 或 Podman，則仍要開 linger（見下方）。

5. **開放 8765 埠給院內網路。**
   理由：使用者用瀏覽器連這個埠進平台。

**如果不用 Docker**，而是直接在 B200 主機上執行（和 DGX 一樣），需要管理者的事情改成下面兩項：
- **主機裝好 apptainer**，平台要用它執行第 5 節的容器。
- **對 n102968 執行一次 `sudo loginctl enable-linger n102968`**。理由：平台帳號可以自己設定服務，但沒有開 linger 的話，帳號登出後服務就會被關掉，主機重開機後也不會自己啟動。開了以後，服務才會一直在背景執行。

## 附錄：我們試做成功的檔案

以下三個檔案放在同一個資料夾，執行 `docker build -t ngs-ui-runtime:1 .` 即可建置。啟動腳本（附錄 A）建議直接使用；Dockerfile（附錄 C）供參考，可依你們的習慣改寫，只要符合第 6、7 節的需求。

### 附錄 A：啟動腳本 entrypoint.sh

```bash
#!/usr/bin/env bash
# Start NGS-UI inside the runtime image: Redis + RQ worker in the background,
# the web service in the foreground. Same commands as the systemd units in
# deploy/systemd/. Code is read from $NGS_UI_HOME/NGS-UI (bind-mounted).
#
# Optional env:
#   NGS_UI_HOME        default /datalake_Intermediate/pipeline/NGS_UI
#   NGS_UI_HOST        default b200; reads $NGS_UI_HOME/hosts/$NGS_UI_HOST.env
#   NGS_UI_REPO        default $NGS_UI_HOME/NGS-UI
#   NGS_UI_PORT        default 8765
#   NGS_UI_REDIS_DIR   default $NGS_UI_HOME/hosts/$NGS_UI_HOST-redis
#   NGS_UI_START_REDIS 0 = use an existing Redis at REDIS_URL
#   NGS_UI_START_WORKER 0 = do not start the RQ worker
set -euo pipefail
umask 0002

: "${NGS_UI_HOME:=/datalake_Intermediate/pipeline/NGS_UI}"
: "${NGS_UI_HOST:=b200}"
IMAGE_PATH="$PATH"
IMAGE_PY=/opt/ngs_ui/venv/bin/python

ENV_FILE="$NGS_UI_HOME/hosts/$NGS_UI_HOST.env"
if [ -r "$ENV_FILE" ]; then
    set -a; . "$ENV_FILE"; set +a
    echo "[entrypoint] env file $ENV_FILE"
else
    echo "[entrypoint] no env file $ENV_FILE; using defaults"
fi
# The image's tools come first; the env file may name host-only paths.
export PATH="$IMAGE_PATH${PATH:+:$PATH}"
export NGS_UI_HOME NGS_UI_HOST
export NGS_UI_VENV_PYTHON="$IMAGE_PY"
: "${NGS_UI_REPO:=$NGS_UI_HOME/NGS-UI}"
: "${NGS_UI_PORT:=8765}"
: "${NGS_UI_REDIS_DIR:=$NGS_UI_HOME/hosts/$NGS_UI_HOST-redis}"
export PYTHONPATH="$NGS_UI_REPO/backend"

if [ ! -d "$NGS_UI_REPO/backend/app" ]; then
    echo "[entrypoint] repo not found: $NGS_UI_REPO (mount NGS_UI_HOME)" >&2
    exit 1
fi
# Nextflow and other tools write under $HOME; the run user may have none.
if [ -z "${HOME:-}" ] || [ ! -w "${HOME}" ]; then
    export HOME="/tmp/ngs-ui-home-$(id -u)"
    mkdir -p "$HOME"
fi
cd "$NGS_UI_REPO"

if [ "${NGS_UI_START_REDIS:-1}" != "0" ]; then
    mkdir -p "$NGS_UI_REDIS_DIR"
    redis-server --bind 127.0.0.1 --port 6379 --protected-mode yes \
        --dir "$NGS_UI_REDIS_DIR" --save 60 1 --appendonly no &
    echo "[entrypoint] redis pid $!"
fi
if [ "${NGS_UI_START_WORKER:-1}" != "0" ]; then
    ( sleep 2; exec rq worker --url "${REDIS_URL:-redis://127.0.0.1:6379/0}" ngs-ui ) &
    echo "[entrypoint] rq worker pid $!"
fi

echo "[entrypoint] web on :$NGS_UI_PORT (host $NGS_UI_HOST, home $NGS_UI_HOME)"
exec "$IMAGE_PY" -m uvicorn app.main:app --host 0.0.0.0 --port "$NGS_UI_PORT"
```

### 附錄 B：Python 套件清單 requirements.lock

```text
# Platform Python packages: pip freeze of the DGM venv (Python 3.12.3),
# 2026-12-15. DGX has the same versions.
annotated-types==0.7.0
anyio==4.13.0
bcrypt==5.0.0
click==8.3.3
et_xmlfile==2.0.0
fastapi==0.115.5
h11==0.16.0
httptools==0.7.1
idna==3.13
itsdangerous==2.2.0
lxml==6.1.0
numpy==2.5.5
openpyxl==3.1.5
pillow==10.4.0
polars==1.42.1
polars-runtime-32==1.42.1
pydantic==2.10.3
pydantic_core==2.27.1
python-docx==1.1.2
python-dotenv==1.2.2
python-multipart==0.0.20
PyYAML==6.0.2
redis==5.2.0
rq==1.16.2
starlette==0.41.3
typing_extensions==4.15.0
uvicorn==0.32.1
uvloop==0.22.1
watchfiles==1.1.1
websockets==16.0
```

### 附錄 C：Dockerfile（參考寫法）

```dockerfile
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
```
