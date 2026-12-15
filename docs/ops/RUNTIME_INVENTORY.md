# NGS-UI 執行環境盤點與 B200 容器（2026-12-15）

這份文件整理三級分析網頁、三級後處理與其他平台功能用到的套件、外部工具、容器和資料，並標示每一項的來源。另外說明 B200 的 Dockerfile 草稿，以及不用 sudo 啟動平台的做法。

版本依 2026-12-15 在 DGM（server）與 DGX（dgx2）執行 `scripts/runtime_inventory.sh` 的結果。這支腳本唯讀，不寫任何檔案。之後版本有變時，重跑一次更新本文件即可：

```bash
bash scripts/runtime_inventory.sh > /tmp/ngs_ui_inventory_$(hostname).txt
```

腳本列出以下資訊：
- 作業系統與 glibc
- 平台 venv 的 Python 與 `pip freeze`
- PATH 上的工具版本
- 載入三級環境腳本後的 Nextflow 版本、framework、assets
- 平台 reference 與各容器目錄中的映像（檔案大小）
- Exomiser、LIRICAL、PharmCAT 的 jar
- 服務狀態與 linger 設定

host env 檔裡有秘密，腳本只讀其中的路徑類設定：`PATH`、`NGS_UI_VENV_PYTHON`、`NGS_UI_HOST`、`NGS_UI_REF_DIR`、`NGS_UI_BIOTOOLS_DIR`、`NGS_UI_TERTIARY_ENV_SCRIPT`。

## 0. 兩台主機概況

| | DGM（server） | DGX（dgx2） |
|---|---|---|
| 作業系統 | Ubuntu 24.04.5，kernel 6.8.0-155 | Ubuntu 22.04.2，kernel 5.15.0-1029-nvidia |
| glibc | 2.39 | 2.35 |
| GPU／驅動 | RTX 2000 Ada，580.196.07 | Tesla V100-SXM3-32GB，535.54.03 |
| 帳號 | n102968 uid 1006，群組 dgm_nckuh gid 1002 | 同左 |
| 平台 Python | 系統 3.12.3，venv `/opt/ngs_ui/venv` | python-build-standalone 3.12.16，venv `NGS_UI/venv` |
| 服務 | ngs-ui、ngs-ui-worker、系統 redis-server | ngs-ui、ngs-ui-worker、ngs-ui-redis（容器） |
| linger | no | no |

## 1. 分類

| 類別 | 意思 |
|---|---|
| **P：原本二級／三級 pipeline** | Nextflow pipeline（`tertiary_code`、`pipeline_code`）本來就在用，平台直接呼叫或沿用。 |
| **S：系統原本就有** | 作業系統或管理者已安裝，平台只是呼叫。 |
| **N：做平台時新裝** | 為平台（含三級後處理）另外安裝的套件、容器或工具。 |
| **R：研究專案帶來** | 原本是獨立的研究專案（INTERVENE PRS），後來搬進平台。 |

## 2. Python 套件（N）

平台需要 Python 3.12 以上，因為 numpy 2.5 要求 3.12。

兩台的平台套件版本完全相同（共 30 個），完整清單在 `deploy/docker/requirements.lock`。`backend/requirements.txt` 只列直接依賴，其餘是自動帶入的。

| 套件 | 版本 | 用途 |
|---|---|---|
| fastapi | 0.115.5 | 網頁 API |
| starlette | 0.41.3 | fastapi 依賴 |
| uvicorn[standard] | 0.32.1 | 網頁伺服器 |
| uvloop / httptools / websockets / watchfiles / python-dotenv / h11 | 0.22.1 / 0.7.1 / 16.0 / 1.1.1 / 1.2.2 / 0.16.0 | uvicorn[standard] 附帶 |
| anyio / idna / click | 4.13.0 / 3.13 / 8.3.3 | 依賴 |
| pydantic / pydantic_core / annotated-types / typing_extensions | 2.10.3 / 2.27.1 / 0.7.0 / 4.15.0 | 資料驗證 |
| redis | 5.2.0 | Exomiser／LIRICAL 工作佇列 |
| rq | 1.16.2 | 工作佇列 worker |
| PyYAML | 6.0.2 | Exomiser／LIRICAL 設定檔 |
| bcrypt | 5.0.0 | 登入密碼 |
| itsdangerous | 2.2.0 | session cookie |
| python-multipart | 0.0.20 | 上傳檔案 |
| python-docx / lxml | 1.1.2 / 6.1.0 | 報告 DOCX |
| openpyxl / et_xmlfile | 3.1.5 / 2.0.0 | OMIM.xlsx、個案清單 xlsx |
| Pillow | 10.4.0 | Documents 圖片預覽 |
| polars / polars-runtime-32 | 1.42.1 | GPN-Star 分數查詢（Research-only） |
| numpy | 2.5.5 | 表型知識庫與引擎 |

Python 內建的 SQLite 版本：DGM 3.45.1、DGX 3.54.1。

**只有測試需要的套件**：DGX 的 venv 另裝了 pytest、httpx、httpcore、certifi、packaging、pluggy、iniconfig、Pygments，正式 image 不必放。前端測試另需 Node.js 與 Playwright，IGV 瀏覽器測試另需 pysam 與 pyBigWig；這些兩台都沒有裝。

## 3. 平台直接呼叫的外部程式

平台以 `shutil.which` 或 subprocess 呼叫下列程式。

| 程式 | DGM | DGX | 類別 | 用在哪裡 |
|---|---|---|---|---|
| bash | 5.2.21 | 5.1.16 | S | 後處理 shell |
| util-linux（flock） | 2.39.3 | 2.37.2 | S | 鎖 |
| gzip | 1.12 | 1.10 | S | 大檔解壓 |
| pigz | 2.8 | 沒有 | S | 解壓較快；選用，沒有就用 gzip |
| gawk（awk） | 5.2.1 | 5.1.0 | S | ClinVar 病例表擷取 |
| git | 2.43.0 | 2.34.1 | S | 更新程式、讀版本 |
| tmux | 3.4 | 3.2a | S | 二級分析網頁啟動（在 DGX 跑） |
| OpenSSH client | 9.6p1 | 8.9p1 | S | DGM 經 SSH 在 DGX 啟動二級；`update_ngs_ui.sh` |
| rsync | 3.2.8 | 3.2.3 | S | reference 母本同步（只在 DGM） |
| apptainer（singularity） | 1.5.5 | 1.4.5 | S | 平台大部分工具都以容器執行（見第 4 節） |
| Java | Temurin 21.0.7（`/opt/java/21.0.7-tem`） | 17.0.17（`/opt/java/jdk-17.0.17+10`） | S／N | Exomiser、LIRICAL、Nextflow |
| Nextflow | 25.04.3（`/usr/local/bin/nextflow`） | 待確認（`/opt/nextflow/nextflow`） | P | 三級分析、PRS |
| bcftools／samtools／htslib（tabix、bgzip） | 1.19／1.19.2／1.19（Ubuntu 套件） | 1.23.1／1.23.1／1.23（`~/bin` 包裝容器） | S（DGM）／N（DGX） | 院內 AF、GIAB、SpliceAI 查表、IGV BAF、規則引擎參考表 |
| redis-server | 7.0.15（系統） | `redis_7.4.sif`（容器） | S（DGM）／N（DGX） | 工作佇列 |
| NVIDIA driver | 580.196.07 | 535.54.03 | S | Pangolin、Parabricks（pipeline 的 GPU 步驟） |

**DGX 的 Nextflow 版本還不知道**：DGX 直接執行 `nextflow -version` 時會試著上網下載而失敗。三級分析是先載入 pipeline 的環境腳本（`NGS2ndAnalysis_env.sh`）再跑 Nextflow，環境腳本應該會指定 `NXF_HOME` 或版本。新版盤點腳本會先載入環境腳本、以離線模式讀版本，並列出 framework 與 assets；請在 DGX 再跑一次確認。

DGM 的 `NXF_HOME` 裡有 `pgscatalog/pgsc_calc`（PRS 用）。離線的主機（DGX、B200）也要有這份 assets，Nextflow 才不會去下載。

## 4. 容器映像

**平台直接呼叫的映像**：

| 映像 | 類別 | 用途 |
|---|---|---|
| `vep_115.sif` | P | Somatic 分析 VEP |
| `annotsv_3.5.10.sif` | P | DRAGEN CNV 整合註解 |
| `automap_1.3.sif` | P | Research-only ROH 補跑 |
| `bcftools_1.23.1.sif`、`samtools_1.23.1.sif` | P | flank rescue、IGV、Somatic |
| `gatk_4.6.2.0.sif` | P | flank rescue HaplotypeCaller、Somatic Mutect2 |
| `pharmcat_3.2.0.sif` | P | PGx 人工採用後重新註解（兩台都沒有 PharmCAT jar，用這個容器） |
| `deepvariant_1.6.1.sif` | N | flank rescue，2026-12-06 pull，放在 `nextflow_containers` |
| `genebe.sif` | N | GeneBe 線上 API，放在平台 reference 根目錄；離線主機不使用 |
| `redis_7.4.sif` | N | DGX 的 Redis，放在 `NGS_UI/containers` |
| `glnexus.sif` | N | 院內 AF 資料庫建置工具（研究用） |
| `pgscatalog-plink2-2.00a5.10.img`、`pgscatalog-utils-2.0.4.img` | R | PRS（pgsc_calc v2.3.0） |

前 7 個 P 類映像由 `ngs_ui_reference.py import-containers` 複製到 DGM 的 `/home/pipeline/reference/hg38/ngs_ui/containers/`；找不到時改用 `nextflow_containers`。

**只在二級／三級 pipeline 裡使用的映像（P）**：datalake 上的 `/datalake_Intermediate/pipeline/nextflow_containers`（兩台共用）：
- bwa 0.7.19、fastp 1.3.0
- parabricks 4.4.0 與 4.7.0-1
- cnvkit 0.9.12、delly 1.7.3、manta 1.6.0、expansionhunter 5.0.0、gangstr 2.5.0
- mosdepth 0.3.13、multiqc 1.33、whatshap 2.8
- optitype 1.3.5、stellarpgx（graphtyper 2.5.1）
- pangolin 1.0.0（cu121、cu130 兩版）
- tertiary_python 1.0.0

DGM 本機另有一份 `/home/pipeline/nextflow_containers`。

**B200 的 GPU 映像要注意**：B200 是新一代（Blackwell）GPU，需要較新的 CUDA 與驅動。依 CUDA 的一般支援規則，CUDA 12.1 的 `pangolin_cu121` 與 Parabricks 4.4.0 可能無法在 B200 執行，應改用 `pangolin_cu130`（驅動須 580 以上，和 DGM 相同）與較新的 Parabricks。這屬於 pipeline 設定，請在 B200 上實際測試確認。

## 5. Java 工具（N）

| 工具 | 版本 | 位置 |
|---|---|---|
| Exomiser | CLI 14.1.0，資料 2508（hg38／hg19） | `<biotools>/exomiser-cli-14.1.0/`（DGM：`/home/pipeline/reference/hg38/ngs_ui/`） |
| LIRICAL | CLI 2.2.1 | `<biotools>/lirical-cli-2.2.1/` |
| PharmCAT | 3.2.0（資料 2026-02-09-10-28） | 兩台都沒有放 jar，使用 `pharmcat_3.2.0.sif` |

舊版腳本在 DGX 找錯了平台 reference 位置：DGX 讀的是 datalake 母本，由設定頁指定。所以 DGX 的 Java 工具與容器沒有列出來，新版腳本已修正。

## 6. 資料（不是套件，但缺了功能會停）

**P 類（pipeline reference）**：
- hg38 FASTA、target BED、ploidy、`haploid_het.awk`
- AnnotSV annotations、dbNSFP、gnomAD genome、ClinGen dosage

**N 類（`<reference>/ngs_ui/`，由 DGM 每天同步到 datalake 母本）**：

| 類別 | 項目 |
|---|---|
| 變異註解 | GeneBe DB 與 SQLite、GPN-MSA、GPN-Star M／V、SpliceAI、LitVar2、ClinVar latest 與名稱表、ClinVar chrM、院內 AF |
| ACMG 規則引擎 | acmg_refs、clinvar_cases、gene_af |
| 其他註解來源 | GIAB stratification、MANE、`cds_combined.bed` |
| 工具資料與模型 | Exomiser／LIRICAL 資料、PRS 模型 |

**放在 `NGS_UI_HOME`（datalake）**：HPO／Orphanet／MONDO 知識庫、OMIM 資料庫、個案資料、帳號資料庫。

## 7. 瀏覽器端（不在伺服器上）

前端在瀏覽器裡從 jsDelivr 載入下列檔案：
- igv.js 2.x
- jsPDF 2.5.2
- Fuse.js 7.0.0
- Noto Sans TC 字型

使用者電腦要能連到 cdn.jsdelivr.net；伺服器本身不需要連網。

## 8. B200 Dockerfile 草稿（`deploy/docker/`）

這個 image 只放執行環境，版本盡量對齊 DGM（基底也和 DGM 同為 Ubuntu 24.04）。程式、資料、reference 都不放進 image，以原本的路徑 bind mount 進去。這樣 B200 與 DGM、DGX 執行同一份 repo，「設定」頁的版本檢查與更新方式都不必改。

| 項目 | image | DGM |
|---|---|---|
| Python | 3.12.3（Ubuntu 套件） | 3.12.3 |
| 平台套件 | `requirements.lock`，30 個 | 相同（實測 `pip freeze` 逐行一致） |
| Java | OpenJDK 21（Ubuntu 套件，實測 21.0.13） | Temurin 21.0.7 |
| Nextflow | 25.04.3 dist（build-arg `NEXTFLOW_VERSION`） | 25.04.3 |
| apptainer | 1.5.5（build-arg `APPTAINER_VERSION`） | 1.5.5 |
| bcftools／samtools／htslib | 1.19／1.19.2／1.19 | 相同 |
| redis-server | 7.0.15 | 7.0.15 |
| git／tmux／OpenSSH／rsync／pigz | 2.43.0／3.4／9.6p1／3.2.8／2.8 | 相同 |
| 使用者 | n102968 uid 1006、dgm_nckuh gid 1002 | 相同 |

Nextflow 用的是自帶完整檔案的 `-dist` 版。實測在 image 裡不連網也能執行 `nextflow -version`。

**建置**：

```bash
docker build -t ngs-ui-runtime:1 -f deploy/docker/Dockerfile \
  --build-arg NGS_UID=1006 --build-arg NGS_GID=1002 .   # B200 的 uid／gid 不同時改這兩個
```

**執行範例**：路徑請依 B200 的實際掛載調整。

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
  ngs-ui-runtime:1
```

`entrypoint.sh` 會讀 `$NGS_UI_HOME/hosts/b200.env`（建立方式同 DGX），以 `umask 0002` 依序啟動 redis、rq worker 和網頁，指令與 systemd unit 相同。

**2026-12-15 在雲端測試機上的實測**：

- 依 `requirements.lock` 建出約 1.35 GB 的 image，`pip freeze` 與 DGM 逐行一致。
- 以 uid 1006、gid 1002 啟動，`/api/healthz` 正常，redis 與 rq worker 都有起來。
- 容器內的 apptainer：
  - Docker 預設權限下無法執行（`not allowed to create user namespace`）。
  - 加上上面三個 `--security-opt` 後可以執行。
  - 要掛載 SIF 還需要 `--device /dev/fuse`，且主機的 `/dev/fuse` 要讓一般使用者可讀寫（Ubuntu 預設 0666）。沒有 fuse 時只能用 `--unsquash`：每次都要先把映像解開，VEP 等大映像會很慢，而且 Nextflow 不會自動加這個參數。
- GPU 與實際的 pipeline 容器沒有測試，要在 B200 上確認。

**要跟 B200 管理者確認的事**：

1. **apptainer 能不能在 Docker 裡跑**：管理者是否同意上面三個 `--security-opt` 加 `/dev/fuse`，或直接用 `--privileged`。如果 B200 主機本身就裝有 apptainer，另一個做法是不用 Docker，比照 DGX 直接用免安裝的 Python（見第 9 節），平台呼叫主機的 apptainer。兩者比較：

   | 做法 | 優點 | 缺點 |
   |---|---|---|
   | Docker | 環境固定 | 需要容器內再跑容器的權限 |
   | 不用 Docker | 與 DGX 完全相同，不需要特別權限 | 需要 B200 主機本身有 apptainer |

2. **使用者與群組**：uid、gid 必須與 datalake 上的檔案擁有者一致。DGM、DGX 都是 n102968＝1006、dgm_nckuh＝1002，image 預設也是這兩個值；B200 不同時，建置時改 `NGS_UID`、`NGS_GID`。**uid 一定要寫進 image**，apptainer 遇到 `/etc/passwd` 沒有的 uid 會直接拒絕執行（已實測）。
3. **`--hostname b200` 要固定**：平台依主機名稱記錄「哪一台在服務」。每次重開都換名字的話，會被誤認成另一台機器。
4. **重開容器會中斷執行中的三級分析**：三級分析、PRS、Somatic 的工作程序都在同一個容器內。停止或重開容器前，要先確認沒有工作在跑。
5. **離線**：
   - Nextflow 用的是自帶完整檔案的 `-dist` 版，不必連網下載本體。
   - PRS 用的 `pgscatalog/pgsc_calc` assets，以及 pipeline 用到的 Nextflow plugin，要先從 DGM 的 `~/.nextflow` 複製到 B200 可讀的位置，再設 `NXF_HOME`（或由三級環境腳本指定），並設 `NXF_OFFLINE=true`。
   - b200.env 要設 `NGS_UI_OFFLINE=1`（同 DGX）。
6. **版本固定**：Python 套件已鎖定在 `requirements.lock`（DGM 的 `pip freeze`）。DGM 的套件改版後，要重新產生這個檔案。Nextflow 與 apptainer 用 build-arg 對齊；若 pipeline 在 DGX 用的 Nextflow 版本與 DGM 不同，以實際跑 pipeline 的版本為準。
7. **bcftools 等工具版本**：image 和 DGM 一樣是 Ubuntu 的 1.19，DGX 則用 1.23.1 容器包裝，兩台都正常運作。平台在 PATH 上用到 view、norm、index、sort、query、annotate、merge、depth 等子指令。
8. **GPU**：見第 4 節。B200 需要 CUDA 12.8 以上的映像與 580 以上的驅動。

## 9. 不用 sudo 啟動平台

目前 DGM、DGX 的服務是 systemd 系統服務，安裝與重啟都要 sudo。不用 sudo 有三種做法：

### 9.1 systemd user unit（建議先試）

`install_ngs_ui_service.py --user-unit` 會把同一組 unit 寫到 `~/.config/systemd/user/`，與系統服務有三處不同：
- 拿掉 `User=` 與 `RequiresMountsFor=`；
- 開機啟動的目標改為 `default.target`；
- 預設不包含 worker 與 Redis，以免和正在跑的系統服務搶佇列與 6379 埠。需要時加 `--worker`、`--redis`。

`KillMode=process`（重啟網頁不會中斷三級工作）與 `UMask=0002` 照舊保留。

**先決條件**：
- **要從 ssh 或終端機直接登入**：用 `sudo su` 或 `su` 切換過來的話，`systemctl --user` 連不到使用者自己的 systemd。
- **要開 linger**：沒有 linger，登出後使用者的 systemd 會關掉服務，開機也不會自己啟動。`loginctl enable-linger` 要不要 sudo 看系統的 polkit 設定：一般從 ssh 登入時通常需要管理者，管理者只要執行一次 `sudo loginctl enable-linger n102968`。DGM 目前 `Linger=no`（第 0-1b 節）。

### 9.2 tmux（沒有 linger 時）

```bash
tmux new -d -s ngs-ui 'cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && set -a && . ../hosts/b200.env && set +a && umask 0002 && PYTHONPATH=backend exec "$NGS_UI_VENV_PYTHON" -m uvicorn app.main:app --host 0.0.0.0 --port 8765'
```

登出後仍會繼續執行，但主機重開機後要手動再啟動一次。如果允許使用 crontab，可以加一行 `@reboot` 自動啟動。

### 9.3 Docker（B200）

容器由 B200 管理者啟動（第 8 節）。平台內部不需要 sudo，網頁、worker 與 Redis 都由容器的 entrypoint 啟動。

### 9.4 在 DGM／DGX 試行（不影響正在服務的系統服務）

以 8766 埠另開一個只有網頁的測試服務，與正式服務共用程式和資料。**試行期間不要從 8766 送出三級分析**，送出的工作會記在同一台主機名下。

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI   # DGM、DGX 都在這個位置
loginctl show-user "$USER" -p Linger               # 看目前 linger
systemctl --user status >/dev/null && echo user-manager-ok
python3 scripts/install_ngs_ui_service.py --user-unit --port 8766            # 先預覽
python3 scripts/install_ngs_ui_service.py --user-unit --port 8766 --install
systemctl --user start ngs-ui.service
curl -s localhost:8766/api/healthz
```

**驗證**：

1. 瀏覽器開 `http://<主機>:8766` 登入並開一個個案。
2. 登出 ssh 再登入，用 `systemctl --user status ngs-ui` 看服務是否還在（沒有 linger 時會停）。
3. 試 `loginctl enable-linger`（不加 sudo），看是否被允許。

**結束試行**：

```bash
systemctl --user disable --now ngs-ui.service
rm ~/.config/systemd/user/ngs-ui.service
systemctl --user daemon-reload
```

如果之後要把正式服務改成 user unit，步驟如下（都在沒有工作執行時做）：

1. 用 sudo 停用系統服務：`sudo systemctl disable --now ngs-ui ngs-ui-worker`。
2. 以 `--user-unit --worker`（DGX 再加 `--redis`）安裝在 8765 埠。
3. 執行 `systemctl --user enable --now ...`。
4. 確認 linger 已開。
