# NGS-UI 執行環境盤點與 B200 容器（2026-12-15）

這份文件整理三級分析網頁、三級後處理與其他平台功能用到的套件、外部工具、容器和資料，並標示每一項的來源。另外說明 B200 的 Dockerfile 草稿，以及不用 sudo 啟動平台的做法。

主機上的實際版本請用 `scripts/runtime_inventory.sh` 確認（唯讀，不寫任何檔案）：

```bash
bash scripts/runtime_inventory.sh > /tmp/ngs_ui_inventory_$(hostname).txt
```

這支腳本會列出以下資訊：
- 作業系統與 glibc
- 平台 venv 的 Python 與 `pip freeze`
- PATH 上的工具版本：bcftools、samtools、java、nextflow、apptainer、tmux、rsync、ssh、pigz、redis
- 容器目錄中的 `.sif`／`.img` 檔
- Exomiser、LIRICAL、PharmCAT 的 jar
- 服務狀態與 linger 設定

host env 檔裡有秘密，腳本只讀其中的 `PATH` 與 `NGS_UI_VENV_PYTHON` 兩個值。下面標「待確認」的版本，跑完腳本即可填上。

## 1. 分類

| 類別 | 意思 |
|---|---|
| **P：原本二級／三級 pipeline** | Nextflow pipeline（`tertiary_code`、`pipeline_code`）本來就在用，平台直接呼叫或沿用。 |
| **S：系統原本就有** | 作業系統或管理者已安裝，平台只是呼叫。 |
| **N：做平台時新裝** | 為平台（含三級後處理）另外安裝的套件、容器或工具。 |
| **R：研究專案帶來** | 原本是獨立的研究專案（INTERVENE PRS），後來搬進平台。 |

## 2. Python（N）

平台程式本身只需要一個 Python 3.12 venv。`backend/requirements.txt` 列出直接依賴；下表是 DGM 的實際版本。2026-12-15 在乾淨的 Ubuntu 24.04 依 requirements.txt 安裝，得到的版本也完全相同。

| 套件 | 版本 | 用途 |
|---|---|---|
| fastapi | 0.115.5 | 網頁 API |
| starlette | 0.41.3 | fastapi 依賴 |
| uvicorn[standard] | 0.32.1 | 網頁伺服器 |
| uvloop / httptools / websockets / watchfiles / python-dotenv / h11 | 0.24.0 / 0.9.0 / 17.4 / 1.3.0 / 1.2.4 / 0.16.0 | uvicorn[standard] 附帶 |
| anyio / idna / click | 4.16.0 / 3.22 / 8.5.1 | 依賴 |
| pydantic / pydantic_core / annotated-types / typing_extensions | 2.10.3 / 2.27.1 / 0.8.0 / 4.16.0 | 資料驗證 |
| redis | 5.2.0 | Exomiser／LIRICAL 工作佇列 |
| rq | 1.16.2 | 工作佇列 worker |
| PyYAML | 6.0.2 | Exomiser／LIRICAL 設定檔 |
| bcrypt | 5.0.0 | 登入密碼 |
| itsdangerous | 2.2.0 | session cookie |
| python-multipart | 0.0.20 | 上傳檔案 |
| python-docx / lxml | 1.1.2 / 6.2.1 | 報告 DOCX |
| openpyxl / et_xmlfile | 3.1.5 / 2.0.0 | OMIM.xlsx、個案清單 xlsx |
| Pillow | 10.4.0 | Documents 圖片預覽 |
| polars / polars-runtime-32 | 1.42.1 | GPN-Star 分數查詢（Research-only） |
| numpy | 2.5.5 | 表型知識庫與引擎 |

另外有 sqlite3（Python 內建）。

- **Python 本身**：DGM 使用系統的 Python 3.12.3（Ubuntu 24.04，S），venv 在 `/opt/ngs_ui/venv`（N）。DGX 系統只有 3.10.6，所以另外裝了 python-build-standalone 3.12.16，放在 `NGS_UI/python3.12`（N），venv 為 `NGS_UI/venv`。numpy 2.5 需要 Python 3.12 以上。
- **只有測試需要（不必放進正式 image）**：pytest、httpx、Node.js 與 Playwright（`tests/*.cjs`），以及 pysam 與 pyBigWig（IGV 瀏覽器測試）。

## 3. 平台直接呼叫的外部程式

平台以 `shutil.which` 或 subprocess 呼叫下列程式：

| 程式 | 版本 | 類別 | 用在哪裡 |
|---|---|---|---|
| bash、coreutils、util-linux（flock） | — | S | 後處理 shell、鎖 |
| gzip、awk | — | S | ClinVar 名稱、病例表解壓 |
| pigz | 待確認（選用） | S | 大檔解壓較快；沒有時改用 gzip |
| git | 待確認 | S | 更新程式、讀版本 |
| tmux | 待確認 | S | 二級分析網頁啟動（只在 DGX） |
| ssh | 待確認 | S | DGM 經 SSH 在 DGX 啟動二級；`update_ngs_ui.sh` |
| rsync | 待確認 | S | reference 母本同步（只在 DGM） |
| apptainer（singularity） | 待確認 | S | 平台大部分工具都以容器執行（見第 4 節） |
| java 17 | DGX：Temurin 17.0.17+10（N）；DGM：待確認 | S／N | Exomiser、LIRICAL、Nextflow、PharmCAT jar |
| nextflow | 待確認（PRS 測試用 24.10.4） | P | 三級分析、PRS |
| bcftools、tabix、bgzip、samtools | DGM：待確認；DGX：`~/bin` 包裝的 1.23.1 容器（N） | S／N | 院內 AF、GIAB、SpliceAI 查表、IGV BAF、規則引擎參考表 |
| redis-server | DGM：系統 redis（S）；DGX：`redis_7.4.sif`（N） | S／N | 工作佇列 |
| NVIDIA driver | — | S | Pangolin（三級 pipeline 的 GPU 步驟） |

## 4. 容器映像

| 映像 | 類別 | 用途 |
|---|---|---|
| `vep_115.sif` | P | Somatic 分析 VEP |
| `annotsv_3.5.10.sif` | P | DRAGEN CNV 整合註解 |
| `automap_1.3.sif` | P | Research-only ROH 補跑 |
| `bcftools_1.23.1.sif`、`samtools_1.23.1.sif` | P | flank rescue、IGV、Somatic |
| `gatk_4.6.2.0.sif` | P | flank rescue HaplotypeCaller、Somatic Mutect2 |
| `pharmcat_3.2.0.sif` | P | PGx 人工採用後重新註解（DGM 版 jar 已登錄 hash） |
| `pangolin_cu121_1.0.0.sif`、StellarPGx、OptiType 等 | P | 只在三級 pipeline 內使用，平台不直接呼叫 |
| `deepvariant_1.6.1.sif` | N | flank rescue（`apptainer pull docker://google/deepvariant:1.6.1`） |
| `genebe.sif` | N | GeneBe 線上 API（離線主機不使用） |
| `redis_7.4.sif` | N | DGX 的 Redis |
| `glnexus.sif` | N | 院內 AF 資料庫建置工具（研究用） |
| `pgscatalog-plink2-2.00a5.10.img`、`pgscatalog-utils-2.0.4.img` | R | PRS（pgsc_calc v2.3.0） |

前 7 個 P 類映像由 `ngs_ui_reference.py import-containers` 複製到 `<reference>/ngs_ui/containers/`；找不到時改用 `nextflow_containers`。

## 5. Java 工具（N）

| 工具 | 版本 | 位置 |
|---|---|---|
| Exomiser | CLI 14.1.0，資料 2508（hg38／hg19） | `<biotools>/exomiser-cli-14.1.0/` |
| LIRICAL | CLI 2.2.1 | `<biotools>/lirical-cli-2.2.1/` |
| PharmCAT | 3.2.0（資料 2026-02-09-10-28） | `<biotools>/pharmcat/pharmcat-3.2.0-all.jar` 或使用上面的容器 |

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

這個 image 只放執行環境：Ubuntu 24.04、Python 3.12 venv、Java 17、Nextflow、apptainer、bcftools／samtools／tabix、tmux、ssh、rsync、pigz、redis 與 tini。程式、資料、reference 都不放進 image，以原本的路徑 bind mount 進去。這樣 B200 與 DGM、DGX 執行同一份 repo，「設定」頁的版本檢查與更新方式都不必改。

**建置**：

```bash
docker build -t ngs-ui-runtime:1 -f deploy/docker/Dockerfile \
  --build-arg NGS_UID=1006 --build-arg NGS_GID=<B200 上 dgm_nckuh 的 gid> .
```

**執行範例**：路徑請依 B200 的實際掛載調整。

```bash
docker run -d --name ngs-ui --hostname b200 --restart unless-stopped \
  --user 1006:<gid> -p 8765:8765 \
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

- 依 requirements.txt 建出約 1.35 GB 的 image。
- 以 uid 1006 啟動，`/api/healthz` 正常，redis 與 rq worker 都有起來。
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

2. **使用者與群組**：uid 必須與 datalake 上的檔案擁有者一致（DGM、DGX 都是 n102968＝1006），gid 用 dgm_nckuh。**uid 一定要寫進 image**，apptainer 遇到 `/etc/passwd` 沒有的 uid 會直接拒絕執行（已實測）。
3. **`--hostname b200` 要固定**：平台依主機名稱記錄「哪一台在服務」。每次重開都換名字的話，會被誤認成另一台機器。
4. **重開容器會中斷執行中的三級分析**：三級分析、PRS、Somatic 的工作程序都在同一個容器內。停止或重開容器前，要先確認沒有工作在跑。
5. **離線**：
   - Nextflow 用的是自帶完整檔案的 `-dist` 版，不必連網下載本體。
   - pipeline 若用到 Nextflow plugin，要先把 DGX 的 `~/.nextflow` 放到可讀的位置，並設 `NXF_HOME` 或 `NXF_OFFLINE=true`。
   - b200.env 要設 `NGS_UI_OFFLINE=1`（同 DGX）。
6. **版本固定**：DGM 上 `runtime_inventory.sh` 印出的 `pip freeze` 可以取代 requirements.txt。Nextflow 與 apptainer 的版本，用 build-arg `NEXTFLOW_VERSION`、`APPTAINER_VERSION` 對齊兩台主機。
7. **bcftools 等工具版本**：Ubuntu 24.04 的 bcftools／samtools／htslib 是 1.19，DGX 與平台容器用的是 1.23.1。平台在 PATH 上用到 view、norm、index、sort、query、annotate、merge、depth 等子指令，兩個版本是否完全相同沒有逐一驗證。要完全一致的話，請比照 DGX 改用 1.23.1 容器包裝，或改裝 1.23.1。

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
