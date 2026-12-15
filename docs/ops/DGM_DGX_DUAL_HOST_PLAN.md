# NGS-UI 搬到 datalake、DGM／DGX 雙主機啟動：規劃與可行性評估

**狀態：階段 0–4 與兩台同時服務已完成（2026-12-05）；原為 2026-11-30 規劃稿，第 9–11 節保留當時的規劃與盤點內容。**

**2026-12-04 更新**：DGM 已完成第 0.6.5 節步驟 E；階段 2（DGX 備援啟動）的程式見第 0.6.6 節（v10.101）。使用者決定兩台同時服務（方案 A），見第 0.6.7 節（v10.102）。

**2026-12-03 更新**：階段 0、1 已完成。biotools 改放各主機本機 `/home/pipeline/reference/hg38/ngs_ui/`、datalake 改掛在 `/` 的新規劃見第 0.6 節（取代第 0.1 節第 2 點與第 3 節 B1／B2）。

目標：

1. 程式與資料從 `/home/n102968/NGS_UI/` 搬到共用的 `datalake_Intermediate/pipeline/NGS_UI/`
   （DGM 看到的是 `/home/datalake_Intermediate/pipeline/NGS_UI/`，DGX 看到的是
   `/datalake_Intermediate/pipeline/NGS_UI/`）。
2. DGM 與 DGX 都能從同一份 repo 啟動 NGS-UI，讀同一份個案與判讀資料。
3. 啟動時指定主機（`dgm`／`dgx`），平台依主機切換功能：三級用對應的 Nextflow profile、
   DGX 關掉所有需要對外網路的功能、二級在 DGX 上直接啟動。

---

## 0. 結論

可行，但成敗取決於三件事，建議先確認再動手：

| # | 關鍵問題 | 為什麼重要 |
|---|---|---|
| 1 | **兩台主機能不能看到相同的絕對路徑** | 平台在很多地方把絕對路徑寫進檔案：個案的 `pipeline_source.json`、review TSV 的 manifest 簽章、檔案清單 SQLite、job state、PRS／Somatic 設定。路徑一不同，DGX 開 DGM 做過的個案會把 review TSV 當成過期而整份重建（WGS 一例數分鐘），兩台交替開還會來回重建；以 DGM 路徑找來源 VCF／BAM 也會找不到。 |
| 2 | **兩台是否同時跑 NGS-UI** | 目前程式假設只有一台主機：job 的 PID 檢查、取消（`killpg`）、SQLite WAL、Nextflow 快取鎖都沒有考慮另一台。只要不同時跑，問題少很多。 |
| 3 | **datalake 是什麼檔案系統（NFS v3／v4、GPFS、Lustre…）** | SQLite（尤其 WAL 模式）與 `flock` 在網路檔案系統上的行為不同；大型隨機讀取的資料庫（GeneBe 44 GB SQLite、院內 AF）放在網路儲存上可能明顯變慢。 |

建議路線（每一步都可回到上一步）：

1. **階段 1**：複製到 datalake，**仍只在 DGM 跑**，驗證效能、鎖與簽章不重建。
2. **階段 2**：DGX 能啟動，但**兩台不同時跑**（一台當備援，或 DGX 只在 DGM 停機時用）。
3. **階段 3**：補齊雙主機同時運作所需的程式修改後，兩台同時跑。
4. **階段 4**：DGX 上直接跑三級（`-profile dgx`）與二級（不再複製程式／貼指令）。

---

## 0.1 盤點結果（2026-11-30，兩台實際執行第 11 節指令）

| 項目 | DGM（`server`，192.168.84.91） | DGX（`dgx2`） | 影響 |
|---|---|---|---|
| Intermediate 掛載 | `hlake:/ifs/Genomics/Intermediate` → `/home/datalake_Intermediate`，**NFS v3**、伺服器 10.11.34.30 | 同一個 export → `/datalake_Intermediate`，NFS v4.2、伺服器 10.11.34.43 | `pipeline` 目錄 inode 相同（8179832272），確認是同一份資料。`/ifs` 是 Dell PowerScale（Isilon）叢集，兩台連到不同節點、用不同 NFS 版本 |
| Raw 掛載 | `/ifs/Genomics/Raw/datalake_Raw` → `/home/datalake_Raw`（v4.2） | `/ifs/Genomics/Raw` → `/datalake_Raw` | 確認 DGM `/home/datalake_Raw` ＝ DGX `/datalake_Raw/datalake_Raw`。**DGM 沒有掛 Raw 的根目錄，看不到 `/datalake_Raw/Other/Reanalysis`**，`config.SECONDARY_WES_FASTQ_ROOTS` 裡這個 root 在 DGM 上一直是空的；DGX 看得到 |
| n102968 | **uid 1006**、gid 1002（dgm_nckuh）、sudo | **uid 1003**、gid 1002、sudo | **UID 不同**（見下方第 1 點）。兩台都有 sudo，方案 A 可行 |
| umask | 0022 | 0022 | 檔案預設只有擁有者可寫 |
| `/home/pipeline` | 本機：reference、tertiary_code（11/21 修改）、nextflow_containers、pipeline_code | 不存在；對應在 `/datalake_Intermediate/pipeline/`（tertiary_code 9/24） | DGM 也看得到 DGX 那份（`/home/datalake_Intermediate/pipeline/tertiary_code`） |
| 三級程式 | `main_tertiary.nf` md5 `395bdf…`，config `f8ec90…` | `main_tertiary.nf` 相同，config `f51bfc…` | 主程式相同、config 不同；兩份 config 都有 `dgm`、`dgx` profile。DGM 11/21 部署過 Pangolin 快取（也改了 `modules/`），要比對整個目錄 |
| 工具 | 都在 `/usr/bin`；java `/opt/java/21.0.7-tem`；nextflow `/usr/local/bin` | nextflow、java 不在 PATH（應由 `NGS2ndAnalysis_env.sh` 提供）；pigz、redis-server 缺；bcftools／tabix／bgzip 在 `~/bin`（DGX 本機 home） | DGX 服務要用絕對路徑或環境腳本 |
| Python | 3.12.3（系統 python 沒有 polars → 服務用的是某個 venv） | 3.10.6 | 已在 Python 3.10 跑過測試：1501 項通過，只有 1 項是測試環境造成的失敗，程式本身可用 3.10 |
| 本機工作空間 | `/` 936G，剩 474G；`nf_work` 1.1T（bind 自 `/scratch`） | `/raid` 28T，剩 4.4T（84%） | DGX 三級 work 放 `/raid` 可以，但與二級 `/raid/DGM/work` 共用空間 |
| datalake Intermediate | 85T，剩 12T（87%） | 同 | biotools 691G 放得下，但空間偏緊 |
| `~/NGS_UI` 大小 | biotools 691G、nf_work 1.1T、tertiary_output_backup 518G、nf_work.hdd-backup 35G、其餘都 < 1G | — | 實際要搬的約 **700G**（biotools＋約 2G 的資料）；`nf_work`、兩個 backup、`nf_stage`、`nf_tmp`、`apptainer_cache` 不搬 |

### 盤點後新增或改變的結論

1. **UID 不同（1006 vs 1003）是新的關鍵問題。** NFS `sec=sys` 以數字 UID 判斷權限：DGM 服務寫的檔（擁有者 1006、權限 644）在 DGX 的 n102968（1003）眼中是「別人的檔」，只能靠群組權限。再加上 umask 0022，DGX **無法修改 DGM 寫的任何檔**，包括 SQLite、判讀資料、鎖檔（NFS 上的 `flock` 會轉成需要寫入權限的 POSIX 鎖，鎖檔不可寫就拿不到鎖）。`session_secret`、`secrets.env` 是 0600，DGX 連讀都不行，服務會啟動失敗。
   - **建議：請管理者把兩台的 n102968 改成同一個 UID**（例如 DGX 改成 1006，要先確認 1006 在 DGX 沒人用，再 chown DGX 上 n102968 的檔案）。這是最乾淨的做法。
   - 無法統一時：兩台服務都設 `UMask=0002`、搬移後 `chmod -R g+w`、目錄加 setgid，0600 的檔改 0640 或由 env 提供，所有建立檔案的地方都不能用 0600。比較容易漏。
2. **方案 A 可行（兩台都有 sudo）**，建議做成**雙向**：
   - DGX：`/home/datalake_Intermediate` ← bind `/datalake_Intermediate`；`/home/datalake_Raw` ← bind `/datalake_Raw/datalake_Raw`。
   - DGM（選做）：`/datalake_Intermediate` ← bind `/home/datalake_Intermediate`；另外掛 `/ifs/Genomics/Raw` 到 `/datalake_Raw`。DGX 二級產生的檔案裡寫的是 `/datalake_*` 路徑，DGM 也能直接讀，DGM 也就看得到 Reanalysis。
   - 平台內部一律使用 `/home/datalake_*`（既有資料都是這種寫法）。在 DGX 上送給 Nextflow／容器的路徑（samplesheet、`--out_dir`）要換成 `/datalake_*`，或在容器 bind 加上 `/home/datalake_*`，因為 `dgx` profile 只 bind `/datalake_*`。
3. **建議 DGM 的 Intermediate 改用 NFS v4.2 掛載**（DGM 的 Raw 已經是 v4.2，表示伺服器支援）。兩台用同一種協定，鎖的行為比較一致；改掛載要停服務，屬於管理操作。之後仍要用兩台同時鎖同一個檔的測試確認。
4. **搬移量約 700G**，以 NFS 寫入速度估計要數小時，可以先在服務照常運作時 rsync 一輪，停機後再 rsync 一次差異。
5. **三級程式**：可以考慮只留一份放在 datalake，兩台共用，profile 分 `dgm`／`dgx`。前提是兩個 profile 裡的 reference 路徑各自正確（DGM 指本機 `/home/pipeline/reference`，DGX 指 datalake 那份）。合併前先在 DGM 上比對兩份完整目錄。

## 0.2 第二輪盤點結果（2026-11-30）

| 項目 | 結果 | 影響／決定 |
|---|---|---|
| DGM 服務 | `User=n102968`，venv 在 **repo 裡** `NGS-UI/.venv`（Python 3.12），unit 直接寫 `NGS_UI_HOME=/home/n102968/NGS_UI`、EMR client id，drop-in 有 `nf_work` 掛載檢查 | venv 不搬（路徑寫死在 venv 內），兩台各建新的 venv；EMR client id 改放主機設定檔或 `secrets.env`，不要留在 unit 裡 |
| UID 1003 | DGM 上是**另一個帳號** `n159488_backup`；DGX 上是 n102968；**1006 在 DGX 沒人用** | 統一 UID 只能把 DGX 的 n102968 改成 1006（DGM 的 1003 已被占用） |
| DGX sudo | 需要密碼（在 sudo 群組） | 有密碼就能做 bind mount、改 UID、裝 systemd 服務 |
| 權限現況 | `data/` 裡 `session_secret`、`categories.json`、`prs_config.json`、`sample_file_index.sqlite` 是 0600，其餘 0644；SQLite 有 `-shm`／`-wal`（WAL 模式） | 證實第 0.1 節第 1 點：不先處理 UID／權限，DGX 讀不到也寫不了 |
| 跨主機擁有者 | DGX 寫的二級輸出（如 `WES_rerun_*`）在 DGM 顯示擁有者 1003、多為 755；DGM 寫的三級輸出在 DGX 顯示 1006、755 | 目前兩邊都只是「讀對方的檔」所以沒出問題；一旦要互相寫就會卡住 |
| 三級程式差異 | 兩份只差 Pangolin 快取（DGM 11/21 部署）：`modules/snv_annotation.nf`、config 的 `pangolin_cache_db` 一行、`scripts/pangolin_cache.py`；其餘只有 log 與 `__pycache__` | DGX 版補裝 Pangolin 快取後兩份即一致。DGX 的 `tertiary_code` 擁有者是 n101569、權限 755，**n102968 不能直接改**，要找 pipeline 維護者（n101569）或請他開群組寫入 |
| dgm profile | `ref_dir=/home/pipeline/reference/hg38`、`sif_dir=/home/pipeline/nextflow_containers`、容器 `--bind /home` | DGM 容器本來就看得到整個 `/home`（含 `/home/datalake_*`） |
| DGX reference | `/datalake_Intermediate/pipeline/reference/hg38/tertiary/` 有 annotsv_annotations、clingen、clinvar、dbnsfp、gnomad_mito、loftee、mitomap、omim、pangolin、pharmcat、strchive、vep_cache | 三級需要的子目錄都在；**版本是否與 DGM 那份相同仍要比對**（尤其 ClinVar 2026-07-20 與 dbNSFP 5.3a） |
| DGX 工具 | 環境腳本提供 nextflow（`/opt/nextflow`）與 java 17；pigz、redis 仍缺 | pigz 在平台內都有 gzip 替代，可不裝；Exomiser 14／LIRICAL 2.2 需要 Java 17，可用；Redis 需另裝（或 DGX 先不開 Exomiser／LIRICAL） |
| DGX `/home` | 本機 879G、剩 304G，root 擁有 | 可以建 `/home/datalake_Intermediate`、`/home/datalake_Raw` 當 bind mount 掛載點 |
| biotools 細項 | genebe 117G、gpn_star 110G、hg38_gnomad41_genome.txt 96G、spliceai 92G、exomiser 81G、inhouse_af 62G、dbnsfp 47G、gpn_msa 35G、AnnotSV 32G，其餘 < 10G | `hg38_gnomad41_genome.txt`（只有舊轉檔腳本用）與 `biotools/dbnsfp`（只有已退役的 `annotate_extra_vep.py` 用）**不必搬**；實際要搬約 **550G** |

### 0.2.1 UID 統一的建議做法（尚未執行）

1. 先在 DGX 列出 datalake 上擁有者為 1003 的檔案（大概就是 DGX 二級輸出、launch、staging），並確認 DGM 的 `n159488_backup` 沒有在 datalake 寫過東西（兩台看到的是同一個數字，分不出是誰寫的）。
2. **改 UID 之前**，用 DGX 的 n102968（仍是 1003、仍是擁有者）把自己在 datalake 上的檔案改成群組可寫：`chmod -R g+rwX`，目錄加 setgid。Isilon 通常會把 root 降權，所以這一步用擁有者自己做，不靠 root。
3. 停掉 DGX 上 n102968 的所有程序（含二級的 tmux），`sudo usermod -u 1006 n102968`（會順便改 DGX 本機 home 裡的檔案），再處理 `/raid/DGM/work` 等本機目錄中擁有者為 1003 的檔案。
4. 兩台的服務都設 `UMask=0002`；datalake 上的 NGS_UI 目錄設群組 `dgm_nckuh` 並加 setgid。之後兩台寫的檔都是 1006／1002，兩邊都能改。

不改 UID 的替代做法：只做第 2、4 步，並把平台內所有寫成 0600 的檔案改成 0640／0660。可行但要逐一改程式，日後新增功能也要記得。

### 0.2.2 三級在 DGX 的兩個細節

- **容器看不到 `/home/datalake_*`**：DGX 用 bind mount 補出 `/home/datalake_*` 後，平台內部路徑都是 `/home/...`，但 `dgx` profile 的容器只 bind `/datalake_*`。NGS-UI 在 DGX 產生的 Nextflow 工作設定（`tertiary_workspace.nextflow_config()` 已經會追加 bind）要多加 `--bind /home/datalake_Intermediate --bind /home/datalake_Raw`，或 samplesheet／`--out_dir` 改寫成 `/datalake_*`。前者改動小，建議採用。
- **Pangolin 快取**：快取是 WAL 模式的 SQLite。DGX 版若照 config 預設放在 `${ref_dir}/tertiary/pangolin/cache/`，就會落在 NFS 上，最多 6 個 GPU task 同時寫，有損壞風險。建議 DGX 的快取放本機 `/raid`，由 NGS-UI 啟動 DGX 三級時以 `--pangolin_cache_db` 指定，第一次可複製 DGM 的快取檔當起點。兩台 GPU 不同，浮點結果可能有極小差異（8/3 以前的輸出就曾有這種衝突），之後用 `pangolin_cache.py compare` 抽查。

## 0.3 使用者決定（2026-11-30）

| 項目 | 決定 |
|---|---|
| DGX n102968 UID | 可以改成 1006（依第 0.2.1 節順序） |
| DGX 版三級程式 | 使用者有 sudo，自行補裝 Pangolin 快取。注意：datalake 若把 root 降權，`sudo` 直接寫 n101569 的檔案會被拒；可改用 `sudo -u n101569` 以擁有者身分執行 `apply_to_pipeline.py --install`（會留 `.bak-時間` 備份），並先告知 pipeline 維護者 |
| HIS／EMR | DGX 連不到 → DGX 的 `NGS_UI_EMR_CLIENT_ID` 留空，EMR／GC 紀錄按鈕停用 |
| 角色 | **判讀與三級：DGM 為主、DGX 備援。二級：DGX 為主。** |

### 0.3.1 依此調整的架構

**同一時間只有一台跑完整 NGS-UI（主／備援）**。這樣第 5 節大部分「兩台同時跑」的問題（另一台誤判 job 失敗、跨主機取消、跨主機鎖）就不必先處理。仍要做的保護：

- **防止兩台同時啟動**：共用的 `data/active_host.json` 記錄目前主機、啟動時間與每分鐘更新的 heartbeat。另一台啟動時若看到 heartbeat 仍新，就拒絕啟動（或只開唯讀），除非明確指定接手（DGM 當機時切到 DGX）。
- **job 記錄主機名稱**：接手時，另一台主機上未完成的 job 標成「在 DGM／DGX 上中斷」，不用 PID 判斷，也不送終止訊號。
- **SQLite 改 DELETE 模式**、**UID 統一** 仍是必要（資料放在 NFS 上，與幾台同時跑無關）。

**二級「DGX 為主」但判讀服務在 DGM**：二級要在 DGX 執行，DGX 的 NGS-UI 平常卻不開。三種做法：

| 做法 | 說明 | 評估 |
|---|---|---|
| A. 維持現狀 | DGM 產生指令，複製貼到 DGX 的 tmux | 不用改，但要手動操作 |
| B. DGM 透過 ssh 啟動（建議） | DGM 服務帳號設好免密碼 ssh 金鑰到 DGX，按「啟動」後 DGM 執行 `ssh dgx2 tmux new -d ...`，跑的仍是現在產生的同一段 shell；清理也同樣透過 ssh 執行。程式碼已在 datalake，DGX 直接用 repo 裡的 QC 腳本與 guard，不必再複製 | 只有一台服務，不需處理同時運作；需要 ssh 金鑰，DGX 只開放 ssh |
| C. DGX 另開「只有二級」的小服務 | DGX 跑一個只開二級頁面的 NGS-UI | 兩個服務同時寫 `data/`（二級索引、job），又回到同時運作的問題，不建議 |

DGX 當備援時（DGM 停機），在 DGX 上就直接本機啟動二級，不經 ssh。

## 0.4 第三輪盤點結果與決定（2026-11-30）

- **dgx profile**：`ref_dir=/datalake_Intermediate/pipeline/reference/hg38`、`sif_dir=/datalake_Intermediate/pipeline/nextflow_containers`，容器 bind `/datalake_Intermediate,/datalake_Raw,/raid`，Pangolin 用 GPU 並以 `gpu_lock.sh` 搶卡。確認第 0.2.2 節：容器看不到 `/home/datalake_*`，NGS-UI 在 DGX 要補 bind。
- **reference 不一致（新的阻擋項目）**：DGM 的 `tertiary/` 有 100 個檔，DGX 只有 37 個。DGX 缺 **dbNSFP 4.9c**（非 Research-only 的預設版本）與 **gnomAD v4.1 genome sites VCF**（每條染色體一個，數十 GB）；diff 只看了前 40 行，還有未列出的差異。若 pipeline 預設模式會用到這些檔案，DGX 跑三級會失敗或缺欄位。要先看完整差異與兩份 config 實際引用哪些檔，再決定補齊（從 DGM 複製，數百 GB）或 DGX 只跑 Research-only（`--academic_dbnsfp true`）。
- **vep_cache**：兩台都是 `115_GRCh38`。
- **擁有者 1003 的檔案**：全部是 DGX 二級輸出（`nextflow_output/*` 各批次）與 `nextflow_launch`。`n159488_backup` 自 2024-12 起沒有登入紀錄，可以視為這些檔都是 DGX n102968 寫的。
- **8765**：使用者電腦連得到 DGX 的 8765。
- **二級**：決定改成 **DGM 透過 ssh 直接在 DGX 啟動**（第 0.3.1 節做法 B）。

### 0.4.1 DGX 改 UID 的完整步驟（使用者執行，尚未執行）

**限制**：`usermod` 不能改正在使用中的帳號。用 n102968 自己 ssh 登入再 `sudo usermod` 會失敗（自己的登入程序也算）。需要另一個有 sudo 的帳號登入 DGX 執行，或由管理者執行。

1. 確認 DGX 上沒有 n102968 的二級工作：`ps -u n102968`、`tmux ls`。
2. **仍是 1003 時**，由 n102968 自己把 datalake 上自己的檔案改成群組可寫（擁有者才能改權限；datalake 會把 root 降權，之後就沒人能改了）。範圍：`nextflow_output` 中自己的批次、`nextflow_launch`、`nextflow_samplesheet_staging` 中自己的檔。目錄加 `g+rwxs`、檔案加 `g+rw`。BAM 等大檔只改權限、不改內容，但檔案數多，NFS 上會跑一段時間。
3. 登出 n102968 的所有連線，用另一個管理帳號執行 `sudo usermod -u 1006 n102968`。這會一併改 DGX 本機 `/home/n102968` 裡的擁有者（含 `~/bin` 的 bcftools）。
4. 本機其他地方擁有者還是 1003 的檔：`sudo find / /raid -xdev -uid 1003`，逐一確認後 `chown -h 1006`（`/raid/DGM/work`、`/tmp/nxf_gpu_locks`、crontab 等）。`-xdev` 確保不會進到 datalake。
5. 驗證：DGX 上 `id n102968` 顯示 1006；在 datalake 建一個測試檔，DGM 上 `ls -ln` 顯示 1006；DGX 能讀 DGM 寫的 0600 檔（例如 `session_secret`，只用 `wc -c` 確認讀得到，不要印內容）。

改完後 datalake 上舊的 1003 檔案擁有者不變，靠群組權限讀寫與刪除；只有「改權限、改時間」這類擁有者限定的動作做不了。之後若要清乾淨，請 datalake 管理者在儲存端把 1003 改成 1006。

**0-1a 檢查結果（2026-11-30）**：1006 在 DGX 沒人用；沒有 crontab；有一個 11/13 的 tmux `ngs2_WES_25WE_re`（二級已結束、只剩互動 shell）與長駐的 `systemd --user`（84 天），改 UID 前都要結束（由管理者 `loginctl terminate-user n102968`）。擁有者 1003 的地方除了 `pipeline/nextflow_output`（78,489 筆，掃一次 96 秒）與 `pipeline/nextflow_launch`（878 筆），還有 **`/datalake_Intermediate/n102968`**（DRAGEN 資料，也是三級 VCF 搜尋根目錄之一），0-1b 要一併處理。執行 `usermod` 的人不必是使用者本人，請 DGX 上另一位 sudo 帳號持有人代為執行即可。

**0-1b 結果（2026-11-30）**：`nextflow_output`（793 秒）、`nextflow_launch`、`nextflow_samplesheet_staging`、`/datalake_Intermediate/n102968` 中擁有者 1003 的檔案與資料夾，改完後「不是群組可寫」的數量皆為 0。部分檔案（如 `260610_WES/26WE0085`）chmod 回 `Operation not permitted`，但這些檔案本來就已群組可寫；0-1e 會以實際寫入權限測試再確認。另發現 `/datalake_Intermediate/n159488/nextflow_launch` 擁有者也是 1003（非 NGS-UI 使用的目錄，不處理）。tmux `ngs2_WES_25WE_re` 已確認二級與 QC 完成（PASS=202）。`Linger=no`。

**0-1c 結果（2026-11-30）**：由 DGX 另一位 sudo 帳號持有人執行。n102968 已無程序；`usermod` 後 DGX 上 `id n102968` 為 uid 1006；DGX 本機（`/`、`/raid`）擁有者 1003 的 50,467,281 筆（主要是 `/raid/DGM/work`）全部改為 1006，耗時約 63 分鐘，剩餘 0。

**0-1e 驗證（2026-11-30）：通過。** DGX `id` 為 1006、家目錄 1006；DGX 在 datalake 建的 0600 檔，DGM 讀得到也刪得掉（兩台 UID 一致）；舊 1003 批次資料夾可新增／刪除檔案。0-1b 的 chmod 錯誤是指令的 `-o` 優先順序寫錯，使檔案分支對所有擁有者的檔案都試著 chmod；非擁有者的 chmod 一律被拒（`Operation not permitted`），所以實際只改到 1003 的檔案，沒有副作用（出錯的兩個檔擁有者是 1004，本來就群組可寫）。**0-1 完成。**

**0-2 結果（2026-11-30）：完成。** DGX `/etc/fstab` 已備份（`/etc/fstab.bak-20261130-100829`）並加入兩行 bind mount（`nofail`、`x-systemd.requires-mounts-for`），`findmnt --verify` 無錯誤，已掛上。DGX 的 `/home/datalake_Intermediate/pipeline`（inode 8179832272）與 `/home/datalake_Raw/Novaseq`（inode 7893029563）與 DGM 同路徑 inode 相同。DGX `/etc/fstab` 另有一行既有的 `/mnt/storage`（`/ifs/dgx2-3463-AIFS`，NFS v3），與本案無關。

**0-3b 結果（2026-11-30）**：以 n101569（兩台皆 uid 1002）預覽 DGX 版三級程式改動，只有預期兩處（`nextflow_tertiary.config` 加 `pangolin_cache_db = "/raid/DGM/pangolin_cache/pangolin_scores.sqlite"`；`modules/snv_annotation.nf` 的 PANGOLIN_SCORE 換成快取版，含移除 `params.containsKey`）。DGM 快取（148,767 筆）以 SQLite 備份快照到 `reference/hg38/tertiary/pangolin/cache_seed_from_dgm.sqlite`。Somatic reference 7 檔（3.2G）已複製到 `/datalake_Intermediate/pipeline/reference/hg38/tertiary/somatic/`。兩台 `gencode.v47.annotation.db`（446,103,552）與 `Homo_sapiens_assembly38.fasta`（3,249,912,778）大小相同，DGM 快取的分區在 DGX 可直接沿用（另需 dgx profile 的 `pangolin_sif` 與 DGM 相同）。gnomAD genome VCF 確認未被三級使用，DGX 不需要。

**0-3c 結果（2026-11-30）：完成。** 以 n101569 身分安裝到 `/datalake_Intermediate/pipeline/tertiary_code`（備份 `modules/snv_annotation.nf.bak-20261130-102736`、`nextflow_tertiary.config.bak-20261130-102736`，還原方式為以 `cp -p` 複製回原檔）。DGX 版 `snv_annotation.nf` 與 DGM 版完全相同；兩份 config 只差 `pangolin_cache_db`（DGX 為 `/raid/DGM/pangolin_cache/pangolin_scores.sqlite`）；dgx profile 容器為 `pangolin_cu121_1.0.0.sif`，與 DGM 相同。DGX `/raid/DGM/pangolin_cache`（n101569:dgm_nckuh、2775）內的快取 integrity ok、148,767 筆，分區與 DGM 相同，`-wal`／`-shm` 沿用 664。datalake 上的暫存起點檔已刪除。**0-3 完成。**

**0-4a 檢查（2026-11-30）**：DGX 系統 Python 3.10.6 沒有 `ensurepip`（不能直接 `python3 -m venv`），系統 pip 22.0.2，glibc 2.35；DGM venv 為 Python 3.12.3、numpy 2.5.5、polars 1.42.1（numpy 2.3 起已不支援 Python 3.10）。**決定**：不用 DGX 系統 Python，改用 python-build-standalone 的 Python 3.12（只需 glibc 2.17，自帶 venv／ensurepip），放在 datalake `/home/datalake_Intermediate/pipeline/NGS_UI/python3.12`，venv 放 `/home/datalake_Intermediate/pipeline/NGS_UI/venv`，套件版本完全照 DGM（pip freeze 當 constraints），只下載 manylinux ≤ 2.35 的 wheel。因為兩台看到同一個絕對路徑，這套環境 DGM 之後也能直接用（階段 1 再決定 DGM 用它或保留本機 venv；放 NFS 上啟動會稍慢）。

**0-4b 結果（2026-11-30）**：在 DGM 下載到 `/home/datalake_Intermediate/pipeline/NGS_UI/_setup/`：`cpython-3.12.16+20261124-x86_64-unknown-linux-gnu-install_only.tar.gz`（SHA256 已核對）、依 DGM `pip freeze` 版本下載的 38 個 wheel（120M，numpy 2.5.5、polars 1.42.1 等，含測試用 pytest／httpx）、`constraints-dgm.txt`、`requirements.txt`。

**0-4c 結果（2026-11-30）：完成。** DGX 上以 `/home/datalake_Intermediate/pipeline/NGS_UI/python3.12`（Python 3.12.16、SQLite 3.54.1）建立 `NGS_UI/venv`，離線安裝 38 個套件，30 個平台套件版本與 DGM 完全相同（其餘 8 個為測試工具）。後端測試 1500 通過、18 略過、12 失敗：10 個是 `test_disease_picks` 需要 `node`（DGX 沒有 node；平台執行時不需要 node，只有這個測試用到），另 2 個（`test_prepare_wes_prefix_reruns`、`test_secondary_findings_scope`）在其他環境同樣失敗，與主機無關。**0-4 完成。**

**0-6a 檢查（2026-11-30）**：DGM `/etc/fstab` 第 18 行 `vers=3,rsize=131072,wsize=524288,hard,proto=tcp,timeo=600,retrans=2`（Raw 為 `defaults`，已協商成 4.2）；systemd 掛載單元 `home-datalake_Intermediate.mount`，沒有 autofs、沒有子掛載或以它為來源的 bind mount；當下沒有程序在用（`fuser` 只有 kernel），沒有 Nextflow／三級工作。試以 v4.2 唯讀另外掛到 `/mnt/v4test` 成功：擁有者顯示數字（1002、1003、1006）、`pipeline` inode 8179832272 相同，試掛已卸載。

**0-6b 結果（2026-11-30）：完成。** DGM `/etc/fstab` 備份為 `/etc/fstab.bak-20261130-143932`，第 18 行改為 `vers=4.2,hard,proto=tcp,timeo=600,retrans=2`（rsize／wsize 協商為 1 MB）；停 NGS-UI → 卸載 → 重新掛載 → 開回，`pipeline` inode 不變、擁有者正確。`findmnt --verify` 的兩個警告（`/swap.img`、daemon-reload 前的提示）與本次無關。**跨主機鎖測試通過**：DGM 持有鎖時 DGX 的 `fcntl.lockf`（SQLite 使用）與 `fcntl.flock`（平台鎖檔使用）都被擋住，釋放後可取得。兩台現在都以 NFS v4.2 掛載同一份 datalake。

**0-6c 補正：寫入大小（2026-11-30）。** 0-6b 沒有指定 rsize／wsize，DGM 協商成 1 MB（`wsize=1048576`），之後從 DGM 寫 ≥1 MB 的檔案都在 close／fsync 時回 EIO、檔案大小 0（512 KB 以下正常）；DGX 協商成 `wsize=1047532`（連到 Isilon 另一節點 10.11.34.43）則正常。搬家 `--copy` 第一次因此在 `NGS-UI/.git/objects/pack/*.pack`（3 MB）失敗。修正：DGM fstab 第 18 行改為 `vers=4.2,rsize=524288,wsize=524288,hard,proto=tcp,timeo=600,retrans=2`（與原 v3 的 wsize 相同；備份 `/etc/fstab.bak-20261130-225225`），停服務、重新掛載後 512 KB／1 MB／8 MB／64 MB 寫入全部成功。影響範圍：14:39–22:52 間三級分析沒有執行（最新三級工作為 11/26），`tertiary_output` 只有 `_index.json`（149 KB）被改寫、沒有 0 byte 檔、服務記錄沒有 I/O 錯誤。**之後任何主機改 datalake 掛載，都要明確寫 rsize／wsize，並以 ≥1 MB 的 `dd … conv=fsync` 測試寫入。**

**0-6d 補記：v4.2 開小檔較慢（2026-11-30）。** v4.2 每次開檔都要 OPEN／CLOSE 往返（DGM 實測 OPEN 4.2 ms、CLOSE 2.3 ms），v3 可靠屬性快取省掉。同樣對 1,200 個個案資料夾各開一個小檔並列出 `03_acmg`：v4.2 第一次 4.3 秒、第二次 2.7 秒；v3 第一次 9.2 秒、第二次 0.8 秒。因此一次開數千個小檔的功能在 v4.2 下明顯變慢：v10.88 修了表徵載入，v10.90 修了主畫面個案清單（原 20 秒）與分類清單。搬家後 `NGS_UI_HOME` 也在 NFS 上，之後若發現其他頁面變慢，先看是否逐案開檔，改成先 stat、有變動才讀。

**0-6e 補記：複製時平台卡住（2026-12-01）。** 第一次 `--copy`（不限速）時平台卡住：rsync 寫入的資料在記憶體累積到 18 GB 待寫（`/proc/meminfo` Writeback），平台的執行緒都卡在 `rpc_wait_bit_killable`（NFS 讀取排在這 18 GB 寫入後面）；rsync 停在 D 狀態、`pkill` 無效，期間曾有 15 秒完全沒有 WRITE 完成，約 15 分鐘後才寫完、平台恢復。改法：`migrate_ngs_ui_home.py --copy` 預設限速 50 MB/s（`--bwlimit MB` 可調、0＝不限；`--final` 時服務已停，預設不限速）。可另外把複製目標經另一個 Isilon 節點（DGX 用的 10.11.34.43）臨時掛載在 `/mnt/ngsui_copy`，讓複製與平台各用一條 NFS 連線；同一個 export，寫入的就是同一份資料。複製時用 `grep Writeback /proc/meminfo` 監看，若持續超過 1–2 GB 就降低限速。

**0-6f 阻礙：DGM 網路卡只有 100 Mb/s（2026-12-02）。** 經 .43 的第二個掛載複製時，待寫資料仍停在約 20 GB、30 秒只完成 673 次 WRITE（約 11 MB/s）。檢查發現 DGM 到 Isilon 走 `enp1s0`（經 192.168.84.253 路由），`ethtool` 顯示 **Speed 100Mb/s**，上限約 11–12 MB/s，與實測一致；TCP 沒有重傳（30 秒 0 次），所以不是封包遺失，而是頻寬滿了。限速 50 MB/s 高於連線上限，所以待寫資料照樣累積。影響：搬家 `--copy` 約 510 GB 要 13 小時以上且會占滿平台的網路；更重要的是 `NGS_UI_HOME` 搬到 datalake 後，GeneBe（44 GB SQLite）、gnomAD、dbNSFP 等都要經這條 100 Mb/s 讀取，三級後處理與平台會非常慢。**階段 1 切換前必須先把 DGM 對外連線恢復到 1 Gb/s 以上**（查網路卡協商、網路線、交換器埠設定），之後再繼續 `--copy`。
核心記錄（`journalctl -k`）：2026-12-01 03:39:07 UTC（台北 11:39）連線為 1000 Mbps，03:40:24 斷線，25 秒後以 100 Mbps 恢復並記 `Link Speed was downgraded by SmartSpeed`（igb 在 1 Gb/s 建不起連線時自動降速，通常是網路線或接頭只剩兩對線可用，或交換器埠問題）；錯誤計數皆為 0。所以 11/30 量到的平台變慢（個案清單 20 秒）發生在降速之前，仍是 NFS v4.2 開檔的問題；12/01 複製時平台卡住則是在降速之後。
2026-12-02 01:55 UTC（台北 09:55）以 `ethtool -r enp1s0` 重新協商，再次以 100 Mbps 連上並記 `downgraded by SmartSpeed`（ssh 中斷數分鐘；服務、datalake 掛載正常，複製殘留的待寫資料寫完）。確認不是暫時性問題，需現場檢查網路線／接頭／交換器埠（或改接 eno1），已請使用者轉資訊室。搬家暫停到恢復 1 Gb/s。
使用者確認 12/01 11:39–11:40 機房施工、搬動過 DGM 主機，降速應與搬動時的網路線／接頭／接點有關；現場依序檢查：重新插緊兩端 → 換一條確定良好的 Cat5e／Cat6 短線直接接交換器（避開轉接頭、牆面資訊插座）→ 換交換器埠 → 改用 eno1，每步以 `journalctl -k` 看是否出現 `Link is Up 1000 Mbps` 且沒有 SmartSpeed。
**2026-12-02 現場處理後 `enp1s0` 恢復 1000 Mb/s**；搬家 `--copy` 改用預設目標路徑、`--bwlimit 60` 繼續。
**0-6g DGM 再次搬動後檢查（2026-12-14，開機 45 分鐘、load 7）**：`enp1s0` 1000 Mb/s 全雙工，7 天內只有開機時一次 `Link is Up 1000 Mbps`、沒有 SmartSpeed；掛載仍為 `vers=4.2,rsize/wsize=524288`；網卡錯誤計數皆為 0，`read_ahead_kb` 128。`dd` 2 GB（寫入 `conv=fsync`、讀取前 drop_caches）：DGM 寫 42.4／40.9 MB/s、讀 22.6／20.7 MB/s；DGX 同時段寫 117 MB/s、讀 43.0 MB/s。測試時 DGM 有 9 個 cyrius（讀 datalake BAM）與 `build_engine_results.py --all --force` 在跑；一次寫＋讀測試期間 TCP 重傳由 312 增至 5,601（12/02 診斷時 30 秒 0 次）。兩台讀取都慢，推測與 readahead 128 KB 有關；DGM 寫入只有 DGX 的三分之一，需在空閒時重測並確認重傳是否來自其他工作。
**第一次 `--copy` 完成（2026-12-02）**：實際以 `--bwlimit 30` 執行，309 分鐘、共 546 GB、46,323 個檔案，平台照常使用。下一步：停機前再跑一次 `--copy` 補差異，然後依步驟 4–8 停機切換。biotools 先照 B1 放 datalake；若切換後第一批三級的後處理（尤其 GeneBe）明顯變慢，可在 `hosts/dgm.env` 暫設 `NGS_UI_BIOTOOLS_DIR=/home/n102968/NGS_UI/biotools`（舊目錄仍在）改讀本機，再評估 B2。
**階段 1 切換完成（2026-12-02 13:39 UTC，台北 21:39）**：停服務與三個排程 → `--final`（第一次因 Exomiser H2 `*.mv.db` 被 SQLite quick_check 誤判、`NGS_UI_VENV_PYTHON` 被列為舊路徑而未寫標記，修正工具後重跑：差異 0、修改時間調整 0、SQLite all ok，22 分鐘）→ `data/prs_config.json` 的 biotools 路徑改到 datalake（備份 `prs_config.json.bak-premove`）→ 從新 repo `install_ngs_ui_service.py --host dgm --timers --install`（7 個 unit 備份 `*.bak-20261202-133906`）→ 啟動。確認：web／worker active，cwd 與 `NGS_UI_HOME` 為 `/home/datalake_Intermediate/pipeline/NGS_UI`，`NGS_UI_TERTIARY_NF_WORK_ROOT` 仍為本機 nf_work，三個排程有下次執行時間，啟動 log 無錯誤。之後：`git pull` 改在新 repo 執行；主機設定改編輯 `/home/datalake_Intermediate/pipeline/NGS_UI/hosts/dgm.env`；舊目錄 `/home/n102968/NGS_UI` 保留作回退與本機 `.venv`／nf_work，觀察一段時間再清理（含 `NGS_UI/_setup/`）。待確認：瀏覽器實測、第一批三級後處理時間（B1）。
**第一批三級（2026-12-03，1 例 WES 23WE0053，Nextflow 全部 cached）**：完成，但後處理 1,928 秒（約 32 分鐘），本機時期 1 例 WES 約 710 秒。分步（秒，括號為本機預設值）：clinvar-latest 163（約 31）、genebe 476（約 330）、spliceai 245（約 108）、litvar2 251（約 30）、gpn-prefetch 411（約 164）、acmg-engine 327（約 3，但規則與參考表 11/20 後已增加，不能全算在 NFS）；giab、院內 AF、MANE 幾乎不變。慢的都是大量查詢 biotools 裡 SQLite／tabix／parquet 的步驟。推測主因：NFS 上 SQLite 每次查詢都要加檔案鎖，Linux NFS 用戶端加鎖時會丟掉該檔的快取，查詢一直重讀網路。另：發布後 `[acmg-recurrence] update failed: database is locked`——`acmg_wes_recurrence.sqlite` 從本機帶來 WAL 模式，web 長駐唯讀連線使寫入端無法切換成 DELETE；已修正為不中斷（v10.89 補充），並以 `scripts/sqlite_journal_modes.py --convert` 在停機時轉換，再 `update_wes_recurrence.py --sample 23WE0053-nckuh` 補回。下一步：先把 `NGS_UI_BIOTOOLS_DIR` 指回本機 `/home/n102968/NGS_UI/biotools`（先把 datalake biotools 新增的 GeneBe API 快取同步回本機），同一例重跑比較；若回到約 12 分鐘，就維持本機 biotools，另評估參考資料庫以唯讀 immutable 開啟後 B1 是否可行。

**階段 0 主機準備全部完成（2026-11-30）**：0-1 UID 統一、0-2 DGX bind mount、0-3 DGX Pangolin 快取與 Somatic reference、0-4 DGX Python 3.12 環境（`NGS_UI/python3.12`、`NGS_UI/venv`）、0-5 DGM→DGX ssh 金鑰、0-6 DGM 改 NFS v4.2。未做：DGM 端反向補 `/datalake_*` 路徑（第 0.1 節第 2 點，選做，目前不需要）；`NGS_UI/_setup/`（安裝檔與測試用程式快照）待階段 1 結束後清除。

### 0.4.2 二級透過 ssh 啟動的需求

- DGM 服務帳號（n102968）建一把**只給這個用途**的 ssh 金鑰（無密碼），公鑰放 DGX `~/.ssh/authorized_keys`，加 `from="192.168.84.91"` 限制來源。
- NGS-UI 按「啟動」時執行 `ssh dgx2 'tmux new -d -s ngs2_<batch> ...'`，tmux 內跑的仍是現在 `_launch_command()` 產生的那段 shell；QC 腳本與 guard 直接用 datalake 上 repo 的版本（DGX 路徑），不再複製到 `/tmp` 或 `${PIPELINE_CODE}`。
- 進度：NGS-UI 讀 `${OUT_DIR}/nextflow.log`、`pipeline_info/`，或 ssh 執行 `tmux has-session` 判斷是否還在跑。
- 「DGX2 清理」同樣透過 ssh 執行既有 guarded script。
- DGX 當備援（DGM 停機）時，同一功能改為本機直接執行，不經 ssh。

**0-5a／5b 結果（2026-11-30）**：DGM 金鑰 `~/.ssh/ngs_ui_dgx_ed25519`（ED25519，`SHA256:5pXF9JAQ…AiqU`，無密碼）。**5c（2026-11-30）**：DGM 以 `ssh-keyscan` 取得的 DGX 指紋與 DGX 本機一致，已在 DGM `known_hosts`；以新金鑰 `ssh -i ~/.ssh/ngs_ui_dgx_ed25519 -o IdentitiesOnly=yes -o BatchMode=yes n102968@10.11.33.75` 免密碼登入成功，DGX 看到的來源為 192.168.84.91，uid 1006，tmux／nextflow／`NGS_UI/venv` 皆在。**0-5 完成。**DGM 上 `dgx2` 這個名稱解析不到（沒有 `~/.ssh/config` 別名、不在 DNS），**NGS-UI 一律用 IP `10.11.33.75`**。DGM 連 DGX 的來源 IP 為 `192.168.84.91`；DGX `~/.ssh/authorized_keys` 已加入此公鑰，限制 `from="192.168.84.91"`、禁止 agent／port／X11 轉送。DGX 主機指紋 ED25519 `SHA256:USiygxCm8gk59AOK7bA7C3llyXoPgxrdeeYywux6fFI`。

## 0.5 第四輪盤點結果（2026-11-30）

- **同名檔案大小全部相同**（ClinVar 20260720、兩版 dbNSFP *_with_pknn、VEP cache、LOFTEE、AnnotSV 註解等），DGX 的三級 reference 與 DGM 一致。第 0.4 節「reference 不一致」的阻擋大致解除。
- **只在 DGM 的檔案**：
  - `dbnsfp/` 6 個：原始 `dbNSFP4.9c_grch38.gz`、gene 表、說明檔。config 用的是 `dbNSFP4.9c_with_pknn_grch38.gz`／`dbNSFP5.3a_with_pknn_grch38.gz`，兩台都有，所以這 6 個不影響三級。
  - `gnomad/` 48 個（gnomAD v4.1 genome sites VCF）：config 有 `gnomad_dir` 參數，但整個 `tertiary_code`（.nf／.config／.py／.sh）都沒有引用（2026-11-30 確認），**DGX 不需要**。
  - `pangolin/cache/pangolin_scores.sqlite`：預期中（只部署在 DGM）。
  - `somatic/` 7 個（約 3.3G，PON、af-only-gnomad、gene regions BED）：Somatic 分析用。DGX 備援要跑 Somatic 就要複製過去。
  - `strchive/strchive_thresholds.json`：0 bytes 的空檔，可忽略。
- DGX 有另一個 sudo 帳號，可以執行 `usermod`。

## 0.6 架構調整（2026-12-03，使用者決定）：biotools 移到本機 reference、datalake 改掛在 `/`

本節取代第 0.1 節第 2 點「平台內部一律使用 `/home/datalake_*`」與第 3 節的 biotools B1／B2 比較。
第 1–11 節其餘內容仍有效，但凡是提到 `/home/datalake_*` 為平台內部路徑、或 biotools 放在 `NGS_UI_HOME` 底下的地方，以本節為準。

### 0.6.1 起因與量測

切到 datalake 後的第一例 WES（23WE0053，Nextflow 全部 cached）：

| 後處理步驟 | biotools 在 datalake | biotools 改回 DGM 本機 |
|---|---|---|
| clinvar-latest | 163 秒 | 2 秒 |
| genebe | 476 秒 | 3 秒 |
| spliceai | 245 秒 | 31 秒 |
| litvar2 | 251 秒 | 3 秒 |
| gpn-prefetch | 411 秒 | 364 秒 |
| acmg-engine | 327 秒 | 127 秒 |
| **後處理合計** | **1,928 秒** | **577 秒** |

結論：
- 參考資料庫（SQLite、tabix、parquet）放在 NFS 會讓後處理慢 3 倍以上，**一律放各主機本機**，datalake 只放用來複製的母本。B1 不採用。
- gpn-prefetch 放本機也只快一點，瓶頸是 GPN-Star 逐條染色體掃描 parquet，之後另外優化。
- acmg-engine 仍有一部分時間花在讀 `data/` 裡的出現次數表與人工 ACMG 資料庫。這兩個是兩台共用、會被寫入的狀態，只能留在 datalake。
- `git pull` 變慢（repo 在 NFS）屬預期：每開關一次檔案都要經網路往返，平台只在啟動時載入程式，執行中不受影響。之後若要改成各主機各放一份 repo，要先把 custom panel 目錄（UI 會寫入 repo 內 `phenotype_data/custom_panels/`）移到 `NGS_UI_HOME`。

### 0.6.2 決定

1. **整個 biotools 搬到 `/home/pipeline/reference/hg38/ngs_ui/`**：工具與資料庫不再分開。Exomiser／LIRICAL 的 H2 資料庫、AnnotSV 註解同樣大量讀取，放本機也比較快。
   - `NGS_UI_BIOTOOLS_DIR` 的預設值改成這個路徑。
   - 程式裡寫死 `NGS_UI_HOME/biotools`、`~/NGS_UI/biotools` 的地方全部改成跟著 `NGS_UI_BIOTOOLS_DIR`。目前這些地方即使設了 env 仍讀舊位置。
2. **每台主機都用同一個路徑** `/home/pipeline/reference/hg38/`（pipeline 的 reference）加上 `ngs_ui/`（平台資料）。
   - 母本放在 `/datalake_Intermediate/pipeline/reference/hg38/`，結構相同。它也是目前 DGX `dgx` profile 的 `ref_dir`。
   - 另開 `ngs_ui/` 子目錄，不混進 `tertiary/`，原因有三：
     - 名稱會撞，例如 clinvar 與 clinvar_latest、gnomad。
     - 更新方式不同：`tertiary/` 跟 pipeline 版本綁定（ClinVar 固定 2026-07-20），`ngs_ui/` 由平台每週／每月更新。
     - 整包一起同步、比對版本比較單純。
3. **datalake 一律用 `/datalake_Intermediate`、`/datalake_Raw` 這兩個路徑**（掛在 `/` 下）。之後加入的 B200 與 DGX 一樣不連網、datalake 也掛在 `/`。
   - `/datalake_Raw` 是 Raw 的根目錄（`/ifs/Genomics/Raw`）。DGM 舊的 `/home/datalake_Raw/X` 對應 `/datalake_Raw/datalake_Raw/X`。
   - `NGS_UI_HOME` 改成 `/datalake_Intermediate/pipeline/NGS_UI`。
   - DGM／DGX 的 `/home/datalake_*` 先保留，觀察一段時間後再拆。
4. **只有 DGM 能上網**：
   - ClinVar 每週、LitVar2 每月、ACMG 參考表、ClinVar 病例表、院內 AF、GPN 等下載或建置，以及 GeneBe 線上查詢，都只在 DGM 做。
   - DGX／B200 透過 datalake 母本取得更新。它們查不到 GeneBe 線上 API 時照現行規則只會警告、照常完成。

### 0.6.3 目標配置

```
各主機本機（DGM、DGX、B200 路徑相同）
/home/pipeline/reference/hg38/
├── Homo_sapiens_assembly38.fasta …、tertiary/ …   ← pipeline（由 pipeline 維護者管理）
└── ngs_ui/                                       ← 原 biotools 全部內容（NGS_UI_BIOTOOLS_DIR）
    ├── genebe/ gpn_msa/ gpn_star/ spliceai/ litvar2/ clinvar_latest/ clinvar/
    ├── inhouse_af/ acmg_refs/ giab_stratification/ gnomad/ prs/ glnexus/
    ├── exomiser-cli-14.1.0/ lirical-cli-2.2.1/ AnnotSV/ genebe.sif
    └── MANE…summary.txt.gz、cds_combined.bed、gene_body.protein_coding.bed、gencode.v50…

datalake（所有主機都掛在 /datalake_Intermediate）
/datalake_Intermediate/pipeline/reference/hg38/   ← 母本（pipeline reference＋ngs_ui/），只用來複製
/datalake_Intermediate/pipeline/NGS_UI/           ← NGS_UI_HOME：repo、data、patient_*、OMIM、phenotype_data、hosts（兩台共用、會被寫入的狀態）
```

- **不搬、之後刪**：本機 biotools 裡的 `dbnsfp/`（47G，只有已退役的 `annotate_extra_vep.py` 用）、`hg38_gnomad41_genome.txt`（96G，只有舊轉檔腳本用）及其 `.idx`。
- **DGX**：本機沒有 `/home/pipeline`，`/home` 只剩約 304G。改在 `/raid` 建 `/raid/DGM/reference/hg38`，bind mount 到 `/home/pipeline/reference/hg38`，用 bind 不用 symlink。B200 依其磁碟比照辦理。
- **同步一律保留修改時間**（rsync `-a`）：各台檔案的大小／時間相同，review 與 ACMG 結果簽章（v10.89 起不看路徑）一致，個案在哪台開都不會重建。

### 0.6.4 執行步驟

依序做，每一步都可單獨回退。步驟 B、C 各需一次停機（約 10–20 分鐘）。

**步驟 A：程式修改（v10.97，2026-12-03 完成）**

- `backend/app/default_paths.py`：`NGS_UI_REF_DIR`（預設 `/home/pipeline/reference/hg38`）與 `NGS_UI_BIOTOOLS_DIR`（預設 `$NGS_UI_REF_DIR/ngs_ui`）。`config` 與所有原本寫死 `NGS_UI_HOME/biotools`、`~/NGS_UI/biotools` 的後端、腳本、shell 都改用它，env 仍可覆寫。
- 使用者決定省掉 biotools 的 AnnotSV（32G）：CNV rescue 改用 `annotsv_3.5.10.sif`（與三級相同）＋ pipeline `tertiary/annotsv_annotations`，`ANNOTSV_BIN` 仍可指定。relocate 不搬它。
- 使用者決定把 custom panel 移出 repo：UI 新增的 panel 寫到 `NGS_UI_HOME/custom_panels/`（含自己的 `panel_metadata.tsv`），程式附帶的仍在 repo，兩處都讀；另一台主機新增的 panel 30 秒內生效。`scripts/move_user_custom_panels.py` 搬移 repo 內既有的（預設預覽）。
- systemd 範本 `RequiresMountsFor` 加上 biotools 目錄（DGX 是 bind mount）。
- `scripts/ngs_ui_reference.py`（系統 python3，預設只預覽）：
  - `check`：列出各資源路徑與是否存在，以及 `hosts/*.env`、`data/prs_config.json`、`secrets.env`（只列變數名稱）中仍指向舊 biotools 的設定。沒有比對個案簽章，改在步驟 B 以 journal 確認沒有重建。
  - `relocate --from OLD --to NEW [--apply]`：同一檔案系統逐項 rename；要求服務與工作都停止；`dbnsfp`、`hg38_gnomad41_genome.txt*`、`gnomad`、`AnnotSV` 留在舊處；`data/prs_config.json` 內舊 biotools 路徑（本機舊位置與 `NGS_UI_HOME/biotools`）改寫並留 `.bak-relocate-*`；可 `--rollback --apply` 搬回。
  - `sync --push|--pull [--init] [--apply]`：只在名為 `ngs_ui/` 的目錄之間進行；目標沒有 `.ngs_ui_reference` 標記時要 `--init`。以 rsync `-a --delete --delete-excluded` 執行：
    - 不送、且從目標刪除：inhouse_af 建置目錄（只送發布的 VCF＋tbi）、`genebe/api_pending/`、`*.backup`、退役項目。
    - 兩端都保留、不送：`*.tmp`、`*.lock`、`-wal/-shm/-journal`。
    - `genebe_api_cache.sqlite` 另以 SQLite backup 快照並保留修改時間。
  - pull 時若有 NGS-UI 工作在跑會拒絕。
- 排程（push／pull timer）尚未做，等步驟 D 再加。

**步驟 B：DGM 整理 biotools（使用者執行）**

B-1：更新程式、刪除殘留（服務照常運作即可）。殘留的 74G 暫存檔來自 9/21 中斷的程序（PID 1494183）；先確認該程序已不存在再刪。datalake 那份若沒有該檔，`rm -f` 會略過。

```bash
cd /home/datalake_Intermediate/pipeline/NGS_UI/NGS-UI && git pull
ps -p 1494183 >/dev/null && echo "PID 1494183 still running: STOP" || for B in /home/n102968/NGS_UI/biotools /home/datalake_Intermediate/pipeline/NGS_UI/biotools; do rm -fv $B/genebe/.genebe_hg38.sqlite.1494183.tmp $B/genebe/genebe_hg38.tsv.gz.backup $B/genebe/genebe_hg38.tsv.gz.tbi.backup $B/inhouse_af/.inhouse_af_deploy.*; done
ls -ld /home/pipeline/reference/hg38 /home/datalake_Intermediate/pipeline/reference/hg38
```

B-2：停機搬移（約 5 分鐘，確認沒有工作在跑）。先預覽：

```bash
cd /home/datalake_Intermediate/pipeline/NGS_UI/NGS-UI
python3 scripts/ngs_ui_reference.py relocate --from /home/n102968/NGS_UI/biotools --to /home/pipeline/reference/hg38/ngs_ui
python3 scripts/move_user_custom_panels.py
```

確認預覽後執行：

```bash
bash <<'EOF'
set -e
cd /home/datalake_Intermediate/pipeline/NGS_UI/NGS-UI
sudo install -d -o n102968 -g dgm_nckuh -m 2775 /home/pipeline/reference/hg38/ngs_ui
sudo systemctl stop ngs-ui-file-index-update.timer ngs-ui-litvar2-update.timer ngs-ui-clinvar-update.timer
sudo systemctl stop ngs-ui ngs-ui-worker
python3 scripts/ngs_ui_reference.py relocate --from /home/n102968/NGS_UI/biotools --to /home/pipeline/reference/hg38/ngs_ui --apply
sed -i.bak-relocate '/^NGS_UI_BIOTOOLS_DIR=/d' /home/datalake_Intermediate/pipeline/NGS_UI/hosts/dgm.env
python3 scripts/move_user_custom_panels.py --apply
NGS_UI_HOST=dgm python3 scripts/ngs_ui_reference.py check
python3 scripts/install_ngs_ui_service.py --host dgm --timers --install
sudo systemctl start ngs-ui ngs-ui-worker
sudo systemctl start ngs-ui-file-index-update.timer ngs-ui-litvar2-update.timer ngs-ui-clinvar-update.timer
systemctl is-active ngs-ui ngs-ui-worker
EOF
```

- `check` 若仍列出 `OLD`，先停下處理再啟動（`set -e` 會在 check 回傳非 0 時停止，服務維持停止狀態）。
- installer 只會改 `RequiresMountsFor`。

B-3：驗證。
- 瀏覽器開一個舊個案，`journalctl -u ngs-ui --since "10 min ago" | grep -c rebuild_start` 應為 0。
- 開「輸入臨床表徵」確認既有 custom panel 都還在。
- 三級重跑 23WE0053，後處理約 577 秒。

B-4：建 datalake 母本（服務照常）。datalake 的 `NGS_UI/biotools` 是 12/2 的副本，同一個 NFS export 內改名即可，不必重新複製 400G。再 push 一次補差異，同時刪掉 AnnotSV、gnomad、inhouse 建置目錄：

```bash
D=/home/datalake_Intermediate/pipeline
mv $D/NGS_UI/biotools $D/reference/hg38/ngs_ui
cd $D/NGS_UI/NGS-UI
python3 scripts/ngs_ui_reference.py sync --push --master $D/reference/hg38/ngs_ui --init
python3 scripts/ngs_ui_reference.py sync --push --master $D/reference/hg38/ngs_ui --init --apply
```

`mv` 需要對 `reference/hg38` 有寫入權限（B-1 的 `ls -ld` 會顯示）；沒有的話請擁有者代為 mv，或改用 `sudo mv` 再 `chown -R`。

回退：

```bash
sudo systemctl stop ngs-ui ngs-ui-worker
python3 scripts/ngs_ui_reference.py relocate --to /home/pipeline/reference/hg38/ngs_ui --rollback --apply
```

再把 `hosts/dgm.env.bak-relocate` 複製回 `dgm.env`，然後啟動服務。custom panel 搬移不必回退：程式維持新版，會讀 `NGS_UI_HOME/custom_panels/`。

**步驟 B 結果（2026-12-03）**：B-1～B-3 完成。19 項 rename 到 `/home/pipeline/reference/hg38/ngs_ui`（退役 5 項留在舊目錄），`data/prs_config.json` 已改寫，`dgm.env` 的暫時覆寫已刪；custom panel 15 個檔與 11 列新 metadata，加上伺服器上改過報告名稱的 60 列（底線改空格、首字大寫），已移到 `NGS_UI_HOME/custom_panels/`；`check` 無舊路徑；7 個 unit 只多了 `RequiresMountsFor`（備份 `*.bak-20261203-060912`）。開舊個案沒有 `rebuild_start`，custom panel 都在。23WE0053 重跑後處理 368.5 秒（clinvar-latest 30、genebe 9、spliceai 29、giab 10、inhouse-af 30、litvar2 44、gpn-prefetch 94、acmg-engine 117）。待做：B-4 建 datalake 母本。

**步驟 C：DGM 改用 `/datalake_*` 路徑（v10.98 程式完成；停機一次，使用者執行）**

B-4 試掛結果（2026-12-03）：
- 以唯讀把 `hlake.hosp.ncku:/ifs/Genomics/Raw` 掛到 `/mnt/rawtest`，`datalake_Raw/Novaseq` 與 `/home/datalake_Raw/Novaseq` inode 相同（7893029563）。
- Raw 根目錄對 DGM 只看得到 `datalake_Raw`、`NextSeq550`、`33datalake_Intermediate`，看不到 `Other`：NFS v4 只顯示開放給這台主機的子目錄。DGM 仍看不到 Reanalysis，要看到需請儲存管理者開放。
- 因此 DGM 不另外掛 NFS，改以 bind 把既有掛載接到新路徑，共用同一個 NFS 連線與快取：
  - `/home/datalake_Intermediate` → `/datalake_Intermediate`
  - `/home/datalake_Raw` → `/datalake_Raw/datalake_Raw`

程式（v10.98）：
- `services/host_paths.py`：
  - `canonical()`：`/home/datalake_Intermediate` → `/datalake_Intermediate`、`/home/datalake_Raw` → `/datalake_Raw/datalake_Raw`，比對完整路徑元件。
  - `localize()`：讀取既有紀錄裡的路徑時，換成本機有掛的那個；兩邊都有掛（DGM 過渡期）時不改。
  - `host_default()`：設定預設值寫成 `/datalake_*`，本機沒掛時退回 `/home/datalake_*`，所以先部署程式、後加掛載也不會壞。
  - 判斷「有掛」＝目錄存在且非空：掛載失敗留下的空掛載點不算；每個程序只判斷一次。
- `config` 的三級 root、VCF／FASTQ／BAM 搜尋 root、二級 output／staging，以及 IGV、檔案清單、PGx／AnnotSV／AutoMap 容器路徑都改用 `host_default`。
- 讀取紀錄時套用 `localize`：`sample_layout.snv_raw_tsv`、未登錄清單、PGx 比對、PRS gVCF anchor 的已存路徑。
- `tertiary_workspace.nextflow_config` 對有掛的 `/datalake_Intermediate`、`/datalake_Raw` 加容器 bind（`dgm` profile 只 bind `/home`；已 bind 者不重複）。
- 影響：
  - 檔案清單、未登錄清單、三級 VCF 索引的 root 改變，會重建一次。
  - review／ACMG 結果不重建。
  - **既有個案第一次重跑三級時 Nextflow 會整個重算一次**，因為輸入 VCF 的路徑變了。
- 部署必須在服務停止、沒有工作時進行：掛上後才啟動的程序與已在執行的程序看到的路徑會不同。

DGM 步驟（指令同時寫在對話中）：
1. 停排程與服務。
2. 在 `/datalake_Intermediate/...`（掛上後）或 `/home/datalake_Intermediate/...` 的 repo `git pull`。
3. 備份 `/etc/fstab`，加兩行 bind（已存在則略過）：
   - `/home/datalake_Intermediate /datalake_Intermediate none bind,nofail,x-systemd.requires-mounts-for=/home/datalake_Intermediate 0 0`
   - `/home/datalake_Raw /datalake_Raw/datalake_Raw none bind,nofail,x-systemd.requires-mounts-for=/home/datalake_Raw 0 0`
   - 然後 `findmnt --verify`、`daemon-reload`、`mount`，以 inode 確認兩邊相同。
4. 從 `/datalake_Intermediate/pipeline/NGS_UI/NGS-UI` 執行 `install_ngs_ui_service.py --host dgm --home /datalake_Intermediate/pipeline/NGS_UI --timers --install`：`WorkingDirectory`、`NGS_UI_HOME`、`RequiresMountsFor` 改成新路徑。
5. 啟動，確認服務的 `NGS_UI_HOME`、開舊個案沒有 `rebuild_start`。
6. 之後一律在 `/datalake_Intermediate/pipeline/NGS_UI/NGS-UI` 操作 git。

回退：
- 停服務，從舊路徑重跑 installer（`--home /home/datalake_Intermediate/pipeline/NGS_UI`），啟動。
- bind 可以留著：兩邊都有掛時程式會用新路徑。要完全回到舊路徑，需移除 fstab 兩行並 `umount`。

**步驟 C 結果（2026-12-03）**：DGM fstab 加兩行 bind，inode 兩兩相同（Intermediate 8179832272、Raw Novaseq 7893029563）；7 個 unit 改為 `/datalake_Intermediate/...`（`WorkingDirectory`、`NGS_UI_HOME`、`EnvironmentFile`、`RequiresMountsFor`，備份 `*.bak-20261203-080241`）。切換後開 23WE0079 時 review 被重建且少了 overlay 註解：overlay／gene index 的 `is_current` 比對了 meta 裡的原始 TSV 路徑，已修正為不看路徑（0d723c4）；更新後重開又重建一次並帶回註解，再 `build_engine_results.py --sample 23WE0079-nckuh` 重算 In-house。檔案清單更新後路徑已是 `/datalake_*`。之後 git 操作在 `/datalake_Intermediate/pipeline/NGS_UI/NGS-UI`。

**步驟 D：DGX、B200（改用設定頁，v10.99）**

使用者決定（2026-12-03）：DGX 是備援，**先直接讀 datalake 母本**（慢沒關係），不複製到本機；B200 也要能跑 UI，且**沒有 sudo**（不能 bind mount、不能改 fstab），帳號與路徑也還不確定。所以各主機的路徑不再靠「每台同一個路徑」，改由右上角「設定」頁指定（見第 0.6.5 節）：

1. DGX：設定頁新增 `dgx`，平台 reference＝`/datalake_Intermediate/pipeline/reference/hg38`（母本），Nextflow 工作目錄＝`/raid/DGM/ngs_ui_nf_work`，機器名稱填 DGX 的 hostname。不需要建 `/home/pipeline/reference/hg38` 或 bind。
2. 日後 DGX 若要改用本機副本：複製母本到 `/raid/DGM/reference/hg38`，再到設定頁把平台 reference 改成那裡即可（不必 bind、不必重啟）。`sync --pull --local /raid/DGM/reference/hg38/ngs_ui` 之後保持更新。
3. B200：同上，只要兩個路徑；服務由 `install_ngs_ui_service.py --host b200 --user-unit`（2026-12-15 已加入，或用 tmux），或由管理者以 `deploy/docker/` 的容器啟動。套件盤點、Dockerfile 草稿與不用 sudo 的試行步驟見 `docs/ops/RUNTIME_INVENTORY.md`。
4. pipeline 維護者評估把 `dgx` profile 的 `ref_dir` 改成本機副本（屬於 pipeline 設定，不在 NGS-UI repo）。
5. DGX 的 `/home/datalake_*` bind 可在觀察期後拆除。B200 不需要 `/home/datalake_*`。
6. DGX 二級 config（`nextflow config -profile dgx -flat`，`dgx_single` 相同）有 4 個容器檔名拼錯（指向不存在的檔案），請轉告 pipeline 維護者 n101569：
   - `withName:EXPANSION.*` → `expansionhunter_5.0.0.si`（少 `f`）
   - `withName:COMBINE_PHASED` → `tertiary_python_1.0.0sif`（少 `.`）
   - `withName:GATK_POSTPROCESS_CNV` → `gatk_4.6.2.0.si`（少 `f`）
   - `withName:MITO_SORT_INDEX_SHIFTED` → `gatk_4.6.2.0sif`（少 `.`）

   **2026-12-04 查證**：4 個 process 都存在（`MITO_SORT_INDEX_SHIFTED` 是 include 別名），且 DGX 7–9 月多批 WES 的 execution trace 都是 COMPLETED／CACHED，所以實際用的容器檔是存在的；先前看到的拼錯很可能是複製終端機長行時漏字，不是設定檔本身錯。用下面「所有容器檔是否存在」的指令直接確認，沒有 MISSING 就不必轉告。

   ```bash
   source /datalake_Intermediate/pipeline/pipeline_code/NGS2ndAnalysis_env.sh >/dev/null 2>&1
   for p in dgx dgx_single; do nextflow -c "$PIPELINE_CONFIG" config "$PIPELINE_CODE" -profile $p -flat 2>/dev/null | grep '\.container = ' | sed "s/.*= '//; s/'\$//" | sort -u | while read f; do [ -e "$f" ] || echo "MISSING ($p) $f"; done; echo "checked $p"; done
   ```

   影響：只有 process 名稱真的符合這 4 個選擇器、而且這次有執行到時才會出錯（Apptainer 找不到映像檔，該 task 失敗）。DGX 目前照常完成二級，可能是這幾個選擇器沒有套到實際的 process（名稱不同，或被其他選擇器取代），也可能是那些步驟沒有執行到；尚未在 DGX 查證。在 DGX 查（唯讀）：

   ```bash
   cd /datalake_Intermediate/pipeline/pipeline_code
   grep -rhoE '^\s*process\s+[A-Za-z0-9_]+' main.nf modules | awk '{print $2}' | sort -u | grep -E 'EXPANSION|COMBINE_PHASED|POSTPROCESS_CNV|SORT_INDEX_SHIFTED'
   ```

   ```bash
   for t in /datalake_Intermediate/pipeline/nextflow_output/*/pipeline_info/execution_trace*.txt; do awk -F'\t' -v f="$t" 'NR>1 && $4 ~ /EXPANSION|COMBINE_PHASED|POSTPROCESS_CNV|SORT_INDEX_SHIFTED/ {sub(/ \(.*/,"",$4); print f"\t"$4"\t"$5}' "$t"; done | sort | uniq -c | tail -40
   ```

**B-0 盤點結果（2026-12-03）**：

- 舊 biotools（`/home/n102968/NGS_UI/biotools`）與 `/home/pipeline/reference/hg38` 都在 `/dev/sda`（`/home`，11T，剩 3.8T），**同一個檔案系統**，relocate 可以直接 rename，瞬間完成、修改時間不變。根目錄 `/` 剩 472G，與此無關。
- 可清掉的殘留（步驟 B 在 relocate 前刪除，datalake 那份同樣刪）：
  - `genebe/.genebe_hg38.sqlite.1494183.tmp`：**74 GB**，9/21 一次中斷的 SQLite 重建留下的暫存檔，現用的是 11/19 的 `genebe_hg38.sqlite`。
  - `genebe/genebe_hg38.tsv.gz.backup`、`.tbi.backup`：2.1G，7/30 的舊版主 DB。
  - `inhouse_af/.inhouse_af_deploy.*`：兩個 0 byte 的部署暫存檔。
- 不搬（退役，觀察後連同舊目錄刪除）：`dbnsfp/`（47G）、`hg38_gnomad41_genome.txt`（96G）與 `.idx`（105M）、`gnomad/`（135M，`gnomad_af.hg38.vcf.gz`，只有舊轉檔腳本 `build_gnomad_af_vcf.sh` 用）。
- `inhouse_af` 62G 幾乎都是建置工作目錄（`_cmp_run1/`、`per_sample/`、`phase0/`、cohort 清單），執行時只用 `inhouse_af.hg38.vcf.gz`＋`.tbi`（約 580M）。整包搬進 `ngs_ui/inhouse_af/`，但 **sync 到母本與其他主機時排除建置工作目錄**，只在 DGM 保留。
- `AnnotSV/`（32G）：CNV rescue 會用其中的 `bin/AnnotSV`，但註解優先讀 pipeline 的 `tertiary/annotsv_annotations`（20G），所以 biotools 裡的註解目前沒用到。先照決定整包搬；之後可評估改用與三級相同的 `annotsv_3.5.10.sif`，省掉這 32G。
- 搬移後 `ngs_ui/` 約 470G（691G 扣掉退役 143G、殘留 76G），sync 給其他主機約 410G（再扣 inhouse 建置目錄）。
- DGM 本機 pipeline reference：`tertiary/gnomad` 525G（三級沒用到，DGX 本來就沒有）、`dbnsfp` 110G 等。datalake 母本 `reference/hg38` 有 `Homo_sapiens_assembly38.fasta.alt`（11/30 alt-aware 修正）與 `gcnv_pon.bak.20260715`，DGM 本機沒有；DGM 不跑二級比對，沒有影響。之後 B200 從母本複製時會一併拿到。

**B-0 盤點指令（DGM，唯讀）**

```bash
B=/home/n102968/NGS_UI/biotools; R=/home/pipeline/reference/hg38
echo "== df"; df -h / /home/pipeline/reference $B | cat
echo "== same filesystem? / owner"; stat -c '%d %U:%G %a %n' $B $R /home/pipeline/reference; ls -A $B
echo "== biotools sizes"; du -sh $B/* 2>/dev/null | sort -h
for d in gnomad clinvar prs acmg_refs inhouse_af genebe glnexus; do echo "-- $d"; ls -la $B/$d 2>&1 | head -15; done
echo "== pipeline reference"; ls $R; ls $R/tertiary; du -sh $R/tertiary/* 2>/dev/null | sort -h
echo "== possible duplicates"; ls $R/tertiary/annotsv_annotations 2>&1 | head; find $R -maxdepth 4 \( -iname '*spliceai*' -o -iname 'MANE*' -o -iname '*giab*' \) 2>/dev/null | head
echo "== datalake reference"; ls -ld /home/datalake_Intermediate/pipeline/reference/hg38; ls /home/datalake_Intermediate/pipeline/reference/hg38 /home/datalake_Intermediate/pipeline/reference/hg38/tertiary
```

---


### 0.6.5 各主機設定頁、PRS 與容器搬進平台 reference（v10.99，2026-12-03）

**決定（使用者）**：
- 主畫面右上角加「設定」，設定每台主機的兩個路徑：**平台 reference**（其下 `ngs_ui/` 放平台資料庫、容器、PRS 資源）與 **Nextflow 工作目錄**。存在 `NGS_UI_HOME/data/host_settings.json`（各主機共用），程式執行時讀它。
- **改了設定不需重啟服務**：每次用到路徑時讀設定（0.5 秒快取、檔案有變才重讀）。工作開始時把當時的路徑寫進工作的環境變數，所以跑到一半改設定不會讓同一個工作用到兩套路徑；這台有工作在跑時，不能改這台的路徑（其他主機的可以）。
- **PRS 資源與 NGS-UI 用的容器都搬進平台 reference**，這樣每台只要設定上面兩個路徑：
  - PRS：`ngs_ui/prs/intervene/`（原 `/home/n102968/2026_INTERVENE_PRS` 的 `pipeline/PGS004879_integrated_v2`、`sensitivity/canonical_v0`、`resources/{config,containers,dbsnp157,reference_panels,scorefiles}`，約 47G；`common3_v0` 不用）。
  - 容器：`ngs_ui/containers/`（annotsv、automap、bcftools、gatk、pharmcat、samtools、vep_115，約 5.4G）。沒放進去前，程式暫時沿用舊的 `nextflow_containers`。
- **PRS 不限帳號、不限路徑**：model lock（SHA256 `a3b2bb7a…`，記錄的是 DGM 的絕對路徑）不改、凍結的計分核心不改。平台改為依內容檢查：lock 本身、模型檔、Model A／B、原始 scorefile 的 SHA256 都照舊比對，只有「路徑必須等於 lock 記錄的路徑」改成「等於記錄的路徑，或依 lock 所在位置換算後的路徑」（`research/prs/model_lock.py`，PRS 工作透過 `PYTHONPATH` 的 `platform_site/sitecustomize.py` 套用到凍結程式與其子程序）。模型內容一樣，所以結果相同。

**程式（v10.99）**：
- `backend/app/default_paths.py`：主機＝`NGS_UI_HOST`，沒設時以機器名稱（hostname）比對設定，都沒有則 `dgm`。路徑優先順序：環境變數 > 設定頁 > 預設值。`config.BIOTOOLS_DIR`、`TERTIARY_NF_WORK_ROOT`、`GENEBE_DB` 等改為每次讀取時計算。
- 設定檔裡的路徑可寫成 `${ref_dir}`、`${biotools_dir}`、`${prs_dir}`、`${containers_dir}`、`${nf_work_root}`、`${binds}`（`data/prs_config.json`、`data/somatic_config.json`）；Nextflow config 用 `@NGS_UI_PRS_DIR@`、`@NGS_UI_REF_DIR@`、`@NGS_UI_BIOTOOLS_DIR@`（Groovy 自己會用 `${...}`），PRS 工作時換成這台的路徑。
- 容器掛載：平台 reference、Nextflow 工作目錄與 datalake 掛載點自動加入 `--bind`（PRS 的 runOptions 與 `APPTAINER_BINDPATH`、Somatic 的 `${binds}`），reference 不在 `/home` 底下的主機也能用。
- `scripts/ngs_ui_reference.py`：
  - `import-prs [--from DIR] [--apply]`：把 PRS 資源搬進 `ngs_ui/prs/intervene/`（同檔案系統 rename，否則複製並保留原檔）；`resources/config/*.config` 的路徑改成 `@NGS_UI_*@`（原檔留 `.before-ngs-ui`）；`data/prs_config.json` 改成 `${prs_dir}/…`（留 `.bak-import-prs-*`）。`prs_config.json` 有不在搬移範圍的檔案時，什麼都不動並列出。可重複執行。
  - `import-containers [--apply]`：複製 7 個容器到 `ngs_ui/containers/`，`data/somatic_config.json` 的容器路徑改成 `${containers_dir}/…`、reference 改 `${ref_dir}/…`、`/home:/home` 改 `/home:/home,${binds}`（留 `.bak-import-containers-*`）。
  - `check` 多列出容器、PRS 資源與設定檔中還寫死的路徑。
- 設定頁 API：`GET/PUT /api/host/settings`、`POST /api/host/settings/check`（只能檢查目前這台；列出 reference、FASTA、tertiary、各資料庫、容器、PRS 資源（含 lock SHA256）、工作目錄可否寫入、是否在網路檔案系統）。修改紀錄保留最近 200 筆。
- 服務啟動時若 `NGS_UI_HOST` 有設定且設定頁沒有這台，自動以目前實際路徑登錄（不會改變現行路徑）。
- `deploy/hosts/*.env.example` 不再寫 `NGS_UI_TERTIARY_NF_WORK_ROOT`（改由設定頁）；env 檔裡若還有，會蓋過設定頁，設定頁會提示。

**步驟 E：DGM 套用（使用者執行）**

E-1 更新、重啟一次（之後改設定都不必重啟）：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && git pull
sudo systemctl restart ngs-ui
```

E-2 開右上角「設定」：應該已有 `dgm`（平台 reference `/home/pipeline/reference/hg38`、工作目錄 `/home/n102968/NGS_UI/nf_work`），按「檢查」。若上方提示 env 檔有 `NGS_UI_TERTIARY_NF_WORK_ROOT`，可先不管（值相同）；之後要改由設定頁管理時，從 `hosts/dgm.env` 刪掉那行並重啟一次。

E-3 PRS 資源（先預覽，沒有 PRS 工作在跑時再 `--apply`；同一個 `/home` 檔案系統，是 rename，瞬間完成）。

**院內批次驗證 cohort_v1 還要跑 `run`（例如 1,516 份健康人計分只做到第 504 筆）時，先不要 `--apply`。** study 建立時固定了程式、`prs_config.json` 與每個資源檔的位置；v10.99 改了其中兩個程式檔（`prs_paths.py`、`multidisease/prepare.py`），搬移又改了資源位置，新版程式下 `run`／`frequency`／`reference` 會拒絕接續（`report` 不檢查，搬完仍可用）。做法：用 datalake 搬家前的本機舊 checkout `/home/n102968/NGS_UI/NGS-UI`（沒有 pull 過 v10.99 時）照原本命令接續，全部跑完再 `import-prs --apply`。先確認舊 checkout 能接續：

```bash
cd /home/n102968/NGS_UI/NGS-UI && git log -1 --format='%h %ad' --date=short
.venv/bin/python - <<'EOF'
import sys; sys.path[:0] = ['.', 'backend']
from pathlib import Path
from research.prs import cohort_validation as c
plan = c.study_read(Path('/home/n102968/NGS_UI/nf_work/prs/_validation_20261114/cohort_v1'))
print('config:', plan['config_path'])
c.verify_current(plan)
print('OK：這個 checkout 可以接續 cohort_v1')
EOF
```

印出 OK 就在這個資料夾用 `docs/ops/PRS_COHORT_VALIDATION.md` 的原命令接續（舊程式與平台服務的 PRS 名額不共用，批次執行期間不要在網頁啟動 PRS）。若出現「設定、模型、資源或程式已變更」，表示這個 checkout 也不是建 study 時的版本，貼回錯誤再決定。cohort_v1 不再需要 `run` 時，直接 `--apply`：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI
python3 scripts/ngs_ui_reference.py import-prs
python3 scripts/ngs_ui_reference.py import-prs --apply
```

E-4 容器：

```bash
python3 scripts/ngs_ui_reference.py import-containers
python3 scripts/ngs_ui_reference.py import-containers --apply
python3 scripts/ngs_ui_reference.py check
```

（2026-12-03 DGM 已完成 E-3、E-4：7 項 PRS 資源 rename 到 `ngs_ui/prs/intervene/`，7 個容器複製到 `ngs_ui/containers/`，備份 `data/prs_config.json.bak-import-prs-20261203-144021`、`data/somatic_config.json.bak-import-containers-20261203-144153`；兩者都沒有警告。）

E-5 測試：開一個有 PRS 的個案按「重新計算」或補跑 PRS、跑一次 Somatic、一例三級。PRS 會開新 run（資源路徑改變），分數應與舊 run 相同。

（2026-12-04 DGM 已完成 E-4 檢查與 E-5：設定頁「檢查」全部通過；26T00970-dragen PRS 新 run 計分與祖源完成；Somatic、三級 23WE0053-nckuh 皆正常。PRS 按風險計算時曾出現「評估日期不能晚於今天」，v10.100 移除。）

E-6 更新母本：`python3 scripts/ngs_ui_reference.py sync --push`（預覽）→ 加 `--apply`。

（2026-12-04 已完成 E-6：第一次推送 PRS 資源與容器，148 個檔案、54.69G。）

E-7 設定頁新增 `dgx`（見步驟 D）。DGX 上的 NGS-UI 服務開起來後，在 DGX 的設定頁按「檢查」。

**還原**：PRS——把 `ngs_ui/prs/intervene/` 下 7 項 `mv` 回原專案、`resources/config/*.before-ngs-ui` 複製回原檔名、`data/prs_config.json.bak-import-prs-*` 複製回去。容器——`data/somatic_config.json.bak-import-containers-*` 複製回去即可（舊容器沒刪）。設定頁——改回原值，或刪掉 `data/host_settings.json`（回到預設值）。

### 0.6.6 階段 2：DGX 備援啟動（v10.101，2026-12-04）

（v10.102 起預設兩台同時服務，見第 0.6.7 節；本節的一次一台仍可用 `NGS_UI_ACTIVE_HOST_MODE=exclusive`。）

依第 0.3.1 節「同一時間只有一台跑完整 NGS-UI」。程式：

1. **同一時間只有一台服務**（`services/active_host.py`）：共用的 `data/active_host.json` 記錄服務中的主機與每 30 秒的心跳。啟動時：沒有紀錄、是自己、對方已正常停止（停止服務時寫入）、或對方心跳超過 2 分鐘，才接手；否則這台以「暫停服務」啟動，所有頁面與 API 回 503 並說明哪台在服務（`/api/healthz`、`/api/host` 例外），且不寫任何共用資料（不刷新索引、不補建表徵檔、不登錄設定）。暫停的這台**不會自動接手**，要等對方停掉後重新啟動這台。服務中若被另一台接手，這台也轉為暫停。兩台時鐘要同步（NTP）。`scripts/active_host.py` 查看紀錄；`release --force` 只在對方確定已停、心跳卻還沒過 2 分鐘時用。`NGS_UI_ACTIVE_HOST_GUARD=0` 可關閉（測試用）。`/api/host` 多 `active_host`。
2. **工作記錄主機**（`services/job_host.py`）：三級、PRS、Somatic、LitVar2、HPO 更新的工作狀態多 `host`。另一台主機的工作不用 PID 判斷（PID 在這台沒有意義），不會被標成失敗；三級的「終止」只能在原主機按（PRS、Somatic 本來就以 cancel 檔通知、PGx 以檔案鎖判斷，跨主機可用）。舊工作沒有 `host`，照舊當成本機。DGM 服務停了但 detached 的三級／PRS 還在跑時，DGX 接手不會把它們誤判成失敗。
3. **三級依主機**：`NGS_UI_TERTIARY_CODE_DIR`（預設 `/home/pipeline/tertiary_code`，`main_tertiary.nf` 與 `nextflow_tertiary.config` 在此；`NGS_UI_TERTIARY_CONFIG` 仍可單獨指定 config）、`NGS_UI_TERTIARY_PROFILE`（預設 `dgm`）、`NGS_UI_TERTIARY_ENV_SCRIPT`（預設 `/home/pipeline/pipeline_code/NGS2ndAnalysis_env.sh`）。`deploy/hosts/dgx.env.example` 設為 `/datalake_Intermediate/pipeline/tertiary_code`、`dgx`、`/datalake_Intermediate/pipeline/pipeline_code/NGS2ndAnalysis_env.sh`。執行時 Log 多一行 `[pipeline] host=… code=… profile=…`。

DGX 上不要裝排程（timer）：檔案清單、索引、LitVar2、ClinVar 的排程只在 DGM 跑（DGX 也沒有網路）。

**步驟 F：DGX 備援測試（使用者執行）**

F-1 DGM 更新（repo 兩台共用，DGX 不必另外 pull）：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && git pull
sudo systemctl restart ngs-ui
python3 scripts/active_host.py
```

應顯示「主機：dgm … 狀態：服務中」。

F-2 DGX 檢查（唯讀）：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI
hostname; id; redis-cli ping
ls -l /datalake_Intermediate/pipeline/tertiary_code/main_tertiary.nf /datalake_Intermediate/pipeline/tertiary_code/nextflow_tertiary.config /datalake_Intermediate/pipeline/pipeline_code/NGS2ndAnalysis_env.sh
NGS_UI_HOME=/datalake_Intermediate/pipeline/NGS_UI NGS_UI_HOST=dgx PYTHONPATH=backend /datalake_Intermediate/pipeline/NGS_UI/venv/bin/python -c "import app.main; from app import config; print('import ok', config.HOST_ROLE, config.BIOTOOLS_DIR, config.TERTIARY_NF_WORK_ROOT)"
bash -lc 'source /datalake_Intermediate/pipeline/pipeline_code/NGS2ndAnalysis_env.sh >/dev/null 2>&1; for t in nextflow apptainer bcftools samtools tabix; do printf "%-10s %s\n" $t "$(command -v $t || echo MISSING)"; done'
```

應看到 `PONG`、三個檔案、`import ok dgx /datalake_Intermediate/pipeline/reference/hg38/ngs_ui /raid/DGM/ngs_ui_nf_work`，五個工具都有路徑。

F-3 DGX 安裝服務（只有 web 與 worker，不裝排程、不設開機啟動）：

```bash
mkdir -p /raid/DGM/ngs_ui_nf_work
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI
python3 scripts/install_ngs_ui_service.py --host dgx --worker
python3 scripts/install_ngs_ui_service.py --host dgx --worker --install
```

第一次會建立 `/datalake_Intermediate/pipeline/NGS_UI/hosts/dgx.env`（由 `deploy/hosts/dgx.env.example` 複製）。

F-4 測試「不會兩台同時服務」（DGM 照常運作）：

```bash
sudo systemctl start ngs-ui
sleep 5; curl -s http://localhost:8765/api/samples; echo
journalctl -u ngs-ui --since "2 min ago" | grep "active host"
sudo systemctl stop ngs-ui
```

應回 `{"detail":"NGS-UI 目前由 dgm（server）提供服務；這台（dgx）暫停服務…"}`。

F-5 切換到 DGX（找沒有三級／PRS／Somatic 在跑的時段）：

DGM：

```bash
sudo systemctl stop ngs-ui ngs-ui-worker
```

DGX：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && python3 scripts/active_host.py
sudo systemctl start ngs-ui ngs-ui-worker
```

`active_host.py` 應顯示 dgm「已正常停止」。用瀏覽器開 `http://10.11.33.75:8765`（若院內電腦連不到 DGX，在可連的電腦用 `ssh -L 8765:localhost:8765 n102968@10.11.33.75` 後開 `http://localhost:8765`）。檢查：右上角「設定」在 dgx 那列按「檢查」；開幾個 WES／WGS 個案；IGV；Documents；可選跑一例三級（DGX 的 Nextflow 快取是新的，整例重跑，reference 讀 datalake 母本會比較慢）。之後看 Log：

```bash
journalctl -u ngs-ui --since "30 min ago" | grep -E "rebuild_start|ERROR|Traceback|active host" | tail -30
```

F-6 切回 DGM：DGX `sudo systemctl stop ngs-ui ngs-ui-worker`，DGM `sudo systemctl start ngs-ui ngs-ui-worker`。

DGX 沒有網路：GeneBe 只查本機、EMR／GC 紀錄停用；LitVar2、ClinVar、HPO 更新按鈕在 DGX 不要按。

### 0.6.7 階段 3：兩台同時服務（v10.102，2026-12-04，使用者決定）

使用者決定（取代第 0.6.6 節「同一時間只有一台服務」）：

1. **方案 A：兩台都開完整網頁服務**。DGM `http://192.168.84.91:8765`、DGX `http://10.11.33.75:8765`，讀寫同一份資料。
2. **在哪台網頁送出，三級就在那台跑**（不自動分配）。
3. **二級「一次只跑一批」只限 NGS-UI 送出的批次**；手動在 DGX 開 tmux 跑的不在限制內，靠約定。

**程式（v10.102）**

| 項目 | 原本 | 改成 |
|---|---|---|
| 服務模式（`services/active_host.py`） | 只有一台服務，另一台 503 | 預設 `NGS_UI_ACTIVE_HOST_MODE=shared`：`data/active_host.json` 記錄每台的心跳與程式版本，兩台都服務。只擋「同一個主機名稱在兩台機器上同時啟動」（例如兩台都設成 dgm）。設 `exclusive` 恢復 v10.101 行為。 |
| 程式版本 | 無 | 啟動時記錄 git commit；兩台版本不同時，右上角「設定」顯示警告（`git pull` 後兩台都要重啟）。 |
| 三級 Nextflow 快取鎖 | `data/jobs/tertiary/.nextflow_locks/{dragen,nckuh}.lock` 兩台共用 | `{host}-{dragen,nckuh}.lock`，各台的快取各自序列化（兩台的工作目錄本來就分開）。清理暫存只看這台的工作。 |
| 三級「終止」 | 只能在原主機按 | 另一台按時寫 `data/jobs/tertiary/{job}/cancel.request`，執行中的 worker 每 2 秒檢查，收到就照原本方式終止自己的程序群組。 |
| 三級進度預估 | `_timing_profile.json` | `_timing_profile.{host}.json`；沒有時先沿用舊檔。 |
| PRS／PGx 重新註解名額 | 全站一個 | 每台各一個（`.execution.{host}.lock`、`slot.{host}.lock`）；院內批次驗證（cohort_validation）用同一把 PRS 名額。 |
| Somatic 名額 | 全站 `max_concurrent_jobs` | 只算這台的工作。 |
| 同一個案不能同時跑 | 共用個案鎖 | 不變（兩台共用、跨主機有效）。 |
| 沒有對外網路的主機 | 只有 GeneBe API、EMR 以 env 關閉 | `NGS_UI_OFFLINE=1`（`dgx.env.example`）：「更新 LitVar2」「更新 HPO」在這台拒絕並說明到 DGM 操作；GeneBe live API 也關閉。 |
| Exomiser／LIRICAL | 各台的 Redis | 工作紀錄多 `host`；另一台的工作不查本機 Redis，只看共用紀錄。 |
| 二級 | 每批自己的 lease | NGS-UI 產生的啟動指令多一把「二級執行中」鎖（DGX 的 `/raid/DGM/.work.ngs-ui-locks/secondary-running.lock`，內容記批次、帳號、開始時間）；已有一批在跑就停止並顯示是哪一批。在 DGX 網頁建立 samplesheet 時也會先提示。 |
| 排程（timer） | 只在 DGM | 不變。 |

**仍要注意**

- 兩台的程式要一起更新：DGM `git pull` 後，DGM 與 DGX 都要重啟 ngs-ui（與 ngs-ui-worker）。版本不同期間，設定頁會顯示警告。
- 同一個個案同時在兩台（或同一台兩個瀏覽器）編輯判讀，後存的會蓋掉先存的；這不是兩台才有的問題（v10.107 起改為自動合併，兩邊改同一項時詢問，見 G-8）。
- DGX 讀 datalake 母本 reference 較慢（第 0.6.1 節：後處理 1,928 秒對本機 577 秒）。DGX 要常態跑三級時，再把 reference 複製到 `/raid`（`ngs_ui_reference.py sync --pull`）並在設定頁改 dgx 的平台 reference；DGX 三級 pipeline 的 `dgx` profile 讀 datalake 的 VEP cache／dbNSFP，由 n101569 評估。
- DGX 的二級（Parabricks）與三級（Pangolin）都用 GPU，同時跑前先確認 GPU lock（`/raid/DGM/gpu_locks`）。
- 第一次在 DGX 跑三級前，先用同一例比對兩台結果（步驟 G-4）。

**之後再做**：~~在 DGX 網頁直接啟動二級~~（v10.105 完成，見 G-6；DGM 經 SSH 啟動見 G-7）、~~同一個案編輯的版本衝突提示~~（v10.107 完成，見 G-8）。

**步驟 G：兩台同時服務（使用者執行）**

前提：步驟 F 的 F-1、F-2 已做。F-3 由下面的 G-2d 取代（多裝 ngs-ui-redis）。

順序：**DGM 一定要先重啟**。舊版（v10.101）的 DGM 讀到新格式的 `active_host.json` 會以為被接手而自行暫停服務。DGX 的 ngs-ui 若正在跑（例如步驟 F 留著），先在 DGX `sudo systemctl stop ngs-ui ngs-ui-worker`。

G-1 DGM 更新並重啟：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && git pull
sudo systemctl restart ngs-ui ngs-ui-worker
python3 scripts/active_host.py
```

G-2 DGX 的工具與 Redis（2026-12-04 檢查結果：DGX 的 `bcftools`、`tabix`、`bgzip` 是 `~/bin` 裡呼叫容器的小腳本，systemd 的預設 PATH 找不到；沒有 `samtools`、沒有 Redis；Java 17 在 `/opt/java`；DGX 連不到 DGM 的 Redis。做法：DGX 的 PATH 加上 `~/bin`、Nextflow、Java，`samtools` 也做成容器小腳本，Redis 以容器跑在 DGX 本機 127.0.0.1）：

G-2a DGM 下載 Redis 容器（DGM 有網路；放在 `NGS_UI_HOME`，不放在會被 `sync --push` 同步刪除的 reference 目錄）：

```bash
mkdir -p /datalake_Intermediate/pipeline/NGS_UI/containers
apptainer pull /datalake_Intermediate/pipeline/NGS_UI/containers/redis_7.4.sif docker://redis:7.4-alpine
```

G-2b DGX 建 `samtools` 小腳本並確認四個工具在乾淨環境可用：

```bash
cat > /home/n102968/bin/samtools <<'SAMTOOLS_EOF'
#!/bin/bash
exec apptainer exec --bind /datalake_Raw,/datalake_Intermediate,/home,/raid "/datalake_Intermediate/pipeline/nextflow_containers/samtools_1.23.1.sif" samtools "$@"
SAMTOOLS_EOF
chmod 755 /home/n102968/bin/samtools
```

```bash
env -i HOME=/home/n102968 PATH=/home/n102968/bin:/opt/nextflow:/opt/java/jdk-17.0.17+10/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin bash -c 'for t in bcftools tabix samtools nextflow java apptainer; do printf "%-10s %s\n" $t "$(command -v $t || echo MISSING)"; done; samtools --version | head -1; apptainer exec /datalake_Intermediate/pipeline/NGS_UI/containers/redis_7.4.sif redis-server --version'
```

G-2c **只在 DGX 已有 `hosts/dgx.env` 時做**（之前做過 F-3）：加上沒有網路、PATH、Java、Redis 的設定（已有同名設定的行不會重複加）。還沒有這個檔時跳過，G-2d 會從 `deploy/hosts/dgx.env.example` 建立，已含這些設定。先看有沒有：`ls -l /datalake_Intermediate/pipeline/NGS_UI/hosts/dgx.env`

```bash
F=/datalake_Intermediate/pipeline/NGS_UI/hosts/dgx.env
add() { grep -q "^${1%%=*}=" "$F" || echo "$1" >> "$F"; }
add 'NGS_UI_OFFLINE=1'
add 'PATH=/home/n102968/bin:/opt/nextflow:/opt/java/jdk-17.0.17+10/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin'
add 'JAVA_BIN=/opt/java/jdk-17.0.17+10/bin/java'
add 'NGS_UI_REDIS_SIF=/datalake_Intermediate/pipeline/NGS_UI/containers/redis_7.4.sif'
add 'NGS_UI_REDIS_DIR=/raid/DGM/ngs_ui_redis'
grep -E '^(NGS_UI_HOST|NGS_UI_OFFLINE|NGS_UI_TERTIARY_PROFILE|PATH|JAVA_BIN|NGS_UI_REDIS_SIF|NGS_UI_REDIS_DIR)=' "$F"
```

G-2d DGX 安裝服務（取代 F-3；先預覽，再安裝；ngs-ui、ngs-ui-worker、ngs-ui-redis 三個，不設開機啟動）：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI
python3 scripts/install_ngs_ui_service.py --host dgx --worker --redis
python3 scripts/install_ngs_ui_service.py --host dgx --worker --redis --install
```

G-3 DGX 啟動（先 Redis，再 web 與 worker）：

```bash
sudo systemctl start ngs-ui-redis
sleep 2; /datalake_Intermediate/pipeline/NGS_UI/venv/bin/python -c "import redis; print('redis', redis.Redis.from_url('redis://127.0.0.1:6379/0').ping())"
sudo systemctl restart ngs-ui ngs-ui-worker
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && python3 scripts/active_host.py
systemctl is-active ngs-ui-redis ngs-ui ngs-ui-worker
```

應看到 `redis True`、dgm 與 dgx 兩台都「服務中」、版本相同，三個服務都是 active。兩台網頁都能開；右上角「設定」看得到兩台的狀態，「檢查」dgx 那列。DGX 網頁登錄一個有 HPO 的測試個案，Exomiser／LIRICAL 應會在 DGX 執行完成（`journalctl -u ngs-ui-worker --since "30 min ago" | tail`）。

（2026-12-04 補）第一次在 DGX 跑 Exomiser 失敗：共用的 `exomiser-cli-14.1.0/application.properties` 寫著 `exomiser.data-directory=/home/n102968/NGS_UI/biotools/exomiser-cli-14.1.0/data`（DGM 舊位置），DGX 沒有這個路徑。v10.103 起執行 Exomiser 時以 `-Dexomiser.data-directory=<這台的 exomiser-cli-14.1.0/data>` 覆寫設定檔（`config.EXOMISER_DATA_DIR`，env `EXOMISER_DATA_DIR` 可另指），不必改設定檔。兩台 `git pull` 後重新啟動 worker（`sudo systemctl restart ngs-ui-worker`），在 DGX 網頁打開該個案按「▶ 開始分析」重跑。使用者回報（2026-12-04）：更新後 DGX 上 Exomiser 與 LIRICAL 都跑完，G-3 完成。

G-4 比對兩台的三級結果：選一個已在 DGM 跑過的小 WES 個案，在 DGX 網頁送三級（輸出 ID 換一個，例如加 `-dgxtest`），跑完後：

```bash
cd /datalake_Intermediate/pipeline/tertiary_output
A=原個案ID; B=原個案ID-dgxtest
for f in 03_acmg/*.snv_indel.acmg.tsv 04_mito/*.mito.tsv 06_cnv_sv/*.cnv.annotated.tsv; do
  a=$(ls $A/$f 2>/dev/null | head -1); b=$(ls $B/$f 2>/dev/null | head -1)
  printf '%-32s %s %s\n' "$f" "$(sort "$a" | md5sum | cut -c1-8)" "$(sort "$b" | md5sum | cut -c1-8)"
done
```

兩欄相同表示結果一致；不同時把兩份前幾行差異（`diff <(sort $a) <(sort $b) | head -20`）貼回。比對完在三級分析清單刪除 `-dgxtest` 個案。

**G-4 結果（2026-12-04，23WE0079，Research-only、不含 PGx）**：DGX 輸出 ID 自動加上 caller 後綴成 `23WE0079-nckuh-dgxtest-nckuh`。三個 pipeline 檔（`03_acmg` SNV、`04_mito`、`06_cnv_sv` CNV）排序後 md5 與 DGM 結果完全相同。DGX 全程 27 分 14 秒：Nextflow 413 秒（第一次在 DGX 跑、沒有快取；VEP 6.4 分、AnnotSV SV 4.2 分並行，Pangolin 全部命中快取 0.1 分）、後處理 1,208 秒、發布 12 秒。後處理分步（秒；括號為第 0.6.1 節 DGM 23WE0053 的 datalake／本機）：clinvar-latest 85（163／2）、genebe 347（476／3）、spliceai 104（245／31）、giab 17、inhouse-af 47、mane 2、litvar2 172（251／3）、gpn-prefetch 238（411／364）、acmg-engine 185（327／127）。慢的仍是讀 datalake 母本 SQLite／tabix 的步驟（clinvar-latest、genebe、spliceai、litvar2 合計約 700 秒，DGM 本機約 40 秒）；gpn-prefetch 反而比 DGM 本機快。把 reference 複製到 `/raid` 後，預估後處理約 9–10 分鐘、全程約 17 分鐘。

注意：DGX 讀的是 datalake 母本，母本只在 DGM 執行 `ngs_ui_reference.py sync --push` 時更新；DGM 每週更新的 ClinVar latest、每月 LitVar2、GeneBe API 快取都在 DGM 本機，DGX 看到的可能較舊，且 DGX 離線不查 GeneBe live API。所以兩台的 08 後處理註解（review TSV、In-house ACMG）可能不同，pipeline 檔一致不代表這部分也一致。

使用者決定（2026-12-04）：DGX 先維持讀 datalake 母本（速度可接受），母本改為 DGM 每天自動同步。

**G-5 母本自動同步（v10.104）**：DGM 排程 `ngs-ui-reference-sync`（每天台北 05:30，排在週三 04:00 ClinVar 更新之後）執行 `ngs_ui_reference.py sync --push --apply --if-idle`。`--if-idle`：共用的 `data/jobs` 裡有其他主機（host 不是 dgm）排隊中或執行中的工作（狀態檔 12 小時內有更新）時，這次跳過、隔天再試。寫入母本時在母本放 `.ngs_ui_sync.lock`（flock），手動與排程不會同時寫；本機樹就是母本時（DGX）直接略過。DGX 不裝這個排程。

G-5a DGM 更新程式（兩台版本要一致，所以 DGX 也重啟）：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && git pull && sudo systemctl restart ngs-ui ngs-ui-worker
```

DGX：

```bash
sudo systemctl restart ngs-ui ngs-ui-worker
```

G-5b DGM 先手動同步一次，確認路徑對（預覽 → 套用）：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI
NGS_UI_HOST=dgm python3 scripts/ngs_ui_reference.py sync --push
NGS_UI_HOST=dgm python3 scripts/ngs_ui_reference.py sync --push --apply
```

預覽第一行應為 `PREVIEW: /home/pipeline/reference/hg38/ngs_ui → /datalake_Intermediate/pipeline/reference/hg38/ngs_ui`。

G-5c DGM 安裝並啟用排程：

```bash
python3 scripts/install_ngs_ui_service.py --timer reference-sync
python3 scripts/install_ngs_ui_service.py --timer reference-sync --install
sudo systemctl enable --now ngs-ui-reference-sync.timer
systemctl list-timers ngs-ui-reference-sync.timer
```

試跑一次並看結果：

```bash
sudo systemctl start ngs-ui-reference-sync.service
journalctl -u ngs-ui-reference-sync -n 30 --no-pager
```

應看到 `COPY: … → …` 與 `Done.`（剛手動同步過，變動應很少）；DGX 有工作在跑時是 `Skipped: …` 並列出工作。

結果（2026-12-04 DGM）：手動同步時母本已無檔案差異（只更新 GeneBe API 快取快照）；排程安裝並啟用，下次 2026-12-05 05:30（台北）；手動啟動 service 一次為 `COPY … Done.`、0 個檔案。安裝時 ngs-ui-worker.service 一併更新（只多 `After=ngs-ui-redis.service`，DGM 不影響）。G-5 完成。

**G-6 DGX 網頁直接啟動二級（v10.105）**：在 DGX 網頁的「二級分析」建立 sample sheet 後，結果區多一個「在這台啟動」按鈕。按下後由 DGX 的 ngs-ui 服務在 DGX 本機開 tmux session `ngs2_{批次}`，執行內容與「複製指令貼上」完全相同（同一個 runner、同一把「一次一批」鎖；WES 一樣接著做 QC）。檔案放在 `data/jobs/secondary/{批次}/`（`launch.json`、`run.sh`、`guard.py`、`launch.sh`），畫面輸出另寫到同目錄 `tmux.log`，網頁的「執行狀態」每 5 秒更新一次，顯示執行中／已完成／失敗與最後一段輸出。仍可在 DGX 終端機 `tmux attach -t ngs2_{批次}` 看完整畫面，結束後 tmux 視窗不會自動關（與原本相同，`exit` 關閉）。已有一批在跑（不論網頁或貼指令啟動）、或同名 tmux session 還開著時拒絕啟動並說明原因。DGM 網頁看不到 `/raid/DGM/work`，所以不顯示按鈕，維持複製指令（設定 `NGS_UI_SECONDARY_LAUNCH=0` 可在 DGX 也關閉，`=1` 強制開啟）。tmux 由服務帳號（n102968）啟動、用預設 socket，所以 SSH 登入同帳號的 `tmux ls` 看得到；`launch.sh` 會帶入服務的 PATH（`hosts/dgx.env`），不受 tmux 伺服器原本環境影響。

G-6a 兩台更新程式並重啟（DGM 先）：

DGM：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && git pull && sudo systemctl restart ngs-ui ngs-ui-worker
```

DGX：

```bash
sudo systemctl restart ngs-ui ngs-ui-worker
```

G-6b 在 DGX 確認服務找得到 tmux 與二級環境檔（應印出 `can_launch True`）：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI
sudo systemctl show ngs-ui -p Environment -p EnvironmentFiles | head -3
NGS_UI_HOST=dgx PYTHONPATH=backend /datalake_Intermediate/pipeline/NGS_UI/venv/bin/python -c "from app.services import secondary_analysis as s; r=s.launch_status(); print('can_launch', r['can_launch'], r['reason'])"
```

G-6c 測試：在 DGX 網頁（`http://10.11.33.75:8765`）的「二級分析」選一個小的 WES 樣本（可用 reanalysis 改名，例如 `-dgxtest`），建立 sample sheet → 按「在這台啟動」。看「執行狀態」是否出現 `由 NGS-UI 網頁啟動` 與 Nextflow 輸出；在 DGX 終端機 `tmux ls` 應看到 `ngs2_{批次}`。跑完確認輸出在 `/datalake_Intermediate/pipeline/nextflow_output/{批次}/`，之後按網頁的「完成 (結束 tmux)」關掉視窗（v10.106 起；在終端機 `tmux kill-session -t ngs2_{批次}` 也可以）。

**G-7 DGM 經 SSH 在 DGX 啟動二級（v10.106，2026-12-05）**：DGM 網頁也能直接啟動二級。DGM 的 ngs-ui 服務以 0-5 建立的金鑰 `~/.ssh/ngs_ui_dgx_ed25519` SSH 到 DGX（`n102968@10.11.33.75`），在 DGX 開 tmux session `ngs2_{批次}`。執行內容與 DGX 網頁按「在這台啟動」相同：同一個 runner、同一把「一次一批」鎖，WES 一樣接著做 QC。

- **按鈕與狀態**：DGM 的按鈕顯示「在 DGX 啟動」，確認視窗與「執行狀態」會註明由 DGM 經 SSH 啟動。
- **檔案**：放在共用的 `data/jobs/secondary/{批次}/`，所以兩台網頁都看得到同一批的狀態。
- **執行畫面**：DGX 的 tmux 每 5 秒把畫面存成 `screen.txt`，DGM 讀這個檔顯示。
- **啟動前的檢查**：DGM 先 SSH 一次確認 DGX 上沒有同名 session、也沒有其他批次在跑，才寫入任何檔案，所以不會改到正在跑的那一批。
- **環境設定**：tmux 只從 DGX 的 `hosts/dgx.env` 取 PATH、LANG、JAVA_BIN，其他設定（含秘密）不讀。
- **連線方式**：SSH 一律 `BatchMode`（不問密碼、不問 host key），連不上時網頁顯示 SSH 的原始錯誤訊息。
- **關閉方式**：
  - 有沒有設定，看 `NGS_UI_SECONDARY_SSH`。沒設定時 DGM 維持只顯示複製指令。
  - `NGS_UI_SECONDARY_LAUNCH=0` 同時關閉本機與 SSH 啟動。

同日另修：

- **顏色**：原本輸出經 `tee`，Nextflow 不是在終端機中執行，所以沒有顏色、也不會原地更新進度。改成直接輸出到 tmux 視窗。`tmux.log` 只記開始一行，結束時把整個視窗的輸出（最多 5,000 行）與「[NGS2] 結束（exit N，時間）」附加上去。
- **執行狀態的自動更新**：原本經 SSH 啟動時不會自動更新，已修正。
- **二級視窗**：維持 920px（曾加寬到 1120px，已改回）；tmux 視窗改為 130 欄，執行畫面字級 10.5px 放得進視窗、不必左右捲，最高到視窗高度。
- **「完成 (結束 tmux)」按鈕**：該批已結束（DONE／FAILED／未啟動）且 tmux 還開著時顯示，兩台都有。
- **「Resume (重跑)」按鈕**（v10.109）：該批上次 FAILED／未啟動時顯示，兩台都有。先關掉上次的 tmux，再用同樣的 samplesheet、同一個 launch／work 目錄與 `nextflow -resume` 重跑，已完成的步驟沿用。
  - 在 DGX 按：直接關閉 tmux。
  - 在 DGM 按：對經 SSH 啟動的批次，SSH 到 DGX 確認一次一批的鎖已不是這批後才關。
  - 在另一台本機啟動的批次，要回到那台的網頁按。
  - 關閉後 `launch.json` 記錄 `closed_at`、`closed_by`。

G-7a 兩台更新程式並重啟（DGM 先）：

DGM：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && git pull && sudo systemctl restart ngs-ui ngs-ui-worker
```

DGX：

```bash
sudo systemctl restart ngs-ui ngs-ui-worker
```

G-7b DGM 確認服務帳號能用金鑰免密碼登入 DGX（0-5 已做過，這裡只是再確認；應印出 tmux 與 python3 版本，不會問密碼）：

```bash
ssh -i ~/.ssh/ngs_ui_dgx_ed25519 -o BatchMode=yes -o IdentitiesOnly=yes -o ConnectTimeout=10 n102968@10.11.33.75 'tmux -V; python3 -V'
```

G-7c DGM 在 host 檔加上 SSH 目標（已有這行則不重複加），再重啟 ngs-ui：

```bash
F=/datalake_Intermediate/pipeline/NGS_UI/hosts/dgm.env
grep -q '^NGS_UI_SECONDARY_SSH=' "$F" || echo 'NGS_UI_SECONDARY_SSH=n102968@10.11.33.75' >> "$F"
grep '^NGS_UI_SECONDARY_SSH' "$F"
sudo systemctl restart ngs-ui
```

G-7d DGM 確認服務會用 SSH 啟動。應印出 `can_launch True ssh dgx`；若是 False，第二欄是原因，例如找不到金鑰或沒有 ssh 指令：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI
NGS_UI_SECONDARY_SSH=n102968@10.11.33.75 PYTHONPATH=backend /home/n102968/NGS_UI/NGS-UI/.venv/bin/python -c "from app.services import secondary_analysis as s; r=s.launch_status(); print('can_launch', r['can_launch'], r.get('via') or r['reason'], r.get('target',''))"
```

G-7e 測試：在 DGM 網頁（`http://192.168.84.91:8765`）的「二級分析」選一個小的 WES 樣本，建立 sample sheet，按「在 DGX 啟動」。確認以下幾點：

- 「執行狀態」註明由 DGM 經 SSH 啟動。
- 畫面每 5 秒自動更新，有顏色。
- DGX 終端機 `tmux ls` 看得到 `ngs2_{批次}`。
- 跑完後按「完成 (結束 tmux)」，DGX 上的 session 會關掉。

同一批在 DGX 網頁重新整理後也看得到同樣的狀態。

結果（2026-12-05）：

- DGM 經 SSH 啟動成功。
- 使用者回報三個問題：沒有顏色、執行狀態不會自動更新、畫面太小。上面的同日修正已處理。
- 顏色與「完成」按鈕待下一批確認。
- 自動更新：同日修正後仍不自動更新，原因是瀏覽器沿用舊的 app.js（靜態檔沒有 Cache-Control）；改為每次確認後，使用者確認已會自動更新。

**G-8 同一個案同時編輯（v10.107，2026-12-05）**：判讀內容（狀態、變異編輯、Secondary findings 勾選、Comment、Clinical presentation、Genetic counseling、分類、Tags 等）存在個案的 `sample_metadata.json`，兩台共用。之前兩個人（或兩台、兩個瀏覽器）同時開同一個案時，後存的會整份蓋掉先存的。

- **版本號**：現在每次儲存都會加一個版本號（`report_revision`），並記錄是誰、在哪台存的。網頁儲存時帶上自己看到的版本號；檔案已經被別人存成新版本時，伺服器不寫入，回應「已被其他人儲存」。
- **自動合併**：網頁收到後重新讀取最新內容，把兩邊的修改合併後再存。
  - 合併的單位：不同變異的狀態、同一變異的不同欄位（例如一邊改 Comment、一邊選 transcript）、不同的欄位（例如一邊改分類、一邊改 Comment）。
  - 這些都直接合併，儲存提示顯示「已合併 某某（在 DGX）於 時間 的修改」。
- **兩邊改了同一項**：跳出對話框，列出兩邊的內容，讓使用者選「保留我的修改」或「改用對方的修改」，其他不衝突的修改照樣合併。
  - 例如同一個變異的狀態，或同一段 Comment。
  - 對話框開著時暫停自動儲存，Esc 與點背景都不會關閉。
- **限制**：
  - 只在儲存時才發現別人改過；畫面不會主動更新別人的修改。
  - 更新前已開著的舊頁面不會送版本號，仍可儲存，但不受保護。更新後請重新整理頁面。
- **不受影響**：手動 ACMG（另存在 manual_acmg 資料庫，本來就保留較新的版本）、基本資料（姓名、病歷號等，另一個 API）、分類改名（本來就有自己的版本檢查）。

G-8a 兩台更新程式並重啟（DGM 先）：

DGM：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && git pull && sudo systemctl restart ngs-ui ngs-ui-worker
```

DGX：

```bash
sudo systemctl restart ngs-ui ngs-ui-worker
```

更新後，所有開著的網頁都要重新整理一次。

G-8b 測試：選一個測試個案，在 DGM 與 DGX 網頁同時打開。

1. DGM 把變異 A 標為 2，DGX 把變異 B 標為 C，等兩邊都顯示「已儲存」。後存的那邊提示應有「已合併 …」，重新整理兩邊都應同時看到 A 與 B 的標記。
2. 兩邊都改 Comment（內容不同），後存的那邊應跳出對話框。選一邊後，重新整理確認結果。
3. 測完把測試標記清掉。

### 0.6.8 退役 `/home/n102968/NGS_UI`（2026-12-08，使用者決定，尚未執行）

目標：平台不再放在個人資料夾。使用者決定：Python 環境改放 `/opt/ngs_ui/venv`、DGM 的 Nextflow 工作目錄改為 `/scratch/ngs_ui/nf_work`；PRS 院內批次驗證 cohort_v1 不再跑、刪除；`tertiary_output_backup`（518G）與 12/2 搬家前的舊資料快照刪除。下列項目先保留原樣、不在本次範圍：`/home/n102968/2026_INTERVENE_PRS`、`/scratch/n102968`（含舊 `nf_work` 402G，已不再使用）、DGX 的 `~/bin`、SSH 金鑰 `~/.ssh/ngs_ui_dgx_ed25519`、DRAGEN 搜尋路徑 `/datalake_Intermediate/n102968`、服務以 `n102968` 帳號執行（改服務帳號另案）。

盤點結果（2026-12-08，DGM，`du -x`）：`prs_validation_work` 646G（cohort_v1，bind 到 `nf_work/prs/_validation_20261114/cohort_v1`）、`tertiary_output_backup` 518G、`nf_work` 402G（bind 自 `/scratch/n102968/nf_work`，fstab 第 22 行；cohort_v1 bind 為第 25 行）、`biotools` 175G（12/3 搬移時留下的 dbnsfp、gnomAD genome 檔、gnomad、AnnotSV，程式已不用）、`nf_work.hdd-backup-20261103-093439` 35G、`apptainer_cache` 6.8G，其餘（`data`、`OMIM`、`patient_*`、`phenotype_data`、`hosts`、`secrets.env` 等）是 12/2 搬家前的舊快照，datalake 已有現行版本。仍在使用的只有：web 與 worker 的 Python（`NGS-UI/.venv`，`hosts/dgm.env` 的 `NGS_UI_VENV_PYTHON`）、`data/host_settings.json` 的 dgm 工作目錄、`ngs-ui.service.d/50-ngs-scratch.conf`（啟動前檢查 nf_work 是掛載點）。共用快取指標 `contexts/shared-{dragen,nckuh}/work-dir.txt` 指向舊路徑。

Nextflow 暫存不搬：快取裡下游 task 的輸入是上游 work 目錄的絕對路徑，換路徑後大多會重算，搬 402G 沒有意義，直接用新的空目錄。影響：已跑過的個案重跑三級時，Nextflow 各步驟會重算一次（Pangolin 有自己的快取，不受影響）；個案 PRS 的暫存（重建的基因型等）不見，重跑 PRS 會從 gVCF 重做。已發布的 00–08 結果、PRS 分數與風險快照都不受影響。

R-1 建新的 Python 環境（不停服務）：

```bash
sudo install -d -o n102968 -g $(id -gn n102968) -m 0755 /opt/ngs_ui
```

```bash
OLD=/home/n102968/NGS_UI/NGS-UI/.venv; PY=$(readlink -f $OLD/bin/python); echo "base: $PY"; $PY -m venv /opt/ngs_ui/venv && $OLD/bin/pip freeze > /tmp/ngs_ui_freeze.txt && /opt/ngs_ui/venv/bin/pip install -r /tmp/ngs_ui_freeze.txt
```

```bash
diff <(/home/n102968/NGS_UI/NGS-UI/.venv/bin/pip freeze) <(/opt/ngs_ui/venv/bin/pip freeze) && echo 套件相同
```

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && time PYTHONPATH=backend /opt/ngs_ui/venv/bin/python -c "import app.main"
```

應印出「套件相同」，import 約 1–2 秒。

R-2 換成新的 Python（重啟一次）：

```bash
sed -i.bak-venv 's#^NGS_UI_VENV_PYTHON=.*#NGS_UI_VENV_PYTHON=/opt/ngs_ui/venv/bin/python#' /datalake_Intermediate/pipeline/NGS_UI/hosts/dgm.env
```

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && python3 scripts/install_ngs_ui_service.py --host dgm --timers
```

預覽確認 `ExecStart` 改為 `/opt/ngs_ui/venv/bin/...` 後，同一行加 `--install`，再：

```bash
sudo systemctl restart ngs-ui ngs-ui-worker
```

```bash
ps -u n102968 -o pid,args | grep -E "uvicorn|rq worker" | grep -v grep
```

兩個程序都應是 `/opt/ngs_ui/venv/bin/...`。回退：`mv hosts/dgm.env.bak-venv hosts/dgm.env`，再跑一次 `--install` 與 restart。

R-3 Nextflow 工作目錄與 cohort_v1（需沒有三級、PRS、Somatic 在跑）：

1. 建新目錄：

```bash
sudo install -d -o n102968 -g $(id -gn n102968) -m 2775 /scratch/ngs_ui /scratch/ngs_ui/nf_work
```

2. 網頁「設定 → 各主機路徑」把 dgm 的 Nextflow 工作目錄改成 `/scratch/ngs_ui/nf_work` 並儲存（有工作在跑時會拒絕）。之後送出的三級、PRS 都用新目錄。
3. 停用舊的掛載檢查（改名保留，systemd 只讀 `*.conf`），重啟讓服務不再依賴舊掛載：

```bash
sudo mv /etc/systemd/system/ngs-ui.service.d/50-ngs-scratch.conf /etc/systemd/system/ngs-ui.service.d/50-ngs-scratch.conf.bak-retire && sudo systemctl daemon-reload && sudo systemctl restart ngs-ui
```

4. 卸載三個 bind（cohort_v1 在兩個路徑各出現一次，最後才卸 nf_work）：

```bash
sudo umount /home/n102968/NGS_UI/nf_work/prs/_validation_20261114/cohort_v1; sudo umount /scratch/n102968/nf_work/prs/_validation_20261114/cohort_v1; sudo umount /home/n102968/NGS_UI/nf_work && findmnt -rn -o TARGET | grep n102968 || echo 已全部卸載
```

5. fstab 移除第 22、25 行（兩行都含 `/home/n102968/NGS_UI/nf_work`），先備份：

```bash
sudo cp -p /etc/fstab /etc/fstab.bak-retire-$(date +%Y%m%d) && sudo sed -i '\#/home/n102968/NGS_UI/nf_work#d' /etc/fstab && grep -n n102968 /etc/fstab; sudo systemctl daemon-reload && sudo findmnt --verify
```

6. 確認：「設定 → 檢查」工作目錄可寫、不在網路磁碟；送一個小的三級（1 例 WES），`/scratch/ngs_ui/nf_work/contexts/` 應出現 `shared-nckuh` 或 `shared-dragen`。

回退：`/etc/fstab.bak-retire-*` 還原、`sudo mount -a`，掛載檢查改回 `.conf`、daemon-reload，網頁工作目錄改回 `/home/n102968/NGS_UI/nf_work`，restart。

R-4 觀察期：整個資料夾改名，觀察幾天；有東西壞掉就表示還有沒找到的依賴，改回原名即可。

```bash
mv /home/n102968/NGS_UI /home/n102968/NGS_UI.retired
```

```bash
sudo journalctl -u ngs-ui -u ngs-ui-worker --since today | grep -iE "n102968/NGS_UI|No such file" | tail -20
```

R-5 刪除（觀察期沒有問題後）：內含 cohort_v1（646G）、`tertiary_output_backup`（518G）、舊快照（含病人資料與 `secrets.env`）、舊程式與 `.venv`。

```bash
rm -rf /home/n102968/NGS_UI.retired
```

有 Permission denied 時，對同一路徑改用 `sudo rm -rf`。可選：`/etc/systemd/system/ngs-ui*.bak-*`、`/etc/fstab.bak-*`、`50-ngs-scratch.conf.bak-retire` 都是舊設定備份，確認穩定後可刪。`/scratch/n102968/nf_work`（舊 Nextflow 暫存，含 cohort_v1 的盤點資料夾）依使用者決定暫留，平台已不使用，之後可刪。

repo 同步：`deploy/hosts/dgm.env.example` 的 `NGS_UI_VENV_PYTHON` 與工作目錄註解改為新路徑。`migrate_nf_work_to_scratch.py`、`migrate_prs_study_storage.py`、`migrate_ngs_ui_home.py` 的預設路徑是當時一次性搬遷用，保留作歷史，不再執行。

## 1. 現況盤點（從 repo 與說明文件找到的路徑）

### 1.1 兩台主機的路徑對照

| 內容 | DGM | DGX | 來源 |
|---|---|---|---|
| datalake Intermediate | `/home/datalake_Intermediate` | `/datalake_Intermediate` | `secondary_analysis.py:302-308` |
| datalake Raw | `/home/datalake_Raw` | `/datalake_Raw/datalake_Raw` | `config.SECONDARY_DGX_RAW_ROOT` |
| Reanalysis FASTQ | 看不到（DGM 沒掛 Raw 根目錄） | `/datalake_Raw/Other/Reanalysis` | `config.SECONDARY_WES_FASTQ_ROOTS` |
| 三級輸出（個案） | `/home/datalake_Intermediate/pipeline/tertiary_output` | `/datalake_Intermediate/pipeline/tertiary_output` | `config.PIPELINE_OUT_ROOT` |
| 二級輸出 | `/home/datalake_Intermediate/pipeline/nextflow_output` | `/datalake_Intermediate/pipeline/nextflow_output` | `config.SECONDARY_*` |
| 容器 SIF | `/home/datalake_Intermediate/pipeline/nextflow_containers`（優先）、`/home/pipeline/nextflow_containers`（fallback） | `/datalake_Intermediate/pipeline/nextflow_containers` | `dragen_cnv_rescue.py`、`pgx_reannotation.py`、`run_automap_roh.sh` |
| 三級 Nextflow 程式 | `/home/pipeline/tertiary_code`（本機磁碟） | `/datalake_Intermediate/pipeline/tertiary_code` | `DGM_DGX_tertiary_pipeline_guide_v3_6.md` 第 54–57 行 |
| 三級 profile | `dgm` | `dgx`（含 GPU lock，與二級搶卡） | 同上 |
| 二級／三級環境腳本 | `/home/pipeline/pipeline_code/NGS2ndAnalysis_env.sh`（三級 worker 預設） | `/datalake_Intermediate/pipeline/pipeline_code/NGS2ndAnalysis_env.sh` | `dragen_run.py:1972`、`config.SECONDARY_DGX_ENV_SCRIPT` |
| hg38 reference | `/home/pipeline/reference/hg38`（本機磁碟） | `/datalake_Intermediate/pipeline/reference`（內容待第 11.1 節確認） | `igv.py:53`、`mitomap_mito.py:43`、`annotate_spliceai.py:27` |
| Pangolin 快取 | `/home/pipeline/reference/hg38/tertiary/pangolin/cache/pangolin_scores.sqlite` | 未部署 | AGENTS.md §7 |
| Nextflow work（三級） | `~/NGS_UI/nf_work` ← bind mount 自 `/scratch/n102968/nf_work`（NVMe） | 無；二級用 `/raid/DGM/work` | `TERTIARY_SCRATCH_MIGRATION.md` |
| NGS_UI_HOME | `/home/n102968/NGS_UI`（本機） | 無 | `config.py` |
| 服務 | systemd `ngs-ui.service`（`KillMode=process`）＋ 5 個 timer | 無 | `deploy/systemd/` |

### 1.2 目前 NGS_UI_HOME 底下的東西（搬移的對象）

| 子目錄 | 內容 | 大小／特性 | 雙主機時應該 |
|---|---|---|---|
| `NGS-UI/` | git repo | 小 | 共用（DGM `git pull`，DGX 直接用） |
| `data/` | `users.db`、`manual_acmg.sqlite`（WAL）、`jobs/`、各種索引、`categories.json`、`session_secret`、`prs_config.json` | 小～中，**有 SQLite 與鎖** | 共用，但需處理 SQLite／鎖（第 5 節） |
| `patient_phenotype/`、`patient_documents/`（SQLite WAL）、`patient_list/`、`OMIM/`、`report/` | 判讀相關資料 | 小～中 | 共用 |
| `phenotype_data/` | hp.obo、HPO 知識庫快照、gene_disease | 數 GB | 共用 |
| `biotools/` | GeneBe 主 DB＋44 GB SQLite cache、GPN-MSA、GPN-Star（V/M 約 110 GB）、LitVar2、ClinVar latest、院內 AF、acmg_refs、Exomiser／LIRICAL、PRS 模型、`cds_combined.bed` | **最大，部分為隨機讀取** | 見第 3 節（共用或同路徑各自一份） |
| `nf_work/` | 三級 Nextflow cache、PRS work | 很大、寫入頻繁 | **各主機自己的本機磁碟，不共用** |
| `secrets.env` | GeneBe API 帳密等 | 小 | 共用（DGX 不會用到 GeneBe API） |

---

## 2. 核心設計：讓兩台看到相同的路徑

### 方案 A（建議）：在 DGX 上用 bind mount 補出 DGM 的路徑

在 DGX 上（需要 root，寫進 `/etc/fstab`，與 DGM 上 `nf_work` 的做法相同）：

```
/datalake_Intermediate        → /home/datalake_Intermediate   (bind)
/datalake_Raw/datalake_Raw    → /home/datalake_Raw            (bind)
```

之後 DGX 上的 NGS-UI 一律從 `/home/datalake_Intermediate/pipeline/NGS_UI/NGS-UI` 啟動，
`NGS_UI_HOME=/home/datalake_Intermediate/pipeline/NGS_UI`。

好處：

- 既有個案裡所有 `/home/datalake_*` 路徑（`pipeline_source.json`、PRS、檔案清單、job state）在 DGX 直接可用，**不用改寫舊資料**。
- review TSV manifest 的路徑簽章兩台相同，不會互相觸發重建。
- 平台裡大部分 `/home/datalake_*` 預設值不用改。
- 用 bind mount 而不是 symlink：程式多處 `Path.resolve()`，symlink 會被解析成 `/datalake_*`，路徑又不一致了。

仍然要處理的：`/home/pipeline/...`（reference、tertiary_code、本機容器）兩台內容與位置不同，
**不建議**在 DGX 上假造 `/home/pipeline`，改用「主機設定檔」指定（第 4 節）。

### 方案 B（DGX 沒有 root 時）：程式內加路徑轉換層

- 新增 `services/host_paths.py`：`localize(path)` 依主機把 `/home/datalake_Intermediate` ↔ `/datalake_Intermediate`、`/home/datalake_Raw` ↔ `/datalake_Raw/datalake_Raw` 互換（完整路徑元件比對；`cleanup_secondary_duplicates.py` 已有雙向對應的前例）。
- 所有「讀取既有檔案裡的路徑」的地方都要經過它：`pipeline_source.json`（`roh.py`、`pgx_concordance.py`、`sample_loader.py`、`unregistered_samples.py`、`snv_zygosity.py`）、PRS gVCF／run 路徑、檔案清單、IGV、job state。
- 簽章：review TSV manifest 的 `overlay.path`、`candidate_bed.path`、GPN 資料庫 `path` 必須在比對前正規化成同一種寫法（或比對時忽略路徑、只比大小／mtime／hash），否則兩台互相重建。
- 每主機各自的索引檔（`data/hosts/{dgm,dgx}/pipeline_vcf_index.json` 等），或索引一律存正規化路徑。

方案 B 改動範圍大、容易漏，漏一處就是「DGX 上某功能讀不到檔」。**能拿到 DGX root 就用方案 A。**

---

## 3. 新目錄規劃

```
datalake_Intermediate/pipeline/NGS_UI/        ← NGS_UI_HOME（兩台共用）
├── NGS-UI/                                   ← repo（DGM git pull；DGX 不需網路）
├── data/  patient_phenotype/  patient_documents/  patient_list/
├── OMIM/  report/  phenotype_data/  vcf/  secrets.env
├── biotools/                                 ← 見下方選項
├── venv-dgm/  venv-dgx/                      ← 各主機的 Python 環境（第 8 節）
└── hosts/
    ├── dgm.env                               ← DGM 主機設定（第 4 節）
    └── dgx.env                               ← DGX 主機設定
```

**各主機本機（不放 datalake）**：

- 三級 Nextflow work／cache（`NGS_UI_TERTIARY_NF_WORK_ROOT`）：DGM 沿用 `/scratch/n102968/nf_work`（目前 bind 在 `~/NGS_UI/nf_work`，搬家後改用 env 直接指向）；DGX 用 `/raid/DGM/ngs_ui_nf_work` 之類的本機 RAID。Nextflow 的 LevelDB 快取不能放網路檔案系統給兩台同時用，`-resume` 也以輸入檔的絕對路徑計 hash，兩台本來就無法共用快取。
- PRS work（`NGS_UI_PRS_WORK_ROOT`，預設跟著上面走）。
- Redis（Exomiser/LIRICAL 佇列）。

**biotools 兩個選項**：

| 選項 | 做法 | 優點 | 缺點 |
|---|---|---|---|
| B1 共用 | 放 datalake，兩台讀同一份 | 只有一份、更新（ClinVar／LitVar2／HPO）DGX 自動拿到；簽章一致 | GeneBe 44 GB SQLite、院內 AF 的大量查詢走網路，後處理可能變慢（之前本機隨機讀就曾一批 10 小時）。**先量測再決定** |
| B2 同路徑各一份 | 兩台都把本機磁碟上的 biotools 掛在**同一個路徑**（例如 `/opt/ngs_biotools`），DGM 更新後 `rsync -a`（保留 mtime）到 DGX | 本機速度 | 要維護同步；只要大小／mtime 不同，review 簽章就不同，DGX 開個案會重建 GPN 欄位 |

建議先用 B1，在階段 1 量一次 WES／WGS 後處理時間；太慢再只把 GeneBe SQLite 與院內 AF 改成 B2。

**（2026-12-03）已量測並決定：不採 B1。整個 biotools 放各主機本機 `/home/pipeline/reference/hg38/ngs_ui/`，datalake 只放母本，見第 0.6 節。**

---

## 4. 主機設定：`NGS_UI_HOST=dgm|dgx`

新增一個主機設定（例如 `config.HOST_ROLE`，env `NGS_UI_HOST`，必填，缺值拒絕啟動，避免猜錯）。
各主機的 systemd unit／啟動腳本載入 `hosts/{host}.env`，把主機相關路徑全部集中在這裡：

```
# hosts/dgx.env（示意，路徑需實地確認）
NGS_UI_HOST=dgx
NGS_UI_HOME=/home/datalake_Intermediate/pipeline/NGS_UI
NGS_UI_TERTIARY_NF_WORK_ROOT=/raid/DGM/ngs_ui_nf_work
NGS_UI_TERTIARY_CONFIG=/datalake_Intermediate/pipeline/tertiary_code/nextflow_tertiary.config
NGS_UI_TERTIARY_MAIN=/datalake_Intermediate/pipeline/tertiary_code/main_tertiary.nf      # 新增
NGS_UI_TERTIARY_PROFILE=dgx                                                              # 新增
NGS_UI_TERTIARY_ENV_SCRIPT=/datalake_Intermediate/pipeline/pipeline_code/NGS2ndAnalysis_env.sh
NGS_UI_REF_DIR=/datalake_Intermediate/pipeline/reference/hg38                           # 新增，統一取代各處 /home/pipeline/reference/hg38
NGS_UI_IGV_REF_DIR=${NGS_UI_REF_DIR}
NGS_UI_CONTAINER_DIR=/datalake_Intermediate/pipeline/nextflow_containers                # 新增
NGS_UI_GENEBE_API_ENABLED=false                                                         # 已存在
NGS_UI_INTERNET=false                                                                   # 新增，關掉所有下載／外部 API
NGS_UI_CDS_CANDIDATE_BED=/home/datalake_Intermediate/pipeline/NGS_UI/biotools/cds_combined.bed
TABIX_BIN=...  BCFTOOLS_BIN=...  JAVA_BIN=...                                           # 兩台都寫絕對路徑
```

### 4.1 依主機切換的功能

| 功能 | DGM | DGX | 說明 |
|---|---|---|---|
| 開個案、判讀、匯出報告、個案清單 | ✅ | ✅ | |
| 三級分析 | `-profile dgm`、`/home/pipeline/tertiary_code` | `-profile dgx`、`/datalake_Intermediate/pipeline/tertiary_code` | 第 6 節 |
| GeneBe live API | ✅ | ❌（只查本機 DB＋API cache） | `NGS_UI_GENEBE_API_ENABLED=false` 已有 |
| ClinVar 每週、LitVar2 每月、HPO 更新、ClinVar 病例表、ACMG 參考表、VCEP 規格、Orphanet／MONDO、PRS 準備下載 | ✅ | ❌（按鈕停用並說明「請在 DGM 執行」） | biotools 共用時 DGX 直接用到更新結果 |
| 二級分析 | 產生指令，貼到 DGX（現況） | **直接啟動**、直接清 work | 第 7 節 |
| EMR／GC 紀錄 | ✅ | 需測試 DGX 能否連 HIS／APIM | 連不到就 `NGS_UI_EMR_CLIENT_ID` 留空 |
| Exomiser／LIRICAL | ✅ | 需 DGX 有 java＋Redis | |
| Somatic | `NGS_UI_SOMATIC_CONFIG` 各主機一份 | 同 | 工具路徑不同 |
| PRS | `data/prs_config.json` 有 DGM 絕對路徑 | 需主機別設定或方案 A | |
| systemd timer | 檔案清單／VCF／FASTQ 索引、ClinVar、LitVar2 | **都不跑** | 避免重複；更新只在 DGM |
| 瀏覽器端外部資源（igv.js、jsPDF、Fuse.js 從 jsDelivr 載入） | 不受影響 | 不受影響 | 由使用者電腦下載，不是伺服器；只要使用者電腦能上網 |

前端：`/api/options`（或新的 `/api/host`）回傳主機與可用功能，標題列顯示目前主機（例如「DGX」小標籤），
停用的按鈕顯示原因。

---

## 5. 兩台同時運作要處理的問題

若只採「同一時間只有一台在跑」（階段 2），本節只有 5.1、5.4 必做。

### 5.1 SQLite 放在網路檔案系統

- `manual_acmg.sqlite`、`patient_documents/documents.sqlite`、WES 出現次數表使用 **WAL 模式**。SQLite 官方說明 WAL 不能用在網路檔案系統（需要共享記憶體），即使只有一台主機寫，放到 NFS 上也有損壞風險。
- 建議：搬到 datalake 前，把這幾個改成 `journal_mode=DELETE`（加一個「共用儲存」設定），並在階段 1 用兩台同時寫的壓力測試確認鎖有效。
- `users.db`、`omim.sqlite`、`file_index` 等 rollback journal 模式依賴 POSIX 鎖；NFSv4 一般可用，NFSv3 要看 lockd。**先確認檔案系統類型。**

### 5.2 job 的 PID 檢查與取消（兩台同時跑時最危險）

- `dragen_jobs._pid_alive()`、`litvar2_jobs`、`hpo_update`、`prs_jobs`、`somatic`、`nextflow_work` 都用 `os.kill(pid, 0)` 判斷 worker 是否還活著。DGX 讀到 DGM 的 running job，本機查不到那個 PID，會把它**標成 failed**。
- 取消用 `os.killpg(pid)`：在另一台按「終止」會對**本機剛好同號的無關程序**送 SIGTERM。
- 修改：job state 記 `host`；只有本機的 job 才做 PID 檢查與取消，另一台的 job 只顯示狀態（必要時加 heartbeat 判斷是否失聯），取消按鈕提示「請到 DGM／DGX 操作」或改用跨主機取消檔。

### 5.3 鎖

- 個案鎖（`.sample_locks`）兩台**應該共用**：避免同一個案同時在兩台跑三級。依賴 `flock` 跨主機生效，需測試。
- Nextflow 快取鎖（`.nextflow_locks/{dragen,nckuh}.lock`）放在共用的 `data/jobs/tertiary/`，兩台會互相等待，但兩台的快取其實是分開的。改成 `{host}-{mode}.lock`。
- Nextflow work 清理（`nextflow_work.py`）只看得到本機程序；work 分開放本機後各清各的即可。

### 5.4 一定會碰到的：路徑簽章

- review TSV manifest 記錄 overlay、candidate BED、GPN 資料庫的路徑與 tabix／Polars 版本。兩台只要路徑、`tabix` 位置或 Polars 版本不同，開同一個案就會重建（WGS 數分鐘）且來回重建。
- 方案 A＋兩台都用絕對路徑的 `TABIX_BIN`＋相同 Polars 版本即可避免。
- 另外 `snv_review.DEFAULT_CANDIDATE_BED = Path.home()/"NGS_UI"/"biotools"/"cds_combined.bed"` 是用**服務帳號的 home**，不是 `NGS_UI_HOME`：搬家後在 DGM 仍指向舊位置，在 DGX 會找不到。需改成從 `BIOTOOLS_DIR` 推導（或兩台都設 `NGS_UI_CDS_CANDIDATE_BED`）。

### 5.5 其他

- 記憶體內快取多半以檔案 mtime／簽章判斷是否過期，另一台寫入後可感知；個案清單總表、未登錄個案索引已有檔案鎖與原子替換。階段 3 前逐一確認。
- 兩台的 `n102968` UID／GID 必須相同（或 NFSv4 idmap 正確），群組 `dgm_nckuh`、`umask 0002`，否則一台寫的檔另一台改不動。
- `session_secret` 共用，兩台的登入 cookie 格式相同（但網址不同，仍需分別登入）。

---

## 6. DGX 上跑三級

程式需參數化的地方：

| 位置 | 現況 | 改法 |
|---|---|---|
| `dragen_run.py:1950` | `main_tertiary.nf` 寫死 `/home/pipeline/tertiary_code/` | `NGS_UI_TERTIARY_MAIN` |
| `dragen_run.py:1951` | `-profile dgm` 寫死 | `NGS_UI_TERTIARY_PROFILE` |
| `dragen_run.py:65`、`:1972` | config、env script 預設 DGM 路徑 | 主機設定檔 |
| `tertiary_workspace.py:116` | 只覆寫 `profiles { dgm {...} }` 的暫存／快取路徑 | 依 profile 名稱產生（`dgx` profile 的 cacheDir／tmp 設定不能蓋掉 NGS-UI 的 job 專用目錄） |
| 後處理 | `annotate_spliceai.py:27-28`（reference、VEP SIF）、`mitomap_mito.py:43`、`inhouse_af_mito.py:33`、`dragen_cnv_rescue.py:276-288`、`pgx_reannotation.py:307` 預設 `/home/pipeline/...` | 統一讀 `NGS_UI_REF_DIR`／`NGS_UI_CONTAINER_DIR` |
| `run_automap_roh.sh:25,29` | `--bind /home`、以 `/home/*` 判斷是否需額外 bind | 方案 A 下仍可運作；方案 B 要改成依實際路徑 bind |
| GeneBe | live API | DGX 設 `NGS_UI_GENEBE_API_ENABLED=false`；未命中的點位在 DGX 處理的個案會缺 GeneBe 分類，之後可在 DGM 對該個案補跑 GeneBe（需提供補跑指令） |
| 輸入路徑 | 三級 modal 的 DRAGEN／in-house VCF 搜尋根目錄 | 方案 A 下不變；方案 B 要依主機換根目錄 |

Nextflow pipeline 本身（不在 NGS-UI repo）要先確認：

- DGX 的 `/datalake_Intermediate/pipeline/tertiary_code` 與 DGM 的 `/home/pipeline/tertiary_code` 是**同一版**（v3.8，82 欄）；兩份是分開維護的，版本不同會產生不同欄位，或觸發「舊 81 欄」的嚴格檢查失敗。
- DGM 已部署的修改：Pangolin 跨個案快取（`docs/ops/pangolin_cache/`，`PANGOLIN_SCORE.nf` 與快取 DB）、VEP 記憶體宣告（只加在 `dgm` profile）。DGX 版要另外部署；Pangolin 快取可考慮放 datalake 兩台共用（SQLite，僅 Nextflow task 內短時間寫入，仍要考慮 5.1 的鎖問題）。
- DGX 跑 dbNSFP 5.3a（Research-only `--academic_dbnsfp`）、SpliceAI score VCF、VEP cache 等 reference 是否齊全。
- 第一次在 DGX 跑同一批個案時，Nextflow 快取不在 DGX 上，所有 task 都會重算（之後就正常 `-resume`）。
- 進度條的時間估計檔 `_timing_profile.json` 以 `pipeline_type:seq_type` 為 key；DGX 速度不同，key 加上主機名稱較準。

---

## 7. DGX 上直接跑二級

現況：DGM 上的 NGS-UI 寫 samplesheet 到 staging，產生一段 shell（含內嵌的 `nextflow_work.py` guard、QC 腳本需先複製到 `${PIPELINE_CODE}/scripts/`），使用者貼到 DGX 的 tmux 執行；清理也是產生指令貼上。

在 DGX 上啟動 NGS-UI 時：

- 「建立 samplesheet」後多一個「直接啟動」：以服務帳號開 detached tmux session（沿用 `_launch_command()` 產生的同一段 shell，`ngs2_{batch}`），進度與 Log 可從 `${OUT_DIR}/nextflow.log`、`pipeline_info/` 讀。
- QC 腳本與 guard 直接用 repo 內的 `scripts/secondary_qc_report.py`、`backend/app/services/nextflow_work.py`，不用再複製到 `${PIPELINE_CODE}` 或 `/tmp`。
- 「DGX2 清理」直接執行（目前是產生指令），沿用同一個 guard 與 admission lock。
- `scripts/inhouse_af/sync_to_dgx.sh` 這類「把程式複製到 DGX」的流程可以退役（repo 已在 datalake）。
- 在 DGM 啟動時維持現在的「產生指令」行為。
- 注意 DGX 上服務帳號要能使用 GPU lock（`/tmp/nxf_gpu_locks/`）、`dgm_nckuh` 群組與 `/raid/DGM/work` 權限；`NGS2ndAnalysis_env.sh` 會清掉殘留 GPU lock，NGS-UI 啟動多個批次時要避免互相清掉正在用的 lock（需讀該腳本確認）。

---

## 8. DGX 的執行環境（沒有網路）

| 項目 | 做法 |
|---|---|
| Python | 先查 DGX 的 Python 版本（需 ≥3.10）。在 DGM 用 `pip download -r backend/requirements.txt --only-binary=:all: --platform manylinux2014_x86_64 --python-version 3.X -d wheelhouse` 下載 wheel，到 DGX `python3 -m venv venv-dgx && venv-dgx/bin/pip install --no-index --find-links wheelhouse -r requirements.txt`。兩台盡量同一個 Python 次版本與套件版本（Polars 版本會進簽章）。 |
| 外部程式 | `nextflow`、`apptainer` DGX 已有；需確認 `bcftools`、`tabix`、`bgzip`、`pigz`、`java`（Exomiser／LIRICAL）、`tmux`、`redis-server`、GNU `stat`、`awk`。缺的用既有容器（例如 `bcftools_1.23.1.sif`）或從 DGM 帶靜態檔。 |
| 服務管理 | 有 root：比照 DGM 建 `ngs-ui.service`（`KillMode=process`，`EnvironmentFile=.../hosts/dgx.env`，`RequiresMountsFor=` 兩個 bind mount 與本機 nf_work）。沒有 root：用 tmux／`nohup` 啟動腳本（重開機需手動重啟）。 |
| 連線 | 確認使用者電腦能連到 DGX（10.11.33.75）的 8765 port（防火牆）。DGX 對內網的 HIS／EMR 是否可連要實測。 |
| 更新程式 | DGM 上 `git pull`，兩台各自重啟服務。注意：DGM pull 之後，DGX 上正在跑的服務仍是舊程式，**兩台要一起重啟**，避免新舊版同時寫同一份資料。 |

---

## 9. 搬移步驟（建議順序）

### 階段 0：盤點（唯讀，兩台都跑）

在兩台各貼一次第 11 節的盤點指令，把輸出貼回來，用來決定方案 A／B、biotools 放哪、缺哪些工具。

### 階段 1：複製到 datalake，仍只在 DGM 跑

程式準備已完成（v10.87 主機設定與 SQLite 模式；v10.89 排程範本、搬家工具、簽章不看路徑）。實際步驟（全部在 DGM，以 n102968 執行）：

1. **部署 v10.89**：`git pull && sudo systemctl restart ngs-ui`，再 `python3 scripts/install_ngs_ui_service.py --timers` 預覽、`--timers --install` 把排程改成範本（仍指向現行路徑；2026-11-30 已完成）。在 `hosts/dgm.env` 加一行 `NGS_UI_VENV_PYTHON=/home/n102968/NGS_UI/NGS-UI/.venv/bin/python`，再 `--timers --install` 一次，把 `ngs-ui-worker.service`（Exomiser／LIRICAL 的 RQ worker，原本手動建立）也改成範本。
2. **唯讀檢查**：`python3 scripts/migrate_ngs_ui_home.py`。看：最上層每一項是複製還是略過、總大小與 datalake 剩餘空間、資料夾內有沒有其他掛載點（有就拒絕複製）、哪些檔案寫著舊路徑、共用 venv 在 DGM 能否 import 以及和現行 `.venv` 的套件差異。
3. **第一次複製（服務照常運作）**：在 tmux 內 `python3 scripts/migrate_ngs_ui_home.py --copy`，約 550G，可能數小時；可重複執行補差異。
4. **停機窗口**：確認沒有三級／二級／PRS／Somatic／PGx 工作在跑，`sudo systemctl stop ngs-ui-file-index-update.timer ngs-ui-litvar2-update.timer ngs-ui-clinvar-update.timer`、`sudo systemctl stop ngs-ui ngs-ui-worker`，再 `python3 scripts/migrate_ngs_ui_home.py --final`。它會：拒絕在仍有服務／工作／開啟中檔案時執行；把來源殘留的 SQLite WAL 併回資料庫；以 `--delete` 做最後複製（目標的 `python3.12/`、`venv/`、`_setup/` 保留）；對個案判讀狀態（data、patient_*、OMIM、hosts、secrets.env 等，biotools／phenotype_data／repo 以外）與所有 ≤8 GB 的 SQLite 用 checksum 再比一次；把 biotools／phenotype_data 的修改時間補到奈秒一致；比對檔案清單、≤2 GB SQLite `quick_check`；通過後在目標寫 `.ngs_ui_migration.json`，之後不能再對同一目標 `--copy`／`--final`（避免舊資料蓋掉新資料）。來源不改動，就是回退點。
5. **修正寫著舊路徑的檔案**（`--final` 最後列出；目前已知 `data/prs_config.json` 的 `multi_model_dir` 等 PRS 路徑）。`hosts/dgm.env` 的 `NGS_UI_TERTIARY_NF_WORK_ROOT=/home/n102968/NGS_UI/nf_work` 是刻意保留（nf_work 留在本機 NVMe），不用改。
6. **切換**：`cd /home/datalake_Intermediate/pipeline/NGS_UI/NGS-UI && python3 scripts/install_ngs_ui_service.py --host dgm --timers` 預覽，確認後加 `--install`（web、worker、排程一起）。Python 取 `hosts/dgm.env` 的 `NGS_UI_VENV_PYTHON`：DGM 用本機 `.venv`（實測 import 1.6 秒，datalake 共用 venv 4.8–6.6 秒），所以舊目錄的 `.venv` 在切換後仍會用到，不能刪。drop-in `50-ngs-scratch.conf`（nf_work 掛載檢查）照舊有效。
7. **啟動**：`sudo systemctl start ngs-ui ngs-ui-worker`，再 `sudo systemctl start` 三個 timer。
8. **驗證**：`/api/host` 的 data_root 為 nfs4、SQLite 模式 DELETE；開數個 WES／WGS 個案，log 不應出現 `snv_review.rebuild_start`，In-house ACMG 不應顯示「已過期」；判讀儲存、匯出 DOCX、Documents 上傳、manual ACMG 儲存；之後跑一批 WES 三級，比較後處理時間（GeneBe 快取不應重建）。
9. **回退**：`cd /home/n102968/NGS_UI/NGS-UI && python3 scripts/install_ngs_ui_service.py --host dgm --timers --install`，再 `sudo systemctl restart ngs-ui ngs-ui-worker`。切換後在新位置做的判讀不會出現在舊目錄，回退前要評估。之後 `git pull` 改在新 repo 執行。

**唯讀檢查結果（2026-11-30）**：複製 549.6 GB（biotools 691G 扣掉 dbnsfp 與 gnomAD genome 檔），datalake 剩 11.2 TB；資料夾內只有 nf_work（含 PRS 研究 bind）一個掛載點，不複製；指向舊位置的 symlink 0 個；需要手改的設定只有 `data/prs_config.json` 的 `multi_model_dir`（GeneBe api_pending、ClinVar／LitVar2／gene_disease manifest、unregistered_samples 的舊路徑只是紀錄）；`.nf_work.ngs-ui-locks/`、`.prs_storage_tool/`、`apptainer_tmp/` 留在本機不複製。

**為什麼搬家不會讓個案重建**（v10.89）：review TSV（candidate BED、GPN-MSA／Star）、In-house ACMG 結果（參考表、ClinVar 病例表）、GeneBe SQLite 快取的有效性比對都改為不看檔案路徑（GeneBe 另不看 ctime），只看大小、修改時間與內容版本。`--final` 會把修改時間補到奈秒一致；若 datalake 無法保存奈秒時間，報告會列出無法設定的檔案，這些檔案對應的個案第一次開啟時才重建。

### 階段 2：DGX 可啟動（兩台不同時跑）

1. DGX 設 bind mount（方案 A）、建 venv、主機設定檔、Redis。
2. 停 DGM 服務 → 啟 DGX 服務 → 驗證開個案（不應重建）、判讀、匯出、IGV（BAM 與 reference 路徑）、Documents。
3. DGX 上試跑一例三級（`-profile dgx`），比對輸出與 DGM 跑同一例的結果（03 TSV 逐欄、08 overlay）。

### 階段 3：同時運作

完成第 10 節 P2 後，先只讓 DGX 做「唯讀瀏覽＋三級」，判讀仍以 DGM 為主，觀察一段時間再全面開放。

### 階段 4：二級直接啟動

完成第 7 節的修改，DGX 上的二級改為直接啟動；DGM 保留產生指令。

---

## 10. 程式修改清單（尚未實作）

**P0：搬到 datalake 就需要（只在 DGM 跑也需要）**

> **v10.87（2026-11-30）已完成**：SQLite 依檔案系統自動選 DELETE／WAL（`services/storage.py`）、candidate BED 跟著 `BIOTOOLS_DIR`、`NGS_UI_HOST`＋`/api/host`、刪除確認路徑由後端提供、`deploy/hosts/*.env.example`＋`deploy/systemd/ngs-ui.service.in`＋`scripts/install_ngs_ui_service.py`。主機設定檔已含 `NGS_UI_TERTIARY_NF_WORK_ROOT`。**v10.89 已完成**：timer units 改為範本（`deploy/systemd/ngs-ui-*-update.service.in`，安裝工具 `--timers`／`--timer NAME`）、搬家工具 `scripts/migrate_ngs_ui_home.py`、review／ACMG engine／GeneBe 快取的有效性比對不看檔案路徑。
>
> **DGM 已改用新 unit（2026-11-30 14:55）**：`install_ngs_ui_service.py --host dgm --install` 安裝 `ngs-ui.service`（原檔備份 `/etc/systemd/system/ngs-ui.service.bak-20261130-145555`），建立 `/home/n102968/NGS_UI/hosts/dgm.env`（0640，EMR client id 由原 `emr.conf` 帶入）；移除重複的 drop-in `emr.conf`、`override.conf`（備份在 `~/ngs-ui-dropins-backup-20261130-145555/`），保留 `50-ngs-scratch.conf`（nf_work 掛載檢查）。重啟後確認：`KillMode=process`、`UMask=0002`、`EnvironmentFiles=…/hosts/dgm.env`、執行中程序有 `NGS_UI_HOST=dgm`、`NGS_UI_TERTIARY_NF_WORK_ROOT=/home/n102968/NGS_UI/nf_work`、EMR id，啟動 log 沒有 host check 警告或錯誤。回退：還原 unit 備份與兩個 drop-in 後 `daemon-reload`、restart。

- `snv_review.DEFAULT_CANDIDATE_BED` 改由 `BIOTOOLS_DIR` 推導。
- `deploy/systemd/*.service` 改用 `EnvironmentFile`，不寫死 `/home/n102968/NGS_UI`；安裝腳本跟著改。
- WAL 模式的 SQLite（`manual_acmg.py:406`、`patient_documents.py:180`、`acmg_engine/recurrence.py:77`）在共用儲存上改 `DELETE`。
- `NGS_UI_TERTIARY_NF_WORK_ROOT` 明確設定（不要再依賴 `NGS_UI_HOME/nf_work`）。
- 前端刪除確認文字 `app.js:14759` 寫死的路徑改由後端提供。

**P1：DGX 能啟動與跑三級**

- 新增 `NGS_UI_HOST`（必填）與 `/api/host`；前端顯示主機、停用無網路功能。
- 三級：`NGS_UI_TERTIARY_MAIN`、`NGS_UI_TERTIARY_PROFILE`；`tertiary_workspace.nextflow_config()` 依 profile 覆寫。
- `NGS_UI_REF_DIR`、`NGS_UI_CONTAINER_DIR` 取代各處 `/home/pipeline/reference/hg38`、`/home/pipeline/nextflow_containers`（IGV、mitomap、in-house AF mito、SpliceAI、AnnotSV rescue、PGx 重新註解、AutoMap）。
- `NGS_UI_INTERNET=false` 時：GeneBe API、ClinVar／LitVar2／HPO 更新、各種下載腳本拒絕執行並說明。
- 只採方案 B 時：`host_paths.localize()` 與所有讀取已存路徑的位置、簽章正規化、主機別索引。

**P2：兩台同時跑**

- job state 加 `host`；PID 檢查與取消只對本機 job（`dragen_jobs`、`litvar2_jobs`、`hpo_update`、`prs_jobs`、`somatic`、`nextflow_work`、`pgx_reannotation`）。
- Nextflow 快取鎖改主機別；`_timing_profile.json` key 加主機。
- timer 只在 DGM 安裝；檔案清單索引只由一台建。
- 跨主機鎖測試工具（兩台同時對同一檔取 `flock`／SQLite 寫入）。

**P3：DGX 直接跑二級**

- 二級「直接啟動」與「直接清理」（只在 `NGS_UI_HOST=dgx` 顯示）；QC 腳本、guard 直接從 repo 執行。

---

## 11. 待確認事項與盤點指令

請使用者確認：

1. ~~DGX 能否取得 root~~：兩台都在 sudo 群組，方案 A 可行。**新增：兩台 n102968 UID 不同（1006／1003），能否請管理者統一。**
2. 兩台要不要同時跑 NGS-UI，還是一台備援即可。
3. 使用者電腦能否連 DGX 的 8765 port；DGX 能否連 HIS／EMR。
4. DGX 的 hg38 reference、VEP cache、dbNSFP、SpliceAI score VCF 位置；DGX 版 `tertiary_code` 是否與 DGM 同版。
5. biotools 先共用（B1）還是同路徑各一份（B2）。

兩台各執行一次（唯讀、不寫任何檔案），把輸出貼回來：

```bash
echo "== host"; hostname; id; umask
echo "== mounts"; df -hT /home/datalake_Intermediate /datalake_Intermediate /home/datalake_Raw /datalake_Raw 2>&1; mount | grep -i datalake
echo "== same files?"; ls -lid /home/datalake_Intermediate/pipeline /datalake_Intermediate/pipeline 2>&1
echo "== pipeline dirs"; ls -ld /home/pipeline/{reference,tertiary_code,nextflow_containers,pipeline_code} /datalake_Intermediate/pipeline/{reference,tertiary_code,nextflow_containers,pipeline_code} 2>&1
echo "== tertiary code version"; for d in /home/pipeline/tertiary_code /datalake_Intermediate/pipeline/tertiary_code; do [ -f "$d/main_tertiary.nf" ] && { echo "$d"; md5sum "$d/main_tertiary.nf" "$d/nextflow_tertiary.config"; grep -n "^\s*\(dgm\|dgx\)\s*{" "$d/nextflow_tertiary.config"; }; done
echo "== tools"; for t in python3 nextflow apptainer singularity bcftools tabix bgzip pigz java tmux redis-server rsync; do printf '%-14s %s\n' "$t" "$(command -v $t || echo MISSING)"; done
python3 --version; python3 -c "import polars, fastapi; print('polars', polars.__version__, 'fastapi', fastapi.__version__)" 2>&1
echo "== disk for local work"; df -h /scratch /raid 2>&1
echo "== NGS_UI size (DGM only)"; du -sh /home/n102968/NGS_UI/* 2>/dev/null | sort -h | tail -20
```

（`/home/n102968/NGS_UI/nf_work` 是 bind mount，`du` 會把 NVMe 上的大小也算進去，屬正常。）

### 11.3 第四輪盤點（唯讀）：reference 差異與 config 引用

DGM 上執行（會用到第 11.2 節留下的 `/tmp/ref_dgm.txt`、`/tmp/ref_dgx.txt`，如果已被清掉就重跑 11.2）：

```bash
bash <<'EOF'
echo "== only in DGM (by top dir)"
diff /tmp/ref_dgm.txt /tmp/ref_dgx.txt | grep '^<' | awk '{print $2}' | cut -d/ -f2 | sort | uniq -c
echo "== only in DGX (by top dir)"
diff /tmp/ref_dgm.txt /tmp/ref_dgx.txt | grep '^>' | awk '{print $2}' | cut -d/ -f2 | sort | uniq -c
echo "== same name, different size"
join <(awk '{print $1, $2}' /tmp/ref_dgm.txt) <(awk '{print $1, $2}' /tmp/ref_dgx.txt) | awk '$2 != $3'
echo "== non-gnomad differences (full)"
diff /tmp/ref_dgm.txt /tmp/ref_dgx.txt | grep -v '/gnomad/' | grep '^[<>]'
echo "== what configs reference (DGM copy)"
grep -nE "gnomad|dbNSFP|dbnsfp|clinvar|spliceai" /home/pipeline/tertiary_code/nextflow_tertiary.config | head -40
echo "== modules using gnomad genome vcf"
grep -rnlE "gnomad\.genomes|gnomad_genome|gnomad_dir" /home/pipeline/tertiary_code/modules /home/pipeline/tertiary_code/main_tertiary.nf 2>/dev/null | head
EOF
```

### 11.2 第三輪盤點（唯讀，2026-11-30 第二輪結果之後）

DGM（DGM 看得到兩份 reference 與兩份 tertiary_code）。整段包在 `bash <<'EOF'` 裡，複製時少貼一行就整段不執行，不會卡在等鍵盤輸入；`vep_cache` 底下檔案很多，只比到第 3 層：

```bash
bash <<'EOF'
echo "== dgx profile"
sed -n '/^\s*dgx\s*{/,/^    }/p' /home/pipeline/tertiary_code/nextflow_tertiary.config | grep -nE "dir|path|ref|bind|runOptions|gpu" | head -30
echo "== reference tertiary diff (name+size, depth<=3)"
( cd /home/pipeline/reference/hg38/tertiary && timeout 300 find . -maxdepth 3 -type f -printf '%p %s\n' | sort ) > /tmp/ref_dgm.txt
( cd /home/datalake_Intermediate/pipeline/reference/hg38/tertiary && timeout 300 find . -maxdepth 3 -type f -printf '%p %s\n' | sort ) > /tmp/ref_dgx.txt
wc -l /tmp/ref_dgm.txt /tmp/ref_dgx.txt
diff /tmp/ref_dgm.txt /tmp/ref_dgx.txt | head -40
echo "== vep_cache versions"
ls /home/pipeline/reference/hg38/tertiary/vep_cache/* /home/datalake_Intermediate/pipeline/reference/hg38/tertiary/vep_cache/* 2>&1 | head
echo "== uid 1003 files on datalake pipeline (depth<=2)"
timeout 300 find /home/datalake_Intermediate/pipeline -maxdepth 2 -uid 1003 -printf '%p\n' 2>/dev/null | head -30
echo "== n159488_backup"
id n159488_backup; last -n 3 n159488_backup 2>/dev/null | head -3
EOF
```

### 11.1 第二輪盤點（唯讀）

DGM：

```bash
echo "== service"; systemctl cat ngs-ui 2>/dev/null | grep -E "ExecStart|Environment|WorkingDirectory|User|UMask"
echo "== uid owners"; getent passwd 1003 1006
echo "== tertiary_code diff"; diff -rq -x .nextflow -x 'work' -x '*.bak-*' /home/pipeline/tertiary_code /home/datalake_Intermediate/pipeline/tertiary_code
echo "== config diff"; diff /home/pipeline/tertiary_code/nextflow_tertiary.config /home/datalake_Intermediate/pipeline/tertiary_code/nextflow_tertiary.config
echo "== profiles"; sed -n '/^\s*dgm\s*{/,/^\s*dgx\s*{/p' /home/pipeline/tertiary_code/nextflow_tertiary.config | grep -nE "dir|path|ref|bind|runOptions" | head -40
echo "== reference"; ls /home/datalake_Intermediate/pipeline/reference /home/datalake_Intermediate/pipeline/reference/* | head -30
echo "== biotools"; du -sh /home/n102968/NGS_UI/biotools/* 2>/dev/null | sort -h | tail -15
echo "== perms"; ls -ln /home/n102968/NGS_UI/data | head -20
echo "== owner of DGX-written files"; ls -ln /home/datalake_Intermediate/pipeline/nextflow_output | tail -5
```

DGX：

```bash
echo "== uid owners"; getent passwd 1003 1006
echo "== sudo"; sudo -n true 2>&1 && echo "sudo ok (no password)" || echo "sudo needs password or not allowed"
echo "== env script"; ( source /datalake_Intermediate/pipeline/pipeline_code/NGS2ndAnalysis_env.sh >/dev/null 2>&1; for t in nextflow java pigz; do printf '%-10s %s\n' "$t" "$(command -v $t || echo MISSING)"; done )
echo "== reference"; ls /datalake_Intermediate/pipeline/reference/* | head -30; ls /datalake_Intermediate/pipeline/reference/hg38/tertiary 2>&1 | head -30
echo "== owner of DGM-written files"; ls -ln /datalake_Intermediate/pipeline/tertiary_output | tail -5
echo "== /home"; ls -ld /home; df -h /home
```
