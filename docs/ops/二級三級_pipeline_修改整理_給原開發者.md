# 二級／三級 pipeline 修改整理（給原開發者）

Dec 1, 2026 · @cym（Dec 29, 2026 補充：三級 TSV 輸出 MANE RefSeq 編號）

## 總覽

二級改了一處：BWA 比對沒有讀到 `.alt` 檔，所以沒做 alt-aware，結果會漏叫變異。三級改了一處：Pangolin 加了跨樣本的分數快取，並順便修掉讓它無法 `-resume` 的寫法。兩項都已在 DGM 正式環境套用並驗證，原始檔都有留備份，可隨時還原。另外三級有一項建議（尚未修改）：TSV 加一欄輸出 VEP 已經有的 MANE RefSeq 編號。

| 項目 | 層級 | 為什麼要改 | 改了哪些檔 | 目前狀態 |
| --- | --- | --- | --- | --- |
| BWA alt-aware 比對 | 二級 | 沒做 alt-aware，ALT contig 對應區段的 read 全部 MQ0，變異叫不出來（實例：KCNQ2） | 參考目錄 1 個連結；`modules/alignment.nf`、`main.nf`、`main_pon.nf` 各 1 行 | 2026-11-30 已改，23WE0051 重跑驗證通過 |
| Pangolin 分數快取 | 三級 | 每例 WES 的 Pangolin 要 8 分鐘，GPU 已跑滿；但 98.4% 的變異之前算過 | `PANGOLIN_SCORE` process（`modules/snv_annotation.nf`）、`nextflow_tertiary.config` 1 行、新增 `scripts/pangolin_cache.py` | 2026-11-21 已在 DGM 部署，輸出與舊版完全一致 |
| `params.containsKey` 修正 | 三級 | 對 `params` 呼叫方法會把整個 params 算進 task hash，PANGOLIN\_SCORE 從來沒被 `-resume` 沿用過 | 同上，併在 Pangolin 修改裡 | 同上 |
| TSV 輸出 MANE RefSeq 編號 | 三級 | VEP 已給 NM 編號，但 TSV 沒輸出，平台只好在後處理用 MANE summary 自己再對一次 | `parse_vep_csq.py` 約 3 行（TSV 最後加一欄） | 建議，尚未修改 |

## 二級：BWA alt-aware 比對

`PARABRICKS_FQ2BAM` 沒有讀到 `Homo_sapiens_assembly38.fasta.alt`，BWA 因此不做 alt-aware 比對，ALT contig 對應的主染色體區段會漏叫變異。修正方式是補一個參考檔連結，並讓 process 把 `.alt` 也放進工作目錄。

### 問題與證據

- 起因：23WE0051 的 KCNQ2 chr20:63433894 T>C，IGV 看得到 16/56 條 alt read，hg19 叫得到，hg38 卻沒有。這些 read 的 MQ 都是 0，XA 全部指向 `chr20_KI270871v1_alt`。
- 參考序列用 Broad 的 `Homo_sapiens_assembly38.fasta`（含 261 個 ALT contig）。參考目錄有 `.fasta.{amb,ann,bwt,pac,sa}` 五個連結指向 `.64.*`，唯獨缺 `.fasta.alt`。
- 即使補了連結也不夠：`PARABRICKS_FQ2BAM` 把參考檔逐一列成 input（`fasta`、`fai`、`dict` 和五個 BWA 索引），Nextflow 只把列出來的檔案放進工作目錄，`pbrun` 找不到 `.alt`。
- 影響（23WE0051 一例）：外顯子 213,726 個區段中，9,670 個有過半 read 是 MQ0。其中 5,046 個（599 個基因，如 MYH11、ACACA、HERC2、PRPF8、SCRIB、KCNQ2）是 ALT contig 造成的；其餘（NBPF、RGPD、C4A／C4B 等）是真正的重複序列，修正後仍會是 MQ0。

### 改了什麼（2026-11-30）

1. 參考目錄 `/home/datalake_Intermediate/pipeline/reference/hg38/` 新增連結：`Homo_sapiens_assembly38.fasta.alt -> Homo_sapiens_assembly38.fasta.64.alt`。
2. `pipeline_code` 三個檔各加一行（備份為 `*.bak-202611301400`）：

```diff
=== modules/alignment.nf（PARABRICKS_FQ2BAM 的 input）
     path bwa_sa
+    path bwa_alt

=== main.nf（呼叫 PARABRICKS_FQ2BAM）
         file("${params.fasta}.sa"),
+        file("${params.fasta}.alt"),

=== main_pon.nf（PON 流程也呼叫同一個 process，參數個數要一致）
     ch_bwa_sa  = file("${params.fasta}.sa")
+    ch_bwa_alt = file("${params.fasta}.alt")
-        ch_bwa_amb, ch_bwa_ann, ch_bwa_bwt, ch_bwa_pac, ch_bwa_sa,
+        ch_bwa_amb, ch_bwa_ann, ch_bwa_bwt, ch_bwa_pac, ch_bwa_sa, ch_bwa_alt,
```

`pbrun` 的指令本身不用改：它用 `--ref Homo_sapiens_assembly38.fasta`，`.alt` 在同一個工作目錄就會自動讀到。

### 驗證

用 23WE0051 在 DGX2 重跑二級：這個位置 112 條 read 沒有 MQ0、平均 MQ 60；chr20:63433894 T>C 叫到了（PASS、0/1），兩個 caller 的 AD 分別為 63,34 與 62,34，VAF 約 0.35，和 IGV 一致。

### 影響範圍

- 改之前所有 in-house hg38 的 WES／WGS 二級結果都受影響，需要重跑二級和三級。DRAGEN 不受影響。
- 院內 AF 資料庫、gCNV／CNVkit 的 PON 也是用舊 BAM 建的，建議一併重建。
- 修改會讓 Nextflow 的 `PARABRICKS_FQ2BAM` cache 失效一次（input 變了），這是預期的。

## 三級：Pangolin 跨樣本分數快取

Pangolin 分數只跟變異本身、參考序列、gene model DB、容器版本和參數有關，跟樣本無關，所以把算過的分數存進 SQLite，每例只把沒算過的變異送 GPU。WES 每例 Pangolin 由約 8 分鐘降到 1 分鐘內，輸出與原版完全相同。

### 為什麼要做

- DGM 的 RTX 2000 Ada 跑 Pangolin 時已經滿載（約 66 W／上限 70 W），每例 WES 約 3,400 個 splice 候選要 8 分鐘，36 例的批次光 Pangolin 就 4–5 小時。
- 統計 803 份 `02_pangolin` 輸出：共 927 萬筆，不重複的變異只有約 15 萬個，重複率 98.4%。

### 改了什麼

| 檔案 | 改動 |
| --- | --- |
| `modules/snv_annotation.nf` 的 `PANGOLIN_SCORE` | 以正式版為底，加上快取流程（見下）；同時修掉 `params.containsKey(...)`（下一節） |
| `nextflow_tertiary.config` | 多一行 `pangolin_cache_db = "${params.ref_dir}/tertiary/pangolin/cache/pangolin_scores.sqlite"` |
| `scripts/pangolin_cache.py`（新增） | 快取工具，只用 Python 標準庫與 SQLite，在容器裡或主機上都能跑；子指令 `split`、`merge`、`seed`、`compare`、`stats`、`namespace` |

`PANGOLIN_SCORE` 的新流程：

1. `pangolin_cache.py split`：查快取，只把沒算過的變異寫成 `pangolin_miss.vcf`。
2. Pangolin 只跑 `pangolin_miss.vcf`；全部都查得到時完全不啟動模型。
3. `pangolin_cache.py merge`：依原本的列順序，把查到的值和新算的值組回 `{sample}.pangolin.vcf`，再把新算的值寫進快取。
4. `pangolin_cache_db = ''` 時直接執行原本的 Pangolin 指令，行為和改之前完全相同（停用開關）。

另外把 `--distance 50`、`-m True` 定義成變數，命令列和快取分區共用，避免兩邊不一致。

### 快取的設計

- **分區**：依「容器檔名｜gene model DB（檔名＋大小）｜參考序列（檔名＋大小）｜distance｜mask」分區。換容器、DB、參考序列或參數，會自動開新的空白分區，不會拿到舊條件算的分數。
- **沒有分數也記**：Pangolin 有跑但沒給分數的變異存成 NULL，下次不會重算。
- **只增不改**：已存在的值不覆寫；每列記錄來源樣本、主機與時間。
- **安全檢查**：Pangolin 輸出缺了任何一個送去計算的變異，`merge` 就失敗，這個 task 的結果也不寫進快取。
- **同時寫入**：SQLite WAL 模式、等待上限 10 分鐘；快取檔要放本機磁碟，不要放 NFS。15 萬個變異約 15 MB。

### 輸出不變

下游 `parse_vep_csq.load_pangolin_scores` 只讀 CHROM／POS／REF／ALT 和 `INFO/Pangolin`，這兩樣和直接跑 Pangolin 完全相同，所以 `PANGOLIN_SCORE`／`PANGOLIN_DETAIL` 欄位和 ACMG BP7 都不變。唯一差別是 VCF 其他欄位保留原始格式（原本 Pangolin 經 PyVCF 重新輸出，例如 QUAL `50` 變成 `50.0`）。

### 部署與驗證（DGM，2026-11-21）

- 快取檔：`/home/pipeline/reference/hg38/tertiary/pangolin/cache/pangolin_scores.sqlite`。DGX 版另放在 `/raid/DGM/pangolin_cache`（本機磁碟）。
- 預建：`pangolin_cache.py seed --since 2026-08-03` 匯入既有輸出 147,916 筆。2026-08-03 以前的輸出與現行結果有 GPU 浮點小數差異（同一變異分數末位不同），這些衝突變異不匯入、之後遇到會重算。
- 安裝備份：`modules/snv_annotation.nf.bak-*`、`nextflow_tertiary.config.bak-*`。
- 24WE 批次實測：每例快取命中 99% 以上，只需新算 13–31 個變異；以 `pangolin_cache.py compare` 比對新舊輸出完全一致（differ=0、only\_left=0、only\_right=0）。
- 停用：config 改成 `pangolin_cache_db = ''`，或命令列加 `--pangolin_cache_db ''`。

## 三級：其他相關修改與建議

### `params.containsKey` 讓 PANGOLIN\_SCORE 無法 -resume（已改）

process 的 script 區塊裡只要對 `params` 呼叫方法（`params.containsKey(...)`、`params.get(...)`、`params[...]`），Nextflow 就會把整個 `params` 算進 task hash。NGS-UI 每個 job 的 `out_dir`、`samplesheet` 都不同，所以 PANGOLIN\_SCORE 每次都重跑，從來沒被 `-resume` 沿用過。改成直接讀屬性：

```diff
# modules/snv_annotation.nf，PANGOLIN_SCORE（原版第 271、274 行）
-                        (params.containsKey('use_gpu_lock') ? params.use_gpu_lock : false)
+                        (params.use_gpu_lock ?: false)
-    def num_gpus      = params.containsKey('pangolin_num_gpus') ? params.pangolin_num_gpus : 1
+    def num_gpus      = (params.pangolin_num_gpus ?: 1)
```

原版的註解說用 `containsKey` 是保險（萬一某個 profile 沒宣告這兩個參數）。改成 `params.xxx ?: 預設值` 一樣保有這層保險：沒宣告的 params 讀到是 null，會落到預設值。2026-12-01 已在 DGM 全面搜尋 `tertiary_code` 與 `pipeline_code` 的 `.nf`／`.config`，除了這裡之外沒有其他 process 用 `params.containsKey`／`params.get`／`params[...]`。重跑同一批時，Nextflow 狀態裡的 PANGOLIN\_SCORE 顯示 `cached` 即代表修正生效。

### VEP\_ANNOTATE 的 memory 宣告（建議，目前未套用）

dgm profile 的 `process_high` 宣告 32 cpus／64 GB，但 VEP 實際約用 17 核、7 GB。125 GB 的主機一次只放得下一個 64 GB 宣告，9 例 WGS 的 VEP 因此完全序列執行，約 7.5 小時。建議在 dgm profile 加：

```groovy
withName: 'VEP_ANNOTATE' { memory = 16.GB }
```

local executor 的 memory 只是排程宣告（Apptainer 沒有記憶體上限），VEP 指令只用 `task.cpus`，所以不影響結果，也不會讓 `-resume` cache 失效。平台 repo 有預覽／安裝工具 `docs/ops/vep_memory/apply_vep_memory.py`。

### GPU 容器啟動逾時自動重試（建議，目前未套用）

24WE0166 曾在負載高時，Apptainer 啟動 GPU 容器逾時失敗（`--nv` 的 `/bin/sed` 一分鐘 timeout）。建議在 dgm profile 的 `withLabel: process_gpu` 加：

```groovy
errorStrategy = { task.attempt <= 2 ? 'retry' : 'terminate' }
maxRetries = 2
```

這兩項不屬於 task hash，加了不會讓既有 cache 失效。

### TSV 輸出 MANE 的 RefSeq 編號（建議，目前未套用）

VEP 已經有每個 MANE transcript 的 RefSeq 編號，但 `parse_vep_csq.py` 沒有把它寫進 `03_acmg/{sample}.snv_indel.acmg.tsv`，平台只好在三級後處理另外補。建議直接從 CSQ 輸出，平台就可以拿掉這一步。

**現況**

- VEP 有開 `--mane`，CSQ 的 `MANE_SELECT`／`MANE_PLUS_CLINICAL` 兩個欄位內容就是 RefSeq 編號（例如 `NM_000546.6`）。
- `parse_vep_csq.py` 只拿這兩欄判斷 `TRANSCRIPT_TYPE` 要填 `MANE_SELECT` 還是別的（`_get_transcript_type_v32`、選 transcript 的邏輯），NM 編號本身沒有輸出。
- v3.4 以前的 `MANE_ALL` 欄帶著 NM，平台從那裡讀；v3.5 拿掉 `MANE_ALL` 後，TSV 裡就沒有任何 RefSeq 編號。
- 平台因此在 2026-06-18 加了後處理步驟 `annotate_mane_refseq.py`：用 MANE summary（平台目前放 v1.5）把 `TRANSCRIPT` 的 ENST 對回 NM，寫成 `REFSEQ_NUC`。卡片、HGVS 和診斷報告都是 NM 優先顯示，所以這個編號是必要的。

**現在這樣做的缺點**

- 後處理要多讀寫一次整份 TSV（WGS 約 600 萬列）。
- 平台的 MANE summary 版本不一定跟 VEP cache 用的 MANE 版本相同。ENST 版本號對不上時只能用去掉版本號的 ENST 比對，可能配到不同版本的 NM。直接用 VEP 給的值就沒有這個問題。

**建議改法**

在 `OUTPUT_COLUMNS` 最後面加一欄（依「新欄位一律加在最後面」的規則），名稱暫定 `REFSEQ_MANE`：該列 transcript 的 `MANE_SELECT` 有值就取它，否則取 `MANE_PLUS_CLINICAL`，都沒有就是 `.`（非 MANE 的 transcript）。

```diff
# parse_vep_csq.py（示意，依平台收錄的舊版副本；位置請以正式版為準）
 OUTPUT_COLUMNS = [
     ...                             # 目前的最後一欄之後
+    "REFSEQ_MANE",                  # ★ MANE Select／Plus Clinical 的 RefSeq 編號（NM_），非 MANE 為 "."
 ]

             for picked_tx, transcript_type in picked_txs:
                 ...
+                refseq_mane = get_any(picked_tx, "MANE_SELECT", "MANE_PLUS_CLINICAL")

                 row_dict = {
                     ...
+                    "REFSEQ_MANE":          refseq_mane,
                 }
```

- 欄位數由 82 變 83。平台的 TSV 驗證只要求至少 82 欄，多一欄只會在 log 留一行提醒，不會讓分析失敗；平台會在收到新版後改讀這一欄，並把後處理的 RefSeq 步驟拿掉（舊個案沒有這欄時仍用原本的方式補）。
- 只需要 NM。蛋白的 NP 編號 VEP 不會給，但平台也沒有顯示，不需要。
- `parse_vep_csq.py` 是被呼叫的腳本，內容改了 Nextflow 不一定會讓 task 重跑（v3.8 加 `HAPLOID_HET` 時遇過）。部署後請在沒有工作進行時清一次三級 Nextflow 暫存，或確認新跑的 TSV 有這一欄。

## 建議下一版怎麼併入

目前的修改是直接改在 DGM 正式環境的檔案上，建議下次更新時併入原始程式庫，避免更新時被覆蓋。

1. **alt-aware**：把三個檔的修改併入；參考序列準備步驟（或安裝說明）加上 `Homo_sapiens_assembly38.fasta.alt` 連結，DGX 端的參考目錄也要有。如果還有其他 process／工具用同一套 BWA 索引，請一併檢查。
2. **Pangolin 快取**：併入新的 `PANGOLIN_SCORE`、`scripts/pangolin_cache.py` 與 config 的 `pangolin_cache_db`。建議快取路徑依 profile 設定（DGM 用參考目錄、DGX 用 `/raid/DGM/pangolin_cache`），預設可保持空字串（關閉）。
3. **containsKey**：只有 PANGOLIN\_SCORE 這一處，已隨 Pangolin 修改一起改掉；之後新寫的 process 請避免在 script 區塊對 `params` 呼叫方法。
4. **VEP memory、GPU 重試**：目前正式 config 都還沒套用，可選，不影響結果。
5. **REFSEQ\_MANE 欄**：`parse_vep_csq.py` 在 TSV 最後加一欄輸出 CSQ 的 MANE RefSeq 編號；請先告知平台欄位名稱，平台會配合改讀這一欄。

### 參考檔案

| 內容 | 位置 |
| --- | --- |
| 交付資料夾（以下五個檔） | DGM `/home/n102968/pipeline_handoff_20261201/` |
| 二級三個檔的實際 diff | `secondary_alt_aware.diff`（對 `*.bak-202611301400`） |
| `PANGOLIN_SCORE` 改前改後完整 diff | `tertiary_snv_annotation.diff`（對 `snv_annotation.nf.bak-20261121-124331`） |
| config 的修改（只有 `pangolin_cache_db` 一行） | `tertiary_config.diff`（對 `nextflow_tertiary.config.bak-20261121-124331`） |
| 正式環境目前在用的版本 | `snv_annotation.nf`、`pangolin_cache.py` |
| 快取部署、預建、驗證、停用步驟 | `pangolin_cache_README.md` |
| 修改前的原始檔 | 二級：`pipeline_code/{modules/alignment.nf,main.nf,main_pon.nf}.bak-202611301400`；三級：`/home/pipeline/tertiary_code/modules/snv_annotation.nf.bak-20261121-124331`、`nextflow_tertiary.config.bak-20261121-124331` |

### 待確認

- 改之前的 in-house hg38 個案要不要全部重跑二級＋三級？院內 AF 資料庫與 gCNV／CNVkit PON 由誰重建？
- VEP memory 宣告與 GPU 重試要不要加進正式 config？
- `REFSEQ_MANE` 欄名是否可以？預計哪一版加入？
