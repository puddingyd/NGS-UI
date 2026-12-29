# 二級／三級 pipeline 修改整理（給原開發者）

Dec 1, 2026 · @cym（Dec 29, 2026 補充：三級 TSV 輸出 MANE RefSeq 編號、PGX\_GVCF 修正）

## 總覽

二級改了一處：BWA 比對沒有讀到 `.alt` 檔，所以沒做 alt-aware，結果會漏叫變異。三級改了一處：Pangolin 加了跨樣本的分數快取，並順便修掉讓它無法 `-resume` 的寫法。這兩項都已在 DGM 正式環境套用並驗證，原始檔都有留備份，可隨時還原。三級 PGx 的 `PGX_GVCF` 另有一項修正（MNP 合併與低品質呼叫），已用 1,926 例驗證，安裝腳本已寫好，尚待安裝到正式環境。另外三級有一項建議（尚未修改）：TSV 加一欄輸出 VEP 已經有的 MANE RefSeq 編號。

| 項目 | 層級 | 為什麼要改 | 改了哪些檔 | 目前狀態 |
| --- | --- | --- | --- | --- |
| BWA alt-aware 比對 | 二級 | 沒做 alt-aware，ALT contig 對應區段的 read 全部 MQ0，變異叫不出來（實例：KCNQ2） | 參考目錄 1 個連結；`modules/alignment.nf`、`main.nf`、`main_pon.nf` 各 1 行 | 2026-11-30 已改，23WE0051 重跑驗證通過 |
| Pangolin 分數快取 | 三級 | 每例 WES 的 Pangolin 要 8 分鐘，GPU 已跑滿；但 98.4% 的變異之前算過 | `PANGOLIN_SCORE` process（`modules/snv_annotation.nf`）、`nextflow_tertiary.config` 1 行、新增 `scripts/pangolin_cache.py` | 2026-11-21 已在 DGM 部署，輸出與舊版完全一致 |
| `params.containsKey` 修正 | 三級 | 對 `params` 呼叫方法會把整個 params 算進 task hash，PANGOLIN\_SCORE 從來沒被 `-resume` 沿用過 | 同上，併在 Pangolin 修改裡 | 同上 |
| PGX\_GVCF 修正 | 三級 | 相鄰 SNP 被合併成 MNP，CYP2C19／CYP2B6 判錯或變成 Unknown；LowQual 的呼叫也被當成真的（實例：CYP2C9 假 \*33） | `PGX_GVCF` process（`modules/pgx_annotation.nf`）：改 1 個參數、加 1 段 awk | 2026-12-29 決定採用，1,926 例 WGS 驗證通過，尚待安裝 |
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

## 三級：PGX\_GVCF 的 MNP 合併與低品質呼叫

`PGX_GVCF` 用 GATK HaplotypeCaller 在 PharmCAT 位點強制呼叫，輸出直接交給 PharmCAT。這裡有兩個問題：緊鄰的兩個 SNP 會被合併成 MNP，PharmCAT 對不上位點；GATK 已經標為低品質的呼叫沒有過濾。修正是把 `--max-mnp-distance` 改成 0，並把 FILTER 非 PASS 的非 ref 呼叫改成 0/0。

### 問題與證據

**相鄰 SNP 被合併成 MNP**

- 原本的 `--max-mnp-distance 1` 註解寫「避免相鄰 SNP 合併成 MNP」，但 GATK 的定義是「距離在這個值以內就合併」，所以設 1 仍會合併緊鄰的兩個 SNP，要設 0 才不合併。
- 1,926 例中有 44 例因此判錯：CYP2C19 有 30 例整個基因變成 Unknown、11 例判成 \*1/\*2（應為 \*2/\*38），CYP2B6 有 3 例。
- 例如 CYP2C19 的 chr10:94842865 CA>TG 蓋掉了 rs3758581（94842866），CYP2B6 的 chr19:41012339 CG>TC,TG 蓋掉了 41012340。

**低品質呼叫沒有過濾**

- 起因是 26T01086 的 CYP2C9：DRAGEN 判 \*1/\*1，in-house 判 \*1/\*33。原因是 chr10:94942255 G>A 這個呼叫，GQ 只有 3、AD 13,1，GATK 自己已標 `LowQual`，但流程沒有看 FILTER。
- DRAGEN 的 star allele caller 會把沒通過 filter 的 genotype 當作 ref，所以改成一樣的做法。

### 改了什麼

`modules/pgx_annotation.nf` 只改 `PGX_GVCF`，input／output、container 和其他 process 都不變：

```diff
         -ip 20 \
-        --max-mnp-distance 1 \
+        --max-mnp-distance 0 \
         --output-mode EMIT_ALL_ACTIVE_SITES \
         --sample-name ${sample_id}

     # QUAL="inf" → "99"（PharmCAT VCF parser 不接受 inf）
+    # FILTER 非 PASS（LowQual）的非 ref 呼叫改成 0/0，與 DRAGEN star allele caller 相同；
+    # 改寫的呼叫列在 .command.err（NGS-UI docs/ops/pgx_gvcf_filter）
     bcftools view ${sample_id}.raw.vcf.gz \
         | awk -F'\t' 'BEGIN{OFS="\t"} /^#/{print; next} \$6=="inf"{\$6="99"; print} \$6!="inf"{print}' \
+        | awk 'BEGIN{FS=OFS="\t"} !/^#/ && \$7!="PASS" && \$7!="." {n=index(\$10 ":", ":"); gt=substr(\$10,1,n-1); if (gt ~ /[1-9]/) {print "[PGX_GVCF] FILTER to 0/0:",\$1,\$2,\$4,\$5,\$7,\$10 > "/dev/stderr"; gsub(/[0-9.]+/,"0",gt); \$10=gt substr(\$10,n)}} {print}' \
         | bgzip -c > ${sample_id}.pharmcat.vcf.gz
```

- 只改非 ref 呼叫的 GT；AD、DP、GQ 和 FILTER 都保留原值。
- 每個被改寫的呼叫會列在該 task 的 `.command.err`，方便追查。
- process 上方那行 `--max-mnp-distance 1` 的註解也一起改掉。

### 為什麼不用 GQ 或 DP 門檻

| 規則 | 改寫的呼叫 | 由不一致變一致 | 由一致變不一致 | 與 DRAGEN 一致率 |
| --- | --- | --- | --- | --- |
| 目前正式版（`--max-mnp-distance 1`、不過濾） | 0 | — | — | 95.00% |
| 只改 `--max-mnp-distance 0` | 0 | 14 | 0 | 95.04% |
| `--max-mnp-distance 0`＋FILTER 非 PASS 改 0/0（採用） | 168 | 47 | 0 | 95.13% |
| `--max-mnp-distance 0`＋GQ<20 改 0/0 | 304 | 45 | 2 | 95.12% |

- 「變一致／變不一致」都是和目前正式版比較。原本是 Unknown 的 30 例 CYP2C19 當作沒有結果，沒有算進 14 和 47。
- GQ<20 會把低深度但正確的同型合子改掉，例如 26T01436 的 VKORC1（1/1、AD 1,20、GQ 18）。
- DP 門檻也不適合：26T01086 的 CYP4F2 是真的異合子，DP 只有 9。
- 已知限制：26T00933 的 RYR1（0/1、GQ 6、AD 2,15）GATK 沒有標 FILTER，這個規則抓不到。

一致率剩下約 5% 的差異主要是命名版本不同（NAT2）、CYP2D6 結構判讀和相位，和這個 process 無關。

### 驗證

- 用正式的 `PGX_ANNOTATE` 重跑 26T 共 1,926 例 DRAGEN WGS，只換 `PGX_GVCF`（這次沒有跑 OptiType），再與 DRAGEN 的 `targeted.json` 逐基因比對，結果如上表。
- 改完後 CYP2C9、CYP2C19、DPYD、UGT1A1 與 DRAGEN 完全一致。每例執行時間只多幾秒。
- 全量驗證時的過濾寫成獨立的 awk 檔，正式版改寫成較短的一行；兩者的 GT 輸出在測試中逐字相同（mawk、gawk、busybox awk 都測過）。

### 影響範圍

- 安裝後 `PGX_GVCF`、PharmCAT、`PGX_PARSE` 的 cache 會失效一次；StellarPGx、OptiType 不受影響。
- 已經發布的個案不會自動更新，要重跑三級（含 PGx）才會用新規則。
- in-house WES 有 BAM 的個案也走這個 process，會一起套用；WES 沒有另外比對過。

### 順帶發現（尚未修改）

同一段的 `QUAL="inf" → "99"` awk，遇到 QUAL 是 inf 的紀錄會輸出兩次：第一條規則把它改成 99 並印出，接著第二條 `\$6!="inf"` 又成立，再印一次。目前沒有看到它影響判型。建議下一版改成只印一次：

```diff
-        | awk -F'\t' 'BEGIN{OFS="\t"} /^#/{print; next} \$6=="inf"{\$6="99"; print} \$6!="inf"{print}' \
+        | awk -F'\t' 'BEGIN{OFS="\t"} !/^#/ && \$6=="inf"{\$6="99"} {print}' \
```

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
6. **PGX\_GVCF 修正**：把 `--max-mnp-distance 0` 和 FILTER 過濾那一行併入 `modules/pgx_annotation.nf`，DGM 與 DGX 兩份都要；可一併修掉 QUAL=inf 印兩次的問題。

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
| PGX\_GVCF 預覽／安裝腳本與說明 | 平台 repo `docs/ops/pgx_gvcf_filter/`（安裝後備份為 `modules/pgx_annotation.nf.bak-*`） |
| PGX\_GVCF 的 1,926 例比對紀錄 | 平台 repo `docs/research/pgx/PGX_INHOUSE_VS_DRAGEN.md` |

### 待確認

- 改之前的 in-house hg38 個案要不要全部重跑二級＋三級？院內 AF 資料庫與 gCNV／CNVkit PON 由誰重建？
- VEP memory 宣告與 GPU 重試要不要加進正式 config？
- `REFSEQ_MANE` 欄名是否可以？預計哪一版加入？
- PGX\_GVCF 修正安裝到 DGM、DGX 的日期（安裝後補上）。QUAL=inf 重複輸出要不要在下一版一起修？
