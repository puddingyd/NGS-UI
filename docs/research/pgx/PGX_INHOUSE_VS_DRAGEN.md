# In-house 三級 PGx 與 DRAGEN 的比較研究紀錄

這份文件是本研究唯一的工作紀錄，從計畫、方法、每次執行到結果與決定都記在這裡，之後每一步都會更新。最新狀態先看「目前進度」，細節依日期記在「執行紀錄」。

- 開始日期：2026-12-10
- 負責：基因醫學部（cym）
- 程式：`scripts/pgx_compare/`（說明見 AGENTS.md 第 7 節）
- 平台現行的比對規則與人工採用流程：`docs/ops/PGX_DRAGEN_CONCORDANCE.md`

## 目前進度（2026-12-12）

| 步驟 | 狀態 |
|---|---|
| 1. 單例找出 CYP2C9 不一致的原因（26T01086） | 完成 |
| 2. 盤點可重跑的 DRAGEN WGS 個案 | 完成：26T 共 1,926 例全部可重跑 |
| 3. 批次重跑程式與 10 例試跑 | 完成 |
| 4. 決定全量重跑的方式 | 完成：不跑 OptiType（`--skip-optitype`），每批 50 例，DGM 單機 |
| 5. HLA-A／HLA-B 的比較對象 | DRAGEN 沒有開 HLA；這次不比較 HLA |
| 6. 全量重跑 1,926 例 | 完成（39 批、約 15 小時、0 例失敗；結果見第 5 節 2026-12-11 全量） |
| 7. 決定過濾規則並修改正式 pipeline | 建議 `--max-mnp-distance 0`＋GATK FILTER 非 PASS 改 0/0（m0_flt），待使用者決定 |
| 8. 比對規則修正（G6PD 名稱、CFTR heterozygous） | 完成（平台 `pgx_concordance.py`） |
| 9. 剩餘不一致逐基因分析 | 2026-12-12 完成（見第 5 節「剩餘不一致逐基因分析」）；CYP2B6 `*1/*9` 6 筆已查（DRAGEN star allele 判讀沒有採用自己 VCF 的 rs2279343）；CYP2D6 表型不同 45 筆兩輪證據完成：支持 DRAGEN 32、支持 in-house（StellarPGx）10、未定 3，建議維持顯示不一致由判讀者人工確認 |
| 10. 把確認過的等同寫法加進比對規則 | 2026-12-12 完成（v10.133）：NUDT15、SLCO1B1 改為一致，CYP4F2 改為相位相容，共 284 筆；`RULE_VERSION` 維持 2 |

## 1. 目的

1. 找出並修正 in-house 三級 PGx 沒有過濾低品質呼叫的問題。起因是 26T01086 的 CYP2C9：DRAGEN 判 *1/*1，in-house 判 *1/*33。修正後的過濾標準要和 DRAGEN 一致。
2. 在已收案的全部健檢 WGS（26T 開頭，不含 26TC）上，比較 in-house 與 DRAGEN 兩套 PGx 的所有基因，包含 CYP2D6、HLA-A、HLA-B 與 MT-RNR1，而不只比較加不加過濾。
3. 把每一種不一致歸類成「命名或定義版本不同」「相位無法確定」「品質過濾」「真正的呼叫差異」，作為之後修改流程或判讀規則的依據。

## 2. 兩套流程

### In-house（三級 Nextflow `PGX_ANNOTATE`，DGM `/home/pipeline/tertiary_code/modules/pgx_annotation.nf`）

| 基因 | 來源 |
|---|---|
| CYP2D6 | StellarPGx（讀 BAM），以 outside call 交給 PharmCAT |
| HLA-A、HLA-B | OptiType（讀 BAM），以 outside call 交給 PharmCAT |
| MT-RNR1 | PGX_MTRN1（BAM 上 `bcftools mpileup -r chrM:827,1494,1555` 檢查覆蓋）＋PGX_PARSE 讀 `04_mito/{ID}.mito.tsv` 判斷三個位點 |
| 其他 18 個基因 | PGX_GVCF：GATK HaplotypeCaller 在 BAM 上對 PharmCAT 位點 `--alleles` 強制呼叫（`-ip 20 --max-mnp-distance 1`、EMIT_ALL_ACTIVE_SITES），沒有任何 GQ、DP 或 FILTER 過濾，再交給 PharmCAT 3.2.0 |

DRAGEN 個案的 04_mito 是 DRAGEN 本身 chrM 呼叫拆出來的（PREPARE_VCF_DRAGEN 分流後 MITO_ANNOTATE）。所以目前 in-house 的 MT-RNR1 判斷不是獨立的，只有 PGX_MTRN1 的 mpileup 是 in-house 自己的證據。

### DRAGEN（`<run>/other/<ID>/germline_seq/<ID>.targeted.json` 或 VCF 同目錄）

- DRAGEN 4.3（SW 10.131.732.4.3.16），star allele 資料庫全部是 PharmGKB Snapshot-2022.01.01。
- star allele caller 讀 DRAGEN 自己的 gVCF，被 hard filter 標記的 genotype 當作 REF（列在 `missingVariantSites`，內含 GT:GQ:DP:FILTER）。沒有另外的 GQ／DP 門檻，門檻來自 gVCF 表頭的 FILTER 定義，1,926 例的 FILTER 定義完全相同。
- 基因結果在 `locusAnnotations`，CYP2D6、CYP2B6 另在最上層的 `cyp2d6`／`cyp2b6`。
- targeted.json 沒有 HLA。DRAGEN 的 HLA 分型是另一個功能（`--enable-hla`），結果寫在 `<prefix>.hla.tsv`。2026-12-11 搜尋 Novaseq 下全部 run 的 `*hla*`（深度 5，涵蓋 `other/<ID>/germline_seq/`）沒有任何檔案，26T01870 的 germline_seq 也沒有，所以這批 DRAGEN 分析沒有開 HLA。26T01870 gVCF 表頭的第一個 `##DRAGENCommandLine` 是 reference hash table 的建置紀錄（Illumina 測試套件名稱含 hla，`--ht-build-hla-hashtable=true` 是把 HLA 序列放進比對用的 hash table，不是 HLA 分型），沒有 `--enable-hla`。結論：DRAGEN 沒有 HLA 分型結果，這次不比較 HLA（使用者 2026-12-11 決定）。

## 3. 資料

盤點（`inventory_dragen_pgx.py`，2026-12-11）：Novaseq 35 個 run 共 1,989 例（26T 1,926、26TC 63）。依使用者決定只用 26T。1,926 例全部有 BAM、BAI、VCF 索引、targeted.json 與 hard-filtered gVCF，沒有同一個案在多個 run 的情形。其中已登錄三級的 DRAGEN 個案 294 例、已發布 07_pgx 234 例，所以大部分要重新呼叫。

## 4. 方法

### 4.1 重跑方式

`batch_rerun_pgx.py` 把正式 `pgx_annotation.nf` 複製出來，只改 PGX_GVCF，其他 process（StellarPGx、OptiType、MT-RNR1、PharmCAT、PGX_PARSE）與 config、profile 都用正式版。每批個案的所有變體共用 Nextflow launch 與 work 目錄，以 `-resume` 讓 StellarPGx、OptiType、MT-RNR1 每例只跑一次。一批完成後刪 work、寫 `done.json`，同一指令重跑會從未完成的批次接續。失敗的個案自動排除並重跑該批，記在 `failed_samples.tsv`。

每個 task 的執行時間記在 `chunks/<n>/logs/<變體>.trace.<次>.txt`（2026-12-11 起），報告彙整成 `process_time.tsv`。

加 `--skip-optitype` 時，Nextflow 參數加 `run_pgx_hla=false`（正式模組本來就有的開關，WES 也是這樣），PGX_HLA_EXTRACT 與 PGX_OPTITYPE 都不執行，PharmCAT 沒有 HLA outside call，HLA-A／HLA-B 沒有結果；其他 process 不受影響（2026-12-11 起）。

加 `--reuse-optitype` 時，已發布 07_pgx 有 `{ID}.optitype.tsv` 的個案先複製到 `reuse/optitype/`，PGX_OPTITYPE 的 script 開頭改為「有這個檔就複製後結束」，沒有的個案照常跑 OptiType（2026-12-11 起）。

### 4.2 比較的變體

| 名稱 | `--max-mnp-distance` | 過濾 |
|---|---|---|
| prod | 1 | 無（等同正式 pipeline） |
| m0 | 0 | 無 |
| m0_flt | 0 | GATK FILTER 非 PASS 的非 ref 呼叫改 0/0 |
| m0_gq20 | 0 | GQ<20 的非 ref 呼叫改 0/0 |

另把已發布的 07_pgx（published）一起比較，用來確認 prod 能重現正式結果。

### 4.3 比對規則

用平台 `backend/app/services/pgx_concordance.py` 的 `compare_gene`（RULE_VERSION 2），與平台畫面標示相同。結果分成一致、相位相容、不一致、無法比對、無結果。一致率＝（一致＋相位相容）／可比較數。平台規則已處理的情況：

- NAT2 舊命名（*13、*13A→*4，*7A、*7B→*7），只在 DRAGEN 2022 資料庫且 PharmCAT 定義 ≥2024-03 時使用。
- NUDT15 *1/*3 對 *1/*2;*3/*6 在特定條件下判為相位相容。
- （2026-12-12，v10.133）DRAGEN 2022 資料庫的 NUDT15 *2 當作 *3、SLCO1B1 *46 當作 *45；CYP4F2 `*1/*4` 對 `*2/*3`、兩個位點都是未定相異型合子時判為相位相容。都只在 PharmCAT 定義 2026-02-09-10-28 且 DRAGEN 2022 資料庫時使用。
- DPYD、RYR1 未定相的多個變異以劑量比較。
- MT-RNR1 在 PharmCAT 沒有結果時用 pgx.tsv。

### 4.4 MT-RNR1

PGX_MTRN1 的 mpileup VCF 會發布到 `results/<變體>/<ID>/pgx_mtrn1/`，報告的 `mtrn1_mpileup` 欄列出三個位點的 GT 與 DP，作為獨立於 DRAGEN 的 in-house 證據。是否另外在 DRAGEN BAM 上跑完整的 in-house 粒線體呼叫（Mutect2 mitochondria mode），看全量結果中 mpileup 與 DRAGEN 不一致的個案數再決定。

## 5. 執行紀錄

### 2026-12-10～11：單例 26T01086（`compare_pgx_methods.py`、`rerun_pgx_nextflow.py`）

- prod 逐檔重現已發布的 07_pgx。
- 只加 GQ<20 過濾就修正 CYP2C9（*1/*33 的 *33 位點 GQ 低）。
- 正式 PGX_GVCF 的 `--max-mnp-distance 1` 會把相鄰 SNP 合併成 MNP，PharmCAT 位點對不上。這一例有 4 處：CYP2C19 chr10:94781858（*2 旁）、TPMT、NAT2、CYP2D6 區。只用 mnp 1 加過濾時 CYP2C19 變成 Unknown，所以需要 `--max-mnp-distance 0`。
- DP≥10 過濾會刪掉 CYP4F2 一個真的 het（GQ 99、DP 9），不採用 DP 門檻。
- mnp 0＋GQ<20 除了 NAT2 命名之外，全部與 DRAGEN 一致。
- 正式 PGX_GVCF 的 `QUAL inf→99` awk 理論上會讓 QUAL=inf 的紀錄印兩次，這一例沒有 QUAL=inf，未造成問題。
- DRAGEN gVCF 展開後 PharmCAT preprocessor 會因 `##GVCFBlock` 表頭拒收，方法 B（直接用 DRAGEN gVCF）需先去掉表頭與 INFO。

### 2026-12-11：盤點

見第 3 節。

### 2026-12-11：10 例試跑（26T 前 10 例，每批 10 例）

時間與空間：

- prod 74 分鐘（新跑 80 個 task）。其他三個變體各約 1 分鐘（新跑 40、沿用 40）。
- Nextflow 暫存 3.6 GB／10 例。
- 各 process 每例的執行時間（`nextflow log`，宣告的 cpus 在括號內；這一批沒有記錄 CPU 與記憶體用量）：

| process | 每例時間 | 宣告 cpus |
|---|---|---|
| PGX_OPTITYPE | 15分21秒～19分49秒（中位數約 18 分） | 8 |
| PGX_GVCF | 10.6～12.4 秒 | 8 |
| PGX_STELLARPGX | 7.9～8.8 秒 | 8 |
| PGX_PHARMCAT | 4.3～5.8 秒 | 8 |
| PGX_HLA_EXTRACT | 3.0～4.2 秒 | 32 |
| PGX_MTRN1 | 0.5～1.4 秒 | 2 |
| PGX_PARSE、PGX_DRAGEN_CONCORDANCE | 1 秒以內 | 2 |

- OptiType 佔全部執行時間的 98% 以上。10 例 OptiType 合計約 182 分鐘，而 prod 只花 74 分鐘，表示同時只跑了約 2.5 個。限制同時數量的可能是 OptiType 宣告的記憶體（同 2026-11 VEP 的情形：宣告值只影響排程，Apptainer 不限制實際用量），需要看 config 與實際用量才能確定。
- 全量估計：1,926 例的 OptiType 合計約 580 小時。同時 2.5 個約 10 天；若能同時 6 個約 4 天；再分一半到 DGX 約 2 天。
- 下一批起每個 task 都有 trace（含 %cpu、peak_rss），用來決定 `--resource PGX_OPTITYPE:cpus=…,memory=…` 的值。
- 主機資源與宣告（2026-12-11 使用者提供）：DGM 64 核、記憶體 125 GB。OptiType 為 `process_medium`，dgm profile 宣告 8 cpus、32 GB。Nextflow local executor 依宣告的記憶體排程，125 GB 只放得下 3 個 32 GB，再扣掉同時在跑的其他 process，所以實際約 2.5 個；CPU 其實夠同時跑 8 個。限制來自記憶體宣告，不是主機真的不夠。
- HLA 這次不比較，OptiType 重跑只會重現已發布的結果。批次程式新增 `--reuse-optitype`：已發布 07_pgx 有 `{ID}.optitype.tsv` 的個案直接沿用（PGX_OPTITYPE 改為複製該檔），沒有的才跑 OptiType；PharmCAT 的 HLA outside call 與正式結果相同。沿用後每例只剩約 30 秒的工作，以 64 核同時 8 個估計，prod 約 2～3 小時、其他三個變體各約 1 小時（估計值，待實際跑完更新）。先以試跑 10 例確認重跑與已發布的 OptiType 結果相同，再決定採用。
- OptiType 再現性（2026-12-11）：試跑 10 例重跑的 `optitype.tsv` 與已發布檔逐字相同（same 10、diff 0），所以沿用已發布結果不改變 HLA outside call。使用者決定全量採用 `--reuse-optitype`。之後使用者改為這次完全不跑 OptiType（`--skip-optitype`），因為 HLA 沒有比較對象，先完成其他基因；以 `--reuse-optitype` 啟動的第一次全量在第一批就終止。

一致率（平台比對規則；四個變體與 published 完全相同）：

| 基因 | 一致／可比較 | 說明 |
|---|---|---|
| ABCG2、CACNA1S、CFTR、CYP2C19、CYP2C9、CYP3A5、G6PD、SLCO1B1、TPMT、UGT1A1、VKORC1 | 10/10 | |
| MT-RNR1 | 10/10 | in-house 判斷來自 DRAGEN 的 04_mito，不是獨立比較 |
| NUDT15 | 10/10 | 其中 3 例為相位相容 |
| DPYD | 7/7 | 1 例相位相容；3 例 DRAGEN 為 `./.`，無法比較 |
| CYP2B6 | 9/10 | 26T00003：DRAGEN `*1/*1+*29`，in-house `*1/*1`（見第 6 節） |
| RYR1 | 9/10 | c.11266C>G 不在 DRAGEN 2022 panel（文件已記錄） |
| NAT2 | 8/10 | 2 例 `*6A/*6A` 對 `*6/*6`；*6A 不在平台的舊命名對照，需查 PharmVar 變更紀錄 |
| CYP2D6 | 7/10 | 3 例都是 *36／*10 串聯結構的拷貝數不同（見第 6 節） |
| CYP4F2 | 7/10 | 2 例 `*2/*3`（DRAGEN）對 `*1/*4`（in-house）；1 例 `*3/*1` 對 `*3/*19`（見第 6 節） |
| HLA-A、HLA-B | 0/0 | DRAGEN targeted.json 沒有 HLA |
| 合計 | 177/187（94.7%） | |

過濾：10 例中沒有任何非 ref 呼叫被兩種過濾規則改寫，四個變體結果相同，沒有 fixed 或 broken。10 例的 prod 都有 MNP 紀錄，但沒有影響結果。

### 2026-12-11：全量 26T 1,926 例（`batch_rerun_pgx.py --skip-optitype --chunk-size 50`）

輸出：`/datalake_Intermediate/n102968/pgx_batch_26T`（report 的 summary.tsv、per_gene.tsv、transitions.tsv、filter_changes.tsv、process_time.tsv 由使用者回傳）。

執行：39 批、約 15 小時；四個變體都是 1,926/1,926 例，`failed_samples.tsv` 為空。234 例有已發布的 07_pgx（published 欄）。

各 process 的時間（`-with-trace`，只計實際執行）：

| process | task 數 | 中位數（分） | 最長（分） | 宣告 cpus | CPU 小時 | 最大記憶體（GB） |
|---|---|---|---|---|---|---|
| PGX_GVCF | 7,654 | 0.1 | 0.4 | 8 | 154.8 | 1.9 |
| PGX_PHARMCAT | 7,704 | 0.1 | 0.5 | 8 | 101.6 | 2.1 |
| PGX_STELLARPGX | 1,876 | 0.2 | 0.3 | 8 | 40.3 | 0.3 |
| PGX_MTRN1 | 1,876 | 0.0 | 0.1 | 2 | 1.4 | 0.1 |
| PGX_PARSE | 7,704 | 0.0 | 0.1 | 2 | 1.2 | 0.0 |
| PGX_DRAGEN_CONCORDANCE | 7,704 | 0.0 | 0.1 | 2 | 0.7 | 0.0 |

（StellarPGx／MTRN1 只有 1,876 個，因為第一批在改成 `--skip-optitype` 前已跑過。）PGX_GVCF 改成 mnp 0 加過濾，每例只多幾秒，對正式 pipeline 的時間沒有影響。

MNP 紀錄：prod（`--max-mnp-distance 1`）1,926 例全部有；mnp 0 的變體只剩 2 例。

整體一致率（全部基因，原比對規則）：

| 變體 | 一致率 | 相對 prod 修好 | 相對 prod 弄壞 | 被過濾改寫的呼叫 |
|---|---|---|---|---|
| prod | 95.00% | – | – | – |
| m0 | 95.04% | 14 | 0 | – |
| m0_flt | 95.13% | 47 | 0 | 168 |
| m0_gq20 | 95.12% | 45 | 2 | 304 |
| published（234 例） | 95.87% | | | |

- m0 本身修好 CYP2C19 11 例、CYP2B6 3 例（MNP 合併相鄰 SNP 造成）。
- prod 與 m0 結果不同的共 44 例，全部是 m0 變成與 DRAGEN 一致，沒有其他基因受影響（2026-12-12 補查 per_gene.tsv）：
  - CYP2C19 30 例 prod 整個基因 Unknown/Unknown → m0 *2/*38（29 例）、*2/*2（1 例）。Unknown 在比對時算「無結果」，所以沒有計入上面的「修好 14」。
  - CYP2C19 11 例 prod *1/*2 → m0 *2/*38（DRAGEN 也是 *2/*38）。
  - CYP2B6 3 例 prod *1/*6 或 *6/*6 → m0 *1/*19 或 *6/*19（DRAGEN 相同）。
  - 另有 6 例 CYP2C19 在 prod 與 m0 都是 Unknown（與 MNP 無關）。
  - 26T01086 已逐筆確認 CYP2C19 是 chr10:94781858 與 *2 位點 94781859 合併成 MNP。
  - 2026-12-12 逐筆看三個代表個案的 pharmcat.vcf.gz（使用者在伺服器執行）：
    - 26T00073（Unknown→*2/*38）：prod 在 chr10:94842865 有 `CA>TG` 0/1，沒有 94842866（rs3758581，*1／*38 的分界位點）自己的紀錄；m0 拆成 94842865 C>T 與 94842866 A>G 兩筆，都是 0/1。
    - 26T00415（*1/*2→*2/*38）：prod 同樣有 94842865 `CA>TG` 0/1（AD 13,12），另外 94842866 A>G 0/1 的強制呼叫紀錄（AD 13,5、GQ 37）出現兩次；同一位置有兩種寫法，PharmCAT 判成兩條都是 G（*1）。m0 只有兩筆 SNP，94842866 AD 13,12。
    - 26T00659（CYP2B6 *1/*6→*1/*19）：prod 在 chr19:41012339 有多等位 MNP `CG>TC,TG`；m0 拆成 41012339 C>T 與 41012340 G>C。prod 看不到 41012340 這個位點，所以判成 *6。
    - 三種型態都是相鄰兩個 SNP 在同一條染色體上被合併；CYP2C19 主要是 rs3758581 旁邊的 94842865。
  - 反方向（m0 與 DRAGEN 不一致而 prod 一致）在 1,926 例、所有基因都是 0 例。
- m0_flt 之後 CYP2C9、CYP2C19、DPYD、UGT1A1 都是 100%。

**過濾規則比較（m0_flt 與 m0_gq20 結果不同的 7 例）**

| 個案 | 基因 | 比較好的一方 | 原因 |
|---|---|---|---|
| 26T00166 | UGT1A1 | flt | gq20 把真的呼叫改成 0/0 |
| 26T00240 | G6PD | flt | 同上 |
| 26T01335 | CYP2C19 | flt | gq20 結果變成 Unknown |
| 26T01436 | VKORC1 | flt | 真的 1/1（GQ 18、AD 1,20）被 gq20 改成 0/0 |
| 26T01785 | CYP3A5、SLCO1B1 | flt | 低深度個案，許多 DP 3～6 的真 1/1 被 gq20 改掉 |
| 26T00933 | RYR1 | gq20 | 0/1、GQ 6、AD 2,15，GATK 沒有標 FILTER |

gq20 改寫的 304 個呼叫多數是低深度的 1/1（GQ 低但 alt 讀數一致），例如 chr12:21222372 的 poly-A indel 與 DP 3～6 的同型合子。GATK 的 FILTER（LowQual 等）只改寫 168 個，沒有弄壞任何一例。結論：**建議正式 pipeline 採用 m0_flt（`--max-mnp-distance 0`＋FILTER 非 PASS 的非 ref 呼叫改 0/0）**，待使用者決定。

**比對規則修正（2026-12-11）**：G6PD 與 CFTR 的差異大多只是寫法不同，平台 `pgx_concordance.py` 已修正（`RULE_VERSION` 不變，見第 8 節）：

- G6PD：DRAGEN 名稱沒有 PharmCAT 的逗號（`CantonTaiwan-Hakka` 對 `Canton, Taiwan-Hakka`），另有 `Taipei‚Chinese-3` 用 U+201A。比對時去掉逗號與 U+201A。
- CFTR：PharmCAT `R74W (heterozygous)` 等於 DRAGEN `R74W/ivacaftor non-responsive CFTR sequence`，比照 DPYD／RYR1 展開成雙倍體。

以修正後規則在本機重算 per_gene.tsv：

| 欄 | G6PD 由不同改為相同 | G6PD 剩下 | CFTR 由不同改為相同 | CFTR 剩下 |
|---|---|---|---|---|
| prod／m0 | 77 | 19 | 9 | 4 |
| m0_flt | 79 | 0（100%） | 9 | 2 |
| m0_gq20 | 78 | 2 | 9 | 2 |
| published | 7 | 1 | – | – |

CFTR 剩下的 2 例（m0_flt）：26T00362 DRAGEN ref/ref、in-house G970D het；26T01507 DRAGEN R74W/ref、in-house R74W/R1162L。

**m0_flt 剩下的不一致**

報告原始的 1,682 筆「不一致」與 6 筆「無法比對」中，有 88 筆（G6PD 79、CFTR 9）已由 v10.132 的比對規則修正解決，實際剩下 1,600 筆：

| 基因 | 數量 | 類別 | 結論 |
|---|---|---|---|
| NAT2 | 436 | 命名版本 | 其實相同（表型全部一致） |
| CYP2D6 | 421 | 結構／拷貝數 | 374 表型相同、2 部分相同、45 表型不同待查 |
| CYP4F2 | 285 | 257 相位、28 新位點 | 相位的 257 等同；28 例 in-house 多判出 |
| RYR1 | 253 | 新位點 | in-house 多判出（247 為正常功能或意義未明） |
| CYP2B6 | 165 | 117 拷貝數、42 新位點、6 相位 | 拷貝數 DRAGEN 多；新位點 in-house 多；相位等同 |
| NUDT15 | 24 | 命名版本 | 其實相同（PharmCAT 3.2.0 沒有 *2） |
| SLCO1B1 | 13 | 10 新位點、2 命名、1 相位 | in-house 多判出 *51 |
| CFTR | 2 | 新位點 | in-house 多判出 |
| CYP3A5 | 1 | 新位點 | in-house 多判出 *9 |
| G6PD | 0 | – | v10.132 比對規則修正後全部一致 |

### 2026-12-12：剩餘不一致逐基因分析

方法：從 PharmCAT GitHub v3.2.0 取得各基因的 allele 定義（`{GENE}_translation.json`，版本 2026-02-09-10-28，與 pipeline 使用的資料版本相同）與 CPIC 表型對照（`phenotype/{GENE}.json`），再對照 per_gene.tsv 的 in-house 呼叫（`m0_flt_calls`，只有不一致時才有值）。

**A. 命名／定義版本不同，其實是同一個結果（462 筆）**

- **NAT2（436）**：DRAGEN 用 Snapshot-2022 的次分型名稱並列出多個候選（例如 `*6A/*7B;*6J/*13;*6J/*13A`），PharmCAT 3.2.0 的定義沒有次分型字母。以 NAT2 傳統的快速（*4、*11、*12、*13）／慢速（*5、*6、*7、*14、*19）分類推算表型，**全部 436 筆的 in-house 表型都落在 DRAGEN 候選的表型集合內**。其中 164 筆（`*6/*7`）DRAGEN 自己的候選就同時含 Intermediate 與 Poor，in-house 判 Poor。要寫進比對規則仍需 PharmVar／GeneFocus 的正式對照表。
- **NUDT15（24）**：PharmCAT 3.2.0 的 `namedAlleles` **完全沒有 *2**（只有 *1、*3～*21）。*3 的定義是 rs746071566＝`AGGAGTC` **或** `AGGAGTCGGAGTC`，加上 rs116855232 T；*6 是只有 4 個重複。也就是舊命名的 *2（2 個重複＋R139C）在現行定義裡併入 *3。in-house 呼叫證實兩個位點都有（例：26T00275 rs746071566 AGGAGTC/AGGAGTCGGAGTC、rs116855232 T/T）。24 筆表型全部相同。這推翻了先前「PharmCAT 沒有判出 *2」的推測——PharmCAT 3.2.0 根本沒有 *2 可判。
- **SLCO1B1 *46（2）**：PharmCAT 3.2.0 有 *45.001、*45.002，沒有 *46。*45.002＝rs2306283 G＋rs4149056 C＋rs71581941 T，與 DRAGEN 的 *46 是同一組變異。表型同為 Decreased Function。

**B. DRAGEN 2022 star allele 資料庫沒有該位點，in-house 多判出來（336 筆）**

這類是 in-house 判讀較完整，不是 in-house 判錯。

| 基因 | 數量 | in-house 多判出的 allele 與位點 | 表型影響 |
|---|---|---|---|
| RYR1 | 253 | c.11266C>G（rs4802584，181）、c.5317C>T（rs192863857，45）等 | 這兩個在 PharmCAT 都是 Normal function；其餘多為 Uncertain。只有 1 例 c.11708G>A（rs148399313）是 Malignant Hyperthermia associated，DRAGEN 沒有報 |
| CYP2B6 | 42 | *39 rs535039125、*40 rs200458614、*41 rs201500445、*43 rs117872433、*44 rs148009906、*48 rs200238771 | *39／*40／*41／*43 與 *6 同為 Decreased function，表型相同；*44／*48 是 Uncertain，表型變成 Indeterminate |
| CYP4F2 | 28 | *8 rs115517770、*9 rs201380574、*17 rs4020346、*19 rs3952537 | PharmCAT 沒有 CYP4F2 表型檔，只有 warfarin 用 rs2108622 |
| SLCO1B1 | 10 | *51 rs200994482 | *51 在 PharmCAT 沒有功能註記，表型變成無法查表 |
| CFTR | 2 | G970D rs386134230、R1162L rs1800120 | 兩個在 PharmCAT 都是 ivacaftor responsive；in-house 多判出對 ivacaftor 適應症有意義 |
| CYP3A5 | 1 | *9 rs28383479（26T01068） | *9 是 Unknown function，表型由 Intermediate 變成 Indeterminate |

**C. 相位不同，基因型其實一樣（264 筆）**

- **CYP4F2 *2/*3 對 *1/*4（257）**：*2＝rs3093105 C、*3＝rs2108622 T、*4＝兩個都有。in-house 兩個位點都是異型合子，PharmCAT 把兩個放在同一條染色體（*1/*4），DRAGEN 放在不同染色體（*2/*3）。兩種寫法對應同一組基因型，而且 warfarin 只看 rs2108622 的劑量，兩種寫法的劑量相同。
- **CYP2B6 *1/*9 對 *1/*6（6）**：*9＝rs3745274 T，*6＝rs3745274 T＋rs2279343 G。in-house 兩個位點都是異型合子，表型同為 Intermediate Metabolizer。
  - **2026-12-12 更正：這 6 筆不是相位差異。** 兩個位點都是未定相異型合子時，*1/*6（同一條）的另一種相位是 *4/*9（不同條），不是 *1/*9；其他 17 筆 DRAGEN 也確實列出 `*1/*6;*4/*9`。DRAGEN 單獨判 *1/*9，表示 DRAGEN 沒有把 rs2279343 算成變異，是位點層級的呼叫差異，移到待查（第 7 節）。
- **SLCO1B1（1）**：26T00274 DRAGEN `*15/*45;*46/*1`、in-house `*1/*45`，三個位點都是異型合子的相位差異，表型同為 Decreased Function。

**D. 結構與拷貝數（519 筆）**

- **CYP2D6（421）**：用 PharmCAT 的 `activityValues` 把兩邊換算成 activity score 與表型（串聯以各成分相加，`*36 + *10` 等既有條目直接查表）：**374 筆表型相同、2 筆 in-house 表型與 DRAGEN 其中一個候選相同、45 筆表型不同**。表型相同的主要型態是 `*10+*36/*5` 對 `*10/*36`（63）、`*1/*10+*36` 對 `*1/*10x2`（36）、`*10+*36/*10+*36` 對 `*10/*36+*10x2`（27）。表型不同的 45 筆最多的是 `*10+*36/*41` 對 `*2/*36+*10`（3）與 `*2/*75` 對 `*2/*2`（2），其餘幾乎都只有 1 例，需要逐例看 StellarPGx 的拷貝數證據。
- **CYP2B6（117）**：DRAGEN 報告重複或同一條染色體上的額外 allele（`*1x2`、`*1+*29`、`*1+*30`、`*6+*9`），PharmCAT 沒有 CYP2B6 的 CNV 判讀能力，所以只給簡單的雙倍體。DRAGEN 這些寫法在 PharmCAT 的表型表裡查不到（`*1/*1x2` 無對應），無法直接比較表型。

**小結**

- 其實相同（命名版本 462＋相位 264）：**726 筆，45%**。（2026-12-12 更正：CYP2B6 6 筆改為待查，相位實為 258 筆、合計 720 筆）
- in-house 判讀較完整（DRAGEN panel 沒有的位點）：**336 筆，21%**。
- 結構／拷貝數（CYP2D6 表型相同 376、CYP2B6 CNV 117）：**493 筆，31%**。
- 真正需要逐例追查：CYP2D6 表型不同的 **45 筆，3%**；另加 CYP2B6 `*1/*9` 6 筆（2026-12-12 已查：DRAGEN star allele 判讀問題，in-house 正確）。

### 2026-12-12：比對規則加入等同寫法（v10.133）

使用者決定把已確認等同的寫法加進平台比對規則（`pgx_concordance.py`）。先對照 PharmCAT GitHub 的 v3.0.0、v3.1.0、v3.2.0 定義檔確認舊名稱的內容：

- NUDT15：v3.1.0 還有 *2（rs746071566 AGGAGTCGGAGTC＋rs116855232 T）與 *3（只有 rs116855232 T）；v3.2.0 刪掉 *2，*3 改為 rs746071566 `AGGAGTC` 或 `AGGAGTCGGAGTC`＋rs116855232 T。所以 DRAGEN 2022 的 *2 是現行 *3 的一種。
- SLCO1B1：v3.0.0 的 *46＝rs2306283 G＋rs4149056 C＋rs71581941 T；v3.1.0 起沒有 *46，*45.002 是同一組三個位點。
- CYP4F2：*2＝rs3093105 C、*3＝rs2108622 T、*4＝兩個都有。

加入的規則（都限 PharmCAT 定義 2026-02-09-10-28 與 DRAGEN `Snapshot-2022.01.01`；其他版本要重新核對後再加）：

| 基因 | 規則 | 狀態 |
|---|---|---|
| NUDT15 | DRAGEN *2 當作 *3 | 一致（原本的 `*1/*3` 對 `*2/*1;*3/*6` 相位相容規則保留且先判斷） |
| SLCO1B1 | DRAGEN *46 當作 *45 | 一致；DRAGEN 列兩個候選時標「相位未定」 |
| CYP4F2 | in-house `*1/*4`、DRAGEN `*2/*3`，且 rs2108622、rs3093105 都是未定相異型合子 | 相位相容（標「相位未定」） |

CYP2B6 `*1/*9` 對 `*1/*6` 查證後不加（見上方更正）。另修正 NAT2 舊命名規則的版本判斷：舊版 PharmCAT 的定義版本寫成 `v1.39.0`，用字串比較會排在 `2024-03` 之後而被誤用，現在只接受日期格式的版本。

用全量 per_gene.tsv（m0_flt）以新規則重算這五個基因：

| 基因 | 改變 | 筆數 |
|---|---|---|
| CYP4F2 | 不一致 → 相位相容（`*1/*4` 對 `*2/*3`） | 257 |
| NUDT15 | 不一致 → 一致（`*3/*3` 對 `*2/*3` 14、`*2/*2` 7；`*3/*5` 對 `*2/*5` 2；`*3/*6` 對 `*2/*6` 1） | 24 |
| SLCO1B1 | 不一致 → 一致（`*37/*45` 對 `*37/*46` 2；`*1/*45` 對 `*15/*45;*46/*1` 1） | 3 |
| CYP2B6、NAT2 | 沒有改變 | 0 |

合計 284 筆，剩下 1,316 筆不一致。（per_gene.tsv 只在不一致時記錄 in-house 呼叫，所以原本 159 筆 NUDT15 相位相容在重算中沒有位點資料；實際平台有位點資料，相位相容規則先判斷，結果不變。）

`RULE_VERSION` 維持 2：人工採用綁定的 fingerprint 包含 `RULE_VERSION`，升版會讓所有基因已存的人工採用都要重新確認。這次只把等同的寫法由「不一致」改為「一致／相位相容」，之前在這些基因上選了 DRAGEN 的人工採用仍然有效（兩邊等同），同 v10.132 的做法。

### 2026-12-12：CYP2B6 `*1/*9` 對 `*1/*6` 6 筆查 DRAGEN VCF

使用者在伺服器以 bcftools 列出 6 例（26T00513、26T00850、26T01105、26T01271、26T01627、26T01640）在 rs3745274（chr19:41006936 G>T，定義 *9）與 rs2279343（chr19:41009358 A>G，*6＝兩者）的呼叫：

| 例 | DRAGEN VCF rs3745274（AD、GQ） | DRAGEN VCF rs2279343（AD、GQ） | in-house m0_flt rs2279343（AD） |
|---|---|---|---|
| 26T00513 | 0/1 PASS 17,17 GQ39 | 0/1 PASS 20,9 GQ20 | 0/1 21,7 |
| 26T00850 | 0/1 PASS 13,18 GQ39 | 0/1 PASS 12,9 GQ26 | 0/1 12,9 |
| 26T01105 | 0/1 PASS 27,13 GQ31 | 0/1 PASS 20,17 GQ34 | 0/1 18,13 |
| 26T01271 | 0/1 PASS 3,13 GQ31 | 0/1 PASS 10,20 GQ34 | 0/1 10,16 |
| 26T01627 | 0/1 PASS 11,12 GQ37 | 0/1 PASS 16,8 GQ23 | 0/1 16,6 |
| 26T01640 | 0/1 PASS 13,9 GQ34 | 0/1 PASS 26,10 GQ12 | 0/1 27,7 |

- DRAGEN 自己的 hard-filtered VCF 與 gVCF 在兩個位點都是 0/1 PASS，與 in-house 相同。
- targeted.json 最上層 `cyp2b6` 只有 `genotype: *1/*9`、`genotypeFilter: PASS`、`Intermediate Metabolizer`，沒有位點明細。
- 結論：差異不在變異呼叫，而在 DRAGEN 的 CYP2B6 star allele 判讀沒有採用 rs2279343。推測 DRAGEN 的 CYP2B6 專用判讀（處理 CYP2B7 同源與融合）另外計算位點，沒有使用小變異 VCF；rs2279343 的 ALT 比例偏低（6 例中 4 例 0.28～0.43），可能未達它的門檻。DRAGEN 未公開此判讀的細節，無法確認。
- 兩位點異型合子、未定相時，合理的解只有 `*1/*6` 或 `*4/*9`，`*1/*9` 等於把 rs2279343 當成參考；in-house `*1/*6` 與 DRAGEN 自己的 VCF 相符。
- 表型三種解都是 Intermediate Metabolizer（*6、*9 為 decreased function，*4 為 increased function），用藥建議相同。
- 不加比對規則（不是等同寫法），維持「不一致」；判讀時採 in-house。

### 2026-12-12：CYP2D6 表型不同 45 筆分類

以 m0_flt 對 DRAGEN 重算（PharmCAT 3.2.0 `phenotype/CYP2D6.json` 的 activityValues，`n/a`＝功能不明→Indeterminate；排除 in-house Unknown 與 DRAGEN 無結果 104 筆），重現 45 筆表型不同。依型態分三類：

| 類 | 筆數 | 型態 | 需要的證據 |
|---|---|---|---|
| A *41 對 *2 | 7 | DRAGEN `*41`、StellarPGx `*2`（*41＝*2＋rs28371725 T，剪接缺陷，activity 0.25 對 1）。另有 24 例兩邊都判 `*10+*36/*41`，所以 in-house 能判出 *41，只是這 7 例沒有 | rs28371725（chr22:42127803 C>T）在 BAM 的 ALT 讀數 |
| B *10／*36 拷貝數 | 18 | 總拷貝數或 *10、*36 的分配不同（例如 DRAGEN `*10+*36/*10+*36x6` 對 StellarPGx `*10/*10x7`；*36 activity 0、*10 0.25） | CYP2D6 外顯子 1–8 與外顯子 9 的深度（*36 的外顯子 9 來自 CYP2D7） |
| C 融合／功能不明 | 20 | 一邊含 CYP2D7-2D6 融合或功能不明 allele（*13、*68、*83、*75、*71、*87、*35、*119），多數是 DRAGEN 判出融合、StellarPGx 沒有；含 `n/a` 者表型為 Indeterminate | 同 B，加上位點 |

新增 `scripts/pgx_compare/cyp2d6_evidence.py`（唯讀）：對每例從 DRAGEN BAM 算外顯子 1–8、外顯子 9 相對旁邊基準區（chr22:41.8–42.1 Mb 中位深度）的拷貝數（MAPQ≥0 與 ≥20），列出關鍵位點的 BAM 讀數與 DRAGEN／in-house VCF 呼叫，以及 StellarPGx 輸出。`--default-set` 為 45 筆加 8 個兩邊一致的對照（CN2、CN1、*36 串聯、重複、*41），用對照校正深度換算的拷貝數。

### 2026-12-12：CYP2D6 45 筆證據結果（第一輪）

使用者在伺服器跑 `cyp2d6_evidence.py --default-set`（53 例全部找到 BAM、targeted.json 與 StellarPGx 輸出）。allele 的定義改用 PharmCAT 3.2.0 `CYP2D6_translation.json`（GitHub v3.2.0 tag，定義版本 2026-02-09-10-28）核對，重點：*39 只有 rs1135840 G＋rs1058164，沒有 100C>T（rs1065852）也沒有 rs16947；*14 沒有 100C>T；*69＝*41＋100C>T；*83＝*36 的外顯子 9 轉換但沒有 *36 外顯子 1–8 的變異（所以沒有 100C>T）；*71、*75、*119 各只有一個位點（rs118203758、rs532668079、rs28371725），其餘同 *1；*35＝*2＋rs769258。

**對照校正**：MAPQ≥0 的外顯子 1–8 拷貝數接近總拷貝數（*1/*1 1.86、*10/*10 2.33、*1/*5 1.06、*10/*5 1.00、*1/*1x2 3.09、*10+*36/*41 2.79、*10+*36/*10+*36 3.67），高拷貝時略低估（約 0.9 倍）；外顯子 9 拷貝數接近「外顯子 9 不是 CYP2D7 來源」的拷貝數（*36、*83、*68 不計）：*10+*36/*10+*36 2.30、*1/*10+*36 1.98、*1/*1x2 3.11。MAPQ≥20 在這區低估較多，以下用 MAPQ≥0。判斷時同時看拷貝數與各位點的 ALT 比例（比例的分母只算外顯子 1–8 會 map 到 CYP2D6 的拷貝；rs1135840 在外顯子 9，分母不含 *36／*83）。

**A 類（*41 對 *2）7 筆全部支持 DRAGEN**：rs28371725 在 BAM 有 8–21 條 ALT（比例 0.22–0.26，三到四個拷貝中一個），DRAGEN VCF 與 in-house VCF 都是 0/1，只是 StellarPGx 判成 *2。表型 DRAGEN IM（0.5 或 0.75）、in-house NM（1.25 或 1.5）。另外 B 類 26T00590、26T01690 也是同樣情形（rs28371725 比例 0.18、0.14，DRAGEN VCF 標 `MosaicLowAF`，拷貝數 5–7 個中一個）。

**B 類 18 筆**：

| 例 | DRAGEN | StellarPGx | 證據（拷貝數 外顯子1–8／9；ALT 比例） | 支持 | 表型 DRAGEN／in-house |
|---|---|---|---|---|---|
| 26T00088 | `*10+*36/*10+*36x6` | `*10/*10x7` | 8.48／2.54：只有約 2 個拷貝有 CYP2D6 外顯子 9，其餘是 *36 | DRAGEN | IM 0.5／NM 2.0 |
| 26T00285 | `*10+*36/*2x2` | `*10/*2x3` | rs1065852 0.54、rs16947 0.58（DRAGEN 預期 0.5、0.5；StellarPGx 0.25、0.75） | DRAGEN | NM 2.25／UM 3.25 |
| 26T00448 | `*36x2/*5` | `*10/*36` | 2.01／0.36：幾乎沒有 CYP2D6 外顯子 9，沒有 *10 | DRAGEN | PM 0／IM 0.25 |
| 26T00590 | `*10+*36x5/*41` | `*10/*10x5` | 5.09／2.60；rs28371725 0.18、rs16947 0.13 | DRAGEN | IM 0.5／NM 1.5 |
| 26T00633 | `*1/*10+*36` | `*1/*36x2` | 3.06／1.63；rs1135840 0.65（StellarPGx 預期外顯子 9 只有 *1，比例 0）；與對照 26T00005 幾乎相同 | DRAGEN | NM 1.25／IM 1.0 |
| 26T00903 | `*2/*36x2` | `*39/*36+*10` | 3.01／1.19；rs16947 0.21（*39 沒有 rs16947） | DRAGEN | IM 1.0／NM 1.25 |
| 26T00950 | `*10x2/*49` | `*10/*49x2` | rs1135822 0.57（39/69；DRAGEN 預期 0.33、StellarPGx 0.67） | 偏 StellarPGx | IM 1.0／NM 1.25 |
| 26T01167 | `*10+*36x2/*39` | `*10/*36+*10x2` | rs1065852 89/89 全部 ALT（*39 沒有 100C>T，DRAGEN 預期 0.75）；外顯子 9 3.03 | StellarPGx | NM 1.25／IM 0.75 |
| 26T01195 | `*10+*36/*49` | `*10/*49x2` | 2.82／2.73（DRAGEN 預期外顯子 9 兩個、StellarPGx 三個）；rs1135822 0.50 | 偏 StellarPGx | IM 0.75／NM 1.25 |
| 26T01206 | `*10+*36/*2x3` | `*2x2/*36+*10` | 4.46／3.80（DRAGEN 5／4、StellarPGx 4／3）；rs16947 0.54 兩者都接近 | 未定（偏 DRAGEN） | UM 3.25／NM 2.25 |
| 26T01302 | `*10x2+*36x2/*10+*36` | `*10/*10x5` | 6.20／3.85（StellarPGx 預期外顯子 9 六個） | DRAGEN | IM 0.75／NM 1.5 |
| 26T01362 | `*10+*36/*10+*36x6` | `*10/*10x6` | 7.61／2.41 | DRAGEN | IM 0.5／NM 1.75 |
| 26T01449 | `*10+*36/*14` | `*2/*10x2` | rs5030865（*14）0.25，兩邊 VCF 都 0/1；StellarPGx 沒判出 *14 | DRAGEN | IM 0.75／NM 1.5 |
| 26T01561 | `*10+*36/*39` | `*10/*36+*10` | rs1065852 50/50 全部 ALT，沒有 *39 | StellarPGx | NM 1.25／IM 0.5 |
| 26T01592 | `*10x2+*36x2/*10+*36x2` | `*10/*10x5` | 5.37／2.30 | DRAGEN | IM 0.75／NM 1.5 |
| 26T01615 | `*1x3/*10+*36x2` | `*1/*36x2+*10x2` | rs1135840 0.35（DRAGEN 預期 0.25、StellarPGx 0.67） | DRAGEN | UM 3.25／NM 1.5 |
| 26T01690 | `*10x2+*36x2/*41` | `*39/*36x2+*10` | rs28371725 0.14、rs16947 0.23（*39 兩者都沒有）；拷貝數 3.91／2.22 比 DRAGEN 少一個，但用 StellarPGx 的結構換成 *41 表型也是 IM | DRAGEN | IM 0.75／NM 1.25 |
| 26T01760 | `*10+*36/*2x2` | `*2x2/*10x2` | 3.82／3.37，位點比例兩者相同 | 未定 | NM 2.25／UM 2.5 |

**C 類 20 筆**（含功能不明 allele 者 PharmCAT 表型為 Indeterminate）：

| 例 | DRAGEN | StellarPGx | 證據 | 支持 |
|---|---|---|---|---|
| 26T00062 | `*10+*36/*13+*69+*83` | `*39/*69x3` | rs28371725 0.26（StellarPGx 三個 *69 預期 0.75） | 偏 DRAGEN（表型 Indeterminate） |
| 26T00150 | `*2/*49` | `*49/*83` | rs16947 8/22 ALT（*83 沒有 rs16947） | 偏 DRAGEN |
| 26T00488 | `*1/*10+*36x2+*83` | `*1/*36x3+*10` | rs1065852 0.63（DRAGEN 預期 0.6、StellarPGx 0.8） | DRAGEN（表型 Indeterminate） |
| 26T00575 | `*10/*83` | `*10/*36` | rs1065852 47/47 全部 ALT（*83 沒有 100C>T） | StellarPGx |
| 26T00591 | `*10+*36/*10+*36x3+*68` | `*10/*10x5` | 5.40／2.30 | DRAGEN（IM 0.5／NM 1.5） |
| 26T00688 | `*10+*36/*10+*36x2+*83` | `*10/*10x5` | 6.18／3.15；rs1065852 0.85（DRAGEN 預期 0.83） | DRAGEN（表型 Indeterminate） |
| 26T00757 | `*1/*10+*36x2+*83` | `*1/*36x2+*10x2` | rs1065852 0.62（0.6 對 0.8）、rs1135840 0.55 | DRAGEN（表型 Indeterminate） |
| 26T01535 | `*10+*36/*13+*14+*36+*68` | `*2/*36x2+*10` | rs5030865（*14）0.25，StellarPGx 沒判出 *14 | DRAGEN 方向（IM 0.75／NM 1.25） |
| 26T01500 | `*1/*10+*13+*36x3` | `*36+*10/*36+*10` | rs1065852、rs1135840 都 1.0，沒有 *1；拷貝數與對照 26T00003 相同 | StellarPGx |
| 26T00841 | `*1/*13` | `*1/*2` | rs16947 0.44；拷貝數 2.03／2.20 看不出融合 | 偏 StellarPGx |
| 26T01217 | `*10+*36/*13+*36+*71` | `*39/*36x2+*10` | 3.86／2.24 較符合 StellarPGx 的 4／2 | 偏 StellarPGx |
| 26T01356 | `*119+*13+*36/*35` | `*41/*36+*10` | rs1065852 0.59（DRAGEN 只有 *36 一個，預期約 0.25）；拷貝數 2.83 | 偏 StellarPGx |
| 26T00024、26T00703 | `*2/*75` | `*2/*2` | 需要 *75 位點 rs532668079 | 未定 |
| 26T01304 | `*2/*75` | `*1/*2` | 同上 | 未定 |
| 26T01262 | `*10+*36/*71` | `*39/*36+*10` | 需要 *71 位點 rs118203758（現有位點兩者預期相同） | 未定 |
| 26T00765 | `*10+*36/*36+*87` | `*10/*36+*10x2` | 外顯子 9 2.88 偏 StellarPGx；需要 *87 位點 rs773790593 | 未定 |
| 26T00106、26T00689、26T00754 | 含 *83 | 含 *36 | 拷貝數與位點比例互相矛盾或兩者相同 | 未定 |

**小結**：45 筆中支持 DRAGEN 26 筆（A 7、B 12、C 7）、支持 StellarPGx 9 筆（B 4、C 5，其中 5 筆只是偏向）、未定 10 筆。

- StellarPGx 常見的錯：(1) 漏判 *41（rs28371725 ALT 比例約 0.14–0.26，9 筆）；(2) 漏判 *14（2 筆）；(3) 高拷貝串聯時把 *36 算成 *10（26T00088、26T00590、26T01302、26T01362、26T01592、26T00591、26T00688）。這些錯都使 in-house 表型偏高（多為 NM，DRAGEN 為 IM）。
- DRAGEN 常見的錯：所有拷貝都有 100C>T 時仍判 *39 或 *83（26T01167、26T01561、26T00575），以及多判一個 *1（26T01500）；融合 allele（*13）的證據也較弱。
- 表型影響：支持 DRAGEN 的 26 筆中，in-house 表型多為較高功能；26T00448 DRAGEN PM、in-house IM。所以 DRAGEN 個案 CYP2D6 不一致時，不能直接採用 in-house。

第二輪：`cyp2d6_evidence.py` 加 *71、*75、*35、*87 位點與逐外顯子拷貝數（看 *13、*68 融合），`--round2` 跑 19 筆（10 筆未定＋9 筆偏向或含融合）與 8 個對照。

### 2026-12-12：CYP2D6 第二輪結果（19 筆）

**新的判斷依據**：第一輪用外顯子 9 的絕對拷貝數，會被 CYP2D7 讀數混進外顯子 9 的程度影響（對照 *1/*1 的外顯子 9 1.93 比外顯子 1–8 的 1.86 還高）。第二輪改用**差值**＝（外顯子 1–8 拷貝數 − 外顯子 9 拷貝數），8 個對照校正後每一個「外顯子 9 來自 CYP2D7 的拷貝」（*36、*83、*68）貢獻約 0.65：沒有轉換者 −0.07～+0.06（*1/*1、*10/*10、*1/*5、*10/*5、*1/*1x2）、一個 0.60～0.63（*1/*10+*36、*10+*36/*41）、兩個 1.37（*10+*36/*10+*36）。所以轉換拷貝數 ≈ 差值 ÷ 0.65，這個量不受 CYP2D7 混入的固定偏移影響，比絕對值可靠，也修正了第一輪對 26T00765、26T00106、26T00689 的判讀。

**逐外顯子拷貝數可以看融合**：*13（5′ 來自 CYP2D7）→ 外顯子 1 的拷貝數比其他外顯子少一個；*68（3′ 來自 CYP2D7）→ 外顯子 1 偏多。26T00841 外顯子 1 只有 1.14 而外顯子 2–9 約 2.0（基準深度 31 偏低但落差很清楚）、26T01217 外顯子 1 3.23 而外顯子 5 4.17 → 支持 *13；26T01535 外顯子 1 5.03 而平均 4.02 → 支持 *68。26T01356（外顯子 1 2.86、平均 2.83）與 26T00062（外顯子 1 3.85、平均 3.58）沒有落差 → DRAGEN 判的 *13 不成立。

| 例 | DRAGEN | StellarPGx | 第二輪證據 | 支持 | 表型 DRAGEN／in-house |
|---|---|---|---|---|---|
| 26T00024 | `*2/*75` | `*2/*2` | rs532668079 只有 6/56 ALT（0.11），DRAGEN 自己的 VCF 沒有呼叫、in-house 0/0；該位點（chr22:42126746）在外顯子 9，轉換差值 −0.67（沒有轉換），外顯子 9 拷貝數反而比 1–8 高 → CYP2D7 讀數混入造成的假 ALT | StellarPGx | Indeterminate／NM 2.0 |
| 26T00703 | `*2/*75` | `*2/*2` | 同上，rs532668079 5/53（0.09） | StellarPGx | Indeterminate／NM 2.0 |
| 26T01304 | `*2/*75` | `*1/*2` | 同上，rs532668079 4/77（0.05） | StellarPGx | Indeterminate／NM 2.0 |
| 26T01500 | `*1/*10+*13+*36x3` | `*36+*10/*36+*10` | rs1065852 全部 ALT（沒有 *1）；差值 1.37 → 2 個轉換（DRAGEN 的 *36x3 要 3 個）；外顯子 1 沒有落差（沒有 *13） | StellarPGx | Indeterminate／IM 0.5 |
| 26T01195 | `*10+*36/*49` | `*10/*49x2` | 差值 0.09 → 0 個轉換，DRAGEN 的 *36 不成立 | StellarPGx | IM 0.75／NM 1.25 |
| 26T01356 | `*119+*13+*36/*35` | `*41/*36+*10` | 差值 0.53 → 1 個轉換（兩邊相同）；外顯子 1 沒有落差 → 沒有 *13；3 個拷貝中 rs16947、rs28371725、rs769258 各 1 個且都不帶 100C>T，所以同一條同時帶這三個變異（帶 rs28371725 即功能下降），另兩條為 *10＋*36 → 活性約 0.5（IM） | StellarPGx | NM 1.25／IM 0.5 |
| 26T00950 | `*10x2/*49` | `*10/*49x2` | 差值 −0.56 → 0 個轉換；rs1135822 0.57（1/3＝0.33、2/3＝0.67，偏 2 個） | 偏 StellarPGx | IM 1.0／NM 1.25 |
| 26T00841 | `*1/*13` | `*1/*2` | 外顯子 1 1.14 對其他 ~2.0 → 一條的 5′ 來自 CYP2D7，*13 成立 | DRAGEN | IM 1.0／NM 2.0 |
| 26T01217 | `*10+*36/*13+*36+*71` | `*39/*36x2+*10` | 外顯子 1 3.23 對外顯子 5 4.17 → *13 成立；StellarPGx 把那條判成完全正常的 *39（活性 1.0）不合理；rs118203758（*71）0.14、DRAGEN 標 MosaicLowAF、in-house 0/1 | DRAGEN | Indeterminate／NM 1.25 |
| 26T01535 | `*10+*36/*13+*14+*36+*68` | `*2/*36x2+*10` | rs5030865（*14）0.25 兩邊 VCF 都 0/1，StellarPGx 把那條判成 *2（2.0）高估；外顯子 1 偏多 → *68；差值 1.82 → 約 3 個轉換（StellarPGx 的結構只有 2 個） | DRAGEN | IM 0.75／NM 1.25 |
| 26T00591 | `*10+*36/*10+*36x3+*68` | `*10/*10x5` | 差值 3.10 → 約 5 個轉換，StellarPGx 的 `*10x6` 要 0 個 | DRAGEN | IM 0.5／NM 1.5 |
| 26T00106 | `*10+*36x2+*83/*2` | `*2x2/*36x2+*10` | 差值 2.01 → 3 個轉換（DRAGEN 的 *36x2＋*83）；rs16947 0.25 於 5 個拷貝＝1 個（StellarPGx 的 *2x2 要 0.4）；100C>T 0.60＝3 個，與 *83 不帶 100C>T 相符 | DRAGEN | Indeterminate／NM 2.25 |
| 26T00689 | `*1/*10+*36x2+*83` | `*1x2/*36x2+*10` | 差值 2.13 → 3 個轉換（StellarPGx 只有 2 個） | DRAGEN | Indeterminate／NM 2.25 |
| 26T00765 | `*10+*36/*36+*87` | `*10/*36+*10x2` | 差值 1.27 → 2 個轉換（StellarPGx 只有 1 個）；rs773790593（*87）0.24 兩邊 VCF 都 0/1，StellarPGx 完全沒判出 | DRAGEN | Indeterminate／IM 0.75 |
| 26T00754 | `*10/*10+*36x2+*83` | `*39/*36x3+*10` | 差值 2.44 → 約 3.75 個轉換，偏向「不帶 100C>T 的那條也是轉換型（*83）」而非 StellarPGx 的 *39；100C>T 0.83＝4/5 | 偏 DRAGEN | Indeterminate／NM 1.25 |
| 26T01760 | `*10+*36/*2x2` | `*2x2/*10x2` | 差值 0.45 → 約 1 個轉換，StellarPGx 的結構要 0 個 | 偏 DRAGEN | NM 2.25／UM 2.5 |
| 26T01206 | `*10+*36/*2x3` | `*2x2/*36+*10` | 差值 0.66 → 1 個轉換（兩邊相同）；總拷貝數 4.46 介於 4 與 5 之間，rs16947 0.53、100C>T 0.46 也介於兩者預期之間 | 未定 | UM 3.25／NM 2.25 |
| 26T01262 | `*10+*36/*71` | `*39/*36+*10` | rs118203758（*71）0.23 兩邊 VCF 都 0/1 PASS → 變異是真的；但該條同時帶 rs1135840 G，嚴格依 PharmCAT 定義不是 *71（*71 其餘位點為 ref），也不是純 *39 | 未定（功能未知，不宜採 in-house 的 NM） | Indeterminate／NM 1.25 |
| 26T00062 | `*10+*36/*13+*69+*83` | `*39/*69x3` | rs16947 0.27＝1 個拷貝，StellarPGx 的 *69x3 要 0.75 → 不成立；外顯子 1 沒有落差 → DRAGEN 的 *13 也不成立；差值 1.19 → 2 個轉換。重建為 4 個拷貝（1 個 *69、2 個轉換、1 個不帶 100C>T），最後那條是 *39（活性 1.0，總 1.25 NM）或 *83（活性未知 → Indeterminate）無法由深度區分 | 未定（兩邊都不符證據） | Indeterminate／IM 1.0 |

**45 筆合計**：支持 DRAGEN 32 筆、支持 StellarPGx（in-house）10 筆、未定 3 筆。第二輪修正了第一輪 4 筆的方向（26T00841、26T01217 由偏 StellarPGx 改為 DRAGEN；26T00765、26T00106、26T00689 由未定改為 DRAGEN；26T00062 由偏 DRAGEN 改為未定）。

- in-house（StellarPGx）的錯有三型：漏判單一位點（*41 9 筆、*14 2 筆、*87 1 筆）、不處理基因轉換與融合（把 *36／*83／*68／*13 當成 *10 或 *39／*2，13 筆）、重複計算正常功能 allele（*2x2、*49x2、*69x3）。三型都讓表型偏高（多為 NM 對 DRAGEN 的 IM），26T00448 甚至 in-house IM 對 DRAGEN PM。
- DRAGEN 的錯有兩型：外顯子 9 的 CYP2D7 讀數造成假 *75（3 筆，ALT 比例只有 0.05–0.11 且 DRAGEN 自己的 VCF 沒有呼叫）、所有拷貝都帶 100C>T 時仍判 *39／*83／*1（4 筆），另有 2 筆 *13 被逐外顯子拷貝數否定。
- 表型方面，支持 DRAGEN 的 32 筆中有 10 筆 DRAGEN 的結論是 Indeterminate（含 *83、*87、*71、*119 等 activity `n/a` 的 allele），不是可直接採用的表型。
- 結論：DRAGEN 個案的 CYP2D6 不一致**不能直接採用 in-house**（32/45 證據支持 DRAGEN，且 in-house 的錯幾乎都是把功能估得太高）；也不能直接採 DRAGEN（10 筆是 Indeterminate、5 筆 DRAGEN 判錯）。建議維持顯示不一致、由判讀者看證據人工確認，必要時以長讀長或 PCR 分型確認融合與拷貝數。

### 2026-12-13：CYP2D6 自動證據判讀規則與第三方工具（2026-12-14 第一次伺服器結果；2026-12-29 規則 v2 結果）

使用者要求：（1）把人工看 BAM 的做法寫成平台規則，對 1,926 例全部驗證（包含兩邊相同、表型相同、表型不同）；（2）表型不同的 45 筆加跑 Cyrius（最新版）、PyPGx、Aldy。

**規則**（`backend/app/services/cyp2d6_evidence.py`，定義檔 `cyp2d6_definitions.json` 由 `scripts/pgx_compare/build_cyp2d6_definitions.py` 從 PharmCAT 3.2.0 `CYP2D6_translation.json`／`phenotype/CYP2D6.json` 產生：171 個 allele、156 個位置、定義版本 2026-02-09-10-28）。目前只做研究，沒有接到畫面。

- 把兩邊的 diplotype 拆成每個拷貝。每個拷貝對外顯子 1、外顯子 2–8、外顯子 9 各有權重：一般 allele 都是 1；*36／*83（外顯子 9 來自 CYP2D7）外顯子 9 只算 0.25（讀數大多比對到 CYP2D7）；*13（CYP2D7 5′端）外顯子 1 算 0.15；*68 只有外顯子 1；*5 全部 0。*13 的 CYP2D6 部分有多種骨架，位點狀態不設限。
- 觀察值：以 chr22:41.8–42.1 Mb（MAPQ≥20）的中位深度為基準，算外顯子 1、外顯子 2–8 平均、外顯子 9 的拷貝數（MAPQ≥0）；在 PharmCAT 定義的每個位置（含 indel，以 mpileup 的 `+N`/`-N` 計）數 ALT 比例。每例只跑 3 次 samtools。
- 對每個 diplotype：預期拷貝數 × 比例係數 s（0.80–1.25，事前標準差 0.10，所以總拷貝數介於整數之間時不硬判）；每個位點的預期 ALT 比例是帶該 ALT 的拷貝佔比（定義用模稜代碼時為一個範圍）；外顯子 9 位點與拷貝數的誤差設得較大。分數＝各項 z² 加總（每個位點最多 25）。
- 判讀：兩邊分數差 ≥5 為「偏向」、≥15 為「支持」；差距不足時看兩邊是否各自吻合（拷貝數 |z|≤3、位點 |z|≤4），分為「兩邊都吻合，無法區分」「兩邊都不符」「無法判定」。兩邊拷貝組成相同（只差順序或寫法）則為「兩邊相同，證據吻合／不符」。DRAGEN 有多個可能結果（`;`）時取最吻合的一個。同時給兩邊的活性分數與 CPIC 表型。

**本機校準**（用第一、二輪上傳的證據表；這兩個表只有 10–14 個位點，伺服器上會用全部 156 個位置）：45 筆人工判讀 vs 規則：

| 人工 | 規則 DRAGEN | 規則 in-house | 規則未定 |
|---|---|---|---|
| DRAGEN（32） | 27 | 0 | 5 |
| in-house（10） | 0 | 8 | 2 |
| 未定（3） | 2 | 0 | 1 |

沒有方向相反的。規則未定的 7 筆：26T00754 兩邊的拷貝數與 100C>T 比例預期完全相同（*10x2+*36x2+*83 與 *36x3+*10+*39 都是 3 個轉換、4/5 帶 100C>T），人工是由「DRAGEN 偶爾把全部拷貝帶 100C>T 的情形判成 *39」推論，證據本身無法區分；26T00633、26T00689、26T01760、26T01195 只差外顯子 9 的轉換數，外顯子 9 拷貝數雜訊大（無轉換的個案外顯子 9 與外顯子 2–8 相差可到 ±0.6）；26T01217、26T01356 含 *13，總拷貝數與觀察不合，兩邊都有罰分。調整的參數：外顯子 9 轉換權重 0.35→0.25（實測每個轉換使外顯子 2–8 減外顯子 9 增加約 0.6–0.85）、*13 位點不設限（26T00841、26T01217 原本因 *13 被當成 *1 骨架而判錯方向）、偏向門檻 6→5。

**程式**：
- `scripts/pgx_compare/cyp2d6_verify_batch.py`：讀全量 `report/per_gene.tsv` 的 CYP2D6 列（DRAGEN 對 m0_flt），找 DRAGEN BAM（`~/pgx_recall_26T.tsv`，沒有再搜原始資料夾），平行收集證據並存 `obs/{ID}.json`（之後調參數用 `--rescore-only` 重算，不再讀 BAM），輸出 verdicts.tsv、summary.tsv（依組別：兩邊字串相同 1,401、表型相同 366、兩邊都 Indeterminate 7、表型不同 48（人工看過的 45 筆＋DRAGEN 有多個可能結果的 3 筆；Indeterminate 對有表型算不同）、沒有結果 104）、manual_45.tsv（人工 vs 規則）。
- `scripts/pgx_compare/cyp2d6_third_party.py`：`--setup` 建 venv 安裝 Cyrius 1.1.1、Aldy 4.8.3、PyPGx 0.28.0（＋pypgx-bundle 0.28.0），之後對 45 筆＋8 個對照在 DRAGEN BAM 上跑三個工具，輸出 compare.tsv（各工具結果、表型、與 DRAGEN／in-house 是否相同）與 summary.tsv。Cyrius 是 DRAGEN CYP2D6 呼叫的前身，與 DRAGEN 不完全獨立。
- 測試 `tests/test_pgx_cyp2d6_rules.py`（合成資料）。

**2026-12-14 第一次伺服器結果（規則 v1，讀全部 156 個位置）**

1,926 例（DRAGEN 對 m0_flt）各組判讀：

| 組別 | 例數 | 支持／偏向 DRAGEN | 支持／偏向 in-house | 兩邊都吻合 | 兩邊都不符 | 無法判定 | 兩邊相同且吻合 | 兩邊相同但不符 | 無法評估 |
|---|---|---|---|---|---|---|---|---|---|
| 字串相同 | 1,401 | 0 | 0 | 0 | 0 | 0 | 1,373 | 28 | 0 |
| 表型相同 | 366 | 44＋25 | 105＋99 | 83 | 2 | 0 | 8 | 0 | 0 |
| 都 Indeterminate | 7 | 3＋1 | 0＋2 | 1 | 0 | 0 | 0 | 0 | 0 |
| 表型不同 | 48 | 15＋8 | 16＋3 | 3 | 0 | 3 | 0 | 0 | 0 |
| 沒有結果 | 104 | — | — | — | — | — | — | — | 104 |

兩邊字串相同時拷貝組成一定相同，所以不會判成偏向任一邊（1,373 筆證據吻合、28 筆兩邊相同但不符）；這組只能確認規則不會亂判，不能檢查方向。

45 筆人工判讀 vs 規則 v1：

| 人工 | 規則 DRAGEN | 規則 in-house | 規則未定 |
|---|---|---|---|
| DRAGEN（32） | 17 | **10** | 5 |
| in-house（10） | **1** | 9 | 0 |
| 未定（3） | 2 | 0 | 1 |

本機校準時沒有方向相反的，伺服器上有 11 筆。原因：
- 人工判 DRAGEN、規則判 in-house 的 10 筆（26T00088、00106、00590、00591、00688、00689、00757、01302、01362、01592）全部是 DRAGEN 判較多 *36 的高拷貝個案。罰分都來自外顯子 9 的轉換位置（rs747998333、rs75467367、rs74478221、chr22:42126625／42126627、rs28371736、rs1135837、rs28371735 等）：規則預期 *36 拷貝在這些位置帶 ALT（比例 0.27–0.47），實際每一筆都是 0.00，連 DRAGEN 與 in-house 都判 *36 的個案也是 0.00。*36 的外顯子 9 來自 CYP2D7，這些讀數比對到 CYP2D7，不會出現在 CYP2D6 的位點上。本機校準用的證據表沒有這些位置，所以當時看不出來。另一方面 in-house 的外顯子 9 拷貝數明顯不合（例如 26T00088 預期 7.4、實際 2.5），這正是 DRAGEN 判 *36 的依據。
- 26T01356（人工 in-house、規則偏向 DRAGEN，差 14.8）：rs769258（31G>A，*35 的定義位點）ALT 比例 0.23（56 reads），in-house 的 *36+*10/*41 解釋不了，DRAGEN 的 *35 可以；之前兩輪的證據表沒有這個位置。人工判讀需要重看，不一定是規則錯。
- 表型相同組偏向 in-house 204 筆、偏向 DRAGEN 69 筆。這組的差異多半就是 *36／*10 的個數，推測也受同一個問題影響（DRAGEN 判較多 *36 時被罰），要等 v2 重算再看。

**規則 v2（2026-12-14）**：*36／*83 拷貝在外顯子 9 的位點不計（參數 `conv_site9`＝0），拷貝數的外顯子 9 權重 0.25 不變。證據檔（`obs/*.json`）不需重收，`--rescore-only` 重算即可（v1 的證據檔仍可讀）。合成測試加入高拷貝 *36 個案。

**第三方工具（45 筆＋8 個對照）**

8 個對照三個工具都與兩邊相同（Aldy 的 `*36X`、`*1+*1` 寫法視為相同）。45 筆依表型比較（工具表型等於哪一邊；Cyrius 的 `None` 與 PyPGx 的 Indeterminate 算沒有結果）：

| 工具 | 同 DRAGEN | 同 in-house | 兩邊都不同 | 沒有結果 | 與人工判讀一致（人工 DRAGEN／in-house） |
|---|---|---|---|---|---|
| Cyrius 1.1.1 | 15 | 4 | 0 | 26 | 13/32、1/10（有結果的 19 筆中 14 筆一致、4 筆相反） |
| Aldy 4.8.3 | 22 | 20 | 3 | 0 | 19/32、9/10 |
| PyPGx 0.28.0 | 23 | 19 | 0 | 3 | 20/32、8/10 |

基因型完全相同：Cyrius 同 DRAGEN 14、同 in-house 2；Aldy 11／7；PyPGx 8／8。三個工具中至少兩個表型站同一邊（多數決）：與人工一致 28 筆、相反 9 筆、沒有多數 5 筆（人工未定 3 筆另計）。

觀察：
- Cyrius 在高拷貝與複雜結構時多半不給結果（26/45），有結果時大多與 DRAGEN 相同；它是 DRAGEN CYP2D6 呼叫的前身，不能當獨立證據。
- Aldy 與 PyPGx 每一筆都給結果，但兩者常互相不同，在人工判 DRAGEN 的個案約三分之一站在 in-house 那邊，主要也是 *36／*10 個數。PyPGx 的結果常與 StellarPGx（in-house）寫法相同，兩者都以 SNV＋深度判斷。
- 結論：第三方工具在這 45 筆無法取代 BAM 證據判讀，只適合作為參考；Aldy／PyPGx 對人工判 in-house 的個案（StellarPGx 沒錯的那些）一致性較高（8–9/10）。

下一步：以 v2 對 1,926 例 `--rescore-only` 重算，看 45 筆是否恢復到與人工方向一致、表型相同組是否不再大量偏向 in-house，再決定是否接到畫面。

**2026-12-29 規則 v2 伺服器結果（`--rescore-only`，1,926 例，0 錯誤）**

| 組別 | 例數 | 支持／偏向 DRAGEN | 支持／偏向 in-house | 兩邊都吻合 | 兩邊都不符 | 兩邊相同且吻合 | 兩邊相同但不符 | 無法評估 |
|---|---|---|---|---|---|---|---|---|
| 字串相同 | 1,401 | 0 | 0 | 0 | 0 | 1,373 | 28 | 0 |
| 表型相同 | 366 | 24＋18 | 2＋24 | 285 | 5 | 8 | 0 | 0 |
| 都 Indeterminate | 7 | 3＋1 | 0 | 3 | 0 | 0 | 0 | 0 |
| 表型不同 | 48 | 23＋12 | 6＋2 | 5 | 0 | 0 | 0 | 0 |
| 沒有結果 | 104 | — | — | — | — | — | — | 104 |

45 筆人工判讀 vs 規則 v2：

| 人工 | 規則 DRAGEN | 規則 in-house | 規則未定 |
|---|---|---|---|
| DRAGEN（32） | 29 | 0 | 3 |
| in-house（10） | 1 | 8 | 1 |
| 未定（3） | 2 | 0 | 1 |

- v1 的 10 筆「人工 DRAGEN、規則 in-house」全部恢復為 DRAGEN。規則未定的 3 筆（26T00689、26T00754、26T01760）都是只差外顯子 9 轉換數或兩邊證據預期相同，與本機校準時相同。
- 唯一方向相反的是 26T01356（人工 in-house、規則偏向 DRAGEN，差 8.0）：rs769258（*35 定義位點）ALT 比例 0.23（56 reads），in-house 的 *36+*10/*41 解釋不了，DRAGEN 的 *119+*13+*36/*35 可以。人工判讀時沒有這個位置，判讀應改為偏向 DRAGEN 或未定（待人工重看）。人工 in-house 的 26T01195 規則未定（差 3.7）。
- 表型相同組：v1 偏向 in-house 204、DRAGEN 69；v2 兩邊都吻合 285、DRAGEN 42、in-house 26，v1 的偏差來自外顯子 9 轉換位點。偏向 in-house 的 26 筆幾乎都是 DRAGEN 多一個 *36（如 `*1/*10+*36x2` 對 `*1/*36+*10`，外顯子 2–8 拷貝數約 2.7–3.2，in-house 的 3 個拷貝較合）；偏向 DRAGEN 的 42 筆多為 in-house 少算 *36（外顯子 9 拷貝數偏低）或漏判 *41／*39 判讀錯（rs16947 有 ALT）。這組表型兩邊相同，差異不影響臨床用藥。
- 字串相同但證據不符的 28 筆都不是兩邊判錯，而是固定的背景讀數或量測問題：
  - chr22:42126938（rs769157652，C>T）：15 筆，ALT 比例約 0.2，兩邊都預期 0。在全部可評估個案中有 144 例此位置 ALT 比例偏高，是固定的背景（推測來自 CYP2D7 讀數），不是真的變異。
  - rs1058164 在 `*10+*36/*10+*36`、`*1/*10+*36` 等個案 ALT 比例 0.3–0.78（預期 0.67–1.00），6 筆：其他拷貝的讀數稀釋。
  - rs199535154＋rs763609904（chr22:42128812／42128818）同時出現 ALT 0.19–0.36：4 筆，另 2 筆表型相同組「兩邊都不符」也是這兩個位置。兩個位置一起出現，可能是兩邊都沒判出的 allele，也可能是背景，待看 IGV。
  - *5 半合子個案深度低（13–22 reads）時，rs1135828、rs77913725、rs17002853 的少量 ALT（0.11–0.27）。
  - 26T00236 `*5/*9`：rs5030656（*9 的 3 bp 缺失）量到 ALT 0.00。**程式錯誤**：samtools mpileup 沒有參考序列時，缺失的鹼基印成 N（`-3NNN`），規則找 `-3CTT` 所以缺失一律算 0。已修正（證據檔版本 `cyp2d6-obs-v2`），11 個缺失位置（*3、*6、*9 等）受影響；這批只有 26T00236 有帶缺失的 allele，不影響其他結果。修正需重新讀 BAM（不加 `--rescore-only` 執行時，舊證據檔會重新收集）。
- 結論：v2 對 45 筆只有 1 筆與人工相反（且是人工判讀時缺資料），表型相同組不再偏向一邊。規則可用來提示判讀者「證據偏向哪一邊」，但「證據不符」需排除固定背景位置後才有意義。

**2026-12-29 規則 v3：每個位置的背景（使用者同意）**

- 做法：用這次兩邊字串相同的個案（1,401 筆）學每個位置的背景。每例先取吻合最好的 diplotype，算 ALT 比例離預期範圍多遠，取 95 百分位的一半當該位置額外的變異（上限 0.15，少於 50 例的位置不學），比預設大才採用。所以只在少數個案出現的真變異不會被當成背景（例如只有 26T00236 帶 *9），但 rs769157652 這種約 8% 個案都有 0.2 的位置會被放寬。
- 輸出多 `site_noise.json`／`site_noise.tsv`（各位置的例數、95 百分位、偏離 >0.1 的例數、採用的背景），規則版本 `cyp2d6-evidence-v3`；`--no-noise` 可回到 v2 比較。
- 待伺服器 `--rescore-only` 重算：看 28 筆證據不符是否多數變吻合、45 筆方向是否維持、哪些位置被加上背景（要確認沒有放寬到 *41 的 rs28371725、*10 的 rs1065852 等判讀關鍵位置）。

### 2026-12-25：DRAGEN 點位與 star allele 頻率（`dragen_site_frequency.py`，待伺服器執行）

使用者要求以 DRAGEN 資料輸出各藥物基因的點位比例（Markdown）。做法：
- 位點：PharmCAT 3.2.0 用來判讀的 22 個基因、1,206 個位置（定義版本 2026-02-09-10-28，`build_pharmcat_site_alleles.py` 由 PharmCAT GitHub v3.2.0 的 `*_translation.json` 產生 `pharmcat_site_alleles.json`，含每個 ALT 對應的 named allele），伺服器不需上網。
- 每例以 `bcftools query -R` 讀 DRAGEN hard-filtered gVCF：該位置有變異紀錄用其基因型，被參考區塊涵蓋算 REF/REF，沒有紀錄算沒有資料，被前面開始的變異涵蓋另計；只有 FILTER PASS 列入頻率，未通過過濾另計（含其中帶 ALT 的人數）。ALT 與 PharmCAT 定義不同者列為「其他 ALT」。
- AF＝ALT 等位基因數 ÷ 可判讀等位基因數（男性 chrX 一個）；帶有＝至少一個 ALT 的人數比例。
- 另由 targeted.json 統計各基因 star allele、diplotype 與 DRAGEN 表型（CYP2D6／CYP2B6 取最上層物件；多個可能結果另計）。
- 輸出 `pgx_batch_26T/dragen_frequency/`：`dragen_pgx_frequency.md`（不含檢體編號）、`site_frequency.tsv`、`star_alleles.tsv`、`diplotypes.tsv`、`phenotypes.tsv`、`errors.tsv`（含檢體編號，只留伺服器），每例觀察存 `obs/`，`--report-only` 可重出報告。

結果：待執行。

## 6. 不一致原因整理（隨全量結果更新）

| 基因 | 原因 | 類別 | 處理 |
|---|---|---|---|
| CYP2C9（26T01086） | 低 GQ 的非 ref 呼叫 | 品質過濾 | 加 GQ 過濾 |
| CYP2C19 等 | `--max-mnp-distance 1` 合併相鄰 SNP | 流程設定 | 改 0 |
| NAT2 | DRAGEN 2022 舊命名（次分型字母）；436 筆表型全部相同 | 命名版本 | *13／*7 已處理；其餘待 PharmVar 對照表 |
| NUDT15 | DRAGEN *2 對 in-house *3；PharmCAT 3.2.0 沒有 *2，*3 涵蓋兩種重複數 | 命名版本 | v10.133 已加入（一致） |
| SLCO1B1 | DRAGEN *46 對 in-house *45；PharmCAT 3.2.0 只有 *45.001／*45.002 | 命名版本 | v10.133 已加入（一致） |
| DPYD、RYR1 | 未定相的多個變異 | 相位 | 已處理 |
| CYP4F2 | *2/*3 對 *1/*4（257 筆）；*4＝*2＋*3 兩個位點在同一條染色體 | 相位 | v10.133 已加入（相位相容） |
| CYP2B6 | *1/*9 對 *1/*6（6 筆）；DRAGEN 沒有把 rs2279343 算成變異 | DRAGEN star allele 判讀沒有採用自己 VCF 的 rs2279343（VCF 兩位點皆 0/1 PASS） | 維持不一致，採 in-house；表型相同 |
| CYP2D6 | 421 筆結構／拷貝數差異，其中 45 筆表型不同；兩輪 BAM 證據後支持 DRAGEN 32、in-house 10、未定 3 | in-house 不處理基因轉換與融合（*36／*83／*68／*13）、漏判單一位點（*41／*14／*87），表型偏高；DRAGEN 會因外顯子 9 的 CYP2D7 讀數假判 *75 | 維持顯示不一致，由判讀者看證據人工確認；不自動採任一邊 |
| SLCO1B1 | `*15/*45;*46/*1` 對 `*1/*45`（1 筆） | 相位 | v10.133 已加入（*46→*45 後一致，標相位未定） |
| RYR1 | c.11266C>G、c.5317C>T 等不在 DRAGEN 2022 panel（253 筆） | DRAGEN 定義缺位點 | in-house 較完整，文件記錄 |
| CYP2B6 | *39／*40／*41／*43／*44／*48 的位點不在 DRAGEN 2022（42 筆） | 同上 | 同上 |
| CYP4F2 | *8／*9／*17／*19 的位點不在 DRAGEN 2022（28 筆） | 同上 | 同上 |
| SLCO1B1 | *51（rs200994482）不在 DRAGEN 2022（10 筆） | 同上 | 同上 |
| CFTR | G970D、R1162L 不在 DRAGEN 2022（2 筆） | 同上 | 同上 |
| CYP3A5 | *9（rs28383479）不在 DRAGEN 2022（1 筆） | 同上 | 同上 |
| CYP2D6 | *36／*10 串聯的拷貝數不同（421 筆） | 真正的呼叫差異（結構） | 374 筆表型相同；45 筆表型不同：BAM 證據支持 DRAGEN 26、StellarPGx 9、未定 10（StellarPGx 漏判 *41／*14、高拷貝把 *36 算成 *10） |
| CYP2B6 | DRAGEN 偵測拷貝數與 *29（CYP2B7-2B6 融合）等額外 allele（117 筆） | 方法能力 | PharmCAT 無 CYP2B6 CNV；DRAGEN 寫法在 PharmCAT 表型表查不到 |

### 6.1 試跑不一致的明細（2026-12-11）

**CYP2D6（3 例）**

| 個案 | DRAGEN | in-house（StellarPGx） | 拷貝數 DRAGEN／in-house |
|---|---|---|---|
| 26T00001 | `*10/*10x2+*36x2` | `*36+*10/*36+*10` | 5／4 |
| 26T00002 | `*10/*10x2+*36x2` | `*36+*10/*36+*10` | 5／4 |
| 26T00010 | `*1/*10+*36x2` | `*1/*36+*10` | 4／3 |

兩邊都認出 *36 與 *10 的串聯（東亞常見的 *36-*10 結構），差在 DRAGEN 每例都多算一個拷貝：26T00001 多一個 *10，26T00010 多一個 *36。

2026-12-11 讀了兩邊的原始輸出：DRAGEN targeted.json 的 `cyp2d6` 只有 `genotype`、`genotypeFilter`（兩例都 PASS）與 `phenotypeDatabaseAnnotation`（null），沒有個別的拷貝數欄位；StellarPGx 輸出有活性分數與表型。依 CPIC 活性分數（*1＝1、*10＝0.25、*36＝0）換算：

| 個案 | DRAGEN 活性分數／表型 | StellarPGx 活性分數／表型 |
|---|---|---|
| 26T00001 | *10＋*10x2＋*36x2 → 0.75，IM | *36+*10／*36+*10 → 0.5，IM |
| 26T00010 | *1＋*10＋*36x2 → 1.25，NM | *1／*36+*10 → 1.25，NM |

兩例的表型相同，所以用藥建議相同；26T00001 的活性分數不同（0.75 對 0.5）但都在 IM 範圍（0.25～1）。差異只在 *36（無功能）或 *10 多一個拷貝，目前沒有第三種方法可以判斷哪一邊的拷貝數正確。全量結果時另外統計 CYP2D6 的「表型一致率」（DRAGEN 的活性分數依 CPIC allele 功能表換算），與 diplotype 字串一致率並列。

**CYP2B6（26T00003）**：DRAGEN `*1/*1+*29`，in-house `*1/*1`。*29 是 CYP2B7 與 CYP2B6 的融合（結構變異），in-house 由 PharmCAT 讀 VCF 判斷，無法偵測結構變異，所以這類差異是方法本身做不到。`*1+*29` 是一條染色體上多一個融合拷貝，對 CPIC 表型的影響待查。

**CYP4F2**：PharmCAT 的 *4 是 rs3093105（*2 的位點）與 rs2108622（*3 的位點）在同一條染色體。兩個位點都是 het 又沒有定相時，`*1/*4` 與 `*2/*3` 是同一組變異的兩種解讀；DRAGEN 2022 資料庫選 `*2/*3`，PharmCAT 選 `*1/*4`。兩者都帶一個 rs2108622，CPIC warfarin 建議只看這個位點，所以建議相同。需以 PharmCAT 定義檔確認後，比照 NUDT15 加成相位相容。`*3/*19` 的 *19 是 PharmVar 2024 年以後才有的定義（DRAGEN 2022 資料庫沒有），定義內容待查 PharmVar。

**NAT2（2 例）**：`*6A/*6A` 對 `*6/*6`。NAT2 在 2024 年 3 月改由 PharmVar 命名，舊的次分型（A、B…）多半合併，*6A 應對應新的 *6，需以 PharmVar NAT2 的對照表確認後加進平台的舊命名對照。

**RYR1（26T00010）**：見上表，DRAGEN 2022 panel 沒有 c.11266C>G。

## 7. 待辦

1. ~~確認 OptiType 重跑與已發布相同、決定是否沿用~~（2026-12-11 完成；最後這次不跑 OptiType）。
2. ~~全量重跑 1,926 例~~（2026-12-11 完成）。
3. 使用者決定過濾規則（建議 m0_flt），之後修改正式 PGX_GVCF（`--max-mnp-distance 0`＋過濾），以 docs/ops 補丁＋安裝腳本交使用者安裝。
4. ~~CYP2D6：算表型（活性分數）一致率~~（2026-12-12 完成：374/421 表型相同）。
5. ~~NUDT15、CYP4F2、SLCO1B1、CYP2B6、CYP3A5、RYR1、CFTR：對照 PharmCAT 3.2.0 定義找原因~~（2026-12-12 完成，見第 5 節）。
6. ~~CYP2D6 表型不同的 45 筆：逐例看 StellarPGx 的拷貝數與活性分數證據~~（2026-12-12 兩輪完成：支持 DRAGEN 32、in-house 10、未定 3；見第 5 節兩個 CYP2D6 小節。結論：不能直接採 in-house，也不能直接採 DRAGEN，維持顯示不一致由判讀者確認）
7. NAT2：以 PharmVar／GeneFocus 的舊新命名對照表確認次分型字母的對應，再擴充平台的舊命名對照（436 筆表型已確認相同，但要加進規則仍需正式對照表）。
8. ~~比對規則加入 NUDT15 *2 ↔ *3、SLCO1B1 *46 ↔ *45、CYP4F2 `*2/*3` ↔ `*1/*4` 相位相容~~（2026-12-12 完成，v10.133，`RULE_VERSION` 維持 2）。CYP2B6 `*1/*9` ↔ `*1/*6` 查證後不是相位問題，不加。
9. 確認 DRAGEN 2022 panel 實際涵蓋的位點清單（目前「不在 panel」是由 DRAGEN 報 Reference 而 in-house 有呼叫推論，尚未看到 DRAGEN 的位點定義檔）。
10. HLA：以已發布的 OptiType 結果統計 HLA-A／HLA-B 頻率與分型成功率。
11. ~~CYP2B6 `*1/*9` 對 `*1/*6` 6 筆（26T00513、26T00850、26T01105、26T01271、26T01627、26T01640）：看 DRAGEN hard-filtered VCF 在 chr19:41009358（rs2279343）的呼叫~~（2026-12-12 完成：DRAGEN VCF 兩位點皆 0/1 PASS，是 DRAGEN star allele 判讀沒有採用，見第 5 節）。
12. CYP2D6 自動證據判讀：v2 結果已記錄（2026-12-29，45 筆只有 26T01356 方向相反，原因是人工判讀時沒有 rs769258）。缺失量測錯誤已修正（obs-v2，需重讀 BAM 才生效）。v3 加入每個位置的背景（由兩邊相同的個案學出），待伺服器重算後決定是否接到平台畫面。
13. DRAGEN 各藥物基因點位與 star allele 頻率（2026-12-25 使用者要求）：程式完成，待伺服器執行並上傳 `dragen_pgx_frequency.md`。

## 8. 決定紀錄

| 日期 | 決定 | 依據 |
|---|---|---|
| 2026-12-11 | 只比較 26T，不含 26TC | 使用者決定 |
| 2026-12-11 | 不使用 DP 門檻 | 26T01086 CYP4F2 真 het 的 DP 為 9 |
| 2026-12-11 | 需要 `--max-mnp-distance 0` | 26T01086 有 4 處 MNP 對不上 PharmCAT 位點 |
| 2026-12-11 | 全部基因都要比較，包含 CYP2D6、HLA、MT-RNR1，全量重跑保留 StellarPGx 與 OptiType | 使用者決定 |
| 2026-12-11 | 這份文件為研究紀錄，每一步都更新 | 使用者要求 |
| 2026-12-11 | 批次程式加 `--resource`，可覆寫 OptiType 等 process 的 cpus、memory、maxForks | OptiType 是全量重跑的瓶頸 |
| 2026-12-11 | 這次不比較 HLA，只看 OptiType 結果的頻率與分型成功率 | DRAGEN 沒有開 HLA；使用者決定 |
| 2026-12-11 | 批次程式加 `--reuse-optitype`（沿用已發布的 OptiType 結果），是否採用待使用者決定 | HLA 不比較時，重跑 OptiType 只會重現已發布結果，卻佔全量 98% 的時間 |
| 2026-12-11 | 全量重跑採用 `--reuse-optitype` | 使用者決定；試跑 10 例重跑與已發布 OptiType 逐字相同 |
| 2026-12-11 | 改為全量不跑 OptiType（`--skip-optitype`），先完成其他基因 | 使用者決定：HLA 沒有比較對象，跑了也無法比較 |
| 2026-12-11 | CYP2D6 *36／*10 拷貝數差異暫不判對錯，改並列表型一致率 | 試跑 2 例兩邊表型相同；沒有第三種方法可判斷拷貝數 |
| 2026-12-11 | 全量結果建議過濾規則用 GATK FILTER（m0_flt），待使用者決定 | m0_flt 修好 47、弄壞 0；gq20 修好 45、弄壞 2，且會把低深度的真同型合子改成 0/0 |
| 2026-12-11 | 平台比對規則修正 G6PD 逗號與 CFTR heterozygous，`RULE_VERSION` 不變 | 只把等同的寫法由「不同」改為「相同」；升版會讓所有已存的人工採用都要重新確認 |
| 2026-12-12 | 比對規則加入 NUDT15 *2→*3、SLCO1B1 *46→*45、CYP4F2 `*1/*4`↔`*2/*3` 相位相容，`RULE_VERSION` 不變 | 使用者決定；對照 PharmCAT v3.0.0～v3.2.0 定義檔確認，只限已核對的定義版本 |
| 2026-12-12 | CYP2B6 `*1/*9` 對 `*1/*6` 不加成相位相容 | 兩位點未定相時 *1/*6 的另一種相位是 *4/*9；DRAGEN 單判 *1/*9 是位點呼叫差異 |
| 2026-12-12 | CYP2B6 `*1/*9` 6 筆維持不一致、判讀採 in-house | DRAGEN 自己的 VCF 兩位點都是 0/1 PASS，in-house `*1/*6` 與之相符；表型相同 |
| 2026-12-12 | CYP2D6 不一致維持顯示不一致，不自動採 in-house 也不自動採 DRAGEN | 45 筆表型不同的兩輪 BAM 證據：支持 DRAGEN 32、in-house 10、未定 3；in-house 的錯幾乎都把功能估得太高，DRAGEN 有 10 筆結論是 Indeterminate、5 筆判錯 |
