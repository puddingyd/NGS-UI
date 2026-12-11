# In-house 三級 PGx 與 DRAGEN 的比較研究紀錄

這份文件是本研究唯一的工作紀錄，從計畫、方法、每次執行到結果與決定都記在這裡，之後每一步都會更新。最新狀態先看「目前進度」，細節依日期記在「執行紀錄」。

- 開始日期：2026-12-10
- 負責：基因醫學部（cym）
- 程式：`scripts/pgx_compare/`（說明見 AGENTS.md 第 7 節）
- 平台現行的比對規則與人工採用流程：`docs/ops/PGX_DRAGEN_CONCORDANCE.md`

## 目前進度（2026-12-11）

| 步驟 | 狀態 |
|---|---|
| 1. 單例找出 CYP2C9 不一致的原因（26T01086） | 完成 |
| 2. 盤點可重跑的 DRAGEN WGS 個案 | 完成：26T 共 1,926 例全部可重跑 |
| 3. 批次重跑程式與 10 例試跑 | 完成 |
| 4. 決定全量重跑的方式（時間、主機、要不要分 DGM／DGX） | 等各 process 執行時間 |
| 5. HLA-A／HLA-B 的 DRAGEN 結果來源 | 待確認：DRAGEN targeted.json 沒有 HLA |
| 6. 全量重跑 1,926 例 | 未開始 |
| 7. 決定過濾規則並修改正式 pipeline | 未開始 |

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
- targeted.json 沒有 HLA。DRAGEN 的 HLA 分型是另一個功能，輸出另一個檔案（是否有開啟、檔案位置待確認）。

## 3. 資料

盤點（`inventory_dragen_pgx.py`，2026-12-11）：Novaseq 35 個 run 共 1,989 例（26T 1,926、26TC 63）。依使用者決定只用 26T。1,926 例全部有 BAM、BAI、VCF 索引、targeted.json 與 hard-filtered gVCF，沒有同一個案在多個 run 的情形。其中已登錄三級的 DRAGEN 個案 294 例、已發布 07_pgx 234 例，所以大部分要重新呼叫。

## 4. 方法

### 4.1 重跑方式

`batch_rerun_pgx.py` 把正式 `pgx_annotation.nf` 複製出來，只改 PGX_GVCF，其他 process（StellarPGx、OptiType、MT-RNR1、PharmCAT、PGX_PARSE）與 config、profile 都用正式版。每批個案的所有變體共用 Nextflow launch 與 work 目錄，以 `-resume` 讓 StellarPGx、OptiType、MT-RNR1 每例只跑一次。一批完成後刪 work、寫 `done.json`，同一指令重跑會從未完成的批次接續。失敗的個案自動排除並重跑該批，記在 `failed_samples.tsv`。

每個 task 的執行時間記在 `chunks/<n>/logs/<變體>.trace.<次>.txt`（2026-12-11 起），報告彙整成 `process_time.tsv`。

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

- prod 74 分鐘（新跑 80 個 task，主要是 StellarPGx 與 OptiType）。其他三個變體各約 1 分鐘（新跑 40、沿用 40）。
- Nextflow 暫存 3.6 GB／10 例。
- 照這個速度全量 1,926 例約需 10 天（DGM 單機、每批 10 例）。每批 50 例能否平行加速，要看各 process 的執行時間與 CPU 用量。

一致率（平台比對規則；四個變體與 published 完全相同）：

| 基因 | 一致／可比較 | 說明 |
|---|---|---|
| ABCG2、CACNA1S、CFTR、CYP2C19、CYP2C9、CYP3A5、G6PD、SLCO1B1、TPMT、UGT1A1、VKORC1 | 10/10 | |
| MT-RNR1 | 10/10 | in-house 判斷來自 DRAGEN 的 04_mito，不是獨立比較 |
| NUDT15 | 10/10 | 其中 3 例為相位相容 |
| DPYD | 7/7 | 1 例相位相容；3 例 DRAGEN 為 `./.`，無法比較 |
| CYP2B6 | 9/10 | 待查 |
| RYR1 | 9/10 | c.11266C>G 不在 DRAGEN 2022 panel（文件已記錄） |
| NAT2 | 8/10 | 2 例 `*6A/*6A` 對 `*6/*6`；*6A 不在平台的舊命名對照，需查 PharmVar 變更紀錄 |
| CYP2D6 | 7/10 | 待查（StellarPGx 對 DRAGEN CYP2D6 caller） |
| CYP4F2 | 7/10 | 定義版本差異：`*1/*4` 對 `*2/*3`（rs2108622 與 rs3093105 都是 het、未定相）、`*3/*19`（*19 是較新的定義）。現行文件沒有記錄 |
| HLA-A、HLA-B | 0/0 | DRAGEN targeted.json 沒有 HLA |
| 合計 | 177/187（94.7%） | |

過濾：10 例中沒有任何非 ref 呼叫被兩種過濾規則改寫，四個變體結果相同，沒有 fixed 或 broken。10 例的 prod 都有 MNP 紀錄，但沒有影響結果。

## 6. 不一致原因整理（隨全量結果更新）

| 基因 | 原因 | 類別 | 處理 |
|---|---|---|---|
| CYP2C9（26T01086） | 低 GQ 的非 ref 呼叫 | 品質過濾 | 加 GQ 過濾 |
| CYP2C19 等 | `--max-mnp-distance 1` 合併相鄰 SNP | 流程設定 | 改 0 |
| NAT2 | DRAGEN 2022 舊命名；*6A | 命名 | *13／*7 已處理；*6A 待查 |
| NUDT15 | *1/*3 對 *1/*2;*3/*6 | 相位 | 已處理 |
| DPYD、RYR1 | 未定相的多個變異 | 相位 | 已處理 |
| RYR1 | c.11266C>G 不在 DRAGEN 2022 panel | 定義版本 | 文件已記錄 |
| CYP4F2 | *2/*3 對 *1/*4、*19 新定義 | 定義版本／相位 | 待補進規則或文件 |
| CYP2D6 | 待查 | | |
| CYP2B6 | 待查 | | |

## 7. 待辦

1. 取得試跑的各 process 執行時間，決定全量重跑的批次大小與是否分到 DGX 平行。
2. 確認 DRAGEN HLA 分型的輸出位置；若 DRAGEN 沒有開啟 HLA，決定 HLA 的比較對象。
3. 查 CYP2D6、CYP2B6 試跑不一致的明細。
4. 全量重跑 1,926 例，依結果決定過濾規則（GATK FILTER 或 GQ<20）。
5. 查 PharmVar 決定 NAT2 *6A 與 CYP4F2 的處理方式。
6. 修改正式 PGX_GVCF（`--max-mnp-distance 0`＋選定的過濾），以 docs/ops 補丁＋安裝腳本交使用者安裝。

## 8. 決定紀錄

| 日期 | 決定 | 依據 |
|---|---|---|
| 2026-12-11 | 只比較 26T，不含 26TC | 使用者決定 |
| 2026-12-11 | 不使用 DP 門檻 | 26T01086 CYP4F2 真 het 的 DP 為 9 |
| 2026-12-11 | 需要 `--max-mnp-distance 0` | 26T01086 有 4 處 MNP 對不上 PharmCAT 位點 |
| 2026-12-11 | 全部基因都要比較，包含 CYP2D6、HLA、MT-RNR1，全量重跑保留 StellarPGx 與 OptiType | 使用者決定 |
| 2026-12-11 | 這份文件為研究紀錄，每一步都更新 | 使用者要求 |
