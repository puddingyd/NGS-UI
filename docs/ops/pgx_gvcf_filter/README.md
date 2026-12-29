# PGX_GVCF 修正：`--max-mnp-distance 0` 與 FILTER 過濾

修改正式三級 pipeline 的 `modules/pgx_annotation.nf`，只動 `PGX_GVCF` 這個 process。安裝由使用者在伺服器上執行。

## 改了什麼

1. `--max-mnp-distance 1` 改成 `0`。設 1 時，GATK 仍會把緊鄰的兩個 SNP 合併成一個 MNP，PharmCAT 就找不到第二個位點。
2. GATK 標了 FILTER（實際上是 `LowQual`）的非 ref 呼叫改成 `0/0`，與 DRAGEN star allele caller 的做法相同。改寫的呼叫會列在該 task 的 `.command.err`。

用 1,926 例 26T WGS 與 DRAGEN 比對過（`docs/research/pgx/PGX_INHOUSE_VS_DRAGEN.md` 的 `m0_flt`）：47 個基因結果由不一致變一致，沒有任何一個由一致變不一致。

## 安裝

安裝時不要有三級分析在跑。先預覽，看過 diff 再安裝。`--install` 會在原檔旁邊留備份 `pgx_annotation.nf.bak-日期時間`，並印出還原指令。

DGM：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI
python3 docs/ops/pgx_gvcf_filter/apply_pgx_gvcf_filter.py
python3 docs/ops/pgx_gvcf_filter/apply_pgx_gvcf_filter.py --install
```

DGX 的三級程式是另一份，要另外裝：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI
python3 docs/ops/pgx_gvcf_filter/apply_pgx_gvcf_filter.py --tertiary-code /datalake_Intermediate/pipeline/tertiary_code
python3 docs/ops/pgx_gvcf_filter/apply_pgx_gvcf_filter.py --tertiary-code /datalake_Intermediate/pipeline/tertiary_code --install
```

模組內容和預期不同（或已經改過）時，腳本會說明原因並停止，不修改任何檔案。

## 安裝後確認

重跑 26T01086 的三級分析並勾選 PGx。CYP2C9 應由 `*1/*33` 變成 `*1/*1`。

- 修改會讓 `PGX_GVCF` 和下游的 PharmCAT、PGX_PARSE 重算一次，StellarPGx 與 OptiType 沿用 cache。
- 之前已發布的個案不會自動更新，要重跑三級（勾選 PGx）才會用新規則。
- in-house WES 有 BAM 的個案也走同一個 process，所以同樣套用。1,926 例的比對只有 DRAGEN WGS，WES 沒有另外比對過。

## 測試

`tests/test_pgx_gvcf_filter_install.py`：只有 `PGX_GVCF` 改變、內容不符時拒絕、預覽／安裝／還原、改寫後的 GT 與全量比對用的過濾程式逐字相同。設定 `NGS_UI_TEST_NEXTFLOW` 時另以假工具實際跑一次 Nextflow。測試用的是從正式模組抄下來的 `PGX_GVCF`（2026-12-11），不是伺服器上的正式檔案。
