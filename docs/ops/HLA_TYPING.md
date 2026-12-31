# HLA 分型（個案頁面的 HLA 卡片，v10.160）

個案頁面在 ROH 與 Secondary findings 之間有一張 HLA 卡片，所有個案都有（TITAN 隱藏診斷分析時也會顯示）。按「補跑 HLA」會直接讀既有的 BAM，不需要重跑二級或三級。

結果只供參考：不改變 PGx，也不寫進任何報告。補跑得到的 HLA-A、HLA-B 和 PGx 使用的結果不同時，卡片會提示。

## 卡片的狀態

| 情況 | 顯示 |
|---|---|
| 三級跑過 PGx（有 OptiType 結果） | 先列 PGx 的 HLA-A、HLA-B，標「部分結果」，附「補跑完整 HLA」 |
| 沒有跑過 PGx | 「補跑 HLA」 |
| 排隊或執行中 | 目前步驟、Log；送出者或管理者可以終止。關閉頁面不影響執行 |
| 完成 | 每個基因一列，附工具、品質與說明；可重新分型，下方「Log」仍可展開 |
| 失敗或終止 | 原因，可以再跑一次；之前成功的結果保留 |
| 找不到 BAM、工具沒裝 | 按鈕停用並說明原因 |

BAM 或二級資料在分型之後換過，會提示結果可能過期。重跑三級不會刪除 HLA 結果；刪除三級輸出會一併刪除。

## 工具

| 基因 | 工具 | 說明 |
|---|---|---|
| HLA-A、B、C | OptiType 1.3.5（與 PGx 同一個容器） | 同時和 T1K 的結果對照，不同時在該列註明 |
| DRB1、DQA1、DQB1、DPA1、DPB1，以及有偵測到的 DRB3、DRB4、DRB5 | T1K 1.0.10＋IPD-IMGT/HLA 3.65.0 | 品質 0–60；0 分視為無法判定 |

- 分型到第二欄位（例如 `DRB1*04:05`）。短讀長無法區分的候選列在「說明」。
- 只偵測到一種 allele 時寫「只偵測到這一種（可能是同型合子）」，因為也可能是另一個 allele 沒有讀到。
- reads 取自 chr6:29.6–33.2 Mb、所有 `chr6_*_alt` 和所有 `HLA-*` contig。二級的參考序列有 `HLA-*` contig，很多 HLA reads 比對在那裡，只抓 chr6 會漏掉。只接受 GRCh38 的 BAM。
- 已發表的 WES 準確度（[T1K 論文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10519407/)）：DRB1 98.5%、DQB1 95.8%；A、B、C 為 OptiType 98.0%、T1K 96.1%。DQA1、DPA1、DPB1 沒有找到 WES 的數字，判讀時請保守。**本院資料尚未驗證，見下方試跑。**

## 安裝（只做一次）

需要對外網路，所以在 DGM 執行：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI
set -a; . "$(systemctl show -p EnvironmentFiles --value ngs-ui | cut -d' ' -f1)"; set +a
python3 scripts/hla/install_t1k.py             # 只檢查，不寫檔
python3 scripts/hla/install_t1k.py --install   # 安裝
```

它會下載 T1K 容器（BioContainers；失敗時改用 Galaxy 的映像）與 IPD-IMGT/HLA 的 `hla.dat`，建好參考序列，用模擬 reads 自我測試，10 個基因都正確才放到定位：

```text
<ngs_ui>/containers/t1k_1.0.10.sif
<ngs_ui>/hla/hla_dna_seq.fa
<ngs_ui>/hla/manifest.json      版本與 SHA256
```

不需要重啟服務。連不到下載來源時，可以用 `--image`、`--hla-dat` 指定已下載的檔案。

DGX 沒有對外網路，由每天 05:30 的 reference 同步取得。要立刻同步，在 DGM 執行 `python3 scripts/ngs_ui_reference.py sync --push --apply`。

OptiType 使用原本 pipeline 的 `optitype_1.3.5.sif`，不需要另外安裝。

## 試跑與驗證

`scripts/hla/type_bam.py` 用和卡片相同的步驟分型，只印表格並寫到 `NGS_UI_HOME/hla_trial/`，不寫進個案：

```bash
# 同一個人的 WES 與 WGS 並排
"$NGS_UI_VENV_PYTHON" scripts/hla/type_bam.py --sample WES個案ID WGS個案ID
# 標準品：與 HG001（NA12878）的已知分型比較
"$NGS_UI_VENV_PYTHON" scripts/hla/type_bam.py --wgs --truth HG001 --bam /路徑/VAL-45.bam /路徑/VAL-46.bam
```

`--sample` 會另外列出 PGx 已發布的 HLA-A、HLA-B 供比較。跑完的 BAM 不會重跑（`--force` 才會）。HG001 的已知分型取自 HLA\*LA 專案公開的 NA12878 結果，不含 DPA1、DPB1。HG002 沒有內建答案，只看重複檢體是否一致。

試跑紀錄：

| 日期 | 檢體 | 結果 |
|---|---|---|
| 2026-12-31 | 院內 WES 1 例（DGM，8 執行緒） | 完成，共 14 分 19 秒：取 reads 10 秒、OptiType 12 分 54 秒、T1K 1 分 15 秒。182,512 對 reads，OptiType 採用 6,189。A、B、C 兩個工具相同，class II 品質 21–60。沒有標準答案可以比對 |

Log 裡可以忽略的訊息：`The index file is older than the data file`（索引的修改時間早於 BAM，samtools 照常讀取）、pandas 的 `FutureWarning`、Pyomo 的 `WARNING`（OptiType 容器內的舊寫法）。`mkdir: cannot create directory '/home/…'` 只出現在 v10.160 最初的版本，已修正，也不影響結果。

## 檔案與設定

| 內容 | 位置 | 環境變數 |
|---|---|---|
| 結果 | `08_postprocessing/{LIS_ID}.hla.json` | |
| 工作狀態與 Log | `data/jobs/hla/{工作編號}/`（完成後刪除暫存 reads） | |
| OptiType、T1K 容器 | `ngs_ui/containers/`，沒有時找 `nextflow_containers/` | `NGS_UI_OPTITYPE_SIF`、`NGS_UI_T1K_SIF` |
| HLA 參考序列 | `ngs_ui/hla/` | `NGS_UI_HLA_DB_DIR` |
| 每件工作的執行緒 | 8（不超過 CPU 數） | `NGS_UI_HLA_THREADS` |
| 每台主機同時執行數 | 1，其他排隊 | `NGS_UI_HLA_MAX_JOBS` |

工作在按下按鈕的那台主機執行，另一台看得到進度也能終止。

## 授權

T1K 為 MIT。IPD-IMGT/HLA 為 CC BY-ND，平台只使用、不散布修改版。OptiType 為 BSD。

程式：`backend/app/services/hla.py`、`backend/app/workers/hla_run.py`、`backend/app/routers/hla.py`、`frontend/hla.js`。測試：`tests/test_hla.py`、`tests/frontend_hla.test.cjs`、`tests/browser_hla.cjs`。
