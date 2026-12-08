# Research-only：flank rescue（target 旁 ClinVar P/LP 位點重新呼叫）

v10.110 加入時名為「ClinVar rescue」，v10.118 改名為 flank rescue：救回的是 capture target
旁邊的點位，ClinVar P/LP 只是挑選位點的條件。舊名稱的結果檔仍可讀取（見「改名」）。

## 為什麼需要
in-house 二級（DGX，pipeline_code）的 DeepVariant 與 HaplotypeCaller 在 WES 都只用
`--interval-file ${params.wes_targets}`（`Illumina_Exome_TargetedRegions_v1.2.hg38.bed`，
沒有 padding）。capture 範圍外的變異完全不會被呼叫，即使 reads 足夠。

- 例：23WE0094R TH c.-70G>A（chr11:2171856，ClinVar P），在 target（`chr11 2171633–2171837`）外 19 bp。
- ClinVar P/LP 368,374 個：原始 BED 內 362,241、BED 外 100 bp 內 3,740（89% 在 25 bp 內）、更遠 2,393。
- 3,740 個的類型：splice donor 1,432、splice acceptor 1,357、intron 849、5′UTR 62、3′UTR 45。

## 做法（只在三級勾 Research-only、NCKUH、WES）
1. 位點清單：ClinVar latest 的 P/LP（不含 conflicting、不分星等、去掉 MT 與非 ACGT）在 BED 外
   100 bp 內者，存 `<ref>/ngs_ui/flank_rescue/`；每週 ClinVar 更新後重建，三級執行時若過期也會重建。
   三級 Log 的「N ClinVar P/LP sites ≤100 bp outside the target」就是這份清單的位點數。
2. 主三級 Nextflow 完成後，讀二級 BAM 與 `recal.txt`（只讀），在每個位點前後 100 bp（合併成區段）：
   GATK `ApplyBQSR` → `HaplotypeCaller`；DeepVariant 1.6.1 CPU 版（WES 模型）。
   照二級 `BCFTOOLS_ENSEMBLE` 合併（性別取二級 samplesheet，unknown 當女性，同二級），
   只保留 allele 等於 ClinVar 位點、且 DV 或 HC 帶 ALT 的紀錄。
3. 有呼叫到的個案另跑一次只含 SNV 的三級 Nextflow（不跑 PGx），結果存
   `08_postprocessing/{SID}.flank_rescue.acmg.tsv`，後處理一起註解成
   `{SID}.flank_rescue.annotated.tsv`，併入 review TSV；`{SID}.flank_rescue.json` 記錄過程。
4. 二級輸出與個案的 00–07 都不寫入。任何失敗只在三級視窗顯示提醒，不影響發布。
5. 卡片標示「flank rescue」。WES 的 DP ≥ 20 門檻照舊，所以深度太低的點仍不顯示。

## 部署
DGM（以及會跑三級的 DGX）先下載 DeepVariant 1.6.1 容器（只需一次）：

```bash
apptainer pull /datalake_Intermediate/pipeline/nextflow_containers/deepvariant_1.6.1.sif docker://google/deepvariant:1.6.1
```

確認容器裡有 WES 模型：

```bash
apptainer exec /datalake_Intermediate/pipeline/nextflow_containers/deepvariant_1.6.1.sif ls /opt/models/wes
```

建立位點清單並看數量（之後會自動維護）：

```bash
cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI && /opt/ngs_ui/venv/bin/python scripts/build_flank_rescue_sites.py
```

GATK 需要 FASTA 的 `.fai` 與 `.dict`（`Homo_sapiens_assembly38.dict`）在同一目錄。

## 改名（v10.118）
- 結果檔：`{SID}.clinvar_rescue.{acmg.tsv,annotated.tsv,json}` → `{SID}.flank_rescue.*`。
  已跑過的個案不必重跑：平台在沒有新名稱時讀舊檔；重跑三級時舊檔會被移除。
- 位點清單目錄：`<ref>/ngs_ui/clinvar_rescue/` → `<ref>/ngs_ui/flank_rescue/`，第一次執行時自動建立。
  舊目錄不再使用，可以刪除。
- 環境變數：`NGS_UI_CLINVAR_RESCUE_*` → `NGS_UI_FLANK_RESCUE_*`（`DIR`、`TARGET_BED`、`FASTA`、
  `PLOIDY`、`HAPLOID_AWK`、`THREADS`）；舊名稱仍有效，兩者都設時用新名稱。
- 三級 Log 的 step 名稱：`clinvar-rescue` → `flank-rescue`；腳本 `scripts/build_flank_rescue_sites.py`。
- review TSV manifest 的簽章鍵 `clinvar_rescue` 改為 `flank_rescue`，舊鍵視為相同，不會因改名重建。

## 驗證
以 23WE0094R 重跑三級並勾 Research-only，三級 Log 會有 `step=flank-rescue` 行（每例呼叫到幾個、
HC／DV 秒數）；完成後主畫面 TH 應出現 c.-70G>A 並帶 badge。

```bash
cat /datalake_Intermediate/pipeline/tertiary_output/23WE0094R-nckuh/08_postprocessing/23WE0094R-nckuh.flank_rescue.json
```

## 限制
- 只呼叫 ClinVar P/LP 的同一 allele；同位置其他 allele、target 旁的其他新變異不列入。
- BED 外 100 bp 以上（深層內含子）不處理。
- DeepVariant 用 Google 官方 1.6.1 CPU 版，與二級 Parabricks 4.4.0 的 DeepVariant 同一版本，但不保證逐位元相同。
- Exomiser 輸入 VCF 與 gene index 不含 flank rescue 點（搜尋基因另外讀 flank rescue 檔）。
