# Research-only：flank rescue（target 旁 ClinVar P/LP 位點重新呼叫）

v10.110 加入時名為「ClinVar rescue」，v10.118 改名為 flank rescue：救回的是 capture target
旁邊的點位，ClinVar P/LP 只是挑選位點的條件。平台只讀新名稱，舊個案的檔案已一次改名（見「改名」）。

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
2. 主三級 Nextflow 完成後先篩檢（v10.151，見下一節）：只有帶 ClinVar ALT 的 read ≥4 條的位點才呼叫。
   讀二級 BAM 與 `recal.txt`（只讀），在這些位點前後 100 bp（合併成區段）同時跑：
   GATK `ApplyBQSR` → `HaplotypeCaller`；DeepVariant 1.6.1 CPU 版（WES 模型）。
   照二級 `BCFTOOLS_ENSEMBLE` 合併（性別取二級 samplesheet，unknown 當女性，同二級），
   只保留 allele 等於 ClinVar 位點、且 DV 或 HC 帶 ALT 的紀錄。
3. 有呼叫到的個案另跑一次只含 SNV 的三級 Nextflow（不跑 PGx），結果存
   `08_postprocessing/{SID}.flank_rescue.acmg.tsv`，後處理一起註解成
   `{SID}.flank_rescue.annotated.tsv`，併入 review TSV；`{SID}.flank_rescue.json` 記錄過程。
4. 二級輸出與個案的 00–07 都不寫入。任何失敗只在三級視窗顯示提醒，不影響發布。
5. 卡片標示「flank rescue」。WES 的 DP ≥ 20 門檻照舊，所以深度太低的點仍不顯示。

## 進度條（v10.152）
三級進度條在 Nextflow 與後處理之間有一段 `flank_rescue`（`tertiary_progress.phase_bands(flank_rescue_kinds=)`，
只在勾 Research-only 且有院內 WES 時出現），寬度依預估時間 `phase:flank_rescue`（預設 40 秒＋每例 18 秒，
2026-12-20 36 例 716 秒）。`FlankRescueProgress`：前 85% 依完成例數，執行中依經過時間給部分進度
（上限為正在跑的例數），三級註解佔最後 15%。每次成功的工作記錄（例數, 秒數）學習時間，同其他階段。

## 呼叫前篩檢（v10.151）
2026-12-19 的 36 例 WES：呼叫共約 40 分鐘（每例 HC 54–122 秒、DV 116–232 秒，一次 4 例），第二次三級註解只 21 秒；
34 例沒有呼叫到任何位點。所以先篩檢，沒有證據的個案不跑 caller。

- `samtools view -M -q 1 -F 1796 -L screen.bed` 經 BAM 索引只讀位點附近的 reads。排除未比對、secondary、QC fail、
  duplicate 與 MAPQ 0（HaplotypeCaller 與 DeepVariant 也都不用這些 reads），不設鹼基品質門檻，
  所以數到的 ALT read 不會少於 caller 實際用到的。
- SNV（同長度）位點：數在差異位置帶 ClinVar ALT 鹼基的 read。indel 位點：數位點 ±25 bp 內有 insertion／deletion
  或 ≥10 bp soft clip 的 read（比對位置可能偏移，所以放寬）。
- 門檻 4 條（`NGS_UI_FLANK_RESCUE_MIN_ALT_READS`）。ALT read ≤3 條的呼叫，在 WES 不是深度 <20（review TSV 不列入），
  就是 VAF <0.2（主畫面與候選清單預設隱藏），所以預設看得到的結果不變。真的異型合子在深度 20 時只有 0.13%
  的機會 ALT ≤3 條，深度越高越低。
- 只呼叫含這些位點的視窗（與原本相同的區段）；沒有位點的個案不跑 caller，Log 顯示 `callers not run`。
- 找不到 samtools（`NGS_UI_SAMTOOLS_BIN`、PATH 或 `NGS_UI_SAMTOOLS_SIF`）、篩檢失敗，或設 `NGS_UI_FLANK_RESCUE_SCREEN=0` 時，
  照舊呼叫全部位點。
- `{SID}.flank_rescue.json` 的 `screen` 記錄每個過門檻位點的 ALT read 數。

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
  平台只讀新名稱；v10.118 部署時以一次性的改名程式把已跑過個案的檔案改名（`os.rename`，大小與
  修改時間不變），review TSV manifest 的簽章鍵 `clinvar_rescue` 一併改為 `flank_rescue`，
  所以 review 不會重建；同一個案已有新名稱的舊檔視為過期刪除。
- 位點清單目錄：`<ref>/ngs_ui/clinvar_rescue/` → `<ref>/ngs_ui/flank_rescue/`（同一程式改名；
  沒有時第一次執行會自動重建）。
- 環境變數：`NGS_UI_CLINVAR_RESCUE_*` → `NGS_UI_FLANK_RESCUE_*`（`DIR`、`TARGET_BED`、`FASTA`、
  `PLOIDY`、`HAPLOID_AWK`、`THREADS`），舊名稱不再讀取。
- 三級 Log 的 step 名稱：`clinvar-rescue` → `flank-rescue`；腳本 `scripts/build_flank_rescue_sites.py`。

## 驗證
以 23WE0094R 重跑三級並勾 Research-only，三級 Log 會有 `step=flank-rescue` 行（每例篩檢後幾個位點、
呼叫到幾個、HC／DV 秒數）；完成後主畫面 TH 應出現 c.-70G>A 並帶 badge。

```bash
cat /datalake_Intermediate/pipeline/tertiary_output/23WE0094R-nckuh/08_postprocessing/23WE0094R-nckuh.flank_rescue.json
```

## 限制
- 只呼叫 ClinVar P/LP 的同一 allele；同位置其他 allele、target 旁的其他新變異不列入。
- BED 外 100 bp 以上（深層內含子）不處理。
- DeepVariant 用 Google 官方 1.6.1 CPU 版，與二級 Parabricks 4.4.0 的 DeepVariant 同一版本，但不保證逐位元相同。
- Exomiser 輸入 VCF 與 gene index 不含 flank rescue 點（搜尋基因另外讀 flank rescue 檔）。
