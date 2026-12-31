# NGS 分析平台 (NGS-UI)

**v10.162** HLA 分型完成後卡片仍可展開 Log。

**v10.161** Manual ACMG 視窗的 PS4 因 PM2 不成立等原因未評時，仍列出 ClinVar 可採計的提交（僅供參考、未計分）；不需重算，更新服務即可。

**v10.160** 個案頁面新增 HLA 卡片（ROH 與 Secondary findings 之間）：「補跑 HLA」在背景直接讀既有 BAM，以 OptiType 分 A／B／C、T1K 分 DRB1／DQA1／DQB1／DPA1／DPB1（到第二欄位）；跑過 PGx 的個案先顯示 HLA-A／B。只供參考，不改 PGx、不進報告。部署後需在 DGM 安裝一次 T1K：`python3 scripts/hla/install_t1k.py --install`。安裝、試跑與限制見 `docs/ops/HLA_TYPING.md`。

**v10.159** 主畫面 HPO／panel 修改後「開始分析 → 覆蓋 default」同步兩份 phenotype TXT（檢體分析資料夾與病人 MRN 主檔）；「輸入臨床表徵」頁重新載入或收到更新通知會呈現同一份最新資料，包含 HPO、panel、權重與預覽，保護未儲存的編輯。其他分析組合不覆蓋病人主檔。

**v10.158** 診斷及健檢報告 DOCX 的簽收日期、出生日期統一為 YYYY/MM/DD，不顯示時間；原始資料不變，更新後端後重新匯出即可。

**v10.157** 診斷報告 DOCX 與健檢報告共用院名、研究報告標題及受檢者資料（檢體編號、病歷號、簽收日期、姓名、性別、出生日期）；更新後端後重新匯出即可。

**v10.156** In-house ACMG 不再使用 ClinGen 專家小組為個別基因訂的 criteria（133 個基因改用一般規則；專家小組對變異的分類照舊採用），規則 v1.24；`build_engine_results.py` 改為整案一次查 WES 出現次數並同時算 4 例（`--jobs`）。部署後 `build_engine_results.py --all --force` 重算。

**v10.155** In-house ACMG 與卡片用同一個轉錄本（先選 consequence 最嚴重的基因，同一基因內 MANE 優先）；同一基因其他轉錄本更嚴重時卡片標紅色「替代轉錄本更嚴重」。規則 v1.23，部署後 `build_engine_results.py --all --force` 重算。

**v10.154** LitVar2 不再對到同一基因的其他點位（以 rsID／ClinGen allele 分組、依 HGVS 選 allele、只用 MANE 轉錄本查詢、別名降級），卡片顯示對到的 LitVar2 名稱並在不確定時加註；需先重建 LitVar2 資料庫（schema 3），既有個案用 `scripts/backfill_litvar2.py --all --apply` 重新查詢（預設只預覽）。

**v10.153** PGx 的 CYP2D6 結果不一致時，顯示 DRAGEN BAM 證據偏向平台或 DRAGEN（只供參考，不改判型與報告）；新的三級分析自動讀取，既有個案用 `scripts/backfill_cyp2d6_evidence.py --all` 補讀。

**v10.152** 三級進度條加入 flank rescue 階段（Nextflow 與後處理之間，依完成例數與預估時間前進，時間從每次執行學習）；原本整段停在同一個百分比。

**v10.151** flank rescue 先篩檢：每例先用 samtools 數 3,151 個位點上帶 ClinVar ALT 的 read，≥4 條的位點才跑 HaplotypeCaller／DeepVariant（只跑那幾個位點的視窗，兩者同時跑），沒有的個案不跑。

**v10.150** Somatic 候選視窗將「🟠 建議 IGV 確認」排在前面。僅當 FILTER 只有 `orientation`、AD 的 ALT ≥ 5、TLOD ≥ 10、F1R2 和 F2R1 各有至少 1 個 ALT，且 ClinVar 為 P／LP 或符合下列熱點才提醒。這些是人工複核的提示門檻，不改變 PASS、FILTER、人工納入或 IGV 驗證結果。將滑鼠移到提示可查看原因。更新前端後重新整理即可套用舊資料。

熱點以 GRCh38 精確等位變異比對，清單在 `frontend/app.js` 的 `SOMATIC_IGV_HOTSPOTS`。首版參照 GeneReviews，涵蓋 [GNAS](https://www.ncbi.nlm.nih.gov/books/NBK274564/) Arg201、Gln227 的 9 個替換，[PIK3CA](https://www.ncbi.nlm.nih.gov/books/NBK153722/) Glu542Lys、Glu545Lys、His1047Arg、His1047Leu 與 [AKT1](https://www.ncbi.nlm.nih.gov/books/NBK99495/) Glu17Lys。其他基因仍可透過 ClinVar P／LP 觸發提醒。清單未涵蓋所有致病熱點。

**v10.149** Documents 上傳、貼上或修改 TXT 時會自動移除 EMR 文字中的隱藏 DEL 字元，將垂直定位與換頁轉為換行。保留原有換行和 Tab。仍會拒絕無效的 UTF-8、其他不支援的控制字元及清理後的空白內容。更新後端服務即可生效，已存文件不變。

**v10.148** Secondary findings 套用主畫面的院內常見隱藏規則；院內常見清單上的變異即使 ClinVar P/LP 也不預設勾選、健檢報告不自動帶入。

**v10.147** SNV 院內常見：其他個案標為 1（Causative）的同一變異，在新個案照常顯示、排序也不扣分（比照 CNV；標 2 或 C 不算；在院內常見清單者仍隱藏與扣分）。

**v10.146** 手動清單分 WES／WGS：「院內常見清單」與「真實致病變異清單」（原「不扣分清單」）各自分 WES 與 WGS（WGS 含 TITAN-WGS），只套用到同一種檢測的個案；卡片「+」選單改為每份清單 WES／WGS 兩個勾選，設定頁可選 WES、WGS 或兩者。gnomAD 東亞倍數維持 3。

**v10.145** 院內常見扣分：WES 帶有比例第二級由 10% 改 5%（WGS AF 同為 2%／5%）；不再因 ClinVar ≥2★ P/LP 一律不扣，改為院內頻率低於 3 倍 gnomAD 東亞 AF 才不扣（另有 ClinGen BA1 例外清單）。新增管理者維護的「院內常見清單」（caller 常漏叫的點位，一律扣 8 點並隱藏）與「不扣分清單」（真實常見變異），在「設定 → 院內常見清單」或卡片 1/2/C/0 旁的「+」編輯；`scripts/inhouse_common_review.py` 唯讀比較 2 倍與 3 倍。ACMG 規則 `ngsui-acmg-v1.22`：PVS1 為 Very strong 時 PM2 才降為 Supporting；PM2 理由移除「（ACMG 2015 原文；也可能是覆蓋不足）」。部署後 `build_engine_results.py --all --force`。

**v10.144** 待分析清單：二級與三級視窗「待分析清單」列出需要跑或重跑的 YYW／YYWE 檢體（規則同 CNV 院內頻率），勾選後「帶入」批次（二級可依研究／自費與原因勾選篩選）；每次二級／三級跑完與每天自動更新（`data/analysis_queue.json`）。檔案清單「刪除重複二級」產生在 DGM／DGX 以 sudo 執行的刪除指令（三級使用中的資料夾不能刪）。「更新 LitVar2」移到首頁資料庫版本；三級 PGx 預設不勾。

**v10.143** CNV 院內頻率（NCKUH WES gCNV）：只計 2026-11-30 alt-aware 修正後二級＋三級都重跑的 YYW／YYWE 個案，依新／舊試劑分兩群各自計算，同群滿 100 人才顯示；≥2% 且 ≥3 人標「院內常見」並預設隱藏（本個案判讀者 1/2/C 或手動 P/LP 照常顯示；其他個案把同一事件標為 1 也照常顯示）。三級發布後自動更新，部署後以 `scripts/update_cnv_recurrence.py --all` 補算。

**v10.140** In-house ACMG 規則升 `ngsui-acmg-v1.21`：開啟 PM6（從 ClinVar 推定 de novo），PS4 與 PM6 可同時給（ClinGen SVI de novo 建議原文沒有限制兩者同時使用）。部署後需 `build_engine_results.py --all --force` 重算。

**v10.139** PM6 選項（仍預設關閉）加兩個條件：PM2 要成立（同 PS4），院內重複出現的變異不給（即使 ClinVar 為 P/LP）。另有「PS4 與 PM6 只計較強者」選項。比較 `validate_engine.py --rule-variants pm6_on,pm6_on_loose,pm6_on_ps4x`。

**v10.138** In-house ACMG 新增「從 ClinVar 評 PM6（推定 de novo）」選項，預設關閉：ClinVar 提交者在樣本來源或文字描述這個變異為 de novo 時，每組（引用相同文獻者合併）0.5 分，0.5／1／2 分對應 Supporting／Moderate／Strong，最高 Strong。需重建 ClinVar 病例表；影響評估 `validate_engine.py --rule-variants pm6_on`。

**v10.135** 每次開啟候選清單都從最上方顯示，包含換個案後開啟。

**v10.134** 儲存 Manual ACMG 後，已開啟的候選清單立即顯示最新分類。SNV/Indel 卡片的 GeneBe 分類縮寫沿用 ACMG 配色。

`scripts/acmg_engine/show_clinvar_record.py VARIATION_ID`：唯讀查某個 ClinVar 紀錄的每筆提交是否被算進 PS4（受影響個案）與原因，以及 PM6 會採用的 de novo 描述。

v10.127：二級 WES FASTQ 搜尋新增 `/datalake_Intermediate/Other/Reanalysis`（Reanalysis 配對）；三級 DRAGEN VCF 搜尋移除 `/datalake_Intermediate/n102968`，只留 NovaSeq；其他根、既有個案與 IGV BAM 讀取不變。更新後重新整理檔案索引（主機環境變數 override 須同步調整）。

v10.98：datalake 預設改用 `/datalake_Intermediate`、`/datalake_Raw/datalake_Raw`（本機沒掛時退回 `/home/datalake_*`；已存紀錄的舊路徑讀取時自動換成本機有掛的那個，`services/host_paths.py`）；三級容器自動 bind 這兩個路徑。

v10.97：平台參考資料庫與工具改放各主機本機 `/home/pipeline/reference/hg38/ngs_ui/`（`NGS_UI_BIOTOOLS_DIR`，`scripts/ngs_ui_reference.py` check／relocate／sync）；UI 新增的 custom panel 改存 `NGS_UI_HOME/custom_panels/`（`scripts/move_user_custom_panels.py` 搬移既有的）；CNV rescue 改用 AnnotSV 容器。

v10.90：個案清單與分類清單改為只 stat 各案登錄檔、有變動才重讀（`tertiary_output/_sample_list.json`），NFS v4.2 下主畫面不再每次開約 4,500 個小檔。
v10.131：規則 `ngsui-acmg-v1.20`，`frequency.fallback_sources` 啟用（gnomAD 2.1.1 外顯子 `*_DBNSFP` 兩欄只在其他大型來源都沒有值時才用），BA1／BS1／PM2／ClinVar override／重複出現一律適用，不設 `fallback_scope`、不分變異類別；`validation.RULE_VARIANTS` 新增 `af_v2_all`（改回全部來源同等計入）。規則檔變更使舊結果過期，部署後 `build_engine_results.py --all --force`。
v10.130：隱性 PM2 驗證結果（`pm2_clinvar_check.py --inheritance recessive`）：門檻 0.02% 維持，Supporting 區間（`pm2_rec_*`）新增部分 ClinVar LR 0.24–1.1，不啟用。`frequency.fallback_scope: "pm2"`（2.1.1 後備只用於 PM2，BA1／BS1 仍看全部來源；結果 `frequency.pm2_max_af`）與 `fallback_sources` 可寫成 `{欄: [取代欄]}`（依族群分開）；變體 `af_v2_fallback_pm2`、`af_v2_by_pop`、`af_v2_by_pop_pm2`，`gene_af.combine()` 多回 `af_v4_pop`。仍未啟用。

v10.129：In-house ACMG 的 BA1／BS1／PM2 理由附上最大 AF 的來源資料庫（`engine.AF_SOURCE_LABEL`、`_frequency()["max_source"]`）。隱性基因 PM2 兩個選項先不開：`frequency.recessive_supporting`（OMIM 只有 AR 的基因，AF 高於 0.02% 但不超過固定上限或該基因第 2 高 P/LP 頻率 × 比例時給 PM2_Supporting）與 `frequency.fallback_sources`（gnomAD 2.1.1 只在 4.1 沒有值時才用）。驗證：`pm2_clinvar_check.py --inheritance recessive`、`validate_engine.py --rule-variants pm2_rec_5e-4,pm2_rec_gene_x1,pm2_rec_gene_x1+5e-4,af_v2_fallback`。

v10.123：二級分析視窗與主畫面上方黑色那條顯示二級進度（上下兩行：二級在上、三級在下，各有進度條、百分比、剩餘時間，點擊開啟對應視窗）。`services/secondary_progress.py` 讀 pipeline 原本就寫的 `{output}/{batch}/pipeline_info/execution_trace_*.txt`，依過去已完成批次學到的每個 process 的 task 數與時間（WES／WGS 分開，`data/jobs/secondary/_timing_profile.json`）估計；新增 `GET /api/secondary/launches/active`。
v10.122：所有分析及表徵頁 modal／drawer 使用共用的 `frontend/modal_backdrop.js` 判斷真正的外圍點擊。從視窗內拖曳選取文字到遮罩不再關閉；按下、放開同一遮罩且非拖曳才關閉，關閉按鈕、Esc 與不可外點關閉的特殊視窗規則不變。

v10.121：Exomiser／LIRICAL 背景完成後只透過 `GET /api/samples/{id}/tool-scores?version=...` 更新卡片分數與工具 Top 20，不重載個案，不關閉候選診斷／基因搜尋 modal，不覆蓋判讀或取消自動儲存；輪詢及 worker 綁定送出的個案與分析版本。不需重跑既有分析。

v10.121：Manual ACMG 視窗在本個案沒有判讀時，Manual 卡改顯示可沿用到本個案的部分（與卡片、報告一致），原個案的完整判讀另列一行；本個案有判讀時顯示本個案的判讀。PM3 改為可沿用到其他個案（`manual_acmg.CASE_SCOPED_CRITERIA`），舊判讀讀取時即依新規則重算。
v10.120：規則 `ngsui-acmg-v1.19`，PS4 也用於 X 性聯隱性（OMIM XL／XLR）基因（`ps4.moi`，原 `dominant_moi`；男性半合子無法用 PM3），`validate_engine.py --rule-variants ps4_xlr_off` 與舊規則比較，部署後 `build_engine_results.py --all --force`。`scripts/omim_db.py rename-symbols [--apply] [--skip …]` 把 OMIM 資料庫的舊基因名稱改為 HGNC 現行名稱（舊名稱留作別名，新名稱已被其他基因使用者不改）；擷取工具與 `/omim/` 的「工作簿」改稱「資料庫」（擴充功能 0.6.9）。
v10.119：平台 OMIM 資料庫用舊基因名稱（例如 TAZ，現為 TAFAZZIN）的基因，以 HGNC 現行名稱也查得到（`omim_store._add_current_symbols()`），In-house 規則的遺傳模式與卡片 OMIM 疾病不再因名稱不同而缺漏（部署後 `build_engine_results.py --all --force`）；採用 OMIM 頁面時基因名稱跟著 OMIM 更新、舊名稱留作別名。新增 `scripts/update_ngs_ui.sh`：在 DGM 一次完成 git pull、DGM 與 DGX 重啟與健康檢查。

v10.118：v10.110 的 Research-only「ClinVar rescue」改名為 flank rescue（救回的是 capture target 旁的點位，ClinVar P/LP 只是挑選位點的條件；也避免與 review TSV 的 ClinVar rescue 同名）：`services/flank_rescue.py`、結果檔 `08/{SID}.flank_rescue.*`、位點清單 `<ref>/ngs_ui/flank_rescue/`、env `NGS_UI_FLANK_RESCUE_*`、三級 Log step `flank-rescue`、卡片 badge「flank rescue」、`scripts/build_flank_rescue_sites.py`、`docs/ops/FLANK_RESCUE.md`。已跑過的個案以部署時的一次性程式改名，平台只讀新名稱。

v10.117：帳號分「管理者」與「使用者」：刪除個案（個案清單、三級分析清單）、清理 Nextflow 暫存、更新 HPO／LitVar2、管理分類、採用 OMIM 擷取、修改主機設定限管理者，使用者看不到這些按鈕；三級／PRS／Somatic 工作只有送出者或管理者可以終止。管理者在右上角「設定 → 帳號管理」修改權限、停用、重設密碼與刪除帳號；第一位管理者為 `cym`（或 `python -m app set-role NAME admin`）。

v10.116：登入視窗新增「註冊」（在「登入」左邊）：帳號、姓名、密碼、確認密碼，送出後立即可用並自動登入；`POST /api/auth/register`，`users.db` 多 `display_name` 欄（舊資料庫第一次連線自動加欄），`/api/auth/me` 回 `name`。

v10.115：In-house ACMG 規則 v1.18——顯性基因最大 AF ≤5e-6 給 PM2_Supporting（原 0）；PS4 的 ClinVar 提交者 1–2 個 Supporting、3–5 個 Moderate、≥6 個 Strong（原最多 Supporting）；印記基因加倍維持關閉。更新後需 `build_engine_results.py --all --force`。

v10.114：Research-only 個案的 SpliceAI 補值結果存在 `{LIS_ID}.snv_acmg_engine.sqlite`（`spliceai_fill` 表，SpliceAI 檔案大小／時間不變即沿用），`build_engine_results.py` 重算不再重查；新增 `scripts/acmg_engine/pm2_clinvar_check.py`，以顯性基因的全部 ClinVar P/LP 與 B/LB 檢查 PM2 上限（核心 `acmg_engine/pm2_clinvar.py`）。
v10.113：ACMG 規則引擎新增三項預設關閉的選項，供驗證後再開啟：顯性基因 PM2 上限（`frequency.pm2_ad_like_max` 可設小的非零值）、印記基因 PM2 上限（`frequency.imprinted`，顯性上限 × `pm2_factor` 或 `pm2_max`）、PS4 ClinVar 依提交者數分級（`ps4.clinvar_strength_by_count`）；`validate_engine.py --rule-variants` 新增 `pm2_ad*`、`*+imprinted`、`imprinted_1e-05`、`ps4_cv_*`，院內個案影響也列 PS4 強度改變。
v10.112：「是否正在分析」的檢查（`dragen_jobs.active_sample_ids()`，以及 Somatic／PRS／PGx 的 `active_ids()`）改用 `services/finished_jobs.scan()`：已結束且狀態檔 10 分鐘未變動的工作在本程序內記住、不再重讀，這段檢查只讀不寫；「載入新個案」選取個案與列清單在 NFS 上約省 2 秒（227 筆三級工作）。服務記錄 `pending-index detail`／`response` 多列各段耗時。

v10.111：SNV 卡片預設轉錄本優先選有基因名稱者（`snv_tsv._transcript_option_sort_key`），沒有基因的 lncRNA 列不再成為預設；VEP 沒有 HGVSc 的 ClinVar 點位，以 ClinVar 的 c.-N／c.*N 名稱顯示，ClinVar 只有 g. 名稱時依 MANE 轉錄本結構計算（`services/clinvar_names.py`，`clinvar_names.sqlite` 含名稱與 MANE `mane_tx` 表，由每週 ClinVar 更新或 `scripts/build_clinvar_names.py` 建立）。

v10.110：Research-only 的 in-house WES 會重新呼叫 capture BED 外 100 bp 內的 ClinVar P/LP 位點（flank rescue，v10.118 前名為 ClinVar rescue，以下為改名後名稱）（二級只在 target 內呼叫，例如 TH c.-70G>A）：三級讀二級 BAM（只讀）以 GATK HaplotypeCaller＋DeepVariant 1.6.1 在這些位置呼叫、照二級規則合併，另跑一次只含 SNV 的三級註解，結果存 `08/{SID}.flank_rescue.{acmg.tsv,annotated.tsv,json}` 並併入 review TSV（`services/flank_rescue.py`）；卡片標「flank rescue」。部署見 `docs/ops/FLANK_RESCUE.md`。

v10.109：二級分析網頁啟動的批次失敗時可按「Resume (重跑)」：`secondary_analysis.resume_launch()`（只限上次 FAILED／未啟動的批次；先 `close_launch()` 關掉 tmux，再以 launch.json 的 seq_type 呼叫 `launch(..., resume_of=)`，runner 本來就用同一批的 launch／work 目錄與 `-resume`），`POST /api/secondary/launches/{batch}/resume`；launch.json 多 `attempt`、`resumed`、`previous_launched_at`。DGM 也能關閉 DGX 本機啟動的批次的 tmux（經 SSH）。按「完成 (結束 tmux)」後黑底執行畫面隨之收起，表示目前沒有二級在跑。

v10.108：候選清單排除 VAF < 0.2 的非 Somatic 點（也不當隱性配對；`prioritization.LOW_VAF`，清單「顯示低 VAF」可列入）；院內常見第一級與隱藏門檻改為 WES 病人 ≥2%、本院 AF ≥0.02（`inhouse_common.py`）。
v10.96：SpliceAI 改為直接查預先計算檔（`services/spliceai_lookup.py`），修正 VEP 插件因基因改名漏給分數；Research-only 個案的 In-house 引擎缺 SpliceAI 時自行補查（`runner.fill_spliceai`）。

v10.95：In-house ACMG 規則 v1.17 開啟依基因頻率門檻（`frequency.gene_threshold`：by_class "3"、classes lof／coding、PM2 × 0.2），需 `gene_af.sqlite` 並 `build_engine_results.py --all --force`。

v10.107：同一個案在兩台（或兩個瀏覽器）同時編輯時不再互相覆蓋：儲存帶上版本（`report_revision`），被別人先存時伺服器回 409，網頁自動合併不同的修改，兩邊改了同一項才跳出對話框讓你選保留哪一邊。

v10.106：DGM 網頁的「二級分析」可按「在 DGX 啟動」，經 SSH 在 DGX 的 tmux 執行同一套 runner 與一次一批鎖（`NGS_UI_SECONDARY_SSH`、`NGS_UI_SECONDARY_SSH_KEY`；只從 DGX 的 `hosts/dgx.env` 帶 PATH／LANG／JAVA_BIN），狀態畫面從 DGX 寫的 `screen.txt` 顯示。批次直接輸出到 tmux pane（不經 tee，保留顏色），tmux.log 於結束後寫入 pane 歷史；批次結束後可按「完成 (結束 tmux)」（`POST /api/secondary/launches/{batch}/close`）關閉 tmux。網頁靜態檔改為每次確認是否更新（`Cache-Control: no-cache`），更新後不再沿用瀏覽器裡的舊 app.js；同名批次重新啟動時不會把上一次的結束訊息當成這次已結束。tmux 視窗為 130 欄，執行畫面（10.5px）放得進 920px 的二級視窗，不必左右捲。

v10.105：DGX 網頁的「二級分析」建立 sample sheet 後可按「在這台啟動」，直接在 DGX 開 tmux 執行（與複製指令貼上相同的 runner 與一次一批鎖），網頁顯示執行狀態與輸出（`data/jobs/secondary/{批次}/tmux.log`）；DGM 網頁維持複製指令。見 `docs/ops/DGM_DGX_DUAL_HOST_PLAN.md` G-6；執行狀態顯示 tmux 畫面（含顏色，`screen.txt`）。

v10.104：DGM 新排程 `ngs-ui-reference-sync` 每天 05:30 把本機 reference 同步到 datalake 母本（`ngs_ui_reference.py sync --push --apply --if-idle`），DGX 有工作在跑時跳過隔天再試；DGX 直接讀母本，所以每週 ClinVar、每月 LitVar2、GeneBe 快取等更新最多晚一天到 DGX。安裝見 `docs/ops/DGM_DGX_DUAL_HOST_PLAN.md` G-5。

v10.103：Exomiser 以 `-Dexomiser.data-directory` 指定這台主機的資料目錄（`config.EXOMISER_DATA_DIR`＝`EXOMISER_HOME/data`，env `EXOMISER_DATA_DIR`），覆寫共用 `application.properties` 寫死的 DGM 舊路徑；修正 DGX 上 Exomiser 啟動失敗。

v10.102：DGM 與 DGX 可同時提供服務（各自網址，讀寫同一份資料）；在哪台網頁送出三級就在那台跑。每台各自的 Nextflow 快取鎖、PRS／PGx／Somatic 名額與進度預估；另一台按「終止」以取消檔通知執行的主機；右上角「設定」顯示兩台的服務狀態與程式版本（版本不同時警告）；`NGS_UI_OFFLINE=1` 的主機不做需要網路的更新；NGS-UI 產生的二級啟動指令一次只跑一批。`NGS_UI_ACTIVE_HOST_MODE=exclusive` 可恢復一次一台。步驟見 `docs/ops/DGM_DGX_DUAL_HOST_PLAN.md` 第 0.6.7 節。

v10.101：DGX 可當備援啟動。同一時間只有一台主機服務（`data/active_host.json` 心跳；另一台啟動時回 503「暫停服務」，`scripts/active_host.py` 查看）；工作記錄執行主機，另一台不會把它判為失敗或終止它；三級的 Nextflow 程式、profile、環境腳本可依主機設定（`NGS_UI_TERTIARY_CODE_DIR`、`NGS_UI_TERTIARY_PROFILE`、`NGS_UI_TERTIARY_ENV_SCRIPT`）。步驟見 `docs/ops/DGM_DGX_DUAL_HOST_PLAN.md` 第 0.6.6 節。

v10.100：PRS 風險計算不再擋「評估日期晚於今天」（瀏覽器本機日期與伺服器 UTC 日期在台灣 0–8 點會差一天）；只要臨床資訊填好就能計算。

v10.99：右上角新增「設定」，指定每台主機的平台 reference 與 Nextflow 工作目錄（存在 `data/host_settings.json`，儲存後立即生效、不需重啟）。PRS 資源與 NGS-UI 用的容器改放平台 reference（`scripts/ngs_ui_reference.py import-prs`、`import-containers`），PRS model lock 改依內容檢查，不再限定原本的帳號與路徑。步驟見 `docs/ops/DGM_DGX_DUAL_HOST_PLAN.md` 第 0.6.5 節。

v10.94：基因頻率門檻新增 `classes`（只套用的類別，`["lof","coding"]` 讓非編碼／同義維持原門檻）與 `exclude_genes`（CYP21A2），評估規則 `gene_af_class3_coding_pm2x0.2`、`gene_af_class3_coding_excl_pm2x0.2`。

v10.93：基因頻率門檻 `by_class: "3"`（功能喪失型／改變蛋白質／非編碼三類分開），評估規則 `gene_af_class3_pm2x0.2`。

v10.92：In-house ACMG 規則 v1.16：聽損專家小組規格的顯性／隱性門檻，混合或未知遺傳模式改用隱性門檻（GJB2 等）；基因頻率門檻新增 `by_class`（功能喪失型與其他變異分開比較），評估規則 `gene_af_class*`。需 `build_engine_results.py --all --force`。

v10.91：In-house ACMG 依基因調整 BS1／PM2 頻率門檻（規則檔 `frequency.gene_threshold`，目前關閉）：`scripts/acmg_engine/build_gene_af.py` 從 ClinVar P/LP 與 gnomAD genome VCF／dbNSFP 建 `gene_af.sqlite`，`show_gene_af.py GENE` 查單一基因，`validate_engine.py --rule-variants all` 比較各參數（ClinVar 標籤與院內個案影響）。

v10.89：準備把平台搬到 datalake：排程改用主機設定範本（`scripts/install_ngs_ui_service.py --timers`），新增 `scripts/migrate_ngs_ui_home.py`（唯讀檢查 → `--copy` → 停機 `--final`），搬家後個案不因路徑改變而重建。步驟見 `docs/ops/DGM_DGX_DUAL_HOST_PLAN.md` 階段 1。

v10.86：候選診斷清單的顯性列，若同基因也有隱性疾病，同基因其他異合子變異也列在下方（例：CAPN3）；「同基因另一個變異」只列 VUS 以上，B／LB 不列。

v10.85：In-house ACMG 規則 v1.15，PS4 的 ClinVar 來源也採計未註明是否有症狀或引用文獻（排除通用文獻）的 P/LP 提交，最多 Supporting；需重建 ClinVar 病例表（`build_clinvar_cases.py`）再 `build_engine_results.py --all --force`。

v10.84：隱性兩個變異的排序分數改為「較弱者致病（兩個都找到）或良性（等於只找到一個）」依機率合併，多一個 VUS 不再讓分數變低。

v10.83：候選診斷清單的隱性基因列，同基因其他異合子變異也以卡片列出（標「同基因另一個變異」），分數與排名不變。

v10.82：修正載入新個案變慢（院內常見的 WES 帶有人數查詢改查預先算好的每個變異病人數表）；部署後執行一次 `update_wes_recurrence.py --rebuild-counts`。

v10.81：Documents 已儲存的 TXT 新增「修改」，會把內容與檔名帶回上方文字欄位；按「儲存修改」更新原文件，或按「取消修改」回到新增模式。修改失敗保留輸入，同時編輯衝突會提示重新載入；舊內容保留供稽核。PDF 新增視窗內預覽，可使用瀏覽器 PDF 檢視器的分頁與縮放，也能切換其他文件。主畫面與 phenotype 分頁共用，更新服務並重新載入即可，不需重跑分析。

v10.80：In-house ACMG 規則 v1.14：PM3 改用 ClinGen 計分——ClinVar 提交者明確寫與致病／疑似致病變異 in trans 每組 1 分、其他描述同型合子或複合異型合子每組 0.5 分（引用相同 PMID 的提交者合併為一組），0.5 分 Supporting、1 分 Moderate、2 分以上 Strong（最高 Strong）。需重建 ClinVar 病例表並重算 In-house 結果。

v10.79：In-house ACMG 規則 v1.13：排序只用規則自算，ClinVar ≥2★ 不再改變排序（ClinGen 專家小組分類照舊採用；ClinVar 單向下限與舊做法列入之後的院內驗證）；PM3 在 ClinVar 提交者明確寫與致病變異 in trans 時給 Strong；PS3 從 ClinVar 提交者描述的異常功能研究給 Supporting（BS3 不做）。需重建 ClinVar 病例表並重算 In-house 結果。

v10.78：In-house ACMG 規則 v1.12：PVS1 的 NMD 改依 MANE exon 結構自行判斷（只有最後一個 exon 或倒數第二個 exon 最後 50 nt 才逃過，不再沿用 VEP NMD plugin）；遺傳模式加讀 OMIM 每個疾病行末的遺傳模式；ClinVar ≥2★ 致病在族群 AF >5% 時不再豁免 BA1（ClinGen BA1 例外清單除外），院內常見扣分同。需重算 In-house 結果。

v10.77：表型名次點數由 7 段區間改為平滑曲線（基因與疾病點數都改；第 1 名仍 +10.2，例如第 2 名 +8.2、第 10 名 +5.8、第 50 名 +3.0，最低基因 −6.1、疾病 −4.8）；原區間與 11 段區間列入院內再測。

v10.76：變異類型先驗把 5′UTR、3′UTR 與深層內含子合併為「非編碼區」−3.3（同義 −5.1、近剪接位內含子 −1.6 不變）；表型知識庫對 Orphanet product6 尚未收錄的新 ORPHA 疾病（例如 PCDH19 clustering epilepsy）改用 HPO genes_to_disease 的基因，需重建知識庫。

v10.75：In-house prioritization 加入變異類型先驗：同義、UTR、內含子變異在剪接預測陰性時，排序點數依 ClinVar 估計扣分（同義 −5.1、5′UTR −1.7、3′UTR −4.9、近剪接位內含子 −1.6、深層內含子 −3.3），ACMG 分類不變。

v10.74：ACMG 規則 v1.11：OMIM 只列 X 性聯隱性的基因，最大 AF ≤0.01% 也比照隱性給 PM2_Moderate（與 PVS1 同時成立仍以 Supporting 計）。部署後需 `build_engine_results.py --all` 重算。

v10.73：ACMG 規則 v1.10：PM2 照 ACMG 2015 原文，族群資料庫完全沒出現給 Moderate、只有隱性遺傳的基因 ≤0.02% 也給 Moderate，與 PVS1 同時成立時以 Supporting 計；Manual ACMG 視窗拿掉 In-house 說明句、灰色小字自動換行。部署後需 `build_engine_results.py --all` 重算。

v10.72：診斷 Word 報告「三、檢測結果」各列靠左，僅「檢體類別：血液」保留兩格縮排；綜合說明前空一行，檢體說明、綜合說明與參考資料標籤改為粗體。變異表格保留欄位對齊，健檢報告與其他章節沿用原格式。更新服務後重新匯出即可，不需重跑分析。

v10.71：候選診斷樹狀圖：器官系統只顯示器官名、標籤最多兩行不再截斷關鍵字；★ 只標在旁系配對的交會處。

v10.70：ACMG 規則 v1.9：修正 CSpec PM1 解析（Cys 編號、雙硫鍵配對、基因體座標）並以 `cspec.PM1_OVERRIDES` 人工修正 FBN1（失去／產生 Cys）、PAH、HNF4A、TNNT2、GP1BA、GP1BB、PAX6、MYO15A、OTOF；Manual ACMG modal 每個 criterion 下顯示 In-house 規則的判斷與理由（`/variants/{vid}/acmg` 的 `inhouse_evidence`）。部署後需 `build_engine_results.py --all` 重算。

v10.69：候選診斷 HPO 關係符號（＝、↑n、↓n、⋀a+b、✕）與樹狀圖：`pheno_engine/lineage.py`（直接上層、層數、疾病圖）、`GET /api/samples/{id}/prioritization/graph?disease=…&all=`、前端 `frontend/hpo_graph.{js,css}`（分層 SVG、連續節點收合、滑鼠移入只亮該組路徑、可顯示疾病其他註記）。

v10.68：候選診斷清單逐項 HPO 配對：`GET /api/samples/{id}/prioritization/explain?disease=…`（`sample_loader.explain_candidates` → `prioritization.explain_diseases`，用個案已儲存的 HPO 與排序同一個快取結果，`match_class`：same／patient_specific／patient_broader＝符合、旁系且淨貢獻 >0＝部分、其餘＝不符合）；前端 `_prioLoadExplain`／`_prioHpoChips` 依顯示中的列批次取資料；Patient phenotype 標題新增 `#phenotype-candidates`（`.btn-pheno-candidates`），由 `updatePrioCandidatesButton()` 同步啟用狀態。

v10.67：階段 6 文獻驗證：`backend/app/services/pheno_engine/benchmark.py`（病例讀取、time-split 合格判斷、鎖定抽樣、LOPO 單次掃描重算基準分、Resnik／不校正／平台舊查表對照、外部工具結果讀入、McNemar、基因群組 bootstrap、名次點數校準、報告）＋`scripts/benchmark_pheno.py run|select-test`（舊的單快照模式保留）；鎖定清單與第一次報告在 `research/pheno_benchmark/`；`GENE_POINTS`／`DISEASE_POINTS` 改用 881 例合併重算；修正 `Engine._set_links` 對重複疾病–基因列的錯誤。

v10.66：表型基因名次點數改用 396＋481 例合併估計（`GENE_POINTS` +10.2／7.5／6.0／4.3／1.6／−1.3／−6.1，`P_MIN`＝`P_FLOOR`＝−6.1）；隱性兩個變異 `PAIR_PHASE_UNKNOWN`＝0；CNV／SV（`prioritization.annotate_events`：`annotsv_points` 分段換算、`_prio_genes` 受影響基因各算 P＋C 取最高、`event_zygosity`）與粒線體（`annotate_mito`、`mito_points`）In-house prioritization，staged `/cnv`、`/sv`、`/mito` 回 `{cnv,sv,mito}_prioritization` 並重排 tier；前端卡片分數列 `.cnv-sv-prio`、CNV 合併後事件名次 `_cnvSvPrioRank`、`_cnvSvCompareImpact` 在 prio 模式改用總分；候選清單 `_prioCandidateList()` 併入 CNV 缺失＋SNV 隱性配對（`ar_genes`、`_prioCnvPairs`）。

v10.65：ACMG 規則 v1.8（`pm1_clinvar.min_stars=1`、`pp2.max_benign_fraction=0.2`，依 ClinVar 標籤驗證：PM1 LR+ 102→137、PP2 LR+ 25→16）；表型引擎 `P_MIN` 由 −3.1 改 −5.4（>1000 名區間的估計值，不再截到 −3.1；`prioritization.P_FLOOR` 同步）；候選診斷視窗 `.prio-wide`（最寬 1560px）、遺傳模式短標籤 `PRIO_MODE_SHORT`。

v10.64：候選診斷清單（計畫階段 5a，SNV/Indel）：`prioritization.gene_candidates()` 列出每個基因所有疾病×遺傳模式×基因型組合（隱性配對只算一次、ref 不成候選），取最高者並保留前 5 個其他組合；`annotate()` 在有 HPO 時把每基因一列、競賽名次排序的前 200 列放進 payload `prioritization.candidates`（`candidate_count` 為總數）。SNV/Indel 標題列「候選診斷」按鈕（無 HPO 停用）開啟沿用搜尋視窗的清單，預設 20 列、「顯示更多」每次 20 列。

v10.63：In-house prioritization（計畫階段 3–4）：`services/prioritization.py` 對每個 SNV/Indel 算 V′（`prio_v_points`＝排序點數含院內常見扣分；無則 0）＋P(g,d)（表型引擎，基因無疾病 −3.1）＋C（OMIM 每個疾病的遺傳模式：AD／XLD／未知 0、AR 同型合子 0、成對 V′_pair −1、單一異合子 WES −3／WGS −4、XLR 男性 0／女性異合子 −3），每個變異取最佳候選；載入時附 `prio`、`prio_total`、`old_rank`，payload `prioritization.mode`＝prio 才依新分數排 tier，沒有 HPO（只有 panel）退回 Score (old)。卡片第一欄「In-house prioritization」＋「Score (old)（rank）」。`validate_engine.py --rule-variants` 以 ClinVar 標籤比較 PM1／PP2 規則調整。

v10.62：ACMG 規則 v1.7：PM3 依 ClinVar 提交描述的同型合子／複合異型合子病人（結構化計數或文字逐句比對，附原文片段；AR 基因、1 個提交者 Supporting、≥2 Moderate；與 PS4 只計較強者），由 `build_clinvar_cases.py` 同一次建置寫入；排序點數 `rank_points` 以 P-KNN LLR 實際值取代 PP3／BP4 點數（分類不變）。計畫第 15 章改為先上線 In-house prioritization（V′＋P＋C，卡片第一欄、直接用於 tier 內排序，原分數改名 Score (old)），院內驗證移到上線後。

v10.61：「預測基因／疾病」按鈕（主畫面 Patient phenotype 複製鍵右邊、`/phenotype/` HPO Terms 標題右側）呼叫 `POST /api/pheno-engine/predict`（免登入、不存資料），以表型引擎列出前 10 名基因與疾病及逐項配對；共用 `frontend/pheno_predict.{js,css}`。ACMG 規則 v1.6 新增 PS4（數病人，取代 PP5）：顯性基因且 PM2 成立時，A＝本平台其他無親緣病人判為致病（1／2–3／≥4 位 → Supporting／Moderate／Strong），B＝ClinVar 受影響個案的提交者（最多 Supporting），取較強者；ClinVar 病例表由 `scripts/acmg_engine/build_clinvar_cases.py` 下載 VCV XML 建置。部署後需 `build_engine_results.py --all --force` 重算。

v10.60：新增表型引擎（候選診斷排序計畫階段 2，`backend/app/services/pheno_engine/engine.py`）：病人 HPO 前處理（alt_id／obsolete 換算、只留表型 term、去除冗餘上層並保留較大權重）、逐項配對、基準分校正的疾病排名、基因排名、表型點數 P（暫定校準）與逐項解釋。`scripts/pheno_engine.py --sample 檢體編號` 在分析版本資料夾寫出 `pheno_engine_{diseases,genes,explain}.tsv` 與 `pheno_engine_run.json` 並印出摘要；`scripts/benchmark_pheno.py` 以 phenopacket 病例評估。2023 版知識庫重現計畫第 12.1 節的開發資料結果（疾病 MRR 0.382、基因 0.486，計畫 0.377／0.481）。不改變現行表型分數與排序。

v10.59：首頁「資料庫版本」改為左右兩欄，減少佔用的高度。

v10.58：首頁「資料庫版本」改為單一表格（資料庫／版本／更新方式），「更新 HPO」按鈕放在 HPO 那一列；Orphanet 疾病–基因資料在連不到官網時改從 Orphanet 官方 GitHub 下載。

v10.57：首頁在「NGS 分析流程」與「版本紀錄」之間新增「資料庫版本」，列出平台使用的各資料庫版本（從伺服器上實際安裝的檔案讀取）；旁邊的「更新 HPO」按鈕會自動下載最新版 HPO、重建表型查表與知識庫並啟用，服務不需重新啟動。In-house ACMG 規則 v1.5：X 性聯隱性基因的 PM2 放寬為整體 AF ≤ 0.01%（女性可能帶因）。

v10.56：新增表型知識庫建置工具 `scripts/build_hpo_kb.py`（候選診斷排序計畫階段 1）：在清理後的 HPO 註記上計算每個 term 的資訊量、疾病基準分，整理平台 OMIM 與 Orphanet 的疾病–基因對應及 MONDO 疾病分組，連同 QC 報告寫成版本化快照；同版本重建結果完全相同。只建資料，不改變現行排序；需安裝 numpy。

v10.55：變異排序改為固定（In-house，含 ClinVar ≥2★ 分級 → GeneBe），判讀者手動判讀 ACMG 只改變畫面與報告的分類，不再改變排序；ClinGen 專家小組（VCEP）的分級直接顯示為 In-house 分類並標明來源。新增 `scripts/acmg_engine/show_variant.py`，可查單一變異每條 ACMG 條目為何符合或不符合。HPO 版本更新改用 `scripts/hpo/build_hpo_gene_table.py --release latest --activate`，一次下載、建表、啟用並更新 hp.obo。

v10.54：ACMG「In-house」改為一律顯示平台規則自行算出的分類與點數；ClinVar ≥2★（或 ClinGen 專家小組）的分級只用在排序的變異分數，不再取代畫面上的 In-house 分類。ClinVar 分級仍在卡片的 ClinVar 欄顯示；兩者不同時，Score 的 ⓘ 會說明排序用了 ClinVar。未手動判讀的變異，畫面與報告上的分類可能因此改變；更新服務並重新載入即可，不需重算。

v10.53：既有已登錄個案會依病歷號與已保存的 default 分析 HPO／panel，自動補建缺少的病人 phenotype 清單。在「輸入臨床表徵」頁只填病歷號、按「載入既有資料」即可顯示；服務啟動時會背景補建，較早查詢也會即時補上。既有人工保存的清單（包含刻意清空）保留，同病歷號多檢體採最近保存的 default，不混合其他分析版本。不需重跑分析，更新並重啟服務即可。

v10.52：主畫面 Patient phenotype 標題旁新增與基本資料相同的複製圖示，一次複製目前選取的 HPO 與 panel（含尚未開始分析的增刪）。格式與「輸入臨床表徵」頁的預覽相同：每行一筆 HPO 名稱＋HP:ID 或 panel 顯示名稱，不含權重。重新載入頁面即可使用。

v10.51：表型分數查表修正（階段 0）。新增 `scripts/hpo/build_hpo_gene_table.py`，從 HPO 原始註記重建 HPO → 基因查表：排除遺傳方式、發病年齡等非表型 term、明確排除（NOT）的註記，以及文獻報告「0 位病人有此表現」的註記，並把舊版 ID 換成現行 ID。建好後不會自動生效；先用 `scripts/hpo/compare_pheno_tables.py` 在既有個案上比較修正前後的表型相關基因與標記變異名次，確認合理後加 `--activate` 並重新啟動服務才改用新表，可隨時 `--deactivate` 改回。啟用後，選了遺傳方式等 term 不再替大量基因加分，也不再稀釋其他 term 的比例，HPO 搜尋會標示「不參與表型排序」；舊個案在下次開啟時自動以新表重算表型分數。

v10.50：Documents 已儲存的 TXT 新增「預覽」，可直接讀取、選取複製文字並切換上一個／下一個文件。視窗加寬，上方「新增文件」與「貼上文字，儲存為 TXT」改為左右排列，減少查看已儲存文件前的捲動；窄螢幕自動上下排列。主畫面與輸入臨床表徵頁同步，更新服務並重新載入即可。

v10.49：Clinical presentation 旁的 Documents 視窗新增「貼上文字，儲存為 TXT」，可輸入檔名與文字，按「儲存 TXT」加入該病人的文件清單，之後可用「修改檔名」更名。自動補 `.txt`，保留中文與換行；儲存失敗會保留輸入。也支援選擇／拖入 UTF-8 TXT，沿用下載、全部 ZIP 與刪除功能。主畫面與輸入臨床表徵頁共用，登入後使用；更新服務並重新載入即可，不需重跑分析。

v10.48 補記：ACMG 規則 v1.4（`ngsui-acmg-v1.4`）—— PM5 參考變異放寬為 ClinVar ≥1★、只有隱性遺傳的基因 PM2 門檻改為 0.07%、膠原蛋白三股螺旋 Gly-X-Y 甘胺酸給 PM1_Moderate，並載入 ClinGen CSpec 的 VCEP 規格（133 個基因：條目適用性與強度上限、BA1／BS1／PM2 門檻、PM1 熱點）。表格由 `scripts/acmg_engine/update_vcep_specs.py` 產生，人工核對表在 `docs/research/acmg_vcep_specs_review.tsv`；部署後需 `build_engine_results.py --all --force` 重算。

v10.47 補記：主畫面「院內常見」勾選合併本院 WGS AF ≥ 0.05＆AC ≥ 50 與（WES 個案）≥ 5% 院內 WES 病人帶有（`services/inhouse_common.py`，WES 出現次數表滿 100 位病人才用，排除本個案病人）；卡片 AF 欄加 `WES_nckuh`、灰色「院內常見」標籤。排序點數扣分（分類與 tier 不變）：WES ≥ 5%／WGS AF ≥ 2.5% 扣 4 點、≥ 10%／AF ≥ 5% 扣 8 點，已有 BS1／BA1 點數抵扣，手動判讀與 ClinVar ≥2★ P/LP 不扣。`diff_replacement.py` 報告新增第一類（Causative）段落。

v10.46 補記：ACMG 規則引擎（`08_postprocessing/{LIS_ID}.snv_acmg_engine.sqlite`）正式取代 pipeline `ACMG_*` 成為「In-house」，有效分類順序改為判讀者 → In-house → GeneBe，tier 1C、排序分數（V）、DOCX 與個案清單都跟著改；pipeline 值保留為 `pipeline_acmg_*` 只供離線比較。沒有規則引擎結果的變異（Somatic、GBA1／specialized、尚未重算的個案）沿用原值。取代前可用 `scripts/acmg_engine/diff_replacement.py` 檢查分類與排序改變（`marked_variants.tsv` 含檢體編號，只在伺服器上核對）。

v10.45 補記：三級後處理新增 ACMG 規則引擎計算，結果存於 `08_postprocessing/{LIS_ID}.snv_acmg_engine.sqlite`，目前只供驗證、不顯示也不改變報告；既有個案以 `scripts/acmg_engine/build_engine_results.py --all` 補算（見計畫書 §5.2.11）；補算不需 fastapi，但讀不到 OMIM 遺傳模式時會拒絕執行（`--allow-no-omim` 可強制），請用 ngs-ui 服務的 Python 執行。離線驗證以 `scripts/acmg_engine/validate_engine.py` 產生彙總報告（不含檢體編號、病人或判讀者名稱；見計畫書 §5.2.10）。依第一次院內驗證改為規則 v1.1（ClinVar ≥2★ 採用、PM5 分強度、ClinVar 推算 PM1／PP2、BP7 缺 phyloP 只看剪接預測），參考表 schema 2，需重建參考表並 `build_engine_results.py --all` 重算。第二次驗證後曾收緊為規則 v1.2，致病變異名次略降，規則 v1.3 將 PM1／PP2 門檻改回 v1.1（VCEP 基因留待載入 CSpec 規格）；參考表不變，只需 `build_engine_results.py --all` 重算。取代 pipeline ACMG 前，以 `scripts/acmg_engine/diff_replacement.py` 產生前後差異報告（分類、tier、排序；`marked_variants.tsv` 含檢體編號，只在伺服器上核對）。

v10.45 補記：檢體編號「年份＋G＋數字」（如 25G00002）一律視為 WGS，個案清單檢驗名稱未寫 WGS 時不再預設成 WES；已登錄成 WES 的這類個案重新載入即改用 WGS 規則。

v10.43：新增[PRS研究工作區搬HDD](docs/ops/PRS_STUDY_STORAGE.md)工具，完整複製與核對既有study後掛回原路徑，保留已完成計分進度；另以專用指令核對並釋放SSD副本。只取獨立工具即可操作，不必更新或重啟正在跑三級的服務；其他三級工作區及原始gVCF不搬移。院內初次檢查遇`/proc/2/environ`的ESRCH而停，尚未搬檔；已修正程序退出／核心執行緒讀取，仍保留權限與活躍工作檢查，需重新取新版工具。這次不更動計分／模型；長期封存與大型暫存清理另行設計。

v10.42：在「載入新個案」與基本資料的 Category／分類的灰色標籤文字旁按小齒輪，即可新增、改名或移除分類。按儲存後，改名套用所有既有個案，移除則將原使用個案改為未分類；兩處選單同步更新，依使用個案數由多到少排序。一般分析執行中也可改分類，僅在實際寫入或搬動個案資料時短暫協調。設定保存在伺服器，之後不需重啟服務即可編輯；本次更新仍需先更新並重啟服務、重新載入頁面。

v10.41：WES 診斷報告「本次檢測基因包括」排除 mtDNA 基因及 SMN1／SMN2、STRC、CYP21A2、NCF1、IKBKG、OPN1LW／OPN1MW、MUC1，Word 與 PDF 的分組／合併清單一致；匯出選擇視窗維持原本寬度，在按鈕上方列出可自然換行的灰色排除提示。其他報告文字、變異結果及原始 panel／HPO 不變，WGS／TITAN-WGS 不套用；重新載入並匯出即可。

2026-11-17補記：[祖源試跑](docs/research/prs/PRS_ANCESTRY_PILOT_2026-11-17.md)六病各有同23份可納入EAS＋觀測門檻比較，4份仍未納入。下一步擴至1,516個候選ID的研究計分，既有結果接續、全量祖源另分批；不更換常模或宣稱臨床確效。

2026-11-16已知子集補記：一名參考者答案覆蓋99.9156%～99.9254%，未知452～785位點；EAS平均絕對誤差5病較小、全部癌症較大，仍不足以更換補值。保留現行方法，下一步先補27份祖源，完整補值／GIAB確效另列待辦。

2026-11-16參考試跑補記：1名參考者×37份缺失清單均產生比較檔，但六病全為部分真值，尚無完整分數／排名誤差；先查既有詳細檔的真值覆蓋與已知子集，不將空指標或零數值失敗當成通過。模型及程式不變。

2026-11-16逐筆補記：222列補值比較已核對，全部癌症／乳癌跨組來自同一份觀測門檻未達者；23份達門檻者六病未跨組，乳癌仍有最大2.041百分點位移。先保持補值及門檻，接有限參考者真值遮罩；不當成準確性驗證。

2026-11-16再補記：[兩種補值頻率與缺失原因](docs/research/prs/PRS_FREQUENCY_REVIEW_2026-11-16.md)已回傳，37份中全部癌症／乳癌各1筆跨組，尚需逐筆品質分層；4份缺失以深度／GQ／FILTER篩選為主，仍須原始QC核對。不改門檻或補值，暫緩全量。

2026-11-16補記：[27份健康人候選試跑](docs/research/prs/PRS_HEALTH_PILOT_2026-11-16.md)已完成，六病皆23/27達觀測位點門檻，同4份缺失較高；先暫緩全量，查缺失與補值敏感度，祖源仍待補。原始每run分數不放Git，程式／模型不變。

2026-11-15補記：[10份標準品同run重複性](docs/research/prs/PRS_STANDARD_REPEATABILITY_2026-11-15.md)已回傳，六病皆達現行觀測比例門檻、各個體五次檢測皆未跨組；最大排名範圍2.041個百分點保留追查。健康人試跑、補值與GIAB外部準確性仍待完成，模型及程式不變。

v10.37：新增[PRS院內批次驗證](docs/ops/PRS_COHORT_VALIDATION.md)，接續已盤點的1,516個健康人候選ID、27個run及10份標準品；提供固定輸入檢查、標準品重複性、每run試跑、六病分布／缺失比較、兩種補值頻率敏感度與有限參考者遮罩試驗。沿用現行計分、執行名額及PRS work／容器暫存，不發布或覆寫UI結果。院內前置摘要已回傳：來源模型核對PASS、1,526份HEADER_PASS；實際計分／補值比較、GIAB外部真值與臨床驗證另待完成，癌症病例對照仍暫緩。

v10.36：新增[PRS健康人與標準品gVCF唯讀盤點](docs/ops/PRS_COHORT_INVENTORY.md)，搜尋Novaseq下26T0候選與HG001／HG002，分開計算檢體ID、檔案及重複來源，不自動選檔或跑分析。PRS workflow已納入六病來源零回文、癌症818,872列權重對照等已完成查核，以及健康人與EAS分布比較的解讀；院內實際人數、補值與分布結果仍待執行。癌症病例對照因臨床資料不足暫緩，計分與風險算法不變。

v10.35：PRS 加入分組邊界／非單調提醒、全部癌症方向待確認及 AF 年輕區間的來源零值說明，UI 與健檢報告使用相同呈現規則。新增六病離線驗證工具與新分析的工具追溯；六個來源檔已核對零回文，真實基因型／補值驗證仍需院內資料。[執行結果](docs/research/prs/PRS_VALIDATION_2026-11-14.md)／[工具操作](docs/ops/PRS_VALIDATION.md)。既有評估重新載入／匯出即可使用新文案，模型及風險數值不變。

v10.34：新增[可整段貼到DGM的二級重複資料盤點程式](scripts/paste_cleanup_secondary_duplicates_dgm.sh)，搜尋`/home/datalake_Intermediate/pipeline/nextflow_output`，三級相依根也加`/home/`。這份入口只產生報告，保留原修改日期規則；同步修正DGM／DGX引用路徑對應。權限不足仍保留候選，實際可讀性由DGM帳號決定。[操作方式](docs/ops/SECONDARY_DUPLICATE_CLEANUP.md)。

v10.33：依使用者確認，DGX二級重複清理改用**sample資料夾修改日期**判斷最新版本及11/5保護界線，不再因建立時間讀不到而整組保留。仍先盤點、要求當次確認碼才刪；引用、WES/WGS及執行中工作的保護保留。請重新複製[新版完整可貼程式](scripts/paste_cleanup_secondary_duplicates.sh)，舊`/tmp`程式不會自動更新。[操作規則](docs/ops/SECONDARY_DUPLICATE_CLEANUP.md)。

v10.32：[PRS流程說明](docs/research/prs/PRS_WORKFLOW.md)在原概念主線下，逐步補上可展開的生資方法、工具／參數、程式路徑與審查重點，並明確區分各病計分位點的reference比對與共用CHD位點的祖源分析。文末可查本機／伺服器入口及資料位置；原「說明」入口下載新版，計分與風險算法不變。

v10.31：提供[可整段貼到DGX的二級重複資料盤點／確認清理程式](scripts/paste_cleanup_secondary_duplicates.sh)，使用`/datalake_Intermediate/pipeline/nextflow_output`，先列每個重複sample的所有日期與路徑，保留最新及11/5起的版本，再要求本次報告確認碼才刪舊sample目錄。日期或相依狀態不明則保留；不改服務、不清整個batch／原始FASTQ／三級／work。[操作與限制](docs/ops/SECONDARY_DUPLICATE_CLEANUP.md)。

v10.05：[PRS流程說明](docs/research/prs/PRS_WORKFLOW.md)改寫為一般使用者可讀版本，先解釋分數、百分位與發病風險，再說明每一步為何需要、資料如何補足資訊，以及開發方法的選擇理由。完整段落搭配例子，工具與驗證細節移至延伸資料；原「說明」入口下載同一份新版文件，分析與數值不變。

v10.04：新增[PRS全流程、開發驗證與方法限制](docs/research/prs/PRS_WORKFLOW.md)，從gVCF到score／percentile／risk，整理套件、資料來源、Method1／2及A／B選擇、原文重現與台灣尚待驗證事項。PRS標題右側「研究用途」旁新增同樣式「說明」，登入後可下載同一份MD。更新服務並重載即可，無須重新分析或計算風險。

v10.03：依最新健檢Word的3則註解修正PRS結果表欄位對齊，保留`====`文字表格，改以固定定位點避免中英數自動字距造成偏移。「整體癌症」在平台表格、病史、曲線、方法說明及新匯出報告統一改為「全部癌症」。重新載入／匯出即可；既有評估及數值保留，不需重新分析或計算風險。[逐則註解對照](docs/ops/PRS_HEALTH_REPORT_COPY_REVIEW.md)。

v10.02：依健檢Word的20則註解更新PRS報告文字與排版，改用對齊的`====`文字表格，已患病疾病仍列百分位並於風險欄說明；評估資訊精簡、補官方來源連結並移除指定段落。健檢主文／附錄移除Word段落方點設定，保留分頁；更新後重新匯出即可，不需重跑分析或風險計算。[逐則註解對照](docs/ops/PRS_HEALTH_REPORT_COPY_REVIEW.md)。

v10.01：檔案清單的三級資料只讀主root `/home/datalake_Intermediate/pipeline/tertiary_output`，排除舊pipeline／UI位置，舊快照入口也立即過濾。SNV/indel VCF欄並列原始VCF與對應`03_acmg/*.snv_indel.acmg.tsv`，皆可下載及Copy。檔案系統未提供建立時間時，日期改用三級註解紀錄並在hover標明；既有索引可即時補上註解檔。更新服務與重載即可，不需重跑分析／重裝timer。[操作與來源](docs/ops/SAMPLE_FILE_INVENTORY_PLAN.md)。

v10.00：PGx 工具校驗支援操作者回報的院內 PharmCAT 3.2.0 JAR（`ff3e16…`），保留現有 SIF。記錄實際程式 SHA，不同 build 不共用重新註解快取；資料版本與逐案零修改重播檢查維持。更新後直接執行 `python scripts/check_pgx_pharmcat.py`，會檢查內含資料及合成註解並列出實際容器／SHA；通過後可在平台重試更新，無需下載替代容器。[檢查方式與限制](docs/ops/PGX_DRAGEN_CONCORDANCE.md)。

v9.99：檔案清單預設留白，輸入sample ID後才顯示結果，清除搜尋即清空。三級資料改為可點擊的資料夾建立日期，旁邊Copy圖示複製完整路徑；多個連結代表多個實際資料夾，不是執行次數。檔案系統未提供建立時間時保留資料夾名稱。更新服務與重新載入即可，不需重掃索引或重裝排程。[使用與日期說明](docs/ops/SAMPLE_FILE_INVENTORY_PLAN.md)。

v9.98：人工採用 DRAGEN 後，背景以固定版本 PharmCAT 重新計算表型、activity score 與整份用藥建議，包含 CYP2C9／HLA-B／SLCO1B1 等共同建議。完成後畫面與報告一起更新；更新中或失敗保留上一份完整結果並暫停 PGx 匯出，可重試或恢復原結果。標題列依序為「結果不一致 → 人工確認後採用 → LowGQ 等其他警示」。管理者先執行 `python scripts/check_pgx_pharmcat.py` 檢查工具；不需重跑 WGS／PGx pipeline，舊人工選擇按「重試更新」。[環境準備與操作](docs/ops/PGX_DRAGEN_CONCORDANCE.md)。

v9.97：PGx 警示與人工採用選單移到基因標題同一排、靠右；不一致用紅色，LowGQ／相位未定等維持黃色。兩邊結果與確認紀錄收進「詳細」，窄螢幕標題列可橫向捲動。更新後重新載入即可。

v9.95：PRS比較曲線改為六疾病同時呈現，桌機上排三張、下排三張，窄螢幕自動改為兩欄／單欄。每圖保留此個案與參考組比較及可展開數值；無法估算的疾病顯示原因。更新後重新載入即可，不需重跑分析或風險計算。

v9.94：依既有多檢體確效報告調整 PGx 警示，補 G6PD 單倍體／同型合子、DPYD het／hom 與 HGVS 別名正規化；特定 NUDT15 相位歧義有位點與版本證據時只標「相位未定」。DPYD／RYR1 多筆元件於畫面與報告完整顯示，保留真正變異／劑量／結構差異。比對規則更新，舊人工選擇需重新確認；不需重跑 PGx。[規則與驗證限制](docs/ops/PGX_DRAGEN_CONCORDANCE.md)。

v9.93：PGx 與同來源 DRAGEN targeted.json 交叉比對，相同結果不加註記，只顯示不一致、LowGQ 或相位未定。不一致基因可在分析區「人工確認後採用」選擇平台／DRAGEN，立即保存並同步畫面、健檢 Word 與 PDF；來源更新後需重新確認。採用 DRAGEN 時停用受影響的原用藥建議，明示待重新註解。[使用方式與比對規則](docs/ops/PGX_DRAGEN_CONCORDANCE.md)。

v9.92：修復六疾病祖源輔助檔缺少`trait_reported`的格式錯誤；舊模型可直接使用，於個案工作區補完整表頭並用實際工具預檢，不重建參考校準。Nextflow確定失敗時停止相關程序、保留分數並顯示原因，不長時間停在執行中。更新後從PRS卡片重試即可；此次程式版本更新會自動使用新run並重做個案計分，不需重跑模型準備。[修復與操作](docs/ops/PRS_MULTI_DISEASE.md)。

v9.96：主畫面新增「檔案清單」六欄表格，檔名可下載、Copy圖示複製完整路徑；FASTQ先顯示兩檔，可展開其餘lane。BAM含BAI且排除repeats；其他只列CNV／SV／合併VCF、DRAGEN gVCF與targeted JSON，未提供項目留白。三級資料可另開資料夾頁，逐層瀏覽與下載。二級、三級與檔案清單改用同一份原子索引及更新入口；單一每日02:00排程須由操作者執行安裝／遷移，既有分析資料不需重跑。[使用、路徑與排程遷移](docs/ops/SAMPLE_FILE_INVENTORY_PLAN.md)。

v9.91：PRS 新增未來20年風險，UI、參考組說明與健檢報告同步顯示；評估年齡超過60歲時20年顯示不適用，10年及至80歲仍依原規則。各疾病病史新表單預設「否」，保留已儲存病史。既有個案按一次「風險計算」即可產生新版評估，不需重跑基因分析。確認既有`nf_work` bind mount與PRS路徑相容，繼續使用原路徑存取SSD。[操作說明](docs/ops/PRS_MULTI_DISEASE.md)。

v9.90：PRS 一次擴充第二型糖尿病、整體癌症、乳癌、心房顫動及癲癇，與 CHD 共用 gVCF 重建、六欄計分及祖源分析。UI 六列表格、各疾病病史、曲線切換及健檢報告已整合。部署後須執行一次共用參考模型準備，再由 PRS 卡片重跑個案；舊 CHD 仍可讀取。1,232 筆原研究風險結果已重現，本機合成流程已測，**完整院內參考資料／WGS 驗收尚待執行**，也尚無台灣臨床追蹤驗證。[啟用、資料限制與驗收](docs/ops/PRS_MULTI_DISEASE.md)。

v9.89：三級分析清單移除後處理工具Log下載按鈕，直接使用「查看Log」。新版整合PRS的三級Log不再附加底部重複的「PRS工作目前狀態」段落；原始紀錄與舊背景工作的狀態追蹤保留。

v9.88：三級勾選PRS時，計分與祖源／品質檢查納入後處理，結束後才顯示100%完成；執行中可看到PRS階段並以「終止」停止整個三級工作。PRS失敗會明示提醒、保留其他三級結果，載入個案後仍可從PRS卡片補跑或更新。未勾選者不執行PRS。終止與Log改為同一靠右按鈕群組，終止緊鄰Log左側。新行為適用更新後啟動的三級工作；已完成結果不需重跑。

v9.87：三級分析視窗僅保留靠右的Log展開／收合按鈕；完整後處理工具Log由「三級分析清單」下載，移除視窗內重複入口。

**個案清單 Disease 欄修正（v9.83）**：疾病摘要支援 `SMu`、`Mi`、`Mu`、`Isol`、`DR` 等代碼；即使遺傳模式為空白或未知，也只保留首行疾病標題，不混入 OMIM 臨床說明。既有摘要與清單快取自動失效重建，更新服務後重新開啟清單即可，不需重跑三級分析；卡片完整說明及報告疾病選取維持原樣。

**三級工作區可整包搬至 NVMe（v9.82）**：DRAGEN／NCKUH Nextflow、PRS、三級 staging／post-processing 與工具暫存統一使用 `nf_work`；以 bind mount 保留既有絕對路徑與續跑紀錄。計算完成後先將全批結果複製到正式儲存位置、逐檔SHA256核對，再依既有可回復流程發布，保留判讀狀態。提供唯讀檢查／停機搬遷工具，操作者自行在伺服器執行；工具保留HDD備份並設定開機掛載、服務掛載檢查，不自行啟停服務。[搬遷、驗收與回復步驟](docs/ops/TERTIARY_SCRATCH_MIGRATION.md)。

INTERVENE PRS 已接成兩階段流程：三級分析勾選 PRS 後，由原始 WGS gVCF 自動產生 score／percentile 與祖源 QC；在 **Secondary findings → PRS** 的疾病表格上方輸入年齡、性別及各疾病病史，再按「風險計算」顯示10年／20年／至80歲風險與比較曲線。六疾病模型須先完成共用參考準備；未啟用者仍可使用舊CHD。尚未完成台灣臨床驗證，見 [六疾病操作](docs/ops/PRS_MULTI_DISEASE.md)、[原CHD設定](docs/ops/PRS_CHD_RESEARCH.md)及[計分程式](research/prs/README.md)。

v9.86：平台PRS與左側目錄均排在PGx之前，標題依指定字樣為「Polygenic risk rcore (PRS)」，改用其他Secondary findings的白底樣式。健檢匯出在PGx前提供「多基因風險評估（PRS）」：已分析並保存有效風險時預設勾選，缺資料／尚未計算／資料過期則反灰且不能勾選；修改臨床資訊後須重新計算。勾選時於PGx前輸出PRS結果、說明及研究限制，百分位與風險四捨五入到小數一位，套組與檢測方法同步加入PRS；未勾選不輸出。綜合說明首行加入「ACMG疾病風險基因」標題（有選ACMG時）。後端再次核對評估來源，避免手動要求或匯出途中資料改變造成過期結果。更新重載即可，不需重跑三級／PRS；院內Word排版仍待驗收。

GBA1、CYP21A2、SMN、HBA specialized caller 已整合進既有卡片與報告。三級 post-processing 會先把 targeted JSON 快照、相關 VCF 證據、正規化結果與 checksum manifest 存到 `08_postprocessing/`；平台不再回原始 JSON／VCF 補 GBA1 證據，亦不複製大型 VCF（資料包須小於 100 MB）。SMN 顯示各基因 CN 與 silent-carrier marker，HBA 保留完整 genotype；未知或定位不明的結果保留待複核狀態，不自動標為致病。健檢及診斷沿用原表格、列點及附錄；HBA 複合結果須依完整 locus 指定健檢分類，既有帶因篩檢清單補入 HBA1／HBA2。部署後舊個案可用 `python3 scripts/rebuild_specialized.py --sample 26T00054-dragen --from-source --apply` 補建，不必重跑 Nextflow/VEP；已有資料包可離線重解析。也可用 `python3 scripts/rebuild_specialized.py --all-dragen --from-source --apply` 批次處理；`python3 scripts/scan_targeted_callers.py` 可唯讀盤點 CYP21A2／SMN／HBA 候選個案。省略 `--apply` 先驗證，既有判讀／選取保留。[資料結構、判讀規則與補建操作](docs/ops/SPECIALIZED_CALLERS.md)；[GBA1 細節](docs/ops/GBA1_SPECIALIZED_CALLER.md)。

主畫面 SNV/Indel 頂部只顯示需要處理的 GBA1 caller 警示；來源未提供 GBA1 specialized 結果時，不顯示全域黃色警示。Specialized caller 結果摘要只在 DRAGEN 個案顯示，院內流程不顯示；DRAGEN 摘要仍保留各 locus 的未提供狀態，供需要判讀該 locus 時查閱。

### 指定範圍 Somatic 分析（v9.35）

載入個案後可在 SNV/Indel 標題旁開啟「Somatic 分析」，輸入多基因、GRCh38 座標或區間，由背景 worker 執行 Mutect2、品質過濾與註解。與完整 germline 去重後，僅新增點位併入原 SNV/Indel 卡片並標示 Somatic pipeline；germline 卡片及 read support 不變。「☑ Somatic」只在有可用的完成結果後顯示。支援三級分析同款進度條、整理後／原始 Log、取消、歷史、刪除、FILTER 複核、IGV、儲存及診斷報告；完成後自動更新主畫面。每次 run 可開啟獨立候選 modal，以完整卡片檢視所有 PASS 與被 FILTER 的點位；候選 modal 不顯示 IGV 驗證選單。主畫面的 IGV 驗證可選未確認／通過／不通過，以黃／綠／紅色顯示。annotation 共用三級 Research-only 的 dbNSFP 5.3a + P-KNN、SpliceAI、GPN-MSA 與本地 post-processing；GeneBe 在 10,000 個候選點位以下依 live API → local DB → API cache 查詢，超過門檻時沿用三級大批次的 local DB 優先流程。

須先在執行主機配置 `NGS_UI_SOMATIC_CONFIG`、GATK／bcftools／Samtools／VEP、dbNSFP + TBI 與相容 reference/cache；不會自動安裝院內資料庫或跨主機排程。[部署與驗證說明](docs/ops/SOMATIC_ANALYSIS.md)；[設定檔範例](deploy/somatic_config.example.json)。

成大醫院基因醫學部的 NGS 三級分析判讀工具。次級 pipeline（Nextflow，跑在另一台 compute cluster）產出 per-sample 的註解 TSV，本平台讓 reviewer 載入個案、檢視 SNV/Indel + CNV/SV + Mitochondria + STR + PGx 變異、標記 causative / candidate / other、整理 ACMG SF / 遺傳癌症 v2.0 / 中風 / Carrier screening secondary findings、撰寫判讀意見，並匯出診斷報告或健檢報告 (docx)。另附一個獨立的「臨床表徵輸入 (HPO / gene panel)」工具掛在 `/phenotype/`。

依開發約定，直接在遠端 default branch 工作並推送；目前 default branch 為 `claude/plan-ngs-ui-RQW8J`，後續以遠端 HEAD 為準，不假定為 `main`。Codex 的工作範圍到修改、測試、commit 與 push 為止，不連入 dev 機部署或重啟服務；部署由使用者自行在 dev 機執行 `git pull && sudo systemctl restart ngs-ui`。

- 後端：FastAPI + uvicorn（Python 3.10+）
- 前端：原生 HTML/CSS/JS，**無 build step**（直接 serve `frontend/`）
- 背景工作：Redis + RQ（Exomiser / LIRICAL 重跑）
- 帳號：SQLite (`data/users.db`) + bcrypt
- 部署：內網 `192.168.84.91:8765`，systemd unit `ngs-ui`

Clinical presentation 的 Documents 圖片預覽可用左右按鈕或鍵盤 ←／→，依清單順序連續查看圖片（略過 PDF）；上方顯示檔案序號，多頁 TIFF 另保留頁內翻頁。圖片工具列可在 50%–400% 間縮放、重設並用四方向按鍵移動；放大後也能以滑鼠／手指拖曳，支援雙擊、鍵盤與 Ctrl／⌘＋滾輪操作，換檔或換頁會回到符合視窗的 100%。ClinVar 卡片以 `P(22)|VUS(1)(1★)` 形式保留縮寫、筆數與星等：P／LP 紅系、VUS 黃、B／LB 綠系分段上色，混合判讀各自保留顏色，完整名稱可在滑鼠停留時查看。共用 SNV/Indel 與 Mito 卡片皆適用；此顯示調整不改變 variant 分類、tier 或 DOCX 資料。

> 開發者 / 接手者請另看 `CLAUDE.md`（架構、資料流、各模組細節、踩雷紀錄）與 `docs/`。

DRAGEN 三級 post-processing 會救回原始 CNV 只有 `cnvLength`／`cnvQual`、且有 SV 支持的事件：A 為整合檔 `PASS + DJ + MatchSv`；B 為明確斷點連結、同染色體同 DEL/DUP、支持 SV 通過 FILTER／樣本 FT、GT 有 alt 且無明確基因型衝突，整合後區間的雙向重疊均 ≥50%。不放寬其他原始 filter，不新增人工候選流程，也不因 rescue 改變 ACMG。原本 PASS 沿用；只對新增 CNV 補 AnnotSV，原始 FILTER／QUAL、座標與支持 SV ID 可在卡片展開查看。in-house 不受影響。

新步驟由 worker 自動執行（CNV/SV 基本註解一律來自 pipeline `06_cnv_sv/`，NGS-UI 已無本機 AnnotSV fallback），讀取同目錄同 sample 的 `.cnv.vcf.gz` 與 `.cnv_sv.vcf.gz`，不另讀原始 SV。需要 AnnotSV：可設定 `ANNOTSV_BIN`；否則使用 `NGS_UI_ANNOTSV_SIF` 指定 image，預設先找 `/home/datalake_Intermediate/pipeline/nextflow_containers/annotsv_3.5.10.sif`，再找舊 `/home/pipeline/nextflow_containers/`。`ANNOTSV_ANNOTATIONS` 指向 reference 的 `share/AnnotSV`；未設定時用 `NGS_UI_REF_DIR`（預設 `/home/pipeline/reference/hg38`）下的 `tertiary/annotsv_annotations/share/AnnotSV`；平台不再附帶自己的 AnnotSV。缺少輸入檔會留下 warning／skipped 記錄並沿用原本結果；有可救回事件卻無法完成註解時，job 失敗且不發布不完整結果。舊個案需重新執行三級分析才產生 rescue（既有 Nextflow 步驟可沿用 resume cache）。

---

## 1. 目錄佈局

程式與一般 runtime 路徑由 `NGS_UI_HOME` 推導；三級輸出統一放在 datalake：

```
NGS_UI/                    ← NGS_UI_HOME
├── NGS-UI/                ← 這個 git checkout（REPO_ROOT）
├── custom_panels/         ← UI 新增的 custom panel（程式附帶的仍在 repo）
├── vcf/                   ← per-sample VCF
├── tertiary_output/       ← 舊 UI sample root；只在舊個案遷移期間讀取
├── patient_phenotype/     ← {MRN}_phenotype.txt（病人層級 HPO/panel 主檔）
│                             + {MRN}_clinical_presentation.txt；舊 LIS 檔只讀 fallback
├── patient_documents/     ← MRN-level 病歷附件、SQLite catalog、軟刪除回收區
├── patient_list/          ← 上傳的「未完成報告清單」xlsx + 衍生 roster.json
├── phenotype_data/        ← git-tracked fixed/custom panels; large HPO refs live in NGS_UI_HOME
│   └── gene_disease/       ← optional GenCC / ClinGen / MONDO raw + SQLite disease補充
├── ngs_panel_deadzone/    ← expanded reportable gene list、HGNC alias map、dead-zone tables
├── OMIM/OMIM.xlsx         ← OMIM 疾病註解表（缺檔則 Disease 欄留空）
└── data/                  ← server runtime state（users.db, manual_acmg.sqlite, jobs/, ...）

/home/datalake_Intermediate/pipeline/tertiary_output/
├── _index.json, _case_table.json
└── {LIS_ID}/
    ├── 03_acmg/{source}.snv_indel.acmg.tsv   ← 唯一完整 SNV source of truth
    │           {source}.annotation_versions.json ← ClinVar 等資料庫版本 sidecar
    ├── 04_mito/, 05_str/, 06_cnv_sv/, 07_pgx/ ← UI 直接讀，不再複製
    └── 08_postprocessing/
        ├── {LIS_ID}.layout.json, {LIS_ID}.pipeline_source.json
        ├── {LIS_ID}.cnv.review.tsv, {LIS_ID}.cnv.rescued.annotated.tsv ← DRAGEN CNV 基準＋rescue／僅 rescue
        ├── {LIS_ID}.cnv_rescue.json ← 規則、來源 checksum 與逐事件證據；完成時才啟用 review TSV
        ├── {LIS_ID}.snv_annotations.sqlite   ← post-processing 稀疏欄位 overlay
        ├── {LIS_ID}.snv_indel.review.tsv, {LIS_ID}.snv_gene_index.sqlite
        ├── {LIS_ID}.litvar2_annotation.json  ← filtered LitVar2 完成 marker / DB 版本
        ├── {LIS_ID}.litvar2_on_demand.sqlite ← gene search / 手動單點版本化快取
        ├── {LIS_ID}.sample_metadata.json, {LIS_ID}.case_summary.json
        ├── {LIS_ID}.roh_regions.tsv, {LIS_ID}.roh_summary.json
        ├── {LIS_ID}.roh.source.{automap.tsv,automap.pdf,bcftools.txt,dragen.bed,dragen_metrics.csv}
        ├── analyses/{ver}/{LIS_ID}.analysis.json、{LIS_ID}.pheno_score.tsv、...
        └── {LIS_ID}.ploidy.vcf.gz、{LIS_ID}.ploidy_qc.txt、{LIS_ID}.vcf_from_tsv.vcf.gz 等
```

開發 checkout 不需要這整棵樹：`NGS_UI_HOME` 未設時，只有典型正式部署路徑 `NGS_UI/NGS-UI` 會把 parent 當作資料根；一般 standalone checkout（例如桌面上的 `NGS-UI`）會 fallback 成 repo 自己，所有路徑都落在 repo 內。

`08_postprocessing` layout v3 的 sample-owned 檔案一律加 `{LIS_ID}.` 前綴，讀取順序固定為 prefixed exact name → 舊版 unprefixed exact name，不使用 wildcard。舊 layout v2 的 `layout.json` 與未加前綴檔仍可直接讀寫；完整重跑或 migration 會非破壞性複製成 prefixed 檔，最後才寫 `{LIS_ID}.layout.json`，不會自動刪除舊檔。

---

## 2. 安裝與啟動

```bash
# 1. 取得程式
git clone <repo> NGS_UI/NGS-UI && cd NGS_UI/NGS-UI

# 2. Python 套件
python3 -m pip install -r backend/requirements.txt

# 3. Redis（背景工作佇列需要；沒有的話 Exomiser/LIRICAL 重跑會無法 enqueue）
#    sudo apt install redis-server && sudo systemctl enable --now redis
#    套件與工具版本盤點、B200 Docker 映像（deploy/docker/）、不用 sudo 的啟動方式
#    （install_ngs_ui_service.py --user-unit）見 docs/ops/RUNTIME_INVENTORY.md。

# 4. （正式環境）把 runtime state 移出 repo；舊三級個案另用
#    scripts/migrate_tertiary_output_layout.py 做 canary 後批次遷移。
#    大型 phenotype reference 仍放在 NGS_UI_HOME/phenotype_data。

# 5. 建第一個帳號
PYTHONPATH=backend python3 -m app create-user <username>     # 互動輸入密碼
PYTHONPATH=backend python3 -m app list-users

# 6. 啟動
PYTHONPATH=backend NGS_UI_HOME=/path/to/NGS_UI \
  python3 -m uvicorn app.main:app --host 0.0.0.0 --port 8765
```

正式環境用 systemd，unit 由範本產生（`deploy/systemd/*.service.in`，主機設定在 `$NGS_UI_HOME/hosts/<host>.env`）。先預覽、確認後再安裝；不會自動重啟或啟用 timer：

```bash
python3 scripts/install_ngs_ui_service.py --host dgm --timers
```
```bash
python3 scripts/install_ngs_ui_service.py --host dgm --timers --install
```
```bash
sudo systemctl restart ngs-ui
```

LitVar2 每月一號背景更新另有 systemd timer（unit 依主機設定產生；首次可先從三級 modal 手動更新）：

```bash
scripts/install_litvar2_timer.sh
systemctl list-timers ngs-ui-litvar2-update.timer
```

最新版 ClinVar UI 比對庫每週三台北時間 04:00 更新（DOCX 仍固定使用 20260720）；安裝器也會在首次安裝時背景啟動一次建庫：

```bash
scripts/install_clinvar_update_timer.sh
systemctl list-timers ngs-ui-clinvar-update.timer
```

三級分析的 DRAGEN / NCKUH VCF 索引每天於台北時間 02:00 自動重掃；UI 仍保留人工更新按鈕，索引不存在或排程失敗時也保留首次建立與 stale fallback：

```bash
scripts/install_tertiary_index_timer.sh
systemctl list-timers ngs-ui-tertiary-index-update.timer
```

二級分析的 WES / WGS FASTQ 索引同樣每天於台北時間 02:00 自動重掃；UI 人工更新、首次建立與 stale fallback 也保留：

```bash
scripts/install_secondary_index_timer.sh
systemctl list-timers ngs-ui-secondary-index-update.timer
```

若要重跑 `23WE`、`24WE`、`25WE` 開頭的 WES 樣本，可在掛載 FASTQ 的 DGM 主機、此 repo 目錄中執行 `python3 scripts/prepare_wes_prefix_reruns.py --dry-run` 先核對樣本與路徑，再執行 `python3 scripts/prepare_wes_prefix_reruns.py`。預設使用每日更新且未過期的二級 FASTQ 索引，並逐筆確認所選 FASTQ 仍存在；若索引不存在／已過期，先更新 UI 索引或加 `--rescan` 即時掃描（大型目錄可能需要數分鐘以上）。`--rescan` 也會檢查同前綴但缺少 R1/R2 的檔案。同一 Sample ID 出現在不同 run 時，依 run 名稱開頭的定序日期（`YYMMDD`／`YYYYMMDD`）選最新的一組，並列出選用與略過的 run；若日期不明或最新日期同日仍有不同 FASTQ，停止讓使用者核對，不用檔案修改時間猜測。程式沿用二級分析的 FASTQ 配對、DGX2 路徑轉換、samplesheet 與 tmux/Nextflow/QC 指令。它會建立 `WES_23WE_re`、`WES_24WE_re`、`WES_25WE_re` 三個 staging 目錄，各含 `samplesheet.csv` 與 `run_on_dgx2.sh`。在 DGX2 分別貼上 `bash /datalake_Intermediate/pipeline/nextflow_samplesheet_staging/WES_23WE_re/run_on_dgx2.sh`（其餘兩批替換 batch name）即可啟動。`sex` 預設 `unknown`；若有正確性別資料，啟動前可修改 CSV。缺少任何一組完整配對或 staging/output 同名目錄已存在時，程式停止且不覆寫舊批次。執行前仍須確認 DGX2 已放置 `scripts/secondary_qc_report.py`，相關前置檢查由產生的指令執行。腳本只準備檔案，不會連線 DGX2 或啟動分析。

背景 worker（Exomiser / LIRICAL 重跑）另外跑：

```bash
PYTHONPATH=backend NGS_UI_HOME=/path/to/NGS_UI python3 -m app.workers.run   # 視實作而定，見 backend/app/workers/
```

---

## 3. 主要環境變數

| 變數 | 預設 | 用途 |
|---|---|---|
| `NGS_UI_HOME` | repo 的上層（找不到則 repo 自己） | 整棵資料樹的根 |
| `NGS_UI_HOST` | `dgm`（未設定時暫用，`/api/host` 與啟動 log 會提醒） | 這個服務跑在哪台主機（`dgm`／`dgx`）；由 systemd 讀 `$NGS_UI_HOME/hosts/<host>.env`（範本 `deploy/hosts/*.env.example`，安裝 `scripts/install_ngs_ui_service.py`） |
| `NGS_UI_SQLITE_JOURNAL_MODE` | `auto` | 平台 SQLite（manual ACMG、Documents、WES 出現次數表、GeneBe API cache）的 journal：`auto`＝在 NFS 等網路檔案系統上用 DELETE、本機磁碟維持 WAL；`wal`／`delete` 強制 |
| `NGS_UI_TERTIARY_ROOT` | `/home/datalake_Intermediate/pipeline/tertiary_output` | 新三級分析統一 root（Nextflow 00-07 + UI `08_postprocessing`） |
| `NGS_UI_AUTOMAP_SIF` | `/home/datalake_Intermediate/pipeline/nextflow_containers/automap_1.3.sif` | in-house 缺 AutoMap 且勾 Research-only 時，三級補跑 AutoMap 使用的 Apptainer image；未設定且主路徑不存在時嘗試舊 `/home/pipeline/nextflow_containers/automap_1.3.sif` |
| `NGS_UI_PIPELINE_OUT_ROOT` | 同上 | `NGS_UI_TERTIARY_ROOT` 的相容 alias |
| `NGS_UI_LEGACY_TERTIARY_OUTPUT_ROOT` | `$NGS_UI_HOME/tertiary_output` | 遷移前 UI sample root（目錄已移除，程式只在存在時讀取）；`TERTIARY_OUTPUT_ROOT` 仍可作舊 alias |
| `NGS_UI_LEGACY_PIPELINE_OUT_ROOT` | `/home/pipeline/tertiary_output` | 遷移前 Nextflow output root（目錄已移除；read-only fallback 只在存在時讀取） |
| `NGS_UI_DATA_ROOT` | `$NGS_UI_HOME/data` | users.db, jobs/ |
| `NGS_UI_MANUAL_ACMG_DB` | `$NGS_UI_HOME/data/manual_acmg.sqlite` | hg38 + normalized chr-pos-ref-alt 全域 manual ACMG revisions/current 與 active Causative/Other observations |
| `NGS_UI_SNV_CACHE_MAX` | `2` | uvicorn process 內保留的 SNV review payload LRU 筆數；設 `0` 可關閉 |
| `NGS_UI_SNV_CACHE_MAX_RAW_MB` | `100` | 只有小於此大小的完整 `03_acmg` raw TSV fallback 解析結果才可進 SNV cache；gene search 缺 index 時串流掃描，不會整份物件化 |
| `NGS_UI_TERTIARY_NF_WORK_ROOT` | 設定頁的「Nextflow 工作目錄」，未設定為 `$NGS_UI_HOME/nf_work` | 三級分析 Nextflow cache/work root；DRAGEN 與 NCKUH 分別共用 `contexts/shared-dragen/`、`contexts/shared-nckuh/` 的 launch/session lineage；新 lineage 的 work 預設在其 `work/`，若承接舊 session 則持續使用該 session 原 work root |
| `NGS_UI_VCF_DIR` | `$NGS_UI_HOME/vcf` | per-sample VCF |
| `NGS_UI_PHENOTYPE_DIR` | `$NGS_UI_HOME/patient_phenotype` | `{MRN}_phenotype.txt`、`{MRN}_clinical_presentation.txt`；舊 `{LIS}_{MRN}` / `{LIS}` phenotype 檔只作 fallback |
| `NGS_UI_PATIENT_DOCUMENTS_DIR` | `$NGS_UI_HOME/patient_documents` | 登入後從主畫面或 `/phenotype/` 管理的 MRN-level PDF/JPG/PNG/TIFF 病歷附件與 `documents.sqlite` |
| `NGS_UI_PATIENT_DOCUMENTS_MIN_FREE_GB` | `10` | 病歷附件串流上傳時保留的最低磁碟空間；`0` 代表不保留，沒有額外 per-file 大小上限 |
| `NGS_UI_PATIENT_LIST_DIR` | `$NGS_UI_HOME/patient_list` | 上傳清單 + roster.json |
| `NGS_UI_PHENO_DATA_DIR` | `$NGS_UI_HOME/phenotype_data` | hp.obo / phenotype_to_genes 等大型 HPO reference |
| `NGS_UI_GENE_DISEASE_DB` | `$NGS_UI_HOME/phenotype_data/gene_disease/gene_disease.sqlite` | optional GenCC / ClinGen / MONDO gene-disease SQLite index；缺檔時靜默停用 |
| `NGS_UI_GENE_DISEASE_RAW_DIR` | `$NGS_UI_HOME/phenotype_data/gene_disease/raw` | GenCC / ClinGen / MONDO raw downloads |
| `NGS_UI_GENE_DISEASE_TSV` | `$NGS_UI_HOME/phenotype_data/gene_disease/gene_disease.tsv` | audit / legacy fallback TSV；runtime 優先讀 SQLite |
| `NGS_UI_GENE_PANELS_DIR` | `REPO_ROOT/phenotype_data/gene_panels` | git-tracked fixed panel gene lists |
| `NGS_UI_FIXED_PANELS_DIR` | `REPO_ROOT/phenotype_data/fixed_panels` | git-tracked fixed panel UI index |
| `NGS_UI_CUSTOM_GENE_PANELS_DIR` | `REPO_ROOT/phenotype_data/custom_panels` | git-tracked custom panel gene lists 與 `panel_metadata.tsv` 名稱／來源／輸出名稱對照表 |
| `NGS_UI_PANEL_DEADZONE_DIR` | `REPO_ROOT/ngs_panel_deadzone` | expanded reportable gene list、HGNC alias map、WES/WGS dead-zone tables |
| `NGS_UI_OMIM_XLSX` | `$NGS_UI_HOME/OMIM/OMIM.xlsx` | OMIM 疾病註解（缺檔 = 停用） |
| `NGS_UI_OMIM_CAPTURE_DIR` | `$NGS_UI_HOME/OMIM/captures` | OMIM 擷取擴充功能送回的頁面原文（append-only，不進 git） |
| `NGS_UI_OMIM_DB` | `$NGS_UI_HOME/OMIM/omim.sqlite` | 平台 OMIM 資料庫；存在時取代 OMIM.xlsx 作為疾病資料來源（`scripts/omim_db.py init` 建立） |
| `NGS_UI_REF_DIR` | 設定頁的「平台 reference」，未設定為 `/home/pipeline/reference/hg38` | 各主機的平台 reference；env 有設定時蓋過設定頁 |
| `NGS_UI_BIOTOOLS_DIR` | `$NGS_UI_REF_DIR/ngs_ui` | 平台參考資料庫與工具（原 `NGS_UI_HOME/biotools`），其下 `containers/`（NGS-UI 用的容器）、`prs/intervene/`（PRS 資源）；`scripts/ngs_ui_reference.py` 檢查、搬移、同步 |
| `NGS_UI_HOST_SETTINGS` | `$NGS_UI_DATA_ROOT/host_settings.json` | 設定頁存的各主機路徑（各主機共用，儲存後立即生效） |
| `NGS_UI_USER_CUSTOM_PANELS_DIR` | `$NGS_UI_HOME/custom_panels` | UI 新增的 custom panel |
| `NGS_UI_GPN_STAR_DIR` | `$NGS_UI_BIOTOOLS_DIR/gpn_star` | 固定 hg38 GPN-Star V/M Parquet bundle＋manifest；只有 Research-only case 以 Polars 補 final review SNV 分數，失敗只 warning／記狀態 |
| `NGS_UI_HLA_DB_DIR`、`NGS_UI_OPTITYPE_SIF`、`NGS_UI_T1K_SIF` | `$NGS_UI_BIOTOOLS_DIR/hla`；`optitype_1.3.5.sif`、`t1k_1.0.10.sif` | HLA 補跑；另有 `NGS_UI_HLA_THREADS`（8）、`NGS_UI_HLA_MAX_JOBS`（每台 1） |
| `NGS_UI_GPN_MSA_DB` | `$NGS_UI_BIOTOOLS_DIR/gpn_msa/scores.tsv.bgz` | 所有三級 case 與 Somatic 都使用；保留 `.tbi`／tabix |
| `NGS_UI_GENEBE_DB` | `$NGS_UI_BIOTOOLS_DIR/genebe/genebe_hg38.tsv.gz` | GeneBe 主 DB；永遠優先於 API cache/live API |
| `NGS_UI_GENEBE_API_CACHE` | 主 DB 同目錄 `genebe_api_cache.sqlite` | live API 成功結果與 30-day no-result cache |
| `NGS_UI_GENEBE_API_PENDING_DIR` | 主 DB 同目錄 `api_pending/` | 可匯入主 DB 的精確 7 欄去重 TSV + JSON sidecar |
| `NGS_UI_GENEBE_API_ENABLED` | `true` | 設 `false` 關閉 live fallback；主 DB 查詢不受影響 |
| `GENEBE_USER` / `GENEBE_API_KEY` / `GENEBE_SIF` | 空／`$NGS_UI_BIOTOOLS_DIR/genebe.sif` | optional GeneBe live API 帳密與預先部署的 pygenebe Apptainer image；可放 mode 0600、git-ignored 的 `$NGS_UI_HOME/secrets.env` |
| `NGS_UI_LITVAR2_DIR` | `$NGS_UI_BIOTOOLS_DIR/litvar2` | LitVar2 bulk、SQLite、manifest、更新狀態與 log |
| `NGS_UI_LITVAR2_BULK_PATH` / `NGS_UI_LITVAR2_DB` | 上述目錄內 `litvar2_variants.json.gz` / `litvar2.sqlite` | 可個別覆寫 bulk 與 slim index 路徑 |
| `NGS_UI_LITVAR2_BULK_URL` | NCBI LitVar 官方 bulk URL | 每月／手動更新來源；三級分析本身不呼叫 LitVar2 API |
| `phenotype_reference/` | `REPO_ROOT/phenotype_reference` | git-tracked Exomiser / LIRICAL rerun YAML templates |
| `NGS_UI_INHOUSE_BAM_ROOT` | `/home/datalake_Intermediate/pipeline/nextflow_output` | IGV 搜尋 in-house / Nextflow BAM 的根目錄；可用 `:` 分隔多個 root；舊 `NGS_UI_BAM_ROOT` 仍作為 fallback |
| `NGS_UI_DRAGEN_BAM_ROOT` | `/home/datalake_Raw/Novaseq:/home/datalake_Intermediate/n102968` | IGV 搜尋 DRAGEN raw / test BAM 的根目錄；尋找 `<run>/bam/{sample}.bam`，排除 `{sample}.repeats.bam` |
| `NGS_UI_IGV_REF_DIR` | `/home/pipeline/reference/hg38` | IGV 本機 hg38 FASTA + `.fai` |
| `NGS_UI_SECONDARY_WES_FASTQ_ROOTS` | `/home/datalake_Raw/NextSeq2000:/home/datalake_Raw/Other/Reanalysis:/datalake_Raw/Other/Reanalysis` | 二級分析 FASTQ 搜尋 WES roots；可用 `:` 分隔 |
| `NGS_UI_SECONDARY_WGS_FASTQ_ROOTS` | `/home/datalake_Raw/Novaseq` | 二級分析 FASTQ 搜尋 WGS roots；WGS 一律使用 lane FASTQ，不使用 merged FASTQ |
| `NGS_UI_SECONDARY_OUTPUT_ROOT` | `/home/datalake_Intermediate/pipeline/nextflow_output` | 二級分析 samplesheet 寫入位置 |
| `NGS_UI_SECONDARY_SAMPLESHEET_STAGING_ROOT` | `/home/datalake_Intermediate/pipeline/nextflow_samplesheet_staging` | NGS-UI 建立 samplesheet 的 staging 位置；DGX2 指令會複製到 output dir |
| `NGS_UI_SECONDARY_DGX_RAW_ROOT` | `/datalake_Raw/datalake_Raw` | DGX2 上對應 DGM `/home/datalake_Raw` 的 raw data root |
| `NGS_UI_SECONDARY_DGX_OUTPUT_ROOT` | `/datalake_Intermediate/pipeline/nextflow_output` | 產生 DGX2 指令時使用的 output root |
| `NGS_UI_SECONDARY_DGX_WORK_ROOT` | `/raid/DGM/work` | 二級分析 DGX2 Nextflow work/cache root；二級 modal 依此產生需貼到 DGX2 執行的清理指令 |
| `EXOMISER_HOME` / `LIRICAL_HOME` / `EXOMISER_DATA_HG38` ... | `biotools/...` | 工具與 data 路徑 |
| `JAVA_BIN` / `JAVA_OPTS` | `java` / `-Xms4g -Xmx16g` | 跑 Exomiser/LIRICAL 用 |
| `REDIS_URL` | `redis://127.0.0.1:6379/0` | RQ 佇列 |
| `NGS_UI_EMR_CLIENT_ID` | `""`（空 = 停用所有 EMR 路徑） | NCKU 內網 HIS / APIM |

固定 WES-I / WES-II / WGS panel 與 custom panel 檔現在都保留在 git 內，server `git pull` 後會直接更新。

---

## 4. Reviewer 操作流程

1. **登入** — 右上角登入；沒有帳號可在登入視窗按「註冊」自行建立（立即可用），管理者也可用 `create-user` 建立。自行註冊的帳號權限為「使用者」，由管理者在「設定 → 帳號管理」調整。

### 載入效能

- HGNC 基因名稱正規化使用快取的反向索引查找，避免 Somatic 全基因組 exon BED 預覽逐列掃描所有 HGNC 名稱，拖慢同一服務的首頁與個案載入。
- 首頁登入後的 `/api/samples` 只載入搜尋用的輕量樣本索引，不同步計算個案清單摘要。
- SNV 載入會把畫面中的 variant IDs 一次送進 `manual_current` / `observations` indexed bulk query，再疊加 per-sample snapshot；不會逐張卡片查 SQLite。Observed badge 只先取 count，實際 case list 點擊後才 lazy 查詢。
- 「個案清單」開啟時呼叫 `/api/samples/case-summary`，後端直接讀統一三級 root 的 `_case_table.json` 總表；若總表缺失或 sample 集合不一致才重建。
- 個案摘要仍會寫入每個 sample 目錄的 `case_summary.json`，依 metadata、TSV/index、Mito TSV 與 OMIM 簽章自動失效；已標記 Mito 會先用 `mito.annotated.tsv` adapter 抓 mito 卡片資料，已標記 SNV 再用 `snv_gene_index.sqlite` 依 variant id 查找，CNV/SV 只讀目標 id。註冊個案、metadata/report/phenotype/analysis 變更與刪除個案時會同步更新 `_case_table.json` 的單一 row；個案清單的刪除只清除註冊/報告狀態並讓 sample 回到未登錄清單，避免開啟個案清單時重掃大型 DRAGEN TSV。
2. **載入新個案** — 點「載入新個案」：
   - 按「EMR 同步」也會依目前填寫的病歷號，重新帶入「輸入臨床表徵」頁面已儲存的 HPO／gene panel，並顯示 Clinical presentation 唯讀預覽。已儲存的 HPO/panel（含明確清空的內容）優先於 EMR；查無資料才用 EMR HPO。EMR 連線失敗不影響已儲存內容的載入，Clinical presentation 在登錄時仍取該病歷號最新內容。
   - LIS_ID 下拉會列出 `08_postprocessing/{LIS_ID}.layout.json`（v3）或舊 `layout.json`（v2）已啟用、但尚未登錄的三級個案；尚在 post-processing 或失敗而沒有 marker 的新目錄不會提早出現。未遷移舊個案仍從 legacy UI root 列出；
   - 若先用「上傳個案清單」匯入過「未完成報告清單」xlsx，MRN / 姓名 / Test type 會自動帶入（來自 `patient_list/roster.json`）。檔案選擇器可一次多選 xlsx，前端會依序上傳並只顯示當次各檔案的成功／失敗與解析統計；歷次紀錄預設收合，按小三角形後才載入。匯入器會掃描所有工作表，標題列可位於任一列／欄；至少需有 `檢體編號`，並同時支援 `檢驗名稱` 與 `檢驗項目` 欄名。三級分析輸出若使用 `{LIS_ID}-dragen` / `{LIS_ID}-nckuh` / `{LIS_ID}-inhouse` 這類 UI 後綴，會先保留後綴作為 sample ID，再回查未加後綴的 roster LIS_ID；
   - Test type 提供 `WES`、`WGS`、`TITAN-WGS`；LIS/sample ID 以兩位數年份加 `T` 開頭（例如 `25T...`、`26T...`、`27T...`）時會自動歸為 `TITAN-WGS`。其他來源若為 DRAGEN，或 in-house 來源 VCF 大於 100 MB，仍預設為 `WGS`；`TITAN-WGS` 的分析門檻、dead zone 與報告方法文字皆沿用 WGS 規則。TITAN-WGS 載入時會預設隱藏診斷分析，可從基本資料下方的小三角切換；Secondary findings、PGx/PharmCAT、健檢報告及儲存仍顯示，而且報告區、分析區內的所有 Secondary findings 子區域都預設展開。「報告」旁的小字標示會自動帶入 ClinVar P/LP，「分析」旁則標示 ClinVar P/LP 預設勾選、Predicted suspect 勾選後才進報告；這兩段說明只在 TITAN-WGS 顯示。WES/WGS 不顯示此切換或小字，並維持既有開合狀態；
   - Clinical presentation 可在檢體編號 / 病歷號下方輸入，會依病歷號 debounce 自動儲存為 `patient_phenotype/{MRN}_clinical_presentation.txt`，載入新個案與主畫面 Clinical presentation 會自動帶入；主畫面 reviewer 修改後也會同步寫回此檔，供 `/phenotype/` 後續載入。若沒有 MRN，才 fallback 使用 LIS_ID 暫存。
   - 主畫面的 Genetic counseling、Clinical presentation 與 Comment 長文字欄位會在載入既有內容、展開卡片及輸入時依 `scrollHeight` 自動增高，完整容納內容而不顯示 textarea 內部垂直捲軸；Comment 右側 Tag picker 維持並排。
   - 主畫面與 `/phenotype/` 的 Clinical presentation 標題右側都有 `Documents`。病歷附件固定依 MRN 共用，清單／預覽／上傳／重新命名／下載／刪除皆需登入；支援 PDF、JPG、PNG、TIF/TIFF，多頁 TIFF 會轉成縮小 PNG 逐頁預覽但下載仍保留原檔。modal 可批次選檔、將檔案拖到上傳區、在上傳前修改檔名，也可把系統截圖貼到同一區域後以圖片儲存；「下載全部 ZIP」會串流打包該 MRN 目前的全部文件，不在伺服器留存另一份 ZIP。檔案串流寫入 UUID 實體名稱，SQLite 保存顯示檔名、SHA-256、上傳者與操作 audit；同一 MRN 的相同內容會拒絕重複上傳，刪除先移到 `trash/`。metadata API 修改 MRN 時會連同 Documents、Clinical presentation 與 phenotype sidecar 自動搬移；新 MRN 已有資料或舊 MRN 仍被其他已登錄個案共用時回 409，不會靜默合併病人資料。
   - MRN 欄旁的 `EMR` 會依目前輸入或清單帶入的病歷號直接開啟院內 HIS EMR；原本的 `EMR 同步` 仍獨立保留，用來抓取 sex、看診紀錄與 EMR phenotype。獨立 `/phenotype/` 頁的「載入既有資料」右側也有同樣式 `EMR` 與 `GC紀錄`；後者需登入，按下後才從 APIM consultation API 抓取並在唯讀 modal 顯示 counseling records。
   - HPO / gene panel 可在這裡選；gene panel 與主畫面同樣使用 `WES-I / WES-II / WGS / Other panel` tabs，預設展開 `Other panel`，固定 panel chip 與搜尋下拉都會顯示基因數量；主畫面 Patient phenotype 與載入新個案的 HPO 搜尋都比照 `/phenotype/` 工具，支援名稱／synonym 拼字容錯，並在命中 term 下顯示可直接選取的上一級 term；HPO / panel 下拉可用上下鍵選取並以 Enter 加入，避免 Enter 誤送出載入個案。病人層級主檔固定為 `patient_phenotype/{MRN}_phenotype.txt`；登錄新個案、`/phenotype/` 儲存，以及主畫面儲存 `default` 分析組合時會同步，換 LIS 仍可依同一 MRN 帶回。主畫面後續新增的其他分析組合只留在 sample-owned analysis version，不覆蓋病人主檔。舊 `{LIS}_{MRN}` / `{LIS}` 檔保留作 fallback，MRN-only 永遠優先；
   - 登錄新個案的未登錄個案欄位可直接輸入 LIS ID、source sample、姓名或 MRN 搜尋，也可從下拉清單選擇；清單由伺服器保存共用精簡索引，登入後預先抓取，開啟視窗先顯示已有清單再背景更新；選取檢體後才讀該個案的 HPO／panel 與 VCF 大小，載入期間會提示。伺服器啟動時預建索引，超過 5 分鐘於背景重新掃描；登錄、取消登錄與三級分析完成／刪除即更新相關項目。病歷號連結更新直接合併新對照，不重掃 pipeline。可按「更新清單」強制掃描，背景更新失敗時保留上次清單。登錄完成會同步切換主畫面與上方個案搜尋框。登錄時不再同步掃完整 TSV 產生 `vcf_from_tsv.vcf.gz`；至少有一個 HPO term 時才會排入 Exomiser/LIRICAL，若 VCF 尚不存在，背景 job 開始前會自動建立或刷新。
   - HPO/panel 的 in-panel 狀態來自 `pheno_score.tsv` 動態補值，不再寫回大型 `snv_indel.annotated.tsv` 的 `IN_PANEL` 欄。
   - 旁邊的「個案清單」可查看已載入個案、依 `WES` / `WGS` / `TITAN-WGS` 篩選並全文搜尋；表格會摘要目前 active analysis 的 HPO/panel、causative / other SNV、CNV、SV、Mito、疾病與 comment。表格內「刪除」會移除 prefixed 與 legacy metadata/case summary 及 `analyses/` 註冊/報告狀態，保留 00-07 pipeline output、其他衍生檔與 MRN-only phenotype 主檔；完成後該 sample 會回到「載入新個案」清單，重新登錄時依 MRN 恢復 HPO/panel。
   - 主畫面搜尋框與個案清單上方有可複選的 `WES` / `WGS` / `TITAN-WGS` 圓形 filter；每類旁邊的 `only` 可一次只保留該類、反選另外兩類。
3. **看變異卡片** — 個案載入後先顯示 SNV/Indel（分段載入），CNV/SV、Mitochondria、STR 與 PGx 在背景載完後補上：
   - 平台剛開啟讀取索引、個案核心資料載入與新個案登錄期間都會顯示不可誤關閉的「資料載入中」遮罩，避免重複點擊。
   - 載入或重新載入個案時會重設 sample-scoped UI 狀態：SNV/CNV/Mito/STR 分頁回到預設頁籤，主畫面 gene search 輸入與 gene search modal 舊結果會清空。
   - SNV/Indel tier：`1A / 1B / 1C / 2`（互斥）。`1C — Predicted suspect` 保留 ACMG points ≥4，並納入 Core predictors（P-KNN LLR ≥1、AlphaMissense、BayesDel_noAF、Pangolin）及 research predictors（REVEL、SpliceAI）的規劃門檻；predictor 只用於收入 reviewer 候選，不顯示額外 trigger badge，也不修改 ACMG points/class。原本 ClinVar P/LP 0★/conflicting 專屬 tier 已移除，未符合其他 1C 條件者歸入 `2 — Other`。
   - SNV/Indel 卡片的 Score 與各個 in-silico predictor 旁有可 hover/focus 的 `ⓘ`：Score 說明 variant/phenotype 計分公式；predictor 顯示本位點 evidence、PP3/BP4 calibrated threshold 或未校準警語，Reference URL 可直接點開。ClinVar 標題固定為 `ClinVar (2026-07-20)`，內容固定顯示 Nextflow baseline，不放 `ⓘ`；標題旁的外部連結圖示優先用 baseline Variation ID 開啟 NCBI ClinVar，baseline 無紀錄時 fallback 最新版 Variation ID，兩者都沒有時隱藏。只有具臨床意義的 weekly change 才在連結圖示旁放紅色 `↑`／綠色 `↓`，hover 顯示最新版分類、原始 `CLNREVSTAT` review status（含 stars）及最新版日期。ClinVar 與 ACMG 中間有資料時新增 ERepo「classification (derived points)」；點擊後 structured modal 依序比較 Manual、ERepo、GeneBe、In-house，ERepo 顯示 VCEP criteria、Apply 與 ClinGen experts 說明，卡片本身不顯示 panel。顯示順序固定為 P-KNN、AlphaMissense、Pangolin、REVEL、SpliceAI、GPN-MSA、GPN-Star-V/M、ESM1b、VARITY_R、BayesDel、CADD、DANN、MutPred2、VEST4、PhactBoost、PhyloP、GERP、SIFT、LOFTOOL；至少前六項直接顯示，若 ClinVar／ACMG／LitVar2 欄較高，會再顯示實際可容納的項目，其餘收在 More。高度判斷只計 LitVar2 可見內容，並在初次版面或 LitVar2 尺寸穩定後重新校正。GPN-Star V/M 各自使用 GRCh38 SNV 的 `llr_calibrated`，越負代表模型預測越受限制／影響越大；V100 依研究分箱套色，M447 不套色；不沿用 MSA 的 `≤ -7` 門檻。V100 套色是探索性研究提示，不自動改變 tier、ACMG、filter、排序或報告。MSA 與 Star（含 0）同時顯示，Star 固定在 MSA 下方，以單行 `GPN-Star-V/M -7.0/-8.0` 顯示；若 MSA 落在第六項的 More 分界，Star 也直接顯示。MSA 保留原有 `≤ -7` contextual tail 提示；Somatic 維持 MSA。CADD、MutPred2、VEST4 與既有已校準工具依文獻 PP3/BP4 threshold 套色；沒有可靠 cutoff 的 DANN 與非 score 型 LOFTOOL 不套色。
   - ClinVar/ACMG 下方顯示 `LitVar2 (版本日期)`：標題維持純文字；有唯一 logical variant 命中時，旁邊的 `SquareArrowOutUpRight` 外部連結圖示開啟代表 LitVar2 結果頁，`No reference`、`NA` 等其餘狀態則開啟 LitVar2 首頁。前五個 PMID 分別直連 PubMed，超過五篇顯示 `and N others`。本地 SQLite v2 保存完整 PMID/identifier aliases；相同 ClinGen CA，或相同 rsID + gene + normalized HGVS（protein HGVS 統一一／三字母格式）的重複 raw records 會合併，PMID 取聯集去重，卡片只顯示一次並可展開 `Merged from N LitVar2 records` 追查每筆來源。合併後仍有多個真正不同的候選才顯示 `Ambiguous match (N variants)`。v1 SQLite 仍可讀，下一次手動／每月更新會沿用已下載的 bulk 重建 v2，不會重複下載相同壓縮檔；schema/lookup version 納入 per-sample cache fingerprint。三級 post-processing 只查 `is_review_retained()` 的 final-review variants（包含 weekly ClinVar 升／降 P/LP rescue），gene search 與卡片 refresh 使用本地按需查詢；舊個案需重跑三級或按 refresh。全程不呼叫 LitVar2 API，也不影響 tier、ACMG、排序或報告。「輸出 PDF」會在移除外部連結前，先把 PMID 與 `and N others` 轉成可換行純文字並保留 merged summary，避免列印結果只剩逗號。
   - 左側「基本資料／報告／分析」及子區導覽點擊後直接跳到目標高度，不再以 smooth scrolling 快速滑過整頁；窄螢幕仍會在跳轉後自動收合側欄。
   - ClinVar release date 不從檔案 mtime、今天日期或報告常數猜測。三級 pipeline 應在 `03_acmg/{source}.annotation_versions.json` 寫入 `databases.clinvar.release_date`；舊資料也接受 `*.tsv.meta.json`、同目錄 `annotation_versions.json` 或 `08_postprocessing/pipeline_source.json.annotation_versions`。缺 sidecar 時 UI 明確顯示「三級輸出未提供」。
   - Patient phenotype 與 Comment 之間的 Dead zone 卡片會依目前 HPO + panel gene set 顯示 cohort-level dead exons；WES 用 20X，WGS（含 in-house / DRAGEN）用 DRAGEN 10X。主畫面先依 CDS dead percentage 分成 70-100%、50-70%、30-50%、<30% 四個區間，區間內再依 gene 的 pheno score 由高到低排序，最後用 CDS percentage 與 gene name 當 tie-breaker；預設只顯示 CDS ≥50% 的列，可用標題列或區塊底部的小三角形展開全部。Dead zone 列改用淡背景警示色：≥70% rose、50-70% orange、30-50% amber、<30% yellow。
   - SNV/Indel 主畫面直接顯示 `snv_indel.review.tsv` 內的候選點，不再另套 gnomAD AF filter；顯示 filter 預設啟用「疾病相關基因」（內部 `disease_associated`，優先使用 `ngs_panel_deadzone/panel/panel_loose_plus_clinical.hgnc_canonical.txt`，缺檔時 fallback 到 `panel_loose.hgnc_canonical.txt`）與「臨床表現相關基因」（內部 `in_panel`）。兩者後方數字會先套用其餘啟用中的 SNV 顯示條件，再計算目前候選點。其後的 `AF_NCKUH ≥ 0.05 & AC ≥ 50` 預設不勾選：SNV/Indel 與 mtDNA 同時達到兩項門檻時預設隱藏，勾選後才顯示；ClinVar non-conflicting P/LP、有效 ACMG P/LP、reviewer `1/2/C` 會 rescue，mtDNA 另 rescue MITOMAP pathogenic/reported 與手動 P/LP。Homozygous／hemizygous 與同一 recessive gene 第二個 candidate 不 rescue。`VAF < 0.2` 預設不勾選，主畫面預設隱藏低 VAF 或 ref genotype 點位，勾選後才顯示；`impact=MODIFIER` 預設不顯示，可手動勾選展開，但 ClinVar P/LP 點位不受 MODIFIER filter 限制。`IMPACT=LOW` 仍會顯示。Gene search modal 保留自己的 `gnomAD_G_AF < 0.01` filter；CNV/SV 與 gene search modal 不受「疾病相關基因」filter 限制。
   - `03_acmg/*.snv_indel.acmg.tsv` 保持 immutable；`REF/ALT=*` 與非 primary contig 改在 review/index/gene search/VCF consumer 端排除，不再整份改寫 raw TSV。worker 會接受 v3.1-v3.4 的 65 欄 TSV；v3.5 移除 `MANE_ALL`、新增 `STRAND_BIAS`，仍為 65 欄且同一 genomic variant 可有多列 transcript。
   - 主畫面讀取 `08_postprocessing/{LIS_ID}.snv_indel.review.tsv`（舊檔 fallback `snv_indel.review.tsv`）：SNV/Indel 會排除 chrM/MT，WES 先濾 DP < 20，再保留 candidate BED 內且 `GNOMAD_G_AF < 0.01` 或 AF 缺值的位點，並 rescue baseline ClinVar P/LP 及 weekly ClinVar `UP_TO_PLP` / `DOWN_FROM_PLP`。這套最終保留規則由 `snv_review.is_review_retained()` 統一提供給 review materialization、SpliceAI、GeneBe live API fallback 與 LitVar2，避免各 annotation 候選集合漂移。GeneBe、weekly ClinVar comparison、GIAB、院內 AF、MANE、SpliceAI 等 post-processing 差異存於 prefixed `snv_annotations.sqlite`，產生 review、gene search 與 reviewer-marked 補點時才合併；GPN-MSA 以 tabix 補所有 case；Research-only 才另以 Polars 按染色體過濾 GPN-Star V/M Parquet。兩者依完整 `(chrom,pos,ref,alt)` join compact review SNV，不寫 sparse overlay，因此 raw gene search 不帶兩者。完整來源固定為 `03_acmg/*.snv_indel.acmg.tsv`，不再永久保存第二份數 GB 的 `snv_indel.annotated.tsv`。gene index offsets 也指向 03_acmg raw；缺 index 時仍可 bounded-memory 串流搜尋。
   - v3.5 `STRAND_BIAS` 在既有 badge 列顯示：`PASS` 為綠色，`WARN(FS=...,SOR=...)` 為紅色，`.` 為紅色 `Strand bias MANUAL`；tooltip 說明 SNV（FS>60/SOR>3.0）或 indel（FS>200/SOR>10.0）門檻。舊 TSV 沒有此欄時不顯示 badge。它只作 QC 提示，不改 tier、排序、ACMG、filter 或報告。
   - Structured ACMG modal 完整列出 28 個 ACMG/AMP 2015 criteria、說明、ACMG 2015 來源及可用的 ClinGen guidance/PubMed；每項可啟用／停用並調 Supporting、Moderate、Strong、Very strong（BA1 另有 Stand-alone）。PP5/BP6 保留可用，但顯示 ClinGen 建議停用的警語。上方並列 Manual、GeneBe、In-house 的 classification + criteria 與 Apply；Apply 只改 editor，按「儲存並套用」才寫入。
   - Manual ACMG modal 上方各來源（有 ERepo 時也包含 ERepo）的 criteria 摘要一律展開 evidence strength，例如 `PM1_Moderate`、`PP3_Supporting`、`PVS1_Very_strong`；Manual 的 Global reusable 行也使用相同格式。這是顯示層格式化，不改資料庫內的精簡 criteria text、Apply 內容或計分。
   - Manual ACMG 全域 match 只用 `hg38 + normalized chr-pos-ref-alt`，不帶 gene/transcript/condition。每次儲存 append 一筆全域 revision（含 users table 內部 id、username snapshot、來源 sample、時間），同時在該 sample 的 `reports.edits[id].manual_acmg` 留最終快照。`PS2/PM6/PP1/PP4/BS4/BP2/BP5` 標為 case/family-specific（v10.121 起 PM3 可沿用）：完整保留在來源 sample/revision，但 Global Manual Apply 與其他 sample 的自動 overlay 會排除。畫面／報告有效優先序為 per-sample snapshot → global reusable manual current → GeneBe → in-house；其他 sample 已有自己的 snapshot 時不會被新的 global revision 覆蓋。儲存後後端權威重算 ACMG points、classification、variant/total score、1C eligibility、tier 與各區排序；若點位換 tier 或排序位置，前端會切到新 tier，並把同一張卡片捲回原本視野位置。正式分類仍維持五級，主卡片以和 ClinVar 相同的單行字體／高度顯示分類與 points 色塊，旁邊 source 為不套色小字；0–5 points 的 VUS 顯示細分成 `VUS-low`（0–1）、`VUS-mid`（2–3）、`VUS-high`（4–5），low 向右漸綠、high 向右漸紅。Modal 左右固定為 Pathogenic／Benign criteria 淡紅／淡綠欄，兩欄皆依 ACMG 2015 evidence type 順序分組；上下各有同一組「關閉／儲存並套用」按鈕。
   - 與 manual ACMG 分開的 observation registry 只保存各 sample 目前 status 恰為 `1`（Causative）或 `2`（Other）的 SNV；Candidate、`0`、已取消與已刪除 sample 不保留。卡片在 HGVS 下一行的既有 badge 列顯示其他 sample 的 `Observed (N)`，點擊獨立 modal 才列 sample ID、Causative/Other、當時 reviewer 與更新時間，目前 sample 自己不計數。
   - Read support 固定顯示 `DP · AD · VAF`。WGS/TITAN-WGS 總 DP<10 會標紅；WES DP<20 仍直接排除。另以第一個 ALT 的 AD<10 獨立顯示紅色 `Low ALT support`，建議 IGV、必要時 Sanger；AD 缺值不會被誤判。這些警示不改 tier 或 filter。
   - SNV/Indel 卡片標籤列會依 GIAB genome-stratification 標出困難區 badge。`scripts/annotate_giab_strata.py` 在暫存 working TSV 產生 `GIAB_STRATA`，最後壓入 `snv_annotations.sqlite`；BED 與 manifest 放在 `NGS_UI_GIAB_STRAT_DIR`。純 UI 提示，不影響 tier 或報告。
   - SNV/Indel 卡片的 OMIM 外部連結會優先使用 TSV 內 OMIM link / ID；若該變異沒有 OMIM disease/ID 但有 gene symbol，仍會顯示 OMIM 按鈕並連到該 gene 的 OMIM geneMap 搜尋頁，方便確認 OMIM 是否已有更新。
   - SNV/Indel 卡片的疾病清單以最新版 `OMIM.xlsx` 的 `Disease1..16` 為權威來源；每個 slot 依 Excel 原順序保留自己的疾病名稱與 rich description / synopsis，即使多個 slots 共用同一 phenotype MIM 也不互相去重或覆寫。若部署了 `NGS_UI_GENE_DISEASE_DB`，後端會把 GenCC / ClinGen / MONDO association 依 gene 合併進 `disease_associations`：supplemental association 仍用 phenotype MIM、MONDO ID、source disease ID 與 gene-scoped normalized disease name 去重；命中 OMIM slot 時只補 evidence badge，不改 OMIM 文字，同一 phenotype MIM 命中多個 OMIM slots 時 evidence 會附加到全部匹配列，且不再額外重複顯示 supplemental disease。只有完全沒有 OMIM match 的 association 才放在下方補充區。DB 由 `python scripts/update_gene_disease_db.py` 建置：下載 GenCC submissions CSV、ClinGen gene validity CSV、MONDO JSON，建立 `gene_disease.sqlite`、audit `gene_disease.tsv`、`source_manifest.json` 與 `build_report.tsv`；GenCC/ClinGen 只納入 `Limited` 以上，低於 `Limited`、disputed/refuted 等會略過。UI 固定先列 OMIM disease，以稍深灰底顯示，第一筆補充疾病前另有細分隔線；OMIM badge 先排除後才限制最多三個 supplemental badges，避免 evidence 被截掉。補充列目前只在 UI 顯示，不改 DOCX 的 `report_diseases` 選取；OMIM disease 只有單行、沒有下方 description/synopsis 時，summary 後會以小 `*` 提醒 curator 補描述，星號不寫回資料也不進列印輸出。只有 `Disease1..16` 全數為空時，後端才會依序從多行 `OMIM_disease` 合成最多 16 個單行 fallback；已有任一 curator slot 時不補其餘空欄，避免 slot 對應錯位。
   - OMIM 疾病列表的遺傳模式只取各筆 `Disease1..16` 的明確標註；原文是 `()` 或未標註時不顯示遺傳模式，不以基因層級 `Inheritance` 補成 `(AD)` 等模式。
   - OMIM 疾病標記 `SMu`（somatic mutation）時，診斷 DOCX 與平台文字報告的疾病句統一寫「其遺傳模式屬於體細胞變異」；疾病名稱與 Phenotype MIM number 仍照原選取輸出。
   - Secondary findings 從 `snv_indel.review.tsv` 產生，依序包含 ACMG SF、遺傳癌症 v2.0（`WES-I__腫瘤醫學__遺傳癌症 v2.0`，209 genes）、中風相關基因（`WGS__神經科__Stroke`）與 Carrier screening，四者共用 ACMG SF 的規則；需符合 panel gene、ClinVar P/LP 或 SNV tier `1A/1B/1C`、VAF ≥ 0.2、zygosity 非 ref，因此會納入 LOFTEE HC、ACMG points ≥4、P-KNN LLR ≥1 及與主 SNV 卡片相同的其他 predictor 候選。分析區保留全部候選點位；同一 variant 命中多個 panel 時會依各 panel 基因內容分別顯示在每個分類，但所有卡片共用同一筆 variant review state，勾選／取消、ACMG、Comment、transcript 與疾病選取會同步。只有 ClinVar P/LP 預設 ✓；其他 1B/1C 候選預設未勾，報告區只顯示 ✓ 點位。任一所屬 panel 有明確取消即以取消為準，健檢匯出時才將不同 panel 的相同 variant 合併去重。
   - 「匯出健檢報告」只提供 ACMG 疾病風險基因、遺傳癌症 v2.0、中風相關基因、帶因者篩查與藥物基因體學五個選項；ACMG 與 PGx 預設勾選，遺傳癌症、中風與帶因者預設不勾。所選疾病 panel 的點位會先合併去重，再統一分成「第一類：與疾病風險相關之致病性或疑似致病性變異位點」與「第二類：符合帶因者狀態之致病性或疑似致病性變異位點」；AD、X-linked、純 AR 同基因兩個以上變異及純 AR homozygous 變異列第一類，純 AR 單一 heterozygous 變異列第二類。§五「本次檢測基因包括」的 panel 標題不再帶「第一類／第二類」等前綴。附錄另起新頁，「附錄」置中且下方空一行，再依序列出變異位點參考資料、ACMG疾病風險基因與相關疾病簡介（含本節文獻），最後才接完整用藥建議。PGx 主文固定列 21 個 CPIC Level A genes，統一為「基因／檢測項目、Allele 1、Allele 2」三欄，不列表型、用藥建議概覽或藥物建議摘要；一般 star allele／haplotype 與已分相 DPYD 各 allele 分欄，DPYD 多筆未定相 source diplotypes 則跨兩個結果欄完整列出所有 named variants、het/hom 並標示「相位未定」。CFTR Reference 採 JSON label 的 `Reference | Reference`，不輸出重複且過長的 ivacaftor-response 功能名稱。ABCG2／VKORC1 則在第一欄列 rsID＋HGVS，後兩欄列 transcript-oriented base 及 Reference／Variant。HLA-A／HLA-B 分型後另列 `HLA-A*31:01`、`HLA-B*15:02`、`HLA-B*57:01`、`HLA-B*58:01`，這四個篩檢子列的第一欄固定縮排兩格，每條 allele 個別顯示 Positive／Negative，因此同型合子風險型可明確顯示兩個 Positive；附錄仍使用 `pharmcat.report.json` 的 CPIC/FDA 完整建議，不含 CYP3A4 與 IFNL3。
   - 健檢匯出選項各自控制主文、基因清單與附錄。未勾 ACMG SF 不輸出其疾病簡介及文獻；未勾 PGx 不輸出基因型、官方用藥資訊、完整用藥建議，也不保留方法中的藥物基因相位／CYP2D6 說明。空白或無效選項回報錯誤，不自動恢復預設勾選。ACMG SF 清單中的「腫瘤相關基因」使用 `ACMG_SF_v3.3` 中的 28 個基因，來源為 `phenotype_data/custom_panels/ACMG_SF_v3.3.txt`；新增的獨立「遺傳癌症 v2.0」選項則使用與診斷相同的完整 209-gene panel，只有勾選才納入其點位與基因清單，單獨勾選不加入 ACMG 衛教或 PGx。
   - ACMG 衛教附錄採「索引表＋疾病介紹」，依血脂、遺傳性腫瘤、心血管、代謝與內分泌、麻醉及其他疾病分六類，完整涵蓋 ACMG SF v3.3 的 84 個基因、36 個疾病群組。依 2026-09-11 使用者追蹤修訂與註解合併三種瘜肉症（APC、MUTYH、BMPR1A、SMAD4），並更新疾病名稱、遺傳模式、臨床表現與追蹤治療文字。2026-09-14 再依追蹤修訂與 4 則註解簡化疾病及追蹤治療文字，三種心肌疾病統一使用「心肌病變」，結節性硬化症及 RPE65 說明改為白話。各疾病間固定空一行；僅 FH 保留補充說明，文獻標題改為「參考資料」並移除查閱日期說明。同日第三輪修訂將 NF2 中文名稱改為「神經纖維瘤症候群第二型」，參考資料接續排版、不強制另頁；前方共留兩個空白行，標題為 11 pt 粗體（同疾病內文），文獻清單 9 pt、網址 8 pt。索引說明緊接「疾病索引」，中英文疾病標題同段同字級；移除遺傳模式通則、逐疾病來源編號及被刪除的補充說明，保留完整 ACMG、ClinGen、GeneReviews／NCI 文末來源與索引跳轉。勾選 ACMG 即附上完整內容，無可回報位點也會加入；不顯示逐基因檢出狀態。內容維護於 `backend/app/report_content/acmg_sf_v3_3.json`；`python scripts/preview_acmg_sf_appendix.py --output /tmp/acmg-appendix.docx` 可產生不讀取病患資料的預覽。
   - 報告區 Causative / Other / Candidate 卡片依 SNV/Indel、CNV/SV、Mitochondria 排列；Secondary findings 報告區預設只展開 ACMG SF，其餘收合。分析區 Secondary findings 預設只展開 ACMG SF，PGx / PharmCAT 預設展開，其餘 secondary panels 預設收合。
   - 主畫面右側不再顯示「✕ 全部收合」浮動按鈕；分析區塊仍可逐一展開或收合。
   - GeneBe ACMG 第二意見（`GENEBE_ACMG_*` 欄）採 **本機主 DB → 本機 API cache → live API**。post-processing 仍先對整張 TSV 查 `NGS_UI_GENEBE_DB`（預設 `biotools/genebe/genebe_hg38.tsv.gz`）的 `acmg_score/acmg_criteria`；主 DB 的 lazy `genebe_hg38.sqlite` 會依來源檔 signature 自動重建，SQLite 失敗才 fallback single-pass streaming。只有主 DB/API cache 都 miss 且符合最終 review TSV 條件的點才送 API：primary/non-mito、WES DP≥20、baseline ClinVar P/LP 或 weekly ClinVar 升／降 P/LP rescue，否則 `GNOMAD_G_AF` 缺值或 <0.01 且位於 candidate BED；WGS 不設 DP hard floor。API 使用 `GENEBE_USER`、`GENEBE_API_KEY` 與預先部署的 `GENEBE_SIF`；缺設定、timeout 或 batch 失敗只警告，三級分析仍以主 DB／pipeline ACMG 完成。成功結果寫到 `NGS_UI_GENEBE_API_CACHE`，並在 `NGS_UI_GENEBE_API_PENDING_DIR` 產生可匯入正式 DB 的精確 7 欄去重 TSV（`#chr,pos,ref,alt,acmg_classification,acmg_score,acmg_criteria`）及 JSON sidecar；明確 no-result 預設 negative-cache 30 天。完整 working TSV 仍只是既有暫存檔，overlay 建好後由 worker `finally` 刪除，不新增永久大型 SNV 副本。主 DB 部署/更新用 `scripts/deploy_genebe_db.sh`，格式要求見 `docs/genebe_db_requirements.md`。
   - 需要跨批次整併 API success cache 時執行 `python scripts/export_genebe_api_cache.py --out /path/genebe_api_rows.tsv`；輸出仍是相同 7 欄、全域 variant-key 去重及自然座標排序，另附 `.tsv.json` sidecar。正式主 DB 的 merge/publish 維持人工、原子部署流程。
   - SNV tier 只在點開時建立該 tier 的卡片 DOM，避免一次 render 全部卡片。
   - SNV/Indel 與 CNV/SV gene 搜尋支援多個基因，以 `,` 或 `、` 分隔；SNV 搜尋由 `/api/samples/{id}/snv-search` 查完整原始 TSV，不受 review TSV 限制。三級分析結尾會預建 `snv_gene_index.sqlite`（gene → raw TSV byte offsets），所以 WGS gene search 不需在載入個案時掃 1–2GB raw TSV；舊樣本若缺 index 才 fallback 到 raw TSV parse。modal 預設勾選 `gnomAD_G_AF < 0.01`，取消後才顯示全部搜尋結果。SNV adapter 會把同一 genomic variant 的多 transcript TSV rows 合併成一張卡，預設顯示 consequence 較嚴重者（同嚴重度時 MANE 優先）；卡片 HGVS 優先用 post-processing 補上的 RefSeq transcript，沒有 RefSeq 時才用 Ensembl。HGVS 旁的小三角可切換 transcript，選擇會寫入 reviewer edits，DOCX、PDF 卡片與個案清單摘要使用同一個 transcript。
   - 展開 SNV/Indel 卡片的 `Transcripts` 表格後，也可直接點選任一 transcript 列切換顯示；目前使用的列會以藍底與「目前顯示」標記。表格列與 HGVS 旁的小三角共用 `selected_transcript_key`，因此重新載入與報告輸出都會保留選擇；每個 option 另保留自己的 `disease_associated`，報告區的疾病相關基因警示依選定 transcript 的 gene 判斷，不再沿用預設 transcript。`BEST_CONSEQUENCE` type 使用紫色 badge，與其他 transcript type 樣式一致。
   - SNV/Indel 卡片的 `1000G EAS` 位於最右側 AF 欄，固定排在 `AF`、`AF_eas`、`AF_nckuh` 後作為第四列；此列預設隱藏，按 `More` 才顯示，不在卡片下方另起一列。
   - SNV/Indel 卡片的 Zygosity 統一顯示為 `het`／`hom`／`hemi`；`hom` 與 `hemi` 使用和 Likely pathogenic 相同的淺紅底，並相容來源資料的 `homozygous`／`hemizygous` 長寫法。這是主畫面視覺提醒，不改 tier、filter、ACMG 或報告內容。
   - Variant 狀態用 `1 / 2 / C / 0` 圓形按鈕；`C` 與 `0` 可並存，`1` 或 `2` 會反選其他狀態；再次點擊已選項目可清空狀態。同一個 variant 在分析區、報告區與搜尋 modal 的按鈕會同步上色。
   - Variant 卡片保留 OMIM `Disease1..16` 完整內容；「個案清單」中的疾病摘要才截到第一個可辨識的遺傳模式括號（例如 `(AD)`、`(AR)`）為止。
   - SNV/Indel、Mitochondria 與 CNV/SV 卡片有 `IGV` 按鈕；基本資料的性別下方另有「☑ 已確認」核取方塊與「確認 SRY」按鈕。SRY 會沿用同一個 modal 開啟 hg19/hg38 對應區域，初始只載入當前 sample，仍可手動加入 sibling，coverage data range 固定 `0-100`；勾選確認狀態會寫進 reviewer metadata。一般 modal 標題會顯示 sample、padded locus、variant 註解與原始座標；alignment 預設用 squished 模式，`visibilityWindow=5 Mb`，SNV/Indel 與 Mito track height 固定 300，CNV/SV track height 150。SNV/Indel 與 Mito 顯示前後 100bp，CNV/SV 顯示前後各 50% flanking area（v10.126 起，原 20%；SRY 仍 20%），不再為了讓 reads 直接出現而縮小 padding。IGV 另以 ROI 標出實際 CNV/SV 區間。CNV/SV（v10.124 起）整段先顯示 pipeline 已產生的 copy-number coverage 曲線（log2，0 為正常）：DRAGEN 讀 `<run>/other/{ID}/germline_seq/{ID}.tn.bw`（bigWig，igv.js 以 range request 直接讀；log2）與 `{ID}.seg.called`（分段；`Segment_Mean` 是線性比值、正常 1，換算 log2 後顯示，v10.125 起不用同值的 `seg.bw`），NCKUH WGS 讀 `05_cnv_sv/{ID}.aligned.sorted.{cnr,cns}`（CNVkit；只畫 log2，不用兩個 `call.cns` 的拷貝數），NCKUH WES 讀 `05_cnv_sv/{ID}.denoisedCR.tsv`（GATK linear copy ratio，以個案體染色體中位數換算 log2），另可勾選 `03_alignment_qc/{ID}.regions.bed.gz`（mosdepth 原始深度；WGS 預設不顯示，WES 預設顯示，各樣本共用同一縱軸刻度）；文字檔由 `/api/igv/cnv-data` 一次回傳一條染色體。BAF（v10.126 起，兩個 pipeline 都有）由個案 SNV VCF（DRAGEN `<run>/vcf.gz/{ID}.hard-filtered.vcf.gz`、NCKUH `04_snv_indel/{ID}.ensemble.fixed.vcf.gz`，需有 .tbi/.csi）以 bcftools 取 PASS 雙等位 SNV 的 AD 計算（深度 ≥10；NCKUH 多樣本欄取深度較大者），`/api/igv/baf-data` 回傳兩軌：「BAF（對折）」＝0.5＋|BAF−0.5|（異合子約 0.5、同型合子約 1；缺失或 LOH 只剩上緣），「異合子比例」＝每 10 個（WGS 密度時 50 個）連續位點中 0.2–0.8 的比例（正常約 0.5，缺失、LOH 與男性 chrX 約 0）；不再使用 DRAGEN `baf.bw`（縮小檢視時平均會把上下兩條帶混在一起）。CNV/SV 一律不使用 autoscale group（igv.js 的 autoscale group 會無視 visibility window 載入畫面內全部 reads，是大 CNV 讓 Chrome out of memory 的主因）；reads 載入範圍 WGS 200 kb、WES 5 Mb（v10.136 起 WES 的 CNV 預設只顯示 copy ratio 與 mosdepth 深度：不顯示 BAF 兩軌，reads 預設不載入，勾選「顯示 reads」才載入；v10.137 起軌道由上而下為各樣本 mosdepth → 各樣本 copy ratio →（WGS）BAF → reads，WES 預設帶入本人與 2 個比對樣本的 BAM，勾選「顯示 reads」後只顯示各樣本 read coverage（高度 50、同一刻度，取畫面內 mosdepth 最高深度 × 1.5 取整）），並提供「左斷點／右斷點／整段」按鈕。同 batch sibling 預設只加 coverage，BAM 改手動加入（WGS；WES 自 v10.137 起預設也加入 sibling BAM）。比對樣本（SNV/Indel、Mito、CNV/SV 皆同）取同一 run／batch 內號碼最接近的 2 個（`26G00203` → `26G00202`、`26G00204`；只比相同前綴，字尾如 R、_2 不計），chrX／chrY 的變異同性別優先（ploidy 核型 → 登錄性別），下拉選單依同順序排列並標示男／女。先確認 primary BAM 與同 batch sibling tracks，再按「載入 IGV」；若 UI sample ID 帶 `-dragen` / `-nckuh` / legacy `-inhouse` / `-WES` / `-WGS`，BAM 查詢可 fallback 到去 suffix 的原始 sample ID。DRAGEN 來源會在 raw Novaseq root 或 `/home/datalake_Intermediate/n102968` 測試 root 找 `<run>/bam/{sample}.bam` 並排除 `{sample}.repeats.bam`；in-house 來源維持找 Nextflow output 的 `02_alignment`。若自動搜尋不適用，可按「其他路徑」從下拉選擇 DRAGEN run 或 in-house batch，列出該 run/batch 可用 BAM 後按「+ 加入」，選定 BAM 會成為原個案後方的比較 track；可繼續從其他資料夾加入，重複 BAM 不會加入。BAM range request 與 hg38 FASTA 都由後端在內網 proxy。
   - CNV：`CNV-1A`（Clinical）、`CNV-1B`（Pathogenic）；SV：`SV-2A / SV-2B`。同一事件若已出現在 Clinical，對應的 Pathogenic 分頁不再重複顯示；此規則只影響主畫面呈現，不改後端分類、ACMG、判讀狀態或報告選取。CNV/SV 分析區依影響類型及臨床優先順序排序，報告區依 `max_pheno_score + scaled AnnotSV ranking score` 由高到低排序；Clinical／Pathogenic 基因表預設顯示所有 phenotype 相關基因，不足五筆時以無關基因補足，優先顯示有 OMIM 疾病者；其餘基因可展開查看。
   - DRAGEN CNV post-processing（policy v2）只用同一 source sample 的 `cnv_sv.vcf.gz` 作為事件與品質來源：擷取 `SVTYPE=CNV`、ALT DEL/DUP、`SVCLAIM=D/DJ`，保留整合後 PASS；另以 Rule B 保留僅 `cnvLength`／`cnvQual` 的 DJ 事件，要求明確斷點連結、同染色體同類型、支持 SV 與 FT（若有）PASS、GT 有 alt 且不衝突、單筆 SV 與 CNV 雙向重疊 ≥50%。不讀原始 `cnv.vcf.gz` 或 raw SV；原始品質不再否決整合後 PASS。全部保留事件依整合後座標重新 AnnotSV，寫入 `08_postprocessing/{LIS_ID}.cnv.review.tsv`，不混入 06 舊註解。可選 `--base-tsv` 只沿用舊事件 ID，缺此檔亦可執行；新事件沿用以 OrigCnvPos/End（缺值用 POS/END）建立的穩定 ID。`cnv_rescue.json` v2 記整合來源 hash、PASS／B 計數與證據；新卡片只呈現整合後資訊，B 不改寫成 PASS。零事件產生空 review，缺整合檔才整個樣本 fallback 既有來源；不新增 rescued-only 註解檔，舊檔由 managed promotion 清理。in-house／SV 頁的註解來源不變；DRAGEN WES 也須有合格整合檔才能使用。舊個案需重新執行 CNV post-processing／三級分析，重新整理頁面不會重算 AnnotSV。
   - 同來源、同染色體、同為 deletion 或同為 duplication 的 CNV/SV，只要相鄰 gap ≤ `250 kb`，或邊界交疊同時 ≤ `10 kb` 且 ≤ 較短片段的 `10%`，就會預設自動整合；比例只用來避免短 CNV 的主要部分互相重疊時被誤當成相鄰片段，不作致病性判斷。copy number 差異不再阻擋視覺整合，原始片段仍可展開查看各自 CN。UI、DOCX 與個案清單改用合併後 parent；parent 會取代最佳原始 segment 的位置，不會掉到 tier 最後。前端會依 sample payload 快取整合結果，避免卡片 render 時反覆重建 parent。
   - Mitochondria：`MITO-1`（ClinVar P/LP 或 MITOMAP confirmed/pathogenic）、`MITO-2`（rare / reported mtDNA variant）、`MITO-3`（other variant）— 若來源 TSV 有 `FILTER` 欄，只列 `FILTER=PASS`；v3.2 `04_mito/{sample}.mito.tsv` 沒有 `FILTER` 時不顯示 Filter 欄。MITOMAP 欄位只在後端分類使用，卡片不顯示 MITOMAP；Disease 改用 `CLINVAR_DN` 依 `&` 拆成 checkbox，勾選者才進 DOCX。卡片第三行並列 `AF_gnomAD` 與本院 `AF_nckuh`；後者從 sites VCF 的 indexed chrM slice 顯示 `AF (carrier AC / callable mito AN; homoplasmic/heteroplasmic carrier 數)`，只供辨識院內常見/重現變異，不影響 tier 或 ACMG。分析區共用 `AF_NCKUH ≥ 0.05 & AC ≥ 50` 開關，符合門檻且未被已知致病／reviewer 狀態 rescue 的 mtDNA 卡片預設隱藏。
   - STR：`STR-P`（pathogenic）、`STR-I`（intermediate / borderline）、`STR-N`（normal / no_threshold）— 讀取 pipeline `05_str/{sample}.str.tsv` 複製出的 `str.tsv`，顯示 STRchive locus、疾病、遺傳模式、repeat count、confidence interval、depth 與 benign/intermediate/pathogenic threshold。
   - PGx / PharmCAT：以精簡後的 `pharmcat.report.json` 為主，後端直接共用健檢 DOCX 規則產生固定 CPIC Level A genes 的畫面資料。報告區顯示用藥建議概覽、藥物摘要及基因型/表型表；分析區顯示六類完整概覽、完整 CPIC/FDA 建議，以及每個 gene 的相關藥物、建議與 allele/variant evidence。generic fallback 以較清楚的「其他用藥建議（參考完整建議與最新藥品仿單）」呈現；相關 JSON 藥物與 MT-RNR1 TSV 補充藥物依藥名去重並只進一個主要分類，明確處置優先，其餘才進「不需調整／無明確調整建議」。藥物建議摘要直接沿用概覽 drug group 已選出的 primary action/source，不會針對摘要來源重新分類。基因名稱維持黑字、diplotype/allele 用淡紫底膠囊，只有需注意 phenotype 顯示紅字；逐 gene 建議拿掉重複的基因／表型欄，需調整藥物排在不需調整之前。normal/uncertain 等仍列相關藥物但標示不需調整。PharmCAT object message 不顯示，MT-RNR1 raw `Unknown` allele placeholder 也隱藏；variant evidence 的 star allele 長清單預設收合，欄名 hover tooltip 說明這是可參與定義的清單而不是病人同時帶有全部 allele。pipeline `07_pgx/{sample}.pgx.tsv` 只在 MT-RNR1 的 JSON 為 Unknown/No Result 時補基因型、風險與藥物範圍，不再決定其他 gene 的主畫面範圍。
   - DRAGEN 依原始 hard-filtered VCF basename 從同層精確尋找 `*.ploidy.vcf.gz`；NCKUH 則從 `04_snv_indel/{source}.ensemble.fixed.vcf.gz` 的 sibling `03_alignment_qc/{source}.ploidy.vcf.gz` 尋找。VCF 複製到 `08_postprocessing/{LIS_ID}.ploidy.vcf.gz`；`ploidy_qc.txt` 也複製成 `{LIS_ID}.ploidy_qc.txt` 留待未來使用，但目前 UI/報告不讀。性別欄顯示可點擊的 `ploidy VCF: {estimated karyotype}`，有訊號時換行逐筆列出 `chrY gain signal` 等染色體與劑量方向。modal 顯示 chromosome dosage 結論、estimated karyotype／病歷性別核對、需要複核的染色體與折疊的完整原始數值。DRAGEN 以 `<DEL>/<DUP>` 作 dosage call，PASS 與 LowQual 分開顯示；NCKUH 以 `SUSPECT` 作 signal，方向依 NDC 判斷。DRAGEN 未原生提供 RATIO 時，UI 以 `DC / autosomeDepthOfCoverage` 顯示 derived ratio。NCKUH 若僅有單筆 chrX 或 chrY 的 `SUSPECT`、且 estimated karyotype 為 XX／XY，基本資料與 modal 使用黃色待複核，原始訊號仍列在表格；非典型核型、多筆或體染色體 signal、DRAGEN 明確 dosage call 仍顯示紅色。沒有 signal 時，病歷性別空白/U 或與 XX/XY 不符顯示黃色，M↔XY、F↔XX 顯示綠色。此優先級只改畫面提醒，不將全染色體平均深度當成 XYY 確診，也不更動 CNV/SV finding 與報告邏輯。
   - ploidy VCF 的 chr1–22 明確 gain/loss 在 CNV/SV 區另有「Ploidy VCF」卡片，可標記 `1/2/C` 並選入報告；NCKUH 僅收 `SUSPECT`，一般非 PASS QC 不建立 finding。卡片採 CNV 樣式顯示紅色 Trisomy／Monosomy、GRCh38 參考染色體範圍、NDC、FILTER、來源，並提供五級套色的人工 ACMG 分類及 Disease／Comment 自由輸入。分析區和報告區的同一 finding 共用並即時同步這三欄，變更後沿用 1.5 秒自動儲存。診斷 DOCX 維持原本第一／二類標題，三欄表格列類別、染色體與拷貝數 `3`／`1`；第一點僅列「此為第 N 號染色體三體／單體，與 Disease 相關。」（空白 Disease 省略後半句），不列 NDC、FILTER、Ploidy VCF 或獨立 ploidy 參考段落。參考染色體範圍不是實測斷點，也不由 NDC 自動判定 ACMG 或鑲嵌比例。重跑後證據改變或訊號消失時會提示清除舊標記，並阻止帶舊標記匯出診斷 DOCX/PDF。已有 ploidy VCF 的個案更新服務並重新載入即可使用，不需重跑三級。
   - 診斷 DOCX 內標為第二類的 SNV/Indel 與 CNV/SV，即使 ACMG 為 Pathogenic／Likely pathogenic，第二點仍使用「無法完全解釋受檢者全部之臨床症狀，其臨床意義須由醫師配合其他相關資料進行最佳綜合判斷。」
   - 健檢 DOCX：ACMG SF 維持既有 ASCII 變異表格，表格內 ACMG/AMP 分級保留英文；表後依 AD、AR、X-linked、zygosity、同基因回報變異數及性染色體組成自動產生中文結果意義與建議。性染色體組成優先讀取已複製的 `ploidy.vcf.gz` 之 `estimatedSexKaryotype`，其次使用 EMR 性別，無資料時採中性文字。AR 單一 heterozygous 變異會寫明「本次僅檢出一個符合報告條件之變異，檢測結果符合帶因者狀態」；AR 多變異會寫明兩變異相位尚未確認，建議進行家族成員檢測以釐清是否位於不同等位基因，方能判斷是否符合體染色體隱性疾病之雙等位基因致病型態。建議句使用「遺傳諮詢或門診相關專科」。X-linked 女性單一變異採可能受 X 染色體失活型態及疾病表現範圍影響的保守文字。WGS 健檢報告平均深度為 27X；方法限制在 CNV 未涵蓋範圍後新增短讀長 WGS 可能偵測疏漏，以及非長讀長造成藥物基因 phasing／haplotype 不確定性兩點，後續 CYP2D6 專一 CNV、粒線體與報告聲明順延為第 7–9 點；診斷報告的 WGS 深度仍為 30X 且不受影響。PGx 報告與主畫面共用同一套後端 presenter；健檢 DOCX 主文使用獨立 `health_genotype_rows`，只輸出固定 21-gene 的「基因／檢測項目、Allele 1、Allele 2」表格與官方查詢連結，不輸出表型、用藥概覽、藥物摘要或動態藥物數量敘述。一般 star allele／haplotype、已分相 DPYD 與 HLA 完整分型逐 allele 分欄；DPYD 多筆未定相結果跨兩個 allele 欄列出全部變異與 het/hom，明示「相位未定」且不假造 cis/trans。CFTR Reference 顯示為 `Reference | Reference`。ABCG2 顯示 `rs2231142 (c.421C>A)`、VKORC1 顯示 `rs9923231 (c.-1639G>A)`，後兩欄統一列 transcript-oriented base 與 Reference／Variant。HLA 另緊接列出 `HLA-A*31:01`、`HLA-B*15:02`、`HLA-B*57:01`、`HLA-B*58:01` 的逐 allele Positive／Negative，四個篩檢子列的第一欄縮排兩格；同型合子風險型顯示 `Positive | Positive`，aggregate positive 在缺少完整分型時不推定兩個 copies，無可判讀結果顯示 `No Result`。MT-RNR1 的 Allele 2 固定為 `N/A`，G6PD 來源只有單一 allele 時亦用 `N/A`，避免複製成假性雙套結果。完整 CPIC/FDA 建議仍依藥物 A-Z 置於附錄，同一藥物只列一次且 CPIC/FDA 來源放在建議句尾括號；只有 MT-RNR1 在 JSON 無有效結果時可由 TSV 補值。IFNL3 不會出現在 PGx 主文、附錄或基因清單，標題與參考依據不列 FDA。
   - 健檢 ACMG SF 的附錄參考資料順序跟上方點位顯示順序一致；同一基因多位點在表格合併時，參考資料也連續列出。
   - ROH 一律只在三級 staging 的 `08_postprocessing` 處理，不修改既有 `00`–`07`。in-house 先找二級 `08_roh/{source}.HomRegions.tsv` 並優先使用；缺檔且勾 Research-only 時，才以 `04_snv_indel/{source}.haplotypecaller.vcf.gz` 和 AutoMap 1.3 container 補跑，補跑失敗會留下 warning 並退回 `{source}.roh.txt`；未勾 Research-only 直接使用 BCFtools。DRAGEN 固定精確讀 `<run>/other/{source}/germline_seq/{source}.roh.bed` 與 metrics，不使用 AutoMap。三種來源都轉成 0-based half-open 的 prefixed `roh_regions.tsv`，UI 以 1-based inclusive 顯示；SNV 的 `In ROH` 由預設可信區段動態 join。預設門檻為 AutoMap 原生 ≥1 Mb、BCFtools ≥1 Mb/markers ≥25/Q ≥20、DRAGEN large ROH ≥3 Mb；畫面仍可查看全部與其他長度門檻，且 DRAGEN 的 `0.070` 顯示為 `0.070%`，不解讀成 7%。

4. **標記與判讀** — 在每個變異上標 causative / candidate / other、用 structured modal 編輯 ACMG criteria/strength、寫 comment。SNV/Indel ACMG 優先序為 per-sample manual snapshot → global manual current → GeneBe → pipeline `ACMG_CLASS`；sample reviewer state 存在 `{LIS}/08_postprocessing/{LIS}.sample_metadata.json`（舊個案仍可寫 legacy 名稱），global revision/observation registry 存在 `NGS_UI_MANUAL_ACMG_DB`。開啟個案清單或匯出 DOCX 前會先 flush 尚未完成的自動儲存。

PGx 原始輸出可用唯讀工具批次稽核 JSON／TSV coverage、固定 21-gene 表格 projection、實際 allele 組合、HLA risk allele copy 狀態、No Result，以及 DPYD 多筆 source diplotypes／未定相 variant calls；工具只把稽核檔寫到指定的 output directory：

```bash
python3 scripts/audit_pgx_report_inputs.py \
  --root /home/datalake_Intermediate/pipeline/tertiary_output \
  --prefix 26T \
  --output-dir /tmp/pgx-audit-26T
```

SNV/Indel 卡片的 ESM1b 依 ClinGen SVI 校準區間上色；ESM1b 分數越低越偏致病，多 transcript TSV 會取最低分作為 worst case。
5. **匯出報告** — 「匯出診斷報告」下載 `GET /api/samples/{LIS}/report.docx`；DOCX 依序輸出第一類、第二類、固定建議文字，再集中列出各 variant 的參考資料。同一類別內的同基因 SNV/Indel 會合併為一個標題與一張多列表格，重複疾病說明只列一次；若各點 ACMG 分級不同，表後中文說明會同時列出所有分級，例如「致病性及疑似致病性」。SNV/Indel 勾選多筆 OMIM disease 時，診斷 DOCX、臨床 TXT 與列印 PDF 會依 `Disease1..16` 順序完整輸出所有勾選疾病名稱及 Phenotype MIM number，兩者均以「、」連接；不同 disease 共用 MIM 時仍保留每一筆，沒有勾選時 fallback 第一筆疾病。第一類沒有結果時固定輸出「未找到與臨床症狀相關基因之已知致病性變異位點。」CNV/SV gene 表的 Phenotype 優先使用 `OMIM.xlsx`，每個 OMIM disease 與已知致病區域重疊 disease 都可勾選；DOCX 在原本 Disease 位置輸出「OMIM 勾選＋致病區域勾選＋自由文字」的去重聯集，以「、」連接且不增加段落。多基因或無 OMIM gene 的片段仍把這個聯集接在第 1 點位置描述。未涵蓋 OMIM 疾病相關基因時不再列出一般基因清單。SNV/Indel 會帶 TSV 的 `RS_ID`，RS ID 欄會預留尾端空格；ClinVar 欄也預留尾端空格，避免 `conflicting classifications` 與 ACMG 欄黏在一起；全形破折號按兩個顯示欄寬計算，避免後方多出一格。SNV transcript header 若有 RefSeq 對到 Ensembl，會顯示 `GENE (ENST...; NM_...)`，沒有 RefSeq 則只顯示 Ensembl；SNV/Indel 與 Mito 核苷酸欄每行最多 13 字元且蛋白質括號另起一行。§五.4 grouped gene list 的 HPO/panel 區塊之間會留空行，且只列 expanded reportable disease-associated genes；WES/WGS DOCX 都不輸出 dead-zone exon 標註，dead-zone 僅保留在主畫面與 phenotype 工具查詢。主畫面 Dead zone 卡片預設收合，樣式與 Genetic counseling／Clinical presentation 相同。旁邊的「輸出 PDF」會開啟列印視窗，輸出報告區的 causative / other / candidate 卡片摘要與本次檢測基因清單；PDF 與 DOCX 一樣會先詢問基因清單要按 HPO/panel 分組或全部合併去重，並在按下輸出時才呼叫 `/api/samples/{id}/report-gene-list` 載入基因清單。列印版會略過 comment、More、Secondary findings；SNV/Indel 的 ACMG 與 ERepo 結果保留分類、分數及來源，CNV/SV 保留已知致病／良性區域重疊完整明細，每張 CNV/SV 卡片的基因表最多列五筆。 變異卡片的彩色 badge 與分類底色會預設列印，不需另外勾選瀏覽器的「背景圖形」。

WES 診斷 DOCX 的單一基因 CNV 會依 AnnotSV breakpoint 與 exon count 列出受影響的 Exon 範圍，斷點位於 exon 內時標示「部分 Exon」；多基因 CNV 與所有 WGS 報告維持原位置描述。CNV 的 ACMG 中文說明使用「變異」而不寫「變異位點」，WES breakpoint 限制句的 `Intron` 後直接接全形逗號。

CNV/SV Phenotype 的 OMIM 疾病使用透明底與細分隔樣式，每個基因預設顯示前 2 筆；已知致病區域重疊每組預設顯示前 5 筆。超過上限時顯示帶剩餘數量的展開／收合按鈕，不影響疾病勾選與報告內容。

診斷 DOCX 的 §五.4「本次檢測基因包括」以冒號結尾；選「合併去重」時先以四個半形空格縮排列出全部 HPO 與 panel 短名稱（panel 不帶 WES-I／WES-II／WGS 及科別前綴），下一行再以相同縮排列出合併去重後的 gene list。選「依 HPO/panel 分組」時，每組名稱與 gene list 也都固定縮排四格，組與組之間留一個空白行。綜合說明中若第一類有結果而第二類沒有，第一類列點後只留一個空白行再列第二類，第二類陰性句後再留一行接家族檢測建議；若第一、二類皆無結果，則不列兩個類別標題，改輸出「在非特定（全部 HPO／panel 短名稱）檢驗套組中未找到已知致病性位點」、持續追蹤建議及固定兩句參考說明。診斷與健檢 DOCX 的族群資料庫固定分兩行：`     b. 族群資料庫: dbSNP (v150)、1000 Genomes (popfreq_max_20150413)、` 使用 5 個前置半形空格，下一行 `                    gnomAD (v4.1 genome)` 使用 20 個前置半形空格。「輸出 PDF」只將變異卡片區縮放到 80%，五欄會分配較多空間給 in-silico predictor，且 predictor 內容必要時換行，不得跨入或擠出 AF 欄；標題與基因清單維持原尺寸。

二級分析 FASTQ discovery index 由 `ngs-ui-secondary-index-update.timer` 每天台北時間 02:00 自動更新；人工「更新索引」、首次建立與 24 小時 stale fallback 保留，排程與 UI 共用 `secondary_analysis.refresh_index()`，並以跨程序 file lock 避免並行寫入。

**WES 二級分析 QC summary（v9.15／腳本 v1.1.0）**：UI 產生的 DGX2 指令會先檢查 QC 執行環境，Nextflow 成功後在 DGX2 從 BAM 計算 QC，於 `<batch>/pipeline_info/report_summary.csv` 產生固定八欄摘要。Total reads ≥30M、Mapping ≥95%、On target ≥40%、Mean depth ≥50X、Uniformity ≥90%；Duplicated rate 僅列出。Mean depth／Uniformity 共用舊深度規則：MQ/BQ ≥0、排除 duplicate、paired overlap 各計一次、含 target 0X；target 沿用 pipeline 的 hg38 `params.wes_targets`。CSV 保留原八欄，不另存品質篩選後的參考深度；新版腳本會使舊方法快取自動失效，補算時更新原報表。需先將 repository 的 `scripts/secondary_qc_report.py` 上傳到 DGX2 `${PIPELINE_CODE}/scripts/secondary_qc_report.py`，再更新 UI 並重新產生指令。樣本未達標為 FAIL，計算失敗為 ERROR；`DONE` 不代表全批樣本 QC 通過。WGS 保留原流程。腳本 v1.2.0 起預設同時處理 4 個樣本（`--jobs`），同一樣本的三次 Samtools 讀取同時進行，數值不變。部署、完整定義與舊批次補算見 [WES QC summary](docs/ops/SECONDARY_QC_REPORT.md)。

二級分析 modal 由右上角「二級分析」開啟，後端掃描 WES roots（NextSeq2000 與 Reanalysis）與 WGS Novaseq FASTQ，提供 WES/WGS 兩個 typeahead 搜尋框、更新索引、批次清單與「加入同批全部樣本」。WGS 下拉選單依主 sample 聚合顯示，每個 sample 註明 lane 數與 FASTQ 檔案數；只收 `*_S*_L00*_R[12]_001.fastq.gz`，不使用同資料夾內的 merged FASTQ。建立 samplesheet 時，後端會把每個 WGS sample 展開成每 lane 一列並寫入 `lane` 欄，交由 FASTP 分 lane QC、FQ2BAM 合併；WES 的掃描、顯示與 samplesheet 行為不變。按「建立 sample sheet」後會先在 `NGS_UI_SECONDARY_SAMPLESHEET_STAGING_ROOT/<batch_name>/samplesheet.csv` 寫出 CSV；DGM `/home/datalake_Raw/...` 會映射到 DGX2 `NGS_UI_SECONDARY_DGX_RAW_ROOT/...`（預設 `/datalake_Raw/datalake_Raw/...`），已經位於 `/datalake_Raw/...` 的路徑不重寫。產生的 tmux launch block 會在 source DGX2 環境後設定 `umask 0002`，再由 runner 建立 `OUT_DIR`、`LAUNCH_DIR`、`WORK_DIR` 並複製 staged samplesheet，讓同屬 `dgm_nckuh` 的使用者可共同管理新建的 Nextflow work tree；共享 root `/raid/DGM/work` 應設定為 group `dgm_nckuh`、mode `2775`。Nextflow 結束或失敗時會複製 `${LAUNCH_DIR}/.nextflow.log` 到 `${OUT_DIR}/nextflow.log`，並保留 tmux pane 不自動關閉，方便確認最後狀態。產生的 Nextflow 指令依 seq type 分流：WES 使用 `dgx` profile，WGS 使用 `dgx_single` profile；WES 另加 `--run_gcnv true`，WES/WGS 都預設加入 `--run_manta`、`--run_expansionhunter`、`--run_automap`，讓二級分析直接產出三個模組的結果。Reanalysis FASTQ 也直接指向原始 `*.R1/R2.clean.fastq.gz`，不再複製或建立 symlink；只改 samplesheet 的 `sample` 欄。因 NGS-UI 跑在 DGM，不能直接清 DGX2；modal 的「顯示 DGX2 清理指令」會依 `NGS_UI_SECONDARY_DGX_WORK_ROOT`（預設 `/raid/DGM/work`）產生 guarded shell script，必須複製到 DGX2 terminal 執行。新版 script 按批次清理，使用中的批次與仍被輸出連結引用的暫存會跳過；逐項回報已清理、保留原因及失敗。啟動腳本從 Nextflow 前到後續 QC／Log 複製完成持有保護鎖，互動 tmux pane 保留不影響釋放；啟動與清理共用鎖，避免檢查後才啟動的空窗。遇到舊版／手動 Nextflow 或無法確認狀態時保守保留。更新後請重新產生啟動與清理指令；不需另外上傳 guard。「複製」會直接寫入剪貼簿，plain-HTTP intranet 自動使用隱藏文字框 fallback，不再跳出手動複製視窗。已清理批次無法沿用原暫存續跑，跳過的批次保留。詳 [安全清理說明](docs/ops/NEXTFLOW_WORK_CLEANUP.md)。

三級分析 modal 的 in-house 與 DRAGEN VCF 各自使用單一 typeahead；Sample ID 列在「加入批次」左側另有「加入同目錄全部檢體」，會把 DRAGEN 同一 run/input 目錄或 NCKUH 同一上層 batch 目錄的檢體依預設 `{source}-dragen` / `{source}-nckuh` ID 一次加入，並沿用來源限制與 sample/path 去重。兩者共用的 discovery index 由 `ngs-ui-tertiary-index-update.timer` 每天台北時間 02:00 自動更新，人工「更新索引」與 24 小時 stale fallback 仍保留，跨程序刷新會用 file lock 避免同時寫入。PGx 和「更新索引」之間的「更新 LitVar2」會啟動 detached worker，背景下載官方 bulk（壓縮檔約 1.8 GB）並重建本地 SQLite；新資料先驗證再原子切換，失敗繼續使用舊版，modal 會顯示進度、版本與錯誤。每次送出三級分析都會啟動 Nextflow `-resume`，不再由 UI 依正式資料夾中的檔案決定是否略過；DRAGEN 與 NCKUH 各自固定使用一條共享 launch/session/work lineage，因此同一 sample 即使前後放在不同 batch，只要 Nextflow 判定 task 的 input、script、container 與其他 hash 條件相同，就能沿用 cache，條件改變的 task 則自行重跑。同一 pipeline 類型一次只允許一個 Nextflow process 開啟共享 cache；後送 job 會停在 `waiting-nextflow-cache`，DRAGEN 與 NCKUH 彼此不互鎖，Nextflow 結束後的驗證與 post-processing 也可繼續並行。共享 lineage 第一次建立時會從舊 launch contexts 選擇與本次 sample 重疊最多的可用 session 承接；不同 session ID 的舊 cache 無法合併，未承接到的 task 會由 Nextflow 正常重算並逐步累積到共享 lineage。相同 UI/source sample 正在執行時，重複送出仍會回 HTTP 409。

Nextflow 的 `--out_dir` 指向 job-private `.staging/{job_id}/`，不直接覆寫正式個案。結束後先驗證該 source sample 的 `00_prepare`–`06_cnv_sv` 目錄以及 82 欄 v3.8 SNV、Mito、STR、CNV、SV 產物；SNV 必須包含 `HAPLOID_HET`，所有欄位依名稱解析（不寫死 `ACMG_CLASS` 欄號），並核對 `DBNSFP_VERSION`。`CALLERS=NONE` 會在所有 GUI raw-row consumer 再防禦性排除；男性 chrX 非 PAR 的 `HAPLOID_HET` 則保留並在卡片顯示人工複核警示。有勾 PGx 時再要求 `07_pgx` 與 PGx/PharmCAT 產物。`Research-only` 勾選時 Nextflow 加 `--academic_dbnsfp true`（5.3a），否則維持 4.9c；同一 checkbox 也控制 post-processing 是否補 SpliceAI 與 GPN-Star。每次 Nextflow 成功、失敗或終止時，worker 會在釋放同模式 shared cache lock 前，把 shared launch 的 `.nextflow.log` 原子快照到該 job 目錄，避免後續 batch 輪替 log；三級分析清單的「查看 Log」顯示完整 NGS-UI `log.txt`，旁邊可在 Nextflow 結束後下載該次完整 `.nextflow.log`。執行中的 job 尚未提供不完整下載；改版前沒有快照的舊 job也不會以共享目錄的其他 run 冒充。驗證通過後，SNV post-processing 在 staging 中完成 weekly ClinVar comparison、GeneBe、SpliceAI-only、GIAB、院內 AF、MANE、LitVar2、prefixed overlay/review/index、MITOMAP 與 ploidy 衍生檔；GPN-MSA 不受 Research-only 控制，所有 case 都嘗試由固定 BGZF/TBI 補 `GPN_MSA_SCORE`；只有勾選 Research-only 才另由本機 Parquet 補 `GPN_STAR_SCORE`（M）及 `GPN_STAR_V_SCORE`（V）。worker 將 `--research-only` 傳到 post-processing 與 review builder，manifest 記 `gpn_star_research_only`；一般載入只繼承明確 true，舊 manifest 沒旗標不視為 opt-in。未開啟時不查 Star 資源，記 `skipped_not_research_only`，已存在的 Star 分數仍保留顯示；新完整重建只寫當次允許的分數。MSA／Star-M／Star-V 獨立 best-effort，各自 `*_annotation`／signature／`*_values`，其中一套失敗不阻擋另一套與三級。Star 缺 manifest、shard 或 Polars 分別記 `skipped_missing_db`、`skipped_missing_shard`、`skipped_missing_polars`，其他失敗 `failed`，成功 `complete`；成功分數來源不會被失敗 refresh 覆蓋。SpliceAI、GeneBe live API 與 LitVar2 僅處理共同 final-review predicate 留下的 variants；LitVar2 DB 缺失或查詢失敗仍為 warning/no-op。hidden working TSV 仍在 `finally` 刪除。最後進入 `promote-output`，以可 rollback 的 rename 切換正式 00–07 與 worker-owned 08 衍生檔，保留當下最新的 reviewer metadata、case summary 與 analyses，並最後才切換 `{LIS_ID}.layout.json`。任何 Nextflow、完整性驗證或其他 post-processing 失敗都只清理 staging，原本正式結果與已載入個案維持可用；批次切換中途失敗則還原同批已切換的 sample。若取消 PGx，舊 `07_pgx` 會在成功切換時移除，避免顯示上一次的 PGx 結果。三級分析清單會忽略 `.staging` / `.rollback`；完整刪除仍會清掉對應 pipeline/UI tree 與 job log，執行中的 sample 不可刪。

同一個 `Research-only` checkbox 也控制 in-house 缺少既有 AutoMap 時是否補跑 AutoMap；DRAGEN ROH 不受此設定影響。ROH 正規化、來源副本、summary 與 AutoMap PDF 都是 worker-owned 08 衍生檔，和 overlay/review/index 一起先在 staging 完成、最後才 promotion，因此 AutoMap 不會修改二級或三級的 `00`–`07`。

部署三級 v3.8 腳本後要注意 Nextflow cache：`add_callers_tag.py`、`parse_vep_csq.py` 的內容變更本身不一定會改 task hash。若共享 `-resume` lineage 仍回傳舊 81 欄 TSV，嚴格 staging 驗證會停止發布並提示 stale cache；請在沒有執行中 job 時，從三級分析清單執行一次「清理 Nextflow 暫存」後再送出。若 NCKUH 二級 ensemble 已重跑、輸入檔已改變，Nextflow 通常會自行重算，不需額外清理。

NCKUH 二級 ensemble 若在男性 chrX 仍輸出 diploid `1/1`，三級 TSV 的 `ZYGOSITY` 會沿用 GT 寫成 `hom`。讀取卡片、Secondary findings、基因搜尋、個案摘要與報告時，會依已儲存的 NCKUH source marker 與 ploidy VCF `estimatedSexKaryotype=XY` 即時將 GRCh38 chrX 非 PAR（排除 PAR1/PAR2 及跨界 REF）的 `hom` 顯示為 `hemi`；重新載入個案即可生效，無需重跑三級。`03_acmg` 原始 TSV、08 overlay／review、GT 與 `HAPLOID_HET` 均不改。缺少 ploidy VCF、非 XY 或 PAR 位置維持原值。

最新版 v3.8 的 DRAGEN compound 規則不改 TSV 欄位：只有 phase 已知且屬同一 phase set 的 het 才能合成；沒有 PS 但使用 phased `|` 的紀錄依 VCF 規格視為同一 set。重疊只有落在 indel 錨定鹼基時可合成，其餘缺失內 SNV、巢狀／互相重疊缺失、錨在缺失內的插入及 symbolic ALT 都由 pipeline 原樣保留；同一鹼基則先套 SNV 再套 indel。GUI 不依座標重做 compound，會保留 pipeline 輸出的各自 variant ID。DRAGEN 多等位拆分後的 `GT=0/0`／`ZYGOSITY=ref` 假列另在共用 raw-row eligibility 防禦性排除，和 `CALLERS=NONE` 一樣不進 review、index、search 或衍生 VCF。

dbNSFP 完全由 Nextflow v3.6 負責：預設 4.9c；勾 `Research-only` 時用 5.3a 並提供 REVEL、MutPred2、VEST4、CADD_phred。Post-processing 的 `annotate_spliceai.py` 只讀 `$NGS_UI_BIOTOOLS_DIR/spliceai/spliceai_scores.raw.{snv,indel}.hg38.vcf.gz` 及各自 `.tbi`，且只對 final-review variants 補 `SPLICEAI_MAX`，不載入 dbNSFP；未勾 Research-only 時整步略過，勾選但 reference/index 缺失則明確失敗。GPN-MSA 保留為所有 case 的 final-review annotation，可用 `scripts/download_gpn_msa_scores.sh` 部署 BGZF/TBI。GPN-Star 是額外的 Research-only final-review annotation：使用官方 `gpn-star-hg38-v100-200m/llr` 與 `gpn-star-hg38-m447-200m/llr` Parquet，座標為 1-based，保留 Float32 精度，缺值不補 0；不對 indel/MNV 拆分推分。採固定 revision，不設更新 timer。Somatic 保留原 GPN-MSA。[官方資料說明](https://huggingface.co/datasets/songlab/gpn-star-scores) 的資料授權為 Apache-2.0；下載 manifest 保留來源、授權、checksum 及 revision。最新版 ClinVar 由 `ngs-ui-clinvar-update.timer` 每週三台北時間 04:00 下載官方 GRCh38 VCF、驗證並原子重建 `$NGS_UI_BIOTOOLS_DIR/clinvar_latest/clinvar_latest.sqlite`；三級 post-processing 對整份 working TSV 串流比對，將最新分類、review status 與日期分開保存在 UI overlay，marker 寫入 `{LIS_ID}.clinvar_comparison.json`。最新版不覆寫 baseline ClinVar 或 tier，只驅動箭頭 hover；診斷／健檢 DOCX 的日期、ClinVar 值及健檢候選集合固定使用 Nextflow 20260720 基準。安裝 timer：`scripts/install_clinvar_update_timer.sh`。

GPN-Star 在 MSA 下方以同一行顯示：`GPN-Star-V/M -7.0/-8.0`，固定 V/M 順序、一位小數；缺值以 `—` 佔位，兩者皆缺則隱藏，0 為有效分數。底層仍保留完整 Float32 精度，V100 以原值判定套色（`S=-V100`）：`S≤1.7` 與 `1.7<S≤3.8` 為 Moderate 綠 `#a5d6a7`；`3.8<S≤5.1` 淺綠 `#dcedc8`；`5.1<S<8.4` 黃 `#fff4a3`；`8.4≤S<9.8` 淺紅 `#ffcdd2`；`9.8≤S<11.6` 與 `S≥11.6` 為 Moderate 深紅 `#ef9a9a`。兩端 Strong 候選因少數類別稀疏，僅借用 Moderate 顏色。所有有效 V 分數皆套色，不依 consequence 或 AF 額外限制；只有 V 數字著色，M 維持中性。M 沿用 `GPN_STAR_SCORE`／`GPN_STAR_score`，V 使用 `GPN_STAR_V_SCORE`／`GPN_STAR_V_score`；兩者各自紀錄 annotation、signature 與成功來源（`gpn_star*`／`gpn_star_v*`）。已 opt-in 的舊 M 個案在補裝 V 後，載入時只刷新 V，不重掃 raw；尚未 opt-in 者須明確選 Research-only 或執行下方 backfill。任何模型缺失／失敗不會清掉另一套或既有成功分數。

Tooltip 使用使用者指定的 ClinVar 2026-10-25、≥2 stars、autosomal missense SNV、gnomAD v4.1 joint AF <0.01 校正說明；「紀錄」只在 `ⓘ` 說明文字內連到 repo 的 [GPN-Star 精簡版 Methods／Results／Conclusion](docs/research/GPN-Star_V100_PP3_BP4_Final_Methods_Results_Conclusion_20261030.md)，卡片標題旁不重複顯示連結；[完整 Step 1–27E 稽核紀錄](docs/research/GPN-Star_ClinVar_PP3_BP4_Steps01-27E_Research_Log_Audited_v0.4_20261030.md) 也保留在 repo。`ⓘ` 不顯示「本位點」列，改以 `Threshold (V model)` 列出實際顯示的 V 分數區間：BP4 Strong `≥ -1.7`、Moderate `-1.7 to -3.8`、Supporting `-3.8 to -5.1`、Indeterminate `-5.1 to -8.4`、PP3 Supporting `-8.4 to -9.8`、Moderate `-9.8 to -11.6`、Strong `≤ -11.6`；Strong 兩端標註 sparse data、需進一步驗證。分箱標籤僅為研究候選，不平均 V/M、不自動設定 ACMG cutoff 或累計證據權重。

部署 GPN-Star（由操作者在 server 執行，使用執行 NGS-UI 的 Python 環境）：

```bash
python -m pip install -r backend/requirements.txt
# 僅讀取官方小型 manifest，列出容量與目錄；不下載分數
python scripts/download_gpn_star_scores.py
# V/M 各 24 shards：chr1–22、X、Y，合計約 109.53 GiB；另留至少 1 GiB 空間
python scripts/download_gpn_star_scores.py --download
# 已有 M 時，只補 V（約 54.67 GiB），不重讀／重下載 M 的大型 shards
python scripts/download_gpn_star_scores.py --models V --download
```

預設固定 revision `a7b13bbf0d2338d74a7e5f0f8466e41ac0722f50`。下載支援中斷續傳，各 shard 經 SHA256、schema、sentinel 驗證後安放，各模型最後才寫啟用 marker（M `manifest.json`、V `manifest.v.json`）；post-processing 不透過網路查患者座標。`--dest` 與 `NGS_UI_GPN_STAR_DIR` 可指定安裝位置。啟用後若要改 revision，下載到另一個固定目錄，再修改 env，避免讀取期間混用版本。無需下載 entropy、BigWig、P 模型或額外 tabix index。中斷可重跑同指令；checksum 錯誤會指出損壞檔案，人工移除該檔再重試。

舊 case 補分（不必重跑 Nextflow/VEP）：

```bash
# 預覽：可指定完整 UI case ID，或 source sample ID 自動對應 -nckuh/-dragen
python scripts/backfill_gpn_star.py --research-only SAMPLE_ID_1 SAMPLE_ID_2
# 先套用 1–2 個案確認，再全批
python scripts/backfill_gpn_star.py --research-only SAMPLE_ID_1 --apply
python scripts/backfill_gpn_star.py --research-only --all --apply
# 需要時覆寫位置
python scripts/backfill_gpn_star.py --root /path/to/tertiary_output \
  --gpn-star-dir /path/to/gpn_star --research-only SAMPLE_ID --apply
```

Star 補分工具會分別補 V/M，並回傳各模型狀態；任一未成功時回傳 `incomplete`／exit 1，但保留另一套成功結果。工具必須明確指定 `--research-only`，並將個案記為 Star research opt-in；預設 dry-run，`--apply` 取得三級共用 sample lock，只修改現有 review 與其 manifest。其他欄位、reviewer state、raw、overlay、gene index 及原有 signatures（包括 stale）保留；缺 review 的個案略過，需先重建 post-processing。每案輸出 JSON 狀態，失敗或略過回傳非零 exit code。失敗補分保留原分數並記錄失敗；manifest 發布失敗會還原 review。更新 review mtime 使執行中服務的 SNV cache 自動失效，重新載入個案即可看到結果。MSA 與 Star 分數各自保留、同時顯示；MSA reference 是一般三級及 Somatic 的必要補分來源，不應移除。若前次只補了 Star，可用 `python scripts/backfill_gpn_msa.py SAMPLE_ID` 補回既有 review 的 MSA，無需 Research-only。

正式 output 仍以 UI sample ID（例如 `VAL-57-dragen` / `VAL-57-nckuh`）管理；Nextflow staging 先依 samplesheet 的原始 `source_sample_id` 接收產物，通過驗證後才 promotion 到 UI sample 目錄。legacy `/home/pipeline/tertiary_output` 已移除；程式保留的 fallback 只在目錄存在時讀取，不參與 cache／切換判斷。

舊個案請先 dry-run，再挑 1–2 個 canary；工具永遠保留舊資料，`{LIS_ID}.layout.json` 也只在 prefixed overlay/review/index 與 metadata checksum 驗證通過後才寫入：

```bash
# 只看計畫，不寫入
PYTHONPATH=backend python scripts/migrate_tertiary_output_layout.py --sample SAMPLE_ID

# canary 實際遷移，確認 UI / gene search / 報告後再跑第二個
PYTHONPATH=backend python scripts/migrate_tertiary_output_layout.py --sample SAMPLE_ID --apply

# marker-only rollback：立即回到 legacy UI root，不刪新舊任何檔案
PYTHONPATH=backend python scripts/migrate_tertiary_output_layout.py --sample SAMPLE_ID --rollback --apply

# canary 驗證完成後批次搬移
PYTHONPATH=backend python scripts/migrate_tertiary_output_layout.py --all --apply
```

遷移已完成：`/home/n102968/NGS_UI/tertiary_output` 與 `/home/pipeline/tertiary_output` 已移除，所有個案都在 `/home/datalake_Intermediate/pipeline/tertiary_output/{LIS_ID}/`。遷移程式會略過舊 `snv_indel.annotated.tsv`、CNV/SV/STR/PGx 純複本，以 03 raw + 舊 enriched TSV 建 sparse overlay，因此 target 不會永久多留一份完整 SNV TSV。

三級分析進度條為時間加權：Nextflow 以 `-ansi-log false -with-trace` 執行，worker 依 task 送出（純文字 stdout，完整 process 名稱）與完成（`data/jobs/tertiary/{job}/trace.txt`）以及每個 process 的預估秒數計算進度，執行中的 task 依已執行時間給部分分數；post-processing 依各子步驟的預估秒數推進。Nextflow、post-processing、寫回正式目錄三段的比例依「固定成本 + 每例成本 × 樣本數」估計，因此單一樣本與大批次的切法不同；每次成功 job 後自動記錄各段與各步驟的實際耗時到 `data/jobs/tertiary/_timing_profile.json`（依 `pipeline_type:seq_type` 分開，Nextflow 只計實際重跑的工作）。Nextflow 執行期間，進度面板會顯示 Nextflow console 風格的即時狀態區塊（每個 process 一列：完成數/總數、cached、執行中）。進度面板另顯示預估剩餘時間，且百分比單調不倒退。（舊版解析 Nextflow ANSI 畫面時，長 process 名稱被左截，VEP / Pangolin / PARSE_CSQ 從未計入，造成跑 VEP 時停在約 16%、Nextflow 結束才跳到 82%。）

三級 post-processing 以整批、逐步驟方式執行（`scripts/postprocess_batch.py`；`scripts/run_stopgaps.sh` 為單一 sample wrapper）：同一批 sample 的 GeneBe、SpliceAI/VEP、院內 AF、ClinVar 最新版、LitVar2、GIAB、MANE 與 GPN-MSA/GPN-Star 都只查一次，再平行寫回各 sample（`NGS_UI_POSTPROC_WORKERS`，預設 min(8, CPU)），review TSV／overlay／gene index 也逐 sample 平行建立。結果與逐一 sample 執行完全相同，但不再對每個 sample 重複讀大型資料庫（原本 133 例 WES 需約 18 小時）。working TSV 依 `NGS_UI_POSTPROC_CHUNK_GB`（預設 40 GiB）分批。GeneBe 本機 SQLite cache 新版為 `WITHOUT ROWID`，既有 cache 仍可用；可於離峰執行 `python scripts/annotate_acmg_genebe.py --rebuild-sqlite` 升級。WGS（每例約 600 萬列）時各步驟皆以串流處理，GeneBe 依 key 順序查 SQLite，平行子行程若因記憶體不足被砍掉會立即報錯而不會卡住。

CNV／SV 四個分頁（Clinical／Pathogenic）皆支援影響類型勾選，適用 DRAGEN／NCKUH、WGS／WES：預設顯示「外顯子／剪接影響」和「位置註解不足」，勾選可擴大顯示。篩選列採單行半透明底色，以英文 Exonic / splicing、Only UTR / intronic、Insufficient annotation 顯示各類別數／總數，不另設標題、按鈕或說明列。Clinical 依命中 HPO／panel 的基因分類，Pathogenic 依所有基因；Clinical 的 P／LP 保持可見；Pathogenic 則實際套用勾選篩選，兩區都保留已標記 1／2／C 的事件。分析排序依 P／LP、影響類型、獨立 HPO 符合度、方向一致的 dosage 證據與 AnnotSV 原始分數；卡片列出英文影響類別、臨床相關基因與英文括號描述，以及 HPO match 分數 / 100。這些選項只控制分析畫面，保留原始事件、ACMG、Clinical／Pathogenic 分類與報告選取。缺少必要註解，或 INV／BND 等無法從區間判斷斷點影響時，保留在位置註解不足。更新服務並重新載入個案即可使用，無須為此重跑三級分析。

DOCX CNV/SV 表格的「變異位置」欄使用 buffered wrap，內容寬度比欄寬少一格，避免座標字串貼到後面的欄位。

可用 `scripts/compare_genebe_spliceai_coverage.py` 抽樣 GeneBe 本機資料庫（例如 `/home/n102968/NGS_UI/biotools/genebe/genebe_hg38.tsv.gz`），再走目前 extra-VEP 的 VEP SpliceAI plugin 路徑產生對照，輸出 `summary.tsv`、`summary_by_kind.tsv`、`mismatches.tsv` 與 `run_metadata.tsv`，評估 GeneBe DB 的 SpliceAI 覆蓋率是否足以取代 extra-VEP / GeneBe API。正式估計建議使用 `--max-sites 100000 --sample-mode chrom-balanced`，避免只取 TSV 前段或讓大型染色體主導結果；未指定 `--seed` 時會由系統亂數產生並記錄在 metadata。

服務啟動時會以 daemon thread 在背景預熱 HPO、phenotype gene map、OMIM 與 mito ClinVar cache，避免解析大型 `phenotype_to_genes.txt` 期間擋住 HTTP port。完整 SNV TSV 的 gene search 走 per-sample `snv_gene_index.sqlite`；index 由 tertiary job 的 post-processing 預建，載入個案後不再自動掃描 WGS raw TSV。`snv_indel.review.tsv` 的 manifest 會記錄 test type 與 WES read-depth hard floor，SNV/Indel 會排除 chrM/MT，WES 樣本會在 review TSV 產生階段直接排除 DP < 20；SNV/Indel 主畫面、gene search 與 reviewer-marked 補點也都套用同一個 WES DP ≥ 20 gate。若舊樣本缺少或尚未更新 `snv_gene_index.sqlite`，報告區會對少量已標記 SNV id 做 raw TSV fallback scan，把 gene search 標記進 1/2/C 的點位補回 payload。Exomiser/LIRICAL 只有 active analysis 至少有一個 HPO term 才可排入；背景 job 會由完整 TSV 產生 `vcf_from_tsv.vcf.gz`，v3.5 多 transcript rows 會先依 `(CHROM,POS,REF,ALT)` 去重，避免同一 variant 在 VCF 重複出現。Secondary findings 透過 `/api/samples/{id}/secondary-snv` 背景載入，來源是 `snv_indel.review.tsv`，只計算 ACMG SF、中風與 Carrier panel，再套 ClinVar/ACMG P/LP、VAF ≥ 0.2、zygosity 非 ref 篩選；不掃完整 raw TSV，也不帶入 BED 外、低 DP、低 VAF/ref 點位。重疊 variant 仍會在每個命中的 panel 顯示，但 review state 跨 panel 共用；健檢 DOCX 才會合併去重。健檢 PGx 概覽會列出摘要表中的全部藥物並交代僅列於附錄的項數；HLA 多 allele 結果只要有 positive 就保留其 actionable 建議，不會因同列其他 negative 被排除。PDF gene list 由 `/api/samples/{id}/report-gene-list` lazy 載入。`in_panel` / `pheno_score` 由 active analysis 的 `pheno_score.tsv` 動態補入，不重寫完整 raw TSV。

三級分析另保存 `source_sample_id`（原始 sequencing sample ID）到 job state 與 `pipeline_source.json`。IGV 先依 sample ID suffix 判斷來源，`-dragen` 強制 DRAGEN roots、`-nckuh` / legacy `-inhouse` 強制 in-house roots；沒有 suffix hint 時才看 `pipeline_source.json` 的 `pipeline_type`。DRAGEN 找 `NGS_UI_DRAGEN_BAM_ROOT/<run>/bam/{sample}.bam`，預設 roots 包含 `/home/datalake_Raw/Novaseq` 與 `/home/datalake_Intermediate/n102968`；in-house 找 `NGS_UI_INHOUSE_BAM_ROOT/<batch>/{sample}/02_alignment/`。自訂輸出 ID 找不到時，會用 sidecar 回查原始 BAM ID；舊個案缺少 sidecar 欄位時，會移除已知 suffix 後用原始 sample ID 搜尋 BAM。IGV 的「其他路徑」資料夾下拉由 `/api/igv/bam-folders` 列出 configured BAM roots 內的 DRAGEN `<run>/bam/` 與 in-house `<batch>`，選 in-house batch 後會列出該 batch 底下各 sample `02_alignment` 的 BAM，排除 `.repeats.bam`。若 systemd 已設定 `NGS_UI_DRAGEN_BAM_ROOT`，需把 `/home/datalake_Intermediate/n102968` 併入該 env，否則會覆蓋程式預設。


### OMIM 擷取擴充功能 `/omim/`（測試版）

用來取代「手動展開 Clinical Synopsis → 全選複製 → 貼進 txt → 跑 `process_genes.py`」的流程。

1. 擴充功能原始碼在 repo 的 `reference/omim_capture/`。在本機 clone 的 repo 上，於 `chrome://extensions`（Edge：`edge://extensions`）開啟開發人員模式後「載入未封裝項目」，直接選 `reference/omim_capture`；之後只要 `git pull`，再在擴充功能卡片按「重新載入」即更新。沒有本機 clone 時，也可在平台「OMIM 擷取」頁（`/omim/`）下載 `ngs-omim-capture.zip` 解壓縮後載入。
2. 在同一頁產生 capture token，貼到擴充功能「設定」並按「儲存並測試連線」。token 只顯示一次，平台只存 hash，可隨時停用。
3. 開啟 `omim.org/entry/{MIM}`（卡片上缺說明的 `*` 可直接點過去）。右下角面板會顯示平台工作簿的狀態；按「Capture 送到平台」會自動展開 Clinical Synopsis、送出頁面內容，面板列出解析結果、注意事項與 Disease 欄預覽。

**啟用採用功能（一次性）**：在 dev 機執行

```bash
PYTHONPATH=backend python scripts/omim_db.py init
```

它會先固定既有個案的報告疾病勾選，再從 OMIM.xlsx 建立 `NGS_UI_HOME/OMIM/omim.sqlite`，之後平台改讀這個資料庫（不需重啟）。擷取後在面板或 `/omim/` 按「採用到平台」，卡片、DOCX 與個案清單就改用新內容；`/omim/` 另有待確認清單（遷移或採用時無法自動判斷的項目，可「保留」或「移除疾病」）與「匯出 OMIM.xlsx」。從此不要再手動改 OMIM.xlsx（資料庫不會讀它）；要回到 xlsx 只需把 `omim.sqlite` 改名。`scripts/omim_db.py status`／`reviews`／`export --out FILE` 可在命令列查看與匯出。

**連續補資料**：`/omim/` 的「待補清單」以基因為單位：先開基因頁同步疾病清單，再補這個基因缺說明或超過一年未更新的疾病；順序是進行中的基因 → 疾病相關基因中基因頁還沒同步的 → 其他。基因頁和平台對不上的項目列在各基因的「待確認」，可直接保留或移除。擴充功能面板下方的「前往」依同樣順序、先把同一個基因做完；擷取後按「採用並前往下一筆」即可在同一個分頁連續處理；也可以只按「Capture 並前往」連續擷取（先不採用，需確認的頁面會停下來），最後到 `/omim/` 按「全部採用」。「略過這頁／略過這個基因」之後不再推薦（可在擴充功能設定清除略過清單、選擇範圍）。

**OMIM 更新清單**：在 `omim.org/statistics/update`（OMIM Update List）頁面，擴充功能面板可「擷取缺少的月份」（總覽頁）或「擷取這個月份」（月份頁）。平台據此判斷哪些基因頁／疾病頁是 OMIM 在我們擷取（或 OMIM.xlsx Done 日期）之後又更新的，列入待補清單的「OMIM 有更新」；所有 OMIM 更新都會進待補清單：還沒同步的基因頁若 OMIM 在 Done 日期之後（或沒有 Done）更新過，也會加基因頁步驟；更新清單中平台完全沒有的基因（「平台沒有的基因」）與平台上沒有任何基因帶著的疾病（「平台沒有的疾病」）各自排進清單，擷取採用後會建立基因或加到對應基因。`/omim/` 的「OMIM 更新清單」卡片顯示涵蓋月份與影響。只擷取已結束的月份；上個月還沒擷取時，主畫面右上角的「OMIM」按鈕會變成深紅色提醒。待補清單不再依「超過一年未更新」重做，只依 OMIM 的更新。

**查詢基因**：`/omim/` 的「查詢基因的 OMIM 資料」可輸入基因名稱（含舊名稱）、基因 MIM 或 phenotype MIM，查看卡片與報告實際使用的疾病內容、內容來源、採用與 OMIM 編輯日期、待補步驟、待確認、已移除疾病與異動紀錄。

擴充功能只在按下按鈕時讀取目前頁面，不會自動開啟或爬其他 OMIM 頁；Synopsis 無法就地展開時才取一次同站的 `/clinicalSynopsis/{MIM}`。擷取存在 `NGS_UI_OMIM_CAPTURE_DIR/{MIM}/`（同內容不重複存檔），資料庫啟用前只保存與比對。

SNV 報告的 OMIM 疾病勾選以 `phenotype MIM＋疾病名稱` 記錄（`report_disease_picks`），OMIM.xlsx 調整順序或改名時已勾選的疾病不會換錯。升級後執行一次：

```bash
PYTHONPATH=backend python scripts/migrate_report_disease_picks.py
PYTHONPATH=backend python scripts/migrate_report_disease_picks.py --apply
```

第一行為 dry-run，確認列出的對應正確再加 `--apply`。

### 臨床表徵工具 `/phenotype/`

同時填寫病歷號與檢體編號後按「儲存」，會建立與上傳個案清單共用的編號對應；只有兩個編號、尚未輸入表徵時也能儲存連結。「載入新個案」選取該檢體後即可自動帶入病歷號與既有 HPO/panel，開啟視窗時會檢查對應資料是否更新，不受一天的清單快取影響。完整 `8BB1` 檢體前綴及 `-dragen`／`-nckuh`／`-inhouse` 後綴均會正規化。既有姓名、科別等資料保留；檢體已連到不同病歷號時會提示衝突。Clinical presentation 自動儲存不會建立編號對應，需按「儲存」。

獨立頁面（內網信任、無需登入）：搜尋 HPO term、套用 / 自訂 gene panel、把結果存成 token 之後在「載入新個案」帶入。Token 限 `[A-Za-z0-9_-]{1,32}`，內容 ≤64KB，panel ≤5000 個基因；自訂 panel 的基因 symbol 不會被轉大寫（`C7orf50` 保持原樣），但會先套用安全 alias 轉成 HGNC-current symbol。

「載入既有資料」會先清空目前頁面的 HPO terms、fixed panel chips、free panel rows 與舊預覽，再依新查詢結果填回；既有 phenotype 載入後會立即顯示預覽，之後新增、移除或修改 HPO/panel 也會即時重繪，不必先儲存。若下一位病人查無 phenotype，頁面與預覽會維持空白，不會沿用上一位病人的 HPO/panel。

主畫面的 Patient phenotype card 也提供 `WES-I / WES-II / WGS / Other panel` tabs，預設展開 `Other panel`；固定 panel 可直接點 chip 選取，其他 panel 仍可用 typeahead 搜尋。Patient phenotype 與「載入新個案」的 HPO typeahead 共用 `/api/hpo/search`；後端解析 `hp.obo` 的 `is_a` 上一級關係，並在原本 exact／prefix／substring 與 synonym 搜尋後加入拼字容錯，兩處下拉共用同一個 parent-row renderer。

固定 panel 的來源是 `reference/fixed_panel_sources/WES-I.xlsx`、`reference/fixed_panel_sources/WES-II.xlsx` 與 `reference/fixed_panel_sources/other_panel/`。更新 Excel 後執行 `PYTHONPATH=backend python scripts/import_fixed_panels.py`，會同步重建三個入口共用、且會進 git 的 `phenotype_data/fixed_panels/index.json` 與 `phenotype_data/gene_panels/*.txt`。WES Excel 只會匯入 `gene panel list` 標記列起始的基因區塊，避免把疾病名或資料來源列誤算成基因。WGS 固定套組另包含血液科 Lymphoid Neoplasm Panel 與 Myeloid Neoplasm Panel；來源 CSV 的 SNV/indel、CNV、STR、Mitochondria 欄位已合併成單一 gene list，不在 phenotype panel 層分 variant type。

HPO reference、固定 panel、custom panel 與既有 `pheno_score.tsv` 讀入時都會先透過 `ngs_panel_deadzone` 的 HGNC alias map 轉成 canonical gene symbol；從 `/phenotype/` 建立 custom panel 時，後端也會先套用 `ngs_panel_deadzone/panel/panel_gene_aliases.tsv` 的安全 alias 再寫入 repo 內 panel 檔。`panel_gene_aliases.tsv` 由 HGNC 官方 `reference/hgnc/hgnc_complete_set.txt`（`prev_symbol` / 唯一 `alias_symbol`）與 `reference/hgnc/withdrawn.txt`（唯一 merged/split replacement）加上 `reference/hgnc/manual_panel_aliases.tsv` 產生，重建指令為 `python scripts/build_hgnc_panel_aliases.py`；衝突項輸出到 `docs/ops/hgnc_alias_conflicts.tsv`，既有 custom panel 仍非 current HGNC 的項目列在 `docs/ops/custom_panel_hgnc_review_20260613.tsv`。Custom panel 名稱、來源與報告輸出名稱集中在 `phenotype_data/custom_panels/panel_metadata.tsv`；欄位依序為 `panel_name`、`source`、`output_name`，PDF 與診斷 DOCX 使用 `output_name`，修改後重啟服務即可生效。從 `/phenotype/` 新建 custom panel 時會同步新增對照列；舊 panel 檔案第一行的 `#source:` 仍可作為未列入對照表時的 fallback。固定 panel 報告名稱則取 `fixed_panels/index.json` 的短名稱，自動省略 WES-I／WES-II／WGS 與科別前綴。SNV/CNV/SV/Mito 變異端也用同一套 canonicalization，再做 `pheno_score` / `in_panel` join。

`/phenotype/` 的 HPO term、fixed panel chip 與 panel 搜尋列都有「查看」按鈕，會呼叫 `GET /api/phenotype-tool/gene-list?kind=hpo|panel&key=...`，在右側 drawer 顯示 canonical gene list、來源、清單內篩選與複製功能，不把完整基因清單塞進主畫面。Topbar 的「搜尋基因」會呼叫 `GET /api/phenotype-tool/gene-memberships?gene=...`，反查某個 canonical gene 出現在哪些 HPO terms / panels。單一 HPO gene-list 查詢在 full phenotype scorer cache 尚未預熱完成時會走 fast path，只掃該 HPO term，避免第一次點「查看」被整份 `phenotype_to_genes.txt` 載入卡住。

---

## 5. 新增一個個案 / mitochondrial annotation

三級 pipeline 的 Mito source 是 `04_mito/{SAMPLE_ID}.mito.tsv`。UI 平常直接讀此檔；若本機 MITOMAP 表確實補到 `MITOMAP_*` 欄位，worker 才在 `08_postprocessing/mito.annotated.tsv` 留一份小型衍生檔並優先讀取。前端 adapter 同時相容舊欄位與 v3.2 欄位；Mito 判讀以 ClinVar P/LP、MITOMAP confirmed/pathogenic、gnomAD-mito rare 或缺值/已報告變異分成三層。本院 AF 不寫回 Mito TSV：FastAPI 啟動背景 warm-up 會透過 `.tbi` 與 `bcftools`/`tabix` 只讀 `NGS_UI_INHOUSE_AF_DB` 的 chrM records 並快取；DB、index 或查詢工具缺失時該欄靜默顯示 `—`。

Mito 卡片若 TSV 沒有 AD，載入時會從同一 `04_mito/` 資料夾、與 TSV 同前綴的 `.mito.vep.vcf.gz` 讀取指定樣本的 `FORMAT/AD`，依位置及 REF/ALT 精確配對；多等位變異只顯示該 ALT 的深度。原 TSV 有 AD 時優先保留；VCF 缺檔或無法配對則顯示 `—`，不由 DP 或 AF 估算。既有個案更新服務並重新載入即可看到 AD，不需重跑三級分析。

舊樣本或手動補跑時，仍可用本 repo 的 legacy script 從 GATK Mutect2 `--mitochondria-mode` 的 VCF 產生 mito TSV（純 Python，只需 VCF + 本地 MITOMAP 表，不需 VEP/bcftools）：

```bash
# MITOMAP_DIR 預設 ${REF_DIR}/tertiary/mitomap，內含
#   mitomap_mutations_coding_control.tsv  與  mitomap_mutations_rna.tsv
scripts/annotate_mito_vcf.sh \
  --in   /path/to/{LIS_ID}.mito.vcf.gz \
  --sample {LIS_ID} \
  --outdir ~/legacy_mito/{LIS_ID}/
# → ~/legacy_mito/{LIS_ID}/mito.annotated.tsv
# 要讓 UI 使用時，複製成
#   /home/datalake_Intermediate/pipeline/tertiary_output/{LIS_ID}/08_postprocessing/{LIS_ID}.mito.annotated.tsv
```

DRAGEN run 若 mtDNA calls 直接包在 `{sample}.hard-filtered.vcf.gz` 的 `chrM/MT` rows，可在 dev 機用專用 wrapper 跑同一套 MITOMAP-only 流程：

```bash
scripts/annotate_dragen_mito_vcf.sh \
  --in /home/datalake_Raw/Novaseq/20260428_LH00873_0015_B23NG3WLT4/vcf.gz/VAL-33.hard-filtered.vcf.gz \
  --sample VAL-33 \
  --outdir ~/legacy_mito/VAL-33
```

批次：

```bash
for s in 26WE0043 26WE0044 26WE0045 26WE0046 26WE0047 26WE0048 26WE0074; do
  scripts/annotate_mito_vcf.sh --in vcf/$s.mito.vcf.gz --sample $s \
    --outdir tertiary_output/$s/
done
```

> 注意：MITOMAP 那兩個 TSV 是 **Latin-1** 編碼（含 0xa0 byte），不是 UTF-8。
> 其他轉檔/遷移/診斷 script 見 `scripts/`（`convert_anno_combined_to_tertiary_tsv.py`、`compare_genebe_spliceai_coverage.py`、`migrate_layout.sh`、`migrate_to_versioned_layout.py` 等）與 `CLAUDE.md`。

---

## 6. 帳號管理

```bash
PYTHONPATH=backend python3 -m app create-user [USERNAME]   # 互動輸入密碼（bcrypt，上限 72 bytes）
PYTHONPATH=backend python3 -m app list-users
```

Session cookie 8 小時、`SameSite=Lax`、`https_only=False`（內網可能還沒 HTTPS）。

---

## 7. 注意事項

- **不要把病人資料 / 大檔 commit 進 git**：`.gitignore` 已排除 `tertiary_output/`、`data/`、`patient_list/`、`phenotype_data/` 內的大型 HPO reference、`_index.json`；但固定與自訂 panel 的 `phenotype_data/fixed_panels/`、`phenotype_data/gene_panels/` 與 `phenotype_data/custom_panels/` 例外追蹤。
- 首頁歡迎文字與版本紀錄放在 `frontend/VERSION.md`；首頁中間的橫向 NGS 分析流程由 `frontend/ANALYSIS_FLOW.md` 管理。流程檔使用固定的 `##` section 與 `|` 前 key 決定版面位置，一般文字修改只需編輯 `|` 後內容。SNV/Indel 的 `review_filter` 文字會顯示在 Prioritization 左側，經箭頭連到右側 `Category`，並直向列出 `1A / 1B / 1C / 2 - Other`；條件或 tier 說明都可直接修改各 key 的 `|` 後內容。前端在未載入個案時依序顯示歡迎訊息、流程圖與版本紀錄；流程檔缺失或格式不完整時只隱藏流程區。之後若有影響判讀流程、報告輸出、資料載入或主要工具入口的更新，需評估是否同步更新這兩份檔案。
- 大型 HPO reference 必須放在 `NGS_UI_PHENO_DATA_DIR`（`hp.obo`、`phenotype_to_genes.txt` 等）；固定與自訂 panel data 則在 repo 的 `phenotype_data/fixed_panels/`、`phenotype_data/gene_panels/` 與 `phenotype_data/custom_panels/`，會跟著 git 更新。
- GenCC / ClinGen / MONDO 補充疾病資料用 `python scripts/update_gene_disease_db.py` 更新；若正式機不能出網，先手動下載 `gencc_submissions.csv`、`clingen_gene_validity.csv`、`mondo.json` 到 `NGS_UI_GENE_DISEASE_RAW_DIR`，再跑 `python scripts/update_gene_disease_db.py --skip-download`。
- EMR 相關功能預設停用，需設 `NGS_UI_EMR_CLIENT_ID` 才會啟用，且只在內網可達。
- `/api/phenotype-tool/*` 與 `/api/healthz` 是刻意公開無認證；`/api/patient_list` 與其餘 `/api/*` 需登入。
- 大型 JSON response 會在瀏覽器支援時自動 gzip；SNV parse + phenotype / Exomiser / LIRICAL / OMIM join 使用有上限的 process-local LRU cache，輸入 TSV 或 sidecar 更新後自動失效。

個案載入異常久時，依 [載入效能診斷](docs/ops/CASE_LOADING.md) 區分登錄、索引與個案資料讀取。v9.73 避免既有 WGS review 僅因 TITAN-WGS 標籤變更而重建，並在真正重建前記錄原因。

v9.76 修正三級與web的Python環境不一致所造成的GPN-Star缺套件略過：三級明確使用平台Python。正常載入保留GPN資料庫／套件版本變動時刷新，三級完成且版本相同則直接沿用結果；同案寫入鎖避免重複更新。未勾Research-only不計算／顯示GPN-Star，三級補分失敗有明確提醒。詳見[載入效能診斷](docs/ops/CASE_LOADING.md)。

PRS 的 DRAGEN 原始 gVCF 預設支援同 run 的 `other/{source}/germline_seq/{source}.hard-filtered.gvcf.gz`（v9.78）；已有個案可直接在 PRS 區補跑。自訂 `gvcf_templates` 仍優先，細節見[PRS 操作說明](docs/ops/PRS_CHD_RESEARCH.md)。

v9.81：PRS容器的 `/tmp`、`/var/tmp` 與TMPDIR明確掛載／指向個案 `nf_work/prs/{個案ID}/.runtime/tmp/`，避免祖源排序暫存吃滿根磁碟；同時涵蓋Nextflow與直接Apptainer呼叫。啟動前實測容器marker與讀寫，失敗即停止並保留既有結果。設定hash已變更，部署後需在PRS區「重新開始」，不用重跑三級。詳見[容器暫存說明](docs/ops/PRS_CHD_RESEARCH.md#容器暫存與根磁碟空間v981)。

v9.84：三級自動PRS在建立worker前即套用個案環境，移除父工作一次性staging/tmp掛載，保留reference及工具設定；三級清理後仍可獨立執行，與PRS頁面手動執行一致。後處理主Log統一列開始／完成／警告／失敗與耗時，完整AnnotSV等工具輸出存`data/jobs/tertiary/{job}/postprocessing.log`，可在三級進度及分析清單下載。三級完成後繼續顯示PRS子工作的實際狀態與錯誤；PRS失敗不回滾已完成三級。更新後失敗PRS可由個案頁面重試，不需重跑三級；已完成PRS可保留。

v9.85：PRS計分可先完成並顯示score／percentile，接著執行祖源Nextflow；通過祖源／品質要求才可算風險。表格明示檢查進度及重跑時保留的舊結果。PRS主Log以同job的固定計分summary為唯一表格數值來源；祖源流程另外計算的SUM／PCT只留在可下載完整Log，原檔不改寫。PGS004879計分、735名東亞參考比較及EstBB＋GBD2019風險方法改成白話說明，具體列出疾病範圍差異；未評估時也能閱讀，移除畫面Model A字眼與重複註腳。模型、風險數值與已保存評估不變，更新並重載即可，不需重跑。

v9.80：PRS 原專案僅提供唯讀模型／參考資源，平台不再使用原 config 的 `project`／`raw_work` 存放個案。大型重建檔、raw audit、Nextflow與工具快取集中在既有三級暫存根目錄下的 `~/NGS_UI/nf_work/prs/{個案ID}/`（跟隨`NGS_UI_TERTIARY_NF_WORK_ROOT`，`NGS_UI_PRS_WORK_ROOT` 可另覆寫），不在 pipeline 根目錄新增資料夾。三級暫存清理保留PRS稽核／接續分析資料；完整刪除個案才清該案work。完整計分／QC與風險快照保存於該個案 `08_postprocessing/{個案ID}.prs/`，UI入口為 `{個案ID}.prs.summary.json`。新工作不接續舊專案 run；已啟動工作需先取消、等停止後更新並重新開始，歷史資料不自動搬移。詳見[路徑與舊工作處理](docs/ops/PRS_CHD_RESEARCH.md#已啟動的舊路徑工作)。
