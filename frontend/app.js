// ------------------------------------------------------------------
// NGS 三級分析 web tool
// Reads tertiary-output TSV/JSON from this server (no GitHub access).
// ------------------------------------------------------------------

import { resetPrsSample, prsClinicalInformationPending } from './prs.js';
import { resetHlaSample } from './hla.js';
import { setupFileInventory, resetFileInventory } from './files.js';
import { setupAnalysisQueue } from './analysis_queue.js';
import { setupHostSettings } from './host_settings.js';

const API_BASE = "/api";
const OMIM_DISEASE_SLOT_COUNT = 16;

// ---------- State ---------------------------------------------------

const state = {
  index:        null,      // [{LIS_ID, Name, MRN, Test, Category}]
  options:      null,      // { category_options: [...] }
  data:         null,      // variants JSON payload
  reports:      null,      // { status, edits, panels, category, updated_at }
  currentLIS:   null,
  dirty:        false,
  diagnosticAnalysisVisible: true,
};
const SAMPLE_TEST_TYPES = ["WES", "WGS", "TITAN-WGS"];
const sampleTestFilters = new Set(SAMPLE_TEST_TYPES);
let activeRohFilter = "default";

function normalizeSampleTestType(value = "", sampleId = "") {
  const id = String(sampleId || "").trim();
  if (/^\d{2}T/i.test(id)) return "TITAN-WGS";
  if (/^\d{2}G\d/i.test(id)) return "WGS";
  return String(value || "").trim().toUpperCase();
}

function isWgsTestType(value) {
  return ["WGS", "TITAN-WGS"].includes(String(value || "").trim().toUpperCase());
}

function currentSampleTestType() {
  const meta = state.data?.meta || {};
  return normalizeSampleTestType(
    meta.Test || meta.test_type || "",
    meta.LIS_ID || meta.lis_id || state.currentLIS || "",
  );
}

function applyDiagnosticAnalysisVisibility() {
  const isTitan = currentSampleTestType() === "TITAN-WGS";
  if (!isTitan) state.diagnosticAnalysisVisible = true;
  const visible = !isTitan || state.diagnosticAnalysisVisible;

  document.body.classList.toggle("titan-sample-active", isTitan);
  document.body.classList.toggle(
    "titan-diagnostic-analysis-hidden",
    isTitan && !visible,
  );

  const row = document.getElementById("diagnostic-analysis-toggle-row");
  row?.classList.toggle("hidden", !isTitan);
  const btn = document.getElementById("btn-toggle-diagnostic-analysis");
  if (btn) {
    btn.setAttribute("aria-expanded", visible ? "true" : "false");
    btn.textContent = visible ? "▾ 隱藏診斷分析" : "▸ 顯示診斷分析";
  }
}

function setupDiagnosticAnalysisToggle() {
  document.getElementById("btn-toggle-diagnostic-analysis")?.addEventListener("click", () => {
    if (currentSampleTestType() !== "TITAN-WGS") return;
    state.diagnosticAnalysisVisible = !state.diagnosticAnalysisVisible;
    applyDiagnosticAnalysisVisibility();
  });
}

function applyTitanSecondaryFindingsDefault() {
  if (currentSampleTestType() !== "TITAN-WGS") return;
  const btn = document.querySelector(".secondary-findings-toggle");
  const body = btn?.nextElementSibling;
  btn?.setAttribute("aria-expanded", "true");
  body?.classList.add("open");
}

// Tracks blocks the user has manually toggled (by host id).
// If a block id is in this set, we respect its wasOpen dataset;
// otherwise we use defaultOpen from the section def.
const toggledBlocks = new Set();

// lucide-react `Copy` icon, vertically mirrored so the foreground square
// sits top-right and the back outline at bottom-left (the orientation the
// claude.ai code-block button uses).
const COPY_ICON_SVG =
  '<svg viewBox="0 0 24 24" width="12" height="12" fill="none" '
  + 'stroke="currentColor" stroke-width="2" stroke-linecap="round" '
  + 'stroke-linejoin="round" aria-hidden="true">'
  + '<rect width="14" height="14" x="8" y="2" rx="2" ry="2"/>'
  + '<path d="M4 8c-1.1 0-2 .9-2 2v10c0 1.1.9 2 2 2h10c1.1 0 2-.9 2-2"/>'
  + '</svg>';

// Lucide `SquareArrowOutUpRight`, used when only the external-link glyph
// (rather than the adjacent label) should open a resource.
const EXTERNAL_LINK_ICON_SVG =
  '<svg viewBox="0 0 24 24" width="12" height="12" fill="none" '
  + 'stroke="currentColor" stroke-width="2" stroke-linecap="round" '
  + 'stroke-linejoin="round" aria-hidden="true">'
  + '<path d="M21 13v6a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2V5a2 2 0 0 1 2-2h6"/>'
  + '<path d="m21 3-9 9"/>'
  + '<path d="M15 3h6v6"/>'
  + '</svg>';

// Lucide `RefreshCw`, used for an explicit lookup against the newest local
// LitVar2 SQLite without re-running the whole tertiary workflow.
const LITVAR2_REFRESH_ICON_SVG =
  '<svg viewBox="0 0 24 24" width="12" height="12" fill="none" '
  + 'stroke="currentColor" stroke-width="2" stroke-linecap="round" '
  + 'stroke-linejoin="round" aria-hidden="true">'
  + '<path d="M21 12a9 9 0 0 0-15-6.7L3 8"/>'
  + '<path d="M3 3v5h5"/>'
  + '<path d="M3 12a9 9 0 0 0 15 6.7l3-2.7"/>'
  + '<path d="M21 21v-5h-5"/>'
  + '</svg>';

const LITVAR2_HOME_URL = "https://www.ncbi.nlm.nih.gov/research/litvar2/";
const _litvar2PendingIds = new Set();

// ---------- Backend fetch ------------------------------------------

// All requests carry the session cookie; same-origin so credentials
// flow automatically, but spelling it out keeps the intent obvious.
async function apiFetch(path, init = {}) {
  const resp = await fetch(`${API_BASE}${path}`, {
    cache: "no-store",
    credentials: "same-origin",
    headers: { "Accept": "application/json", ...(init.headers || {}) },
    ...init,
  });
  if (resp.status === 401) {
    showLoginModal();
    throw new Error("not authenticated");
  }
  if (resp.status === 404) return null;
  if (!resp.ok) throw await _apiError(resp, path);
  return await resp.json();
}

// Error with the server's reason (FastAPI "detail") appended, so alerts
// say why a request failed instead of only "400 Bad Request".
async function _apiError(resp, path) {
  let detail = "";
  try {
    const body = await resp.json();
    const d = body?.detail;
    detail = typeof d === "string" ? d : (d ? JSON.stringify(d) : "");
  } catch (_) { /* not JSON */ }
  const err = new Error(`${resp.status} ${resp.statusText} on ${path}${detail ? `：${detail}` : ""}`);
  err.status = resp.status;
  err.detail = detail;
  return err;
}

// Server paths shown in the delete confirmation come from /api/host, so the
// text matches the host (DGM / DGX) and storage layout the server runs with.
let _hostInfoPromise = null;
function hostInfo() {
  if (!_hostInfoPromise) {
    _hostInfoPromise = apiFetch("/host").catch(() => { _hostInfoPromise = null; return null; });
  }
  return _hostInfoPromise;
}

async function _pipelineDeleteConfirmText(sid, pipelineSid) {
  const info = await hostInfo();
  const root = (info?.tertiary_root || "/home/datalake_Intermediate/pipeline/tertiary_output").replace(/\/+$/, "");
  let text = `確定刪除三級分析原始檔案、NGS-UI 個案資料與 job log？\n\n${root}/${sid}/`;
  const legacy = Array.isArray(info?.legacy_roots) ? info.legacy_roots : [];
  if (legacy.length) {
    const lines = legacy.map((r) => `${String(r.path || "").replace(/\/+$/, "")}/${r.kind === "pipeline" ? pipelineSid : sid}/`);
    text += `\n\n若為舊個案，也會清除：\n${lines.join("\n")}`;
  }
  return `${text}\n\n此操作無法復原。`;
}

async function apiPut(path, body) {
  const resp = await fetch(`${API_BASE}${path}`, {
    method: "PUT",
    credentials: "same-origin",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  });
  if (resp.status === 401) { showLoginModal(); throw new Error("not authenticated"); }
  if (!resp.ok) {
    const body = await resp.json().catch(() => ({}));
    const detail = body.detail;
    const message = typeof detail === "string" ? detail
      : (detail && typeof detail.message === "string" ? detail.message : `${resp.status} ${resp.statusText} on ${path}`);
    const err = new Error(message);
    err.status = resp.status;
    err.detail = detail;
    throw err;
  }
  return await resp.json();
}

// ---------- Sample loading -----------------------------------------

async function loadIndex() {
  // Backend returns one entry per sample with keys
  // {sample_id, lis_id, name, mrn, test_type, category, ...}.
  // The combobox / matchSamples below expect the legacy upper-case keys
  // (LIS_ID / Name / MRN / Test / Category), so map both shapes here.
  const data = await apiFetch("/samples");
  const list = Array.isArray(data) ? data : [];
  state.index = list.map(r => {
    const lisId = r.lis_id || r.sample_id || r.LIS_ID || "";
    return {
      LIS_ID:    lisId,
      Name:      r.name || r.Name || "",
      MRN:       r.mrn || r.MRN || "",
      Test:      normalizeSampleTestType(r.test_type || r.Test || "", lisId),
      Category:  r.category || r.Category || "",
      Tag:       (r.tags || []).join(",") || r.Tag || "",
      sample_id: r.sample_id || r.lis_id || r.LIS_ID || "",
    };
  });
  const opts = await apiFetch("/options").catch(() => null);
  state.options = opts && typeof opts === "object"
    ? opts
    : { category_options: [], tag_suggestions: [] };
  return list;
}

function matchSamples(q) {
  if (!state.index) return [];
  const s = (q || "").trim().toLowerCase();
  return state.index.filter(r => {
    if (!sampleTestFilters.has((r.Test || "").toUpperCase())) return false;
    if (!s) return true;
    return ["LIS_ID", "Name", "MRN"].some(k => {
      const v = (r[k] || "").toString().toLowerCase();
      return v && v.includes(s);
    });
  }).slice(0, 50);
}

function resolveLIS(query) {
  if (!state.index) return null;
  const s = (query || "").trim();
  if (!s) return null;
  const visible = state.index.filter(r => sampleTestFilters.has((r.Test || "").toUpperCase()));
  // Exact match on LIS_ID first, then MRN, then single-hit Name
  const hitLis = visible.find(r => (r.LIS_ID || "").trim() === s);
  if (hitLis) return hitLis;
  const hitMrn = visible.find(r => (r.MRN || "").trim() === s);
  if (hitMrn) return hitMrn;
  const hitNames = visible.filter(r => (r.Name || "").trim() === s);
  if (hitNames.length === 1) return hitNames[0];
  if (hitNames.length > 1) throw new Error(`找到 ${hitNames.length} 筆同名樣本，請改用 LIS_ID 或病歷號`);
  // Fallback: single partial match across fields
  const partial = matchSamples(s);
  if (partial.length === 1) return partial[0];
  return null;
}

let _sampleLoadingDepth = 0;
function showSampleLoading() {
  _sampleLoadingDepth += 1;
  document.getElementById("sample-loading-modal")?.classList.remove("hidden");
}
function hideSampleLoading() {
  _sampleLoadingDepth = Math.max(0, _sampleLoadingDepth - 1);
  if (!_sampleLoadingDepth) {
    document.getElementById("sample-loading-modal")?.classList.add("hidden");
  }
}

function resetSampleScopedUiState() {
  resetPrsSample(state.data?.sample_id || state.currentLIS);
  resetHlaSample(state.data?.sample_id || state.currentLIS);
  document.getElementById("filter-somatic").checked = true;
  document.getElementById("filter-somatic-label").classList.add("hidden");
  document.getElementById("somatic-modal").classList.add("hidden");
  activeTierTab = null;
  activeCnvSvTab = null;
  activeMitoTab = null;
  activeStrTab = null;
  activeRohFilter = "default";
  document.querySelectorAll(".gene-search-input").forEach(inp => {
    inp.value = "";
  });
  const modalInput = document.getElementById("gene-search-modal-input");
  if (modalInput) {
    modalInput.value = "";
    modalInput.style.display = "";
    modalInput.dataset.kind = "snv";
  }
  const modalTitle = document.getElementById("gene-search-title");
  if (modalTitle) modalTitle.textContent = "基因變異搜尋";
  const modalResults = document.getElementById("gene-search-results");
  if (modalResults) modalResults.innerHTML = "";
  const gnomadFilter = document.getElementById("gene-search-filter-gnomad-af");
  if (gnomadFilter) gnomadFilter.checked = true;
  const omimFilter = document.getElementById("gene-search-filter-omim");
  if (omimFilter) omimFilter.checked = true;
  const lowVafFilter = document.getElementById("gene-search-filter-lowvaf");
  if (lowVafFilter) lowVafFilter.checked = false;
  const geneModal = document.getElementById("gene-search-modal");
  geneModal?.classList.remove("hide-omim");
  if (geneModal) delete geneModal.dataset.rankTool;
  hideModal("gene-search-modal");
  _geneSearchToken += 1;
}

async function _loadSample(LIS_ID) {
  // The combobox carries the row's `sample_id` (which equals LIS_ID for
  // legacy samples). Look it up so we use the directory name the backend
  // wants on the URL path.
  const previousTestType = currentSampleTestType();
  const sameTitanSample = state.currentLIS === LIS_ID && previousTestType === "TITAN-WGS";
  const row = (state.index || []).find(r => r.LIS_ID === LIS_ID);
  const sid = row?.sample_id || LIS_ID;
  const data = await apiFetch(`/samples/${encodeURIComponent(sid)}`);
  if (!data) throw new Error(`找不到 sample ${sid}`);
  const reports = await apiFetch(`/samples/${encodeURIComponent(sid)}/report`) || {
    status: {}, edits: {}, panels: {}, clinical_description: "",
    genetic_counseling: "", comment: "",
    category: null, sry_confirmed: false, yield: 0, updated_at: null,
  };
  if (!reports.secondary_findings || typeof reports.secondary_findings !== "object") {
    reports.secondary_findings = {};
  }
  if (reports.clinical_description == null) reports.clinical_description = "";
  if (reports.genetic_counseling   == null) reports.genetic_counseling   = data.genetic_counseling || "";
  if (reports.comment == null)               reports.comment = "";
  if (!Array.isArray(reports.tags))          reports.tags = [];
  if (!Array.isArray(reports.manual_variants)) reports.manual_variants = [];
  if (!Array.isArray(reports.cnv_sv_merges)) reports.cnv_sv_merges = [];
  _stopJobPolling();
  state.data       = data;
  state.toolScores = null;
  state.snvSearchVariants = {};
  _litvar2PendingIds.clear();
  state.reports    = reports;
  _reportBase      = _reportSnapshot(reports);
  _mergeNotice     = "";
  state.currentLIS = LIS_ID;
  const loadedTestType = currentSampleTestType();
  state.diagnosticAnalysisVisible = loadedTestType === "TITAN-WGS"
    ? (sameTitanSample && state.diagnosticAnalysisVisible)
    : true;
  state.dirty      = false;
  _saveError       = "";
  _lastSavedAt     = null;
  clearTimeout(_autoSaveTimer);
  resetSampleScopedUiState();
  // Reset manual-toggle tracking between samples so defaultOpen applies fresh.
  toggledBlocks.clear();
  applyTitanSecondaryFindingsDefault();

  // Staged loading: the core payload above carries empty CNV/SV + Mito + STR + PGx
  // side-channels (aux_pending) and secondary SNV panel categories
  // (secondary_pending). Pull them in the background so the
  // SNV/Indel view + report sections appear immediately; each card
  // re-renders itself when its data lands. A monotonic token drops a
  // stale response that arrives after the user switched samples.
  if (data.aux_pending) {
    const token = (state._auxLoadToken = (state._auxLoadToken || 0) + 1);
    state.cnvPending = true;
    state.svPending = true;
    state.mitoPending  = true;
    state.strPending = true;
    state.pgxPending = true;
    state.rohPending = true;
    state.secondaryPending = true;
    apiFetch(`/samples/${encodeURIComponent(sid)}/secondary-snv`)
      .then(aux => {
        if (token !== state._auxLoadToken || !state.data) return;
        if (aux) {
          _applyToolScoresToVariants(aux.variants);
          state.data.variants = { ...(state.data.variants || {}), ...(aux.variants || {}) };
          state.data.categories = { ...(state.data.categories || {}), ...(aux.categories || {}) };
          state.data.secondary_pending = false;
        }
        state.secondaryPending = false;
        try { renderReportSections(); } catch (_e) {}
        try { renderCandidateSections(); } catch (_e) {}
      })
      .catch(() => {
        if (token !== state._auxLoadToken) return;
        state.secondaryPending = false;
        if (state.data) state.data.secondary_pending = false;
        try { renderReportSections(); } catch (_e) {}
        try { renderCandidateSections(); } catch (_e) {}
      });
    apiFetch(`/samples/${encodeURIComponent(sid)}/cnv`)
      .then(aux => {
        if (token !== state._auxLoadToken || !state.data) return;
        if (aux) Object.assign(state.data, aux);
        state.cnvPending = false;
        try { renderCnvSvTabBar(); } catch (_e) {}
        try {
          if (document.querySelector("#gene-search-modal .gene-search-card.prio-wide")
              && !document.getElementById("gene-search-modal")?.classList.contains("hidden")) renderPrioCandidates();
        } catch (_e) {}
        // Causative / Other sections may carry CNV/SV ids from
        // state.reports.status that were rendered as "missing
        // variant" while the aux payload was still empty.
        try { renderReportSections(); } catch (_e) {}
      })
      .catch(() => {
        if (token !== state._auxLoadToken) return;
        state.cnvPending = false;
        try { renderCnvSvTabBar(); } catch (_e) {}
      });
    apiFetch(`/samples/${encodeURIComponent(sid)}/sv`)
      .then(aux => {
        if (token !== state._auxLoadToken || !state.data) return;
        if (aux) Object.assign(state.data, aux);
        state.svPending = false;
        try { renderCnvSvTabBar(); } catch (_e) {}
        try { renderReportSections(); } catch (_e) {}
      })
      .catch(() => {
        if (token !== state._auxLoadToken) return;
        state.svPending = false;
        try { renderCnvSvTabBar(); } catch (_e) {}
      });
    apiFetch(`/samples/${encodeURIComponent(sid)}/mito`)
      .then(aux => {
        if (token !== state._auxLoadToken || !state.data) return;
        if (aux) Object.assign(state.data, aux);
        state.mitoPending = false;
        try { renderMitoTabBar(); } catch (_e) {}
        // Same as above for Mito — refresh the report sections so
        // mito ids resolve once the payload lands.
        try { renderReportSections(); } catch (_e) {}
      })
      .catch(() => {
        if (token !== state._auxLoadToken) return;
        state.mitoPending = false;
        try { renderMitoTabBar(); } catch (_e) {}
      });
    apiFetch(`/samples/${encodeURIComponent(sid)}/str`)
      .then(aux => {
        if (token !== state._auxLoadToken || !state.data) return;
        if (aux) Object.assign(state.data, aux);
        state.strPending = false;
        try { renderStrTabBar(); } catch (_e) {}
      })
      .catch(() => {
        if (token !== state._auxLoadToken) return;
        state.strPending = false;
        try { renderStrTabBar(); } catch (_e) {}
      });
    apiFetch(`/samples/${encodeURIComponent(sid)}/pgx`)
      .then(aux => {
        if (token !== state._auxLoadToken || !state.data) return;
        if (aux) Object.assign(state.data, aux);
        state.pgxPending = false;
        try { renderPharmcatBlock("sec-pharmcat"); } catch (_e) {}
        try { renderPharmcatBlock("cat-pharmcat-c"); } catch (_e) {}
      })
      .catch(() => {
        if (token !== state._auxLoadToken) return;
        state.pgxPending = false;
        try { renderPharmcatBlock("sec-pharmcat"); } catch (_e) {}
        try { renderPharmcatBlock("cat-pharmcat-c"); } catch (_e) {}
      });
    apiFetch(`/samples/${encodeURIComponent(sid)}/roh`)
      .then(aux => {
        if (token !== state._auxLoadToken || !state.data) return;
        if (aux) Object.assign(state.data, aux);
        state.rohPending = false;
        try { renderRohCard(); } catch (_e) {}
      })
      .catch(() => {
        if (token !== state._auxLoadToken) return;
        state.rohPending = false;
        if (state.data) state.data.roh_pending = false;
        try { renderRohCard(); } catch (_e) {}
      });
  } else {
    state.cnvPending = false;
    state.svPending = false;
    state.mitoPending  = false;
    state.strPending = false;
    state.pgxPending = false;
    state.rohPending = false;
  }
}

async function loadSample(LIS_ID, opts = {}) {
  const showLoading = opts.showLoading !== false;
  if (showLoading) showSampleLoading();
  try {
    const result = await _loadSample(LIS_ID);
    const sampleInput = document.getElementById("q-lis");
    if (sampleInput) sampleInput.value = LIS_ID || "";
    updateWelcomeVisibility();
    return result;
  } finally {
    if (showLoading) hideSampleLoading();
  }
}

// ---------- Formatting helpers --------------------------------------

const CLINVAR_ABBREV = {
  "pathogenic": "P", "p": "P",
  "likely pathogenic": "LP", "lp": "LP",
  "uncertain significance": "VUS", "vus": "VUS",
  "variant of uncertain significance": "VUS",
  "benign": "B", "b": "B",
  "likely benign": "LB", "lb": "LB",
  "conflicting classifications of pathogenicity": "Conflict",
  "conflicting interpretations of pathogenicity": "Conflict",
};

function _formatClinvarPart(part) {
  const text = String(part || "").replace(/_/g, " ").replace(/\s+/g, " ").trim();
  if (!text) return "";
  const m = text.match(/^(.*?)\s*\(\s*(\d+)\s*\)$/);
  const classification = (m ? m[1] : text).trim();
  const label = classification.split("/").map(value => {
    const name = value.trim();
    return CLINVAR_ABBREV[name.toLowerCase()] || name;
  }).join("/");
  return label + (m ? `(${m[2]})` : "");
}

function _formatClinvarParts(text) {
  return String(text || "")
    .split(/[,&|]/)
    .map(_formatClinvarPart)
    .filter(Boolean)
    .join("|");
}

function _clinvarDisplayValue(sig, conf) {
  const sigStr = String(sig ?? "").trim();
  if (!sigStr || /^(\.|NA|N\/A)$/i.test(sigStr)) return "";
  const confStr = String(conf ?? "").trim();
  if (/^conflicting[ _]/i.test(sigStr) && confStr && !/^(\.|NA|N\/A)$/i.test(confStr)) {
    return confStr;
  }
  return sigStr;
}

function formatClinvar(sig, conf, stars) {
  const value = _clinvarDisplayValue(sig, conf);
  if (!value) return "—";
  const starTxt = (stars != null && stars !== "") ? `(${stars}★)` : "";
  return (_formatClinvarParts(value) || "—") + starTxt;
}

function renderClinvarValue(sig, conf, stars) {
  const value = _clinvarDisplayValue(sig, conf);
  if (!value) return "—";
  // Color each assertion under its own label: the order and counts never
  // determine a gradient or an overall variant classification.
  const parts = _formatClinvarParts(value).split("|").filter(Boolean);
  const html = parts.map(part => {
    const match = part.match(/^(.*?)(\(\d+\))?$/);
    const labels = match[1].split("/");
    const count = match[2] || "";
    const tokens = labels.map((label, index) => {
      const cls = classifySignificance(label) || "";
      const text = label + (index === labels.length - 1 ? count : "");
      return `<span class="clinvar-token ${cls}">${escapeHtml(text)}</span>`;
    }).join('<span class="clinvar-separator">/</span>');
    return `<span class="clinvar-assertion">${tokens}</span>`;
  }).join('<span class="clinvar-separator">|</span><wbr>');
  const fullText = [sig, value !== String(sig ?? "").trim() ? value : ""]
    .filter(Boolean).join("：").replace(/_/g, " ");
  const starTxt = stars != null && stars !== "" ? `(${stars}★)` : "";
  const title = `${fullText}${starTxt ? ` ${starTxt}` : ""}`;
  return `<span class="clinvar-value" title="${escapeAttr(title)}" aria-label="${escapeAttr(title)}">${html}<span class="clinvar-stars">${escapeHtml(starTxt)}</span></span>`;
}

// Map any ClinVar / ACMG classification string (canonical, abbreviated,
// with or without underscores) to one of the five color buckets. Returns
// null when the text doesn't match any known classification — in that
// case no background color is applied (e.g. conflicting calls, blanks,
// free-form user notes). P/LP → P (red), B/LB → B (dark green).
const SIG_CLASSES = [
  "sig-p", "sig-lp", "sig-vus", "sig-vus-low", "sig-vus-mid",
  "sig-vus-high", "sig-lb", "sig-b",
];
function classifySignificance(text) {
  if (text == null) return null;
  const t = String(text).trim().toLowerCase().replace(/[_-]/g, " ");
  switch (t) {
    case "pathogenic":                        case "p":     return "sig-p";
    case "pathogenic/likely pathogenic":
    case "likely pathogenic/pathogenic":      case "p/lp":  return "sig-p";
    case "likely pathogenic":                 case "lp":    return "sig-lp";
    case "vus low":                                         return "sig-vus-low";
    case "vus mid":                                         return "sig-vus-mid";
    case "vus high":                                        return "sig-vus-high";
    case "uncertain significance":
    case "variant of uncertain significance": case "vus":   return "sig-vus";
    case "likely benign":                     case "lb":    return "sig-lb";
    case "benign":                            case "b":     return "sig-b";
    case "benign/likely benign":              case "b/lb":  return "sig-b";
    default:                                                return null;
  }
}

function vusSubclassForScore(classification, score) {
  const normalized = String(classification || "").trim().toLowerCase().replace(/[_-]/g, " ");
  if (normalized === "vus low") return "VUS-low";
  if (normalized === "vus mid") return "VUS-mid";
  if (normalized === "vus high") return "VUS-high";
  if (!["vus", "uncertain significance", "variant of uncertain significance"].includes(normalized)) {
    return "";
  }
  const points = Number(score);
  if (!Number.isInteger(points)) return "";
  if (points >= 0 && points <= 1) return "VUS-low";
  if (points >= 2 && points <= 3) return "VUS-mid";
  if (points >= 4 && points <= 5) return "VUS-high";
  return "";
}

function acmgDisplayClassification(classification, score, backendSubclass = "") {
  return backendSubclass || vusSubclassForScore(classification, score) || classification || "";
}

// In-silico annotations use tool-specific evidence calibration.  Do not infer
// a generic PP3/BP4 strength from a score merely because it is 0–1: only the
// tools backed by Pejaver 2022, Bergquist 2025, or ClinGen SVI Splicing are
// labelled PP3/BP4 below. GPN-Star displays exploratory research bins only.
const IN_SILICO_REFERENCES = {
  pejaver:   { url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC9748256/", pmid: "36413997" },
  bergquist: { url: "https://pubmed.ncbi.nlm.nih.gov/40084623/", pmid: "40084623" },
  splicing:  { url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC10357475/", pmid: "37352859" },
  gpnmsa:    { url: "https://www.nature.com/articles/s41587-024-02511-w", pmid: "39747647" },
  pangolin:  { url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC9022248/", pmid: "35449021" },
  pknn:      { url: "https://doi.org/10.1101/2025.09.24.678417", pmid: "" },
  dann:      { url: "https://pubmed.ncbi.nlm.nih.gov/25338716/", pmid: "25338716" },
  phactboost:{ url: "https://pubmed.ncbi.nlm.nih.gov/38934805/", pmid: "38934805" },
  loftool:   { url: "https://doi.org/10.1093/bioinformatics/btv602", pmid: "27563026" },
  logofunc:  { url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC10688473/", pmid: "38037155" },
  maxentscan:{ url: "https://pubmed.ncbi.nlm.nih.gov/15285897/", pmid: "15285897" },
  pdivas:    { url: "https://pmc.ncbi.nlm.nih.gov/articles/PMC10563346/", pmid: "37817060" },
};

const IN_SILICO_CALIBRATIONS = {
  pknn: {
    lines: [
      "PP3_Strong: ≥ 4", "PP3_Moderate: 2 to < 4",
      "PP3_Supporting: 1 to < 2", "Uncertain: > -1 to < 1",
      "BP4_Supporting: > -2 to ≤ -1", "BP4_Moderate: > -4 to ≤ -2",
      "BP4_Strong: ≤ -4",
    ], reference: IN_SILICO_REFERENCES.pknn,
  },
  alphamissense: {
    lines: [
      "PP3_Strong: ≥ 0.990", "PP3_3-point: 0.972–0.989",
      "PP3_Moderate: 0.906–0.971", "PP3_Supporting: 0.792–0.905",
      "Indeterminate: 0.170–0.791", "BP4_Supporting: 0.100–0.169",
      "BP4_Moderate: 0.071–0.099", "BP4_3-point: ≤ 0.070",
    ], reference: IN_SILICO_REFERENCES.bergquist,
  },
  pangolin: {
    lines: [
      "Predicted splice impact: |score| ≥ 0.20",
      "Indeterminate: |score| < 0.20",
      "這是原始模型 benchmark cutoff，並非通用 PP3/BP4 calibration",
    ], reference: IN_SILICO_REFERENCES.pangolin,
  },
  esm1b: {
    lines: [
      "PP3_Strong: ≤ -24.0", "PP3_3-point: -23.9 to -14.0",
      "PP3_Moderate: -13.9 to -12.2", "PP3_Supporting: -12.1 to -10.7",
      "Indeterminate: -10.6 to -6.4", "BP4_Supporting: -6.3 to -3.2",
      "BP4_Moderate: -3.1 to 8.7", "BP4_3-point: ≥ 8.8",
    ], reference: IN_SILICO_REFERENCES.bergquist,
  },
  varity: {
    lines: [
      "PP3_Strong: ≥ 0.965", "PP3_3-point: 0.915–0.964",
      "PP3_Moderate: 0.842–0.914", "PP3_Supporting: 0.675–0.841",
      "Indeterminate: 0.252–0.674", "BP4_Supporting: 0.117–0.251",
      "BP4_Moderate: 0.064–0.116", "BP4_3-point: 0.037–0.063",
      "BP4_Strong: ≤ 0.036",
    ], reference: IN_SILICO_REFERENCES.bergquist,
  },
  bayesdel: {
    lines: [
      "PP3_Strong: ≥ 0.50", "PP3_Moderate: 0.27 to < 0.50",
      "PP3_Supporting: 0.13 to < 0.27", "Indeterminate: -0.18 to < 0.13",
      "BP4_Supporting: > -0.36 to -0.18", "BP4_Moderate: ≤ -0.36",
    ], reference: IN_SILICO_REFERENCES.pejaver,
  },
  revel: {
    lines: [
      "PP3_Strong: ≥ 0.932", "PP3_Moderate: 0.773–0.931",
      "PP3_Supporting: 0.644–0.772", "Indeterminate: 0.291–0.643",
      "BP4_Supporting: 0.184–0.290", "BP4_Moderate: 0.017–0.183",
      "BP4_Strong: 0.004–0.016", "BP4_Very_Strong: ≤ 0.003",
    ], reference: IN_SILICO_REFERENCES.pejaver,
  },
  cadd: {
    lines: [
      "PP3_Moderate: ≥ 28.1", "PP3_Supporting: 25.3 to < 28.1",
      "Indeterminate: > 22.7 to < 25.3", "BP4_Supporting: > 17.3 to 22.7",
      "BP4_Moderate: > 0.15 to 17.3", "BP4_Strong: ≤ 0.15",
    ], reference: IN_SILICO_REFERENCES.pejaver,
  },
  mutpred2: {
    lines: [
      "PP3_Strong: ≥ 0.932", "PP3_Moderate: 0.829 to < 0.932",
      "PP3_Supporting: 0.737 to < 0.829", "Indeterminate: > 0.391 to < 0.737",
      "BP4_Supporting: > 0.197 to 0.391", "BP4_Moderate: > 0.010 to 0.197",
      "BP4_Strong: ≤ 0.010",
    ], reference: IN_SILICO_REFERENCES.pejaver,
  },
  vest4: {
    lines: [
      "PP3_Strong: ≥ 0.965", "PP3_Moderate: 0.861 to < 0.965",
      "PP3_Supporting: 0.764 to < 0.861", "Indeterminate: > 0.449 to < 0.764",
      "BP4_Supporting: > 0.302 to 0.449", "BP4_Moderate: ≤ 0.302",
    ], reference: IN_SILICO_REFERENCES.pejaver,
  },
  spliceai: {
    lines: [
      "PP3: ≥ 0.20", "BP4: ≤ 0.10", "Indeterminate: > 0.10 and < 0.20",
      "須配合 variant context 與 ClinGen SVI splicing decision tree 使用",
    ], reference: IN_SILICO_REFERENCES.splicing,
  },
  gpnstar: {
    lines: [
      "Pathogenic / Benign 之套色依 ClinVar (2026-10-25 版本) ≥2 stars 的 autosomal missense SNV，針對 AF <0.01 (gnomAD v4.1 joint) 之 variants 做 calibration 而成 ({{record}}) ，非正式官方公開之標準。",
      "Threshold (V model)",
      "- BP4_Strong：≥ -1.7 Strong（sparse data; need further validation）",
      "- BP4_Moderate：-1.7 to -3.8",
      "- BP4_Supporting：-3.8 to -5.1",
      "- Indeterminate：-5.1 to -8.4",
      "- PP3_Supporting：-8.4 to -9.8",
      "- PP3_Moderate：-9.8 to -11.6",
      "- PP3_Strong：≤ -11.6 Strong（sparse data; need further validation）",
    ],
    recordUrl: "https://github.com/puddingyd/NGS-UI/blob/claude/plan-ngs-ui-RQW8J/docs/research/GPN-Star_V100_PP3_BP4_Final_Methods_Results_Conclusion_20261030.md",
  },
  gpnmsa: {
    lines: [
      "分數是 ALT 相對 REF 的 log-likelihood ratio；越低代表模型預測越 deleterious",
      "作者使用的 hard cutoff（情境提示）：≤ -7",
      "連續／相對分數，尚未校準成 ACMG PP3/BP4；不產生 benign evidence",
      "固定 GRCh38 pre-computed score，僅涵蓋 SNV",
    ], reference: IN_SILICO_REFERENCES.gpnmsa,
  },
  dann: {
    lines: [
      "分數越高表示模型預測越 deleterious",
      "作者未提供可通用於臨床分類的 cutoff，亦無可靠 PP3/BP4 strength calibration",
    ], reference: IN_SILICO_REFERENCES.dann,
  },
  phactboost: {
    lines: [
      "Model pathogenic class: ≥ 0.50", "Model benign class: < 0.50",
      "尚無可靠的通用 PP3/BP4 strength calibration；顏色只表示模型分類",
    ], reference: IN_SILICO_REFERENCES.phactboost,
  },
  phylop: {
    lines: [
      "PP3_Moderate: ≥ 9.741", "PP3_Supporting: 7.367 to < 9.741",
      "Indeterminate: > 1.879 to < 7.367", "BP4_Supporting: > 0.021 to 1.879",
      "BP4_Moderate: ≤ 0.021", "文獻註明 PhyloP validation 為 marginal",
    ], reference: IN_SILICO_REFERENCES.pejaver,
  },
  gerp: {
    lines: [
      "Indeterminate / no PP3 cutoff: > 2.70",
      "BP4_Supporting: > -4.54 to 2.70", "BP4_Moderate: ≤ -4.54",
    ], reference: IN_SILICO_REFERENCES.pejaver,
  },
  sift: {
    lines: [
      "PP3_Moderate: 0", "PP3_Supporting: > 0 to 0.001",
      "Indeterminate: > 0.001 to < 0.080", "BP4_Supporting: 0.080 to < 0.327",
      "BP4_Moderate: ≥ 0.327",
    ], reference: IN_SILICO_REFERENCES.pejaver,
  },
  loftool: {
    lines: [
      "LoF-intolerant gene quartile: ≤ 0.25", "Other genes: > 0.25",
    ], reference: IN_SILICO_REFERENCES.loftool,
  },
};

// In-silico predictors in display order. At least the first six populated
// tools are always visible. When the ClinVar / ACMG / LitVar2 column is
// taller, additional tools are promoted up to its rendered bottom edge;
// the remainder stay under ▾ More. Empty cells are skipped entirely.
const IN_SILICO_TOOLS = [
  { key: "pknn",          label: "P-KNN LLR",     scoreField: "PKNN_LLR",            extraField: "PKNN_evidence" },
  { key: "alphamissense", label: "AlphaMissense", scoreField: "AlphaMissense_score", predField: "AlphaMissense_pred" },
  // Pangolin is signed: -0.87 = strong splice loss, +0.87 = strong
  // splice gain. Classify by |score| so both colour-code the same way;
  // we still display the signed number so reviewers see the direction.
  { key: "pangolin",      label: "Pangolin",      scoreField: "Pangolin_score" },
  { key: "revel",         label: "REVEL",         scoreField: "REVEL_score" },
  { key: "spliceai",      label: "SpliceAI",      scoreField: "SpliceAI_score" },
  { key: "gpnmsa",        label: "GPN-MSA",       scoreField: "GPN_MSA_score" },
  { key: "gpnstar",       label: "GPN-Star-V/M",  scoreField: "GPN_STAR_score", pairedField: "GPN_STAR_V_score" },
  { key: "esm1b",         label: "ESM1b",         scoreField: "ESM1b_score",         predField: "ESM1b_pred" },
  { key: "varity",        label: "VARITY_R",      scoreField: "VARITY_R" },
  { key: "bayesdel",      label: "BayesDel",      scoreField: "BayesDel",            predField: "BayesDel_pred" },
  { key: "cadd",          label: "CADD",          scoreField: "CADD_score" },
  { key: "dann",          label: "DANN",          scoreField: "DANN" },
  { key: "mutpred2",      label: "MutPred2",      scoreField: "MutPred2_score",       predField: "MutPred2_pred" },
  { key: "vest4",         label: "VEST4",         scoreField: "VEST4_score" },
  { key: "phactboost",    label: "PhactBoost",    scoreField: "PhactBoost" },
  { key: "phylop",        label: "PhyloP",        scoreField: "PhyloP" },
  { key: "gerp",          label: "GERP",          scoreField: "GERP" },
  { key: "sift",          label: "SIFT",          scoreField: "SIFT_score",          predField: "SIFT_pred" },
  { key: "loftool",       label: "LOFTOOL",       scoreField: "LOFTOOL" },
];
const IN_SILICO_PRIMARY_COUNT = 6;

function _hasNum(x) {
  return x != null && x !== "" && Number.isFinite(Number(x));
}

function _populatedInSilicoTools(v) {
  return IN_SILICO_TOOLS.filter(t => _hasNum(v[t.scoreField]) || (t.pairedField && _hasNum(v[t.pairedField])));
}

function _inSilicoMinimumCount(keys) {
  const count = Math.min(IN_SILICO_PRIMARY_COUNT, keys.length);
  // Keep the two GPN scores together when MSA is the last primary row.
  return keys[count - 1] === "gpnmsa" && keys[count] === "gpnstar" ? count + 1 : count;
}

function _evidence(cls, label) { return { cls, label }; }

function _pknnEvidence(text) {
  const value = String(text || "").trim().replace(/[ -]+/g, "_");
  if (/^PP3_(Strong|Very_Strong)$/i.test(value)) return _evidence("sig-p", value);
  if (/^PP3_/i.test(value)) return _evidence("sig-lp", value);
  if (/^BP4_(Strong|Very_Strong|Moderate)$/i.test(value)) return _evidence("sig-b", value);
  if (/^BP4_/i.test(value)) return _evidence("sig-lb", value);
  return _evidence("sig-vus", value || "Uncertain");
}

function _toolEvidence(v, tool) {
  if (tool.key === "gpnstar") {
    if (!_hasNum(v.GPN_STAR_V_score)) return _evidence("", "V100 無分數；M447 不套色");
    const score = Number(v.GPN_STAR_V_score);
    if (score <= -11.6) return _evidence("sig-p", "V100: S≥11.6");
    if (score <= -9.8) return _evidence("sig-p", "V100: PP3 Moderate 候選（9.8≤S<11.6）");
    if (score <= -8.4) return _evidence("sig-lp", "V100: PP3 Supporting 候選（8.4≤S<9.8）");
    if (score < -5.1) return _evidence("sig-vus", "V100: 未定級（5.1<S<8.4）");
    if (score < -3.8) return _evidence("sig-lb", "V100: BP4 Supporting 候選（3.8<S≤5.1）");
    if (score < -1.7) return _evidence("sig-b", "V100: BP4 Moderate 候選（1.7<S≤3.8）");
    return _evidence("sig-b", "V100: S≤1.7");
  }
  const x = Number(v[tool.scoreField]);
  if (!Number.isFinite(x)) return _evidence("", "Not available");
  switch (tool.key) {
    case "pknn": return _pknnEvidence(v.PKNN_evidence);
    case "alphamissense":
      if (x >= .990) return _evidence("sig-p", "PP3_Strong");
      if (x >= .972) return _evidence("sig-p", "PP3_3-point");
      if (x >= .906) return _evidence("sig-lp", "PP3_Moderate");
      if (x >= .792) return _evidence("sig-lp", "PP3_Supporting");
      if (x >= .170) return _evidence("sig-vus", "Indeterminate");
      if (x >= .100) return _evidence("sig-lb", "BP4_Supporting");
      if (x >= .071) return _evidence("sig-b", "BP4_Moderate");
      return _evidence("sig-b", "BP4_3-point");
    case "pangolin": return Math.abs(x) >= .20
      ? _evidence("sig-lp", "Predicted splice impact")
      : _evidence("sig-vus", "Indeterminate");
    case "esm1b":
      if (x <= -24.0) return _evidence("sig-p", "PP3_Strong");
      if (x <= -14.0) return _evidence("sig-p", "PP3_3-point");
      if (x <= -12.2) return _evidence("sig-lp", "PP3_Moderate");
      if (x <= -10.7) return _evidence("sig-lp", "PP3_Supporting");
      if (x <= -6.4) return _evidence("sig-vus", "Indeterminate");
      if (x <= -3.2) return _evidence("sig-lb", "BP4_Supporting");
      if (x <= 8.7) return _evidence("sig-b", "BP4_Moderate");
      return _evidence("sig-b", "BP4_3-point");
    case "varity":
      if (x >= .965) return _evidence("sig-p", "PP3_Strong");
      if (x >= .915) return _evidence("sig-p", "PP3_3-point");
      if (x >= .842) return _evidence("sig-lp", "PP3_Moderate");
      if (x >= .675) return _evidence("sig-lp", "PP3_Supporting");
      if (x >= .252) return _evidence("sig-vus", "Indeterminate");
      if (x >= .117) return _evidence("sig-lb", "BP4_Supporting");
      if (x >= .064) return _evidence("sig-b", "BP4_Moderate");
      if (x >= .037) return _evidence("sig-b", "BP4_3-point");
      return _evidence("sig-b", "BP4_Strong");
    case "bayesdel":
      if (x >= .50) return _evidence("sig-p", "PP3_Strong");
      if (x >= .27) return _evidence("sig-lp", "PP3_Moderate");
      if (x >= .13) return _evidence("sig-lp", "PP3_Supporting");
      if (x > -.18) return _evidence("sig-vus", "Indeterminate");
      if (x > -.36) return _evidence("sig-lb", "BP4_Supporting");
      return _evidence("sig-b", "BP4_Moderate");
    case "revel":
      if (x >= .932) return _evidence("sig-p", "PP3_Strong");
      if (x >= .773) return _evidence("sig-lp", "PP3_Moderate");
      if (x >= .644) return _evidence("sig-lp", "PP3_Supporting");
      if (x >= .291) return _evidence("sig-vus", "Indeterminate");
      if (x >= .184) return _evidence("sig-lb", "BP4_Supporting");
      if (x > .016) return _evidence("sig-b", "BP4_Moderate");
      if (x > .003) return _evidence("sig-b", "BP4_Strong");
      return _evidence("sig-b", "BP4_Very_Strong");
    case "cadd":
      if (x >= 28.1) return _evidence("sig-lp", "PP3_Moderate");
      if (x >= 25.3) return _evidence("sig-lp", "PP3_Supporting");
      if (x > 22.7) return _evidence("sig-vus", "Indeterminate");
      if (x > 17.3) return _evidence("sig-lb", "BP4_Supporting");
      if (x > .15) return _evidence("sig-b", "BP4_Moderate");
      return _evidence("sig-b", "BP4_Strong");
    case "mutpred2":
      if (x >= .932) return _evidence("sig-p", "PP3_Strong");
      if (x >= .829) return _evidence("sig-lp", "PP3_Moderate");
      if (x >= .737) return _evidence("sig-lp", "PP3_Supporting");
      if (x > .391) return _evidence("sig-vus", "Indeterminate");
      if (x > .197) return _evidence("sig-lb", "BP4_Supporting");
      if (x > .010) return _evidence("sig-b", "BP4_Moderate");
      return _evidence("sig-b", "BP4_Strong");
    case "vest4":
      if (x >= .965) return _evidence("sig-p", "PP3_Strong");
      if (x >= .861) return _evidence("sig-lp", "PP3_Moderate");
      if (x >= .764) return _evidence("sig-lp", "PP3_Supporting");
      if (x > .449) return _evidence("sig-vus", "Indeterminate");
      if (x > .302) return _evidence("sig-lb", "BP4_Supporting");
      return _evidence("sig-b", "BP4_Moderate");
    case "spliceai":
      if (x >= .20) return _evidence("sig-lp", "PP3");
      if (x <= .10) return _evidence("sig-b", "BP4");
      return _evidence("sig-vus", "Indeterminate");
    case "gpnmsa": return x <= -7
      ? _evidence("sig-lp", "Deleterious tail (context only)")
      : _evidence("sig-vus", "Contextual score");
    case "dann": return _evidence("", "No calibrated evidence");
    case "phactboost": return x >= .50
      ? _evidence("sig-lp", "Model pathogenic") : _evidence("sig-lb", "Model benign");
    case "phylop":
      if (x >= 9.741) return _evidence("sig-lp", "PP3_Moderate");
      if (x >= 7.367) return _evidence("sig-lp", "PP3_Supporting");
      if (x > 1.879) return _evidence("sig-vus", "Indeterminate");
      if (x > .021) return _evidence("sig-lb", "BP4_Supporting");
      return _evidence("sig-b", "BP4_Moderate");
    case "gerp":
      if (x > 2.70) return _evidence("sig-vus", "No calibrated PP3");
      if (x > -4.54) return _evidence("sig-lb", "BP4_Supporting");
      return _evidence("sig-b", "BP4_Moderate");
    case "sift":
      if (x === 0) return _evidence("sig-lp", "PP3_Moderate");
      if (x <= .001) return _evidence("sig-lp", "PP3_Supporting");
      if (x < .080) return _evidence("sig-vus", "Indeterminate");
      if (x < .327) return _evidence("sig-lb", "BP4_Supporting");
      return _evidence("sig-b", "BP4_Moderate");
    case "loftool": return x <= .25
      ? _evidence("sig-lp", "LoF-intolerant gene quartile")
      : _evidence("sig-vus", "Gene-level context only");
    default: return _evidence("sig-vus", "No calibrated evidence");
  }
}

function _annotationHint(title, lines, reference = null, options = {}) {
  const recordLink = options.recordUrl
    ? `<a href="${escapeAttr(options.recordUrl)}" target="_blank" rel="noopener noreferrer">紀錄</a>`
    : "紀錄";
  const body = [`<strong>${escapeHtml(title)}</strong>`]
    .concat((lines || []).map(line => `<div>${escapeHtml(line).replace("{{record}}", recordLink)}</div>`));
  if (reference?.url) {
    const pmid = reference.pmid ? ` (PMID: ${escapeHtml(reference.pmid)})` : "";
    body.push(`<div class="tip-reference">Reference: <a href="${escapeAttr(reference.url)}" target="_blank" rel="noopener">${escapeHtml(reference.url)}</a>${pmid}</div>`);
  }
  const className = ["info-hint", options.className || ""].filter(Boolean).join(" ");
  const dataId = options.dataId != null ? ` data-id="${escapeAttr(options.dataId)}"` : "";
  return `<button type="button" class="${className}"${dataId} aria-label="${escapeAttr(title)} 註解" data-tip-html="${escapeAttr(body.join(""))}">ⓘ</button>`;
}

function _gpnStarScoreText(score) {
  return _hasNum(score) ? Number(score).toFixed(1) : "—";
}

function _gpnStarPairText(v) {
  // Fixed V/M order; do not turn missing values into zero or swap models.
  return [_gpnStarScoreText(v.GPN_STAR_V_score), _gpnStarScoreText(v.GPN_STAR_score)].join("/");
}

function _renderInSilicoCell(v, tool) {
  const score = v[tool.scoreField];
  const has = _hasNum(score) || (tool.pairedField && _hasNum(v[tool.pairedField]));
  const pred = tool.predField ? (v[tool.predField] || "").trim() : "";
  const evidence = has ? _toolEvidence(v, tool) : _evidence("", "Not available");
  const calibration = IN_SILICO_CALIBRATIONS[tool.key] || {};
  const dynamicLines = tool.key === "gpnstar"
    ? (calibration.lines || [])
    : [`本位點：${evidence.label}`].concat(calibration.lines || []);
  const hint = _annotationHint(tool.label, dynamicLines, calibration.reference, { recordUrl: calibration.recordUrl });
  const pair = tool.key === "gpnstar" ? _gpnStarPairText(v).split("/") : null;
  const valueTxt = tool.key === "gpnstar"
    ? `<span class="gpn-star-v-score ${evidence.cls}">${escapeHtml(pair[0])}</span>/${escapeHtml(pair[1])}`
    : has
    ? (pred ? `${fmtNum(score)} (${escapeHtml(pred)})` : fmtNum(score))
    : "—";
  return `<span class="in-silico-row" data-in-silico-tool="${escapeAttr(tool.key)}">`
       + `<span class="k">${escapeHtml(tool.label)}${hint}</span>`
       + `<span class="v ${tool.key === "gpnstar" ? "" : evidence.cls}">${valueTxt}</span>`
       + `</span>`;
}

const _pendingInSilicoFitCards = new Set();
let _inSilicoFitFrame = 0;
const _observedInSilicoLitvar2 = new WeakSet();
let _inSilicoLitvar2ResizeObserver = null;

function _litvar2RenderedBottom(litvar2) {
  const box = litvar2.getBoundingClientRect();
  let bottom = box.top;
  for (const child of litvar2.children) {
    // A closed <details> may retain a box influenced by its hidden records
    // during initial layout. Only its visible summary should determine how
    // many predictor rows may be promoted above More.
    const visible = child.matches("details:not([open])")
      ? child.querySelector(":scope > summary") || child
      : child;
    const rect = visible.getBoundingClientRect();
    if (rect.width || rect.height) bottom = Math.max(bottom, rect.bottom);
  }
  return bottom > box.top ? bottom : box.bottom;
}

function _observeInSilicoLitvar2(card) {
  const litvar2 = card?.querySelector(".litvar2-references");
  if (!litvar2 || typeof ResizeObserver !== "function") return;
  if (!_inSilicoLitvar2ResizeObserver) {
    _inSilicoLitvar2ResizeObserver = new ResizeObserver(entries => {
      entries.forEach(entry => {
        const targetCard = entry.target.closest(".variant-card");
        if (!targetCard?.isConnected) {
          _inSilicoLitvar2ResizeObserver?.unobserve(entry.target);
          return;
        }
        _scheduleInSilicoPredictorFit(targetCard);
      });
    });
  }
  if (_observedInSilicoLitvar2.has(litvar2)) return;
  _observedInSilicoLitvar2.add(litvar2);
  _inSilicoLitvar2ResizeObserver.observe(litvar2);
}

function _fitInSilicoPredictors(card) {
  const column = card?.querySelector(".in-silico-column");
  const litvar2 = card?.querySelector(".litvar2-references");
  const more = column?.querySelector(":scope > .in-silico-more");
  const marker = more?.querySelector(".in-silico-extras-start");
  if (!column || !litvar2 || !more || !marker || !more.classList.contains("hidden")) return;

  const rows = IN_SILICO_TOOLS
    .map(tool => column.querySelector(`[data-in-silico-tool="${tool.key}"]`))
    .filter(Boolean);
  const minimum = _inSilicoMinimumCount(rows.map(row => row.dataset.inSilicoTool));
  const placeRows = visibleCount => {
    rows.forEach((row, index) => {
      if (index < visibleCount) column.insertBefore(row, more);
      else more.insertBefore(row, marker);
    });
  };

  // Reset before measuring so a previous wider viewport or longer LitVar2
  // result cannot keep stale promoted rows visible.
  placeRows(minimum);
  const litvarBottom = _litvar2RenderedBottom(litvar2);
  if (!litvarBottom) return; // The card is currently inside a collapsed block.

  let visibleCount = minimum;
  for (let index = minimum; index < rows.length; index += 1) {
    const row = rows[index];
    column.insertBefore(row, more);
    const keyBottom = row.querySelector(".k")?.getBoundingClientRect().bottom || 0;
    const valueBottom = row.querySelector(".v")?.getBoundingClientRect().bottom || 0;
    if (Math.max(keyBottom, valueBottom) <= litvarBottom + 0.5) visibleCount += 1;
    else break;
  }
  placeRows(visibleCount);
}

function _scheduleInSilicoPredictorFit(root = null) {
  if (root?.matches?.(".variant-card")) {
    _pendingInSilicoFitCards.add(root);
  } else {
    (root || document).querySelectorAll?.(".variant-card").forEach(card => {
      _pendingInSilicoFitCards.add(card);
    });
  }
  if (_inSilicoFitFrame) return;
  _inSilicoFitFrame = requestAnimationFrame(() => {
    _inSilicoFitFrame = 0;
    const cards = Array.from(_pendingInSilicoFitCards);
    _pendingInSilicoFitCards.clear();
    cards.forEach(card => {
      if (card.isConnected) _fitInSilicoPredictors(card);
    });
  });
}

window.addEventListener("resize", () => _scheduleInSilicoPredictorFit());
document.addEventListener("toggle", ev => {
  if (ev.target.matches?.(".litvar2-references details")) {
    _scheduleInSilicoPredictorFit(ev.target.closest(".variant-card"));
  }
}, true);

// LoGoFunc emits strings like "GOF (0.123)*", "LOF (0.456)", or "Neutral (...)".
// A trailing star means probability > class-specific cutoff (deeper red);
// no star but class is GOF / LOF gives a lighter red. Neutral is a model-level
// negative call (light green), not calibrated ACMG BP4 evidence.
function classifyLoGoFunc(text) {
  if (text == null || text === "" || text === "—") return null;
  const s = String(text).trim();
  const m = s.match(/^(GOF|LOF|Neutral)/i);
  if (!m) return null;
  if (m[1].toUpperCase() === "NEUTRAL") return "sig-lb";
  return s.endsWith("*") ? "sig-p" : "sig-lp";
}

// MaxEntScan_diff has no reliable, general-purpose PP3/BP4 calibration.
// Keep it visibly yellow as contextual evidence instead of mapping an
// arbitrary raw-score difference onto ACMG evidence strength.
function classifyMaxEntScan(score) {
  if (score == null || score === "") return null;
  return Number.isFinite(Number(score)) ? "sig-vus" : null;
}

// PDIVAS paper sensitivity operating points (not PP3/BP4 calibration):
// ~0.501 gives 80% sensitivity; 0.082 gives 95% sensitivity.
// Source: Kurosawa R et al, BMC Genomics 2023.
function classifyPDIVAS(score) {
  if (score == null || score === "") return null;
  const x = Number(score);
  if (!Number.isFinite(x)) return null;
  if (x >= 0.501) return "sig-p";
  if (x >= 0.082) return "sig-lp";
  return "sig-vus";
}

// in_silico_prediction comes through as "<n_pathogenic> - <n_vus> - <n_benign>".
// Render each count as a coloured chip so the direction reads at a glance.
function fmtInSilico(text) {
  if (text == null || text === "") return "—";
  const m = String(text).match(/^\s*(\d+)\s*-\s*(\d+)\s*-\s*(\d+)\s*$/);
  if (!m) return escapeHtml(String(text));
  return `<span class="sig-p">${m[1]}</span> - `
       + `<span class="sig-vus">${m[2]}</span> - `
       + `<span class="sig-b">${m[3]}</span>`;
}

function formatClinvarDate(d) {  if (!d) return "";
  const s = String(d);
  const m = s.match(/^(\d{4})(\d{2})(\d{2})$/);
  if (m) return `${m[1]}-${m[2]}-${m[3]}`;
  return s;
}

function fmtNum(v, digits = 3) {
  if (v == null || v === "") return "—";
  const n = Number(v);
  if (!Number.isFinite(n)) return String(v);
  return n.toFixed(digits).replace(/\.?0+$/, "");
}

function fmtInt(v) {
  if (v == null || v === "") return "—";
  return Math.round(Number(v)).toString();
}

function fmtTxt(v) {
  if (v == null || v === "") return "—";
  return String(v);
}

function snvZygosityDisplay(v) {
  if (v == null || v === "") return "—";
  const raw = String(v).trim();
  const normalized = raw.toLowerCase().replace(/[_-]/g, " ");
  if (["heterozygous", "heterozygote", "het"].includes(normalized)) return "het";
  if (["homozygous", "homozygote", "homo", "hom", "hom alt", "homozygous alt"].includes(normalized)) return "hom";
  if (["hemizygous", "hemizygote", "hemi"].includes(normalized)) return "hemi";
  return raw;
}

function snvZygosityClass(v) {
  return ["hom", "hemi"].includes(snvZygosityDisplay(v).toLowerCase()) ? "sig-lp" : "";
}

// "21,18 (0.46)" — AD with VAF in parens. Either half falls back to a dash
// if the underlying field is missing, so a partially populated sample still
// renders cleanly.
// Sum AD ('4,6' / '4,6,0') → total DP. Returns null when AD is blank
// or contains non-numeric parts.
function adTotalDp(ad) {
  if (ad == null || ad === "") return null;
  const parts = String(ad).split(",").map(s => s.trim()).filter(Boolean);
  let sum = 0;
  for (const p of parts) {
    if (p === "." || p.toUpperCase() === "NA") continue;
    const n = Number(p);
    if (!Number.isFinite(n)) return null;
    sum += n;
  }
  return sum;
}

// `sig-lp` (the red ACMG-LP background) when total DP < 10 — clinical
// WGS convention; reviewer should IGV-confirm or Sanger-validate before
// reporting. Empty / unparseable AD → no class.
function lowDpClass(ad, cutoff = 10) {
  const dp = adTotalDp(ad);
  return (dp != null && dp < cutoff) ? "sig-lp" : "";
}

function fmtAdVaf(ad, vaf) {
  const adPart  = (ad == null || ad === "") ? "—" : String(ad);
  const vafPart = (vaf == null || vaf === "" || !Number.isFinite(Number(vaf)))
    ? "—"
    : fmtNum(vaf);
  return `${adPart} (${vafPart})`;
}

function fmtDepthSupport(v) {
  const dp = (v?.depth != null && v.depth !== "" && Number.isFinite(Number(v.depth)))
    ? fmtInt(v.depth)
    : "—";
  const ad = (v?.AD == null || v.AD === "") ? "—" : String(v.AD);
  const vaf = (v?.alt_af == null || v.alt_af === "" || !Number.isFinite(Number(v.alt_af)))
    ? "—"
    : fmtNum(v.alt_af);
  return `DP ${dp} · AD ${ad} · VAF ${vaf}`;
}

function depthSupportHint(v) {
  const lines = [];
  if (v?.low_depth) lines.push(`Low total depth (DP ${v.depth ?? "?"})`);
  if (v?.low_alt_support) lines.push(`Low ALT support (ALT AD ${v.alt_depth ?? "?"} < 10)`);
  if (v?.somatic) return `${lines.join("; ")} — 請核對 IGV、FILTER 與適合此低比例的驗證方法`;
  return lines.length ? `${lines.join("; ")} — 建議 IGV 複核，必要時 Sanger 確認` : "";
}

// ── IGV.js integration ─────────────────────────────────────────────
// Reviewer-side BAM viewer. Click the IGV button on any SNV / CNV /
// SV card → modal opens with igv.js pinned to that locus, BAM auto-
// detected from the sample's SID (sibling BAMs available as add-ons).
// Backend serves BAM/BAI via /api/igv/file with HTTP range support.

const IGV_SCRIPT_URL = "https://cdn.jsdelivr.net/npm/igv@2/dist/igv.min.js";
const IGV_ALIGNMENT_VISIBILITY_WINDOW = 5000000;
// WGS CNV/SV: reads in a multi-Mb window exhaust Chrome's memory, so the
// whole event is shown with the pipeline's copy-number coverage tracks
// and reads only load once the view is zoomed in to this width.
const IGV_CNV_WGS_ALIGNMENT_WINDOW = 200000;
const IGV_BREAKPOINT_FLANK = 2500;
const IGV_CNV_FLANK_FRACTION = 0.5;
const IGV_SRY_FLANK_FRACTION = 0.2;
const IGV_DEPTH_AUTOSCALE_GROUP = "ngs-ui-cnv-depth";
// Track order from the top: every sample's depth, then every sample's
// copy ratio, then BAF; reads go below all of them.
const IGV_COVERAGE_GROUP_ORDER = ["depth", "ratio", "baf"];
let _igvLoaded = null;       // Promise → resolves when window.igv exists
let _igvBrowser = null;       // current igv.js Browser instance
const _igvBams = [];          // [{label, path, sample_id, batch}]
let _igvSiblings = [];        // candidate add-ons from same batch
let _igvFolderBams = [];      // manual server-folder BAM candidates
let _igvFolderDirs = [];      // known server-side BAM folders
let _igvLocus = "";
let _igvSampleId = "";
let _igvVariant = null;
let _igvIsSry = false;
let _igvCoverage = [];        // CNV/SV: [{sample_id, label, bam_path, tracks}]
let _igvShowDepth = false;    // CNV/SV: mosdepth raw depth (on by default for WES)
let _igvShowReads = true;     // CNV/SV: alignment tracks (off by default for WES)
let _igvInitSeq = 0;          // guards overlapping _initIgvBrowser calls
let _igvOpenSeq = 0;          // guards late responses after reopening the modal
const _igvCovDataCache = new Map();  // `${path}|${chr}` → Promise<features[]>

function _loadIgvScript() {
  if (_igvLoaded) return _igvLoaded;
  _igvLoaded = new Promise((res, rej) => {
    const s = document.createElement("script");
    s.src = IGV_SCRIPT_URL; s.async = true;
    s.onload = () => res(window.igv);
    s.onerror = () => rej(new Error("failed to load igv.js"));
    document.head.appendChild(s);
  });
  return _igvLoaded;
}

function _bamUrl(path) {
  return `${API_BASE}/igv/file?path=${encodeURIComponent(path)}`;
}

function _bamIndexUrl(bam) {
  const indexPath = bam?.index_path || (bam?.path ? `${bam.path}.bai` : "");
  return _bamUrl(indexPath);
}

// Pick a locus string ("chr1:12345-12545") with padding from a variant
// payload. SNV/Indel gets ~100bp context; CNV/SV gets 50% flanks on each
// side so the coverage inside the event can be compared with enough
// normal sequence around it (SRY keeps 20%).
function _igvLocusFor(v, opts = {}) {
  if (v.specialized?.evidence?.length) {
    const positions = v.specialized.evidence.flatMap(r => {
      const own = r.CHROM && r.POS ? [`${r.CHROM}:${Math.max(1, r.POS - 100)}-${r.POS + 100}`] : [];
      const related = String(r.info?.JIDS || "").split(",").map(x => x.match(/^(chr[^_]+)_(\d+)_(\d+)$/)).filter(Boolean)
        .map(m => `${m[1]}:${Math.max(1, Number(m[2]) - 100)}-${Number(m[3]) + 100}`);
      return [...own, ...related];
    });
    return [...new Set(positions)].join(" ");
  }
  if (!v) return "";
  if (v.gba && v.POS) {
    const geneRegion = `${_normalizeChrom(v.CHROM)}:${Math.max(1, v.POS - 100)}-${(v.END || v.POS) + 100}`;
    const homologous = (v.gba.evidence || []).flatMap(r => String(r.info?.JIDS || "").split(","))
      .map(s => /^(chr\w+)_(\d+)_(\d+)$/.exec(s))
      .filter(m => m && Math.abs(Number(m[2]) - v.POS) > 10000);
    if (!homologous.length) return geneRegion;
    const low = Math.min(...homologous.map(m => Number(m[2])));
    const high = Math.max(...homologous.map(m => Number(m[3])));
    return `${geneRegion} ${homologous[0][1]}:${low - 100}-${high + 100}`;
  }
  const chrom = _normalizeChrom(v.CHROM || "");
  if (!chrom) return "";
  const start = Number(v.POS);
  const isCnvSv = v.END != null && v.REF == null && v.ALT == null;
  const end = isCnvSv ? Number(v.END) : start + Math.max(1, (v.REF || "A").length);
  if (!Number.isFinite(start)) return chrom;
  if (!Number.isFinite(end)) return chrom;
  // The coverage tracks show the whole view, so the flanks are no longer
  // trimmed to keep reads loaded (reads appear once zoomed in).
  const flank = v.igv_mode === "sry" ? IGV_SRY_FLANK_FRACTION : IGV_CNV_FLANK_FRACTION;
  const pad = isCnvSv ? Math.max(1, Math.ceil((end - start) * flank)) : 100;
  return `${chrom}:${Math.max(1, start - pad)}-${end + pad}`;
}

function _igvRoiFor(v) {
  if (!v || v.END == null || v.REF != null || v.ALT != null) return undefined;
  const chr = _normalizeChrom(v.CHROM || "");
  const start = Number(v.POS);
  const end = Number(v.END);
  if (!chr || !Number.isFinite(start) || !Number.isFinite(end)) return undefined;
  const source = (v.source || "SV").toUpperCase();
  const svType = v.sv_type || "";
  return [{
    name: `${source} ${svType} ${chr}:${start}-${end}`.trim(),
    color: "rgba(220, 38, 38, 0.18)",
    features: [{ chr, start: Math.max(0, start - 1), end }],
  }];
}

// CNV/SV (not the SRY shortcut or specialized-caller loci) get the
// coverage-track view.
function _igvIsCnvSvView(v, isSry = false) {
  if (!v || isSry || v.gba || v.specialized?.evidence?.length) return false;
  return v.END != null && v.REF == null && v.ALT == null;
}

function _igvAlignmentWindow(cnvView, wgs) {
  return cnvView && wgs ? IGV_CNV_WGS_ALIGNMENT_WINDOW : IGV_ALIGNMENT_VISIBILITY_WINDOW;
}

function _igvBreakpointLoci(v) {
  const chr = _normalizeChrom(v?.CHROM || "");
  const start = Number(v?.POS);
  const end = Number(v?.END);
  if (!chr || !Number.isFinite(start) || !Number.isFinite(end)) return null;
  const win = (p) => `${chr}:${Math.max(1, p - IGV_BREAKPOINT_FLANK)}-${p + IGV_BREAKPOINT_FLANK}`;
  return { left: win(start), right: win(end) };
}

// CNV/SV defaults: WES shows copy ratio + mosdepth depth only (BAF from
// a handful of exome SNVs and the reads, whose coverage mosdepth already
// shows, add little); WGS keeps BAF and reads, depth off.
function _igvCnvDefaults(wgs) {
  return wgs
    ? { showDepth: false, showReads: true, showBaf: true }
    : { showDepth: true, showReads: false, showBaf: false };
}

// igv.js track configs for one sample's coverage files. `dataFor(track)`
// returns inline features for the text formats (GATK / CNVkit / mosdepth);
// bigWig files are read by igv.js itself through /api/igv/file.
function _igvCoverageTrackConfigs(sample, dataFor, showDepth, opts = {}) {
  const showBaf = opts.showBaf !== false;
  const label = sample.label || sample.sample_id || "";
  const src = (t, extra) => t.format === "bigwig"
    ? { format: "bigwig", url: _bamUrl(t.path), ...extra }
    : { features: dataFor(t) || [], ...extra };
  const byRole = (role) => (sample.tracks || []).find(t => t.role === role);
  const out = [];
  const signal = byRole("signal");
  const segment = byRole("segment");
  const signalCfg = signal && {
    type: "wig", name: `${label} · ${signal.label}`, graphType: "points", pointSize: 2,
    color: "rgb(90, 90, 90)", altColor: "rgb(90, 90, 90)",
    ...src(signal),
  };
  const segmentCfg = segment && {
    type: "wig", name: `${label} · ${segment.label}`, graphType: "line",
    color: "rgb(234, 88, 12)", altColor: "rgb(234, 88, 12)",
    ...src(segment),
  };
  const parts = [signalCfg, segmentCfg].filter(Boolean);
  if (parts.length) {
    out.push({
      type: "merged", ngsGroup: "ratio",
      name: `${label} copy ratio (log2)`,
      height: 90, min: -2, max: 2, autoscale: false,
      tracks: parts,
    });
  }
  const baf = byRole("baf");
  if (!showBaf) {
    // WES: BAF not shown.
  } else if (baf && baf.format === "baf") {
    // From the SNV VCF: folded BAF (het ≈ 0.5, hom ≈ 1; a deletion or LOH
    // leaves only the top band) and the share of het sites per run of
    // sites (≈0 across a deletion / LOH, and on a male chrX).
    const d = dataFor(baf) || {};
    out.push({
      type: "wig", ngsGroup: "baf", name: `${label} · BAF（對折）`, graphType: "points", pointSize: 2,
      height: 50, min: 0.5, max: 1, autoscale: false, color: "rgb(37, 99, 235)",
      features: d.points || [],
    });
    out.push({
      type: "wig", ngsGroup: "baf", name: `${label} · 異合子比例`, graphType: "bar",
      height: 40, min: 0, max: 1, autoscale: false, color: "rgb(13, 148, 136)",
      features: d.het || [],
    });
  } else if (baf) {
    out.push({
      type: "wig", ngsGroup: "baf", name: `${label} · ${baf.label}`, graphType: "points", pointSize: 2,
      height: 50, min: 0, max: 1, autoscale: false, color: "rgb(37, 99, 235)",
      ...src(baf),
    });
  }
  const depth = byRole("depth");
  if (depth && showDepth) {
    // One shared y-axis across samples so their depths compare directly
    // (inline features only; reads are never in this group).
    out.push({
      type: "wig", ngsGroup: "depth", name: `${label} · ${depth.label}`, graphType: "bar",
      height: 50, autoscale: true, autoscaleGroup: IGV_DEPTH_AUTOSCALE_GROUP,
      color: "rgb(120, 120, 120)",
      ...src(depth),
    });
  }
  return out;
}

function _igvOrderCoverageTracks(perSample) {
  const rank = (cfg) => {
    const i = IGV_COVERAGE_GROUP_ORDER.indexOf(cfg.ngsGroup);
    return i < 0 ? IGV_COVERAGE_GROUP_ORDER.length : i;
  };
  const flat = perSample.flatMap((cfgs, sampleIdx) => cfgs.map((cfg, i) => ({ cfg, sampleIdx, i })));
  flat.sort((a, b) => rank(a.cfg) - rank(b.cfg) || a.sampleIdx - b.sampleIdx || a.i - b.i);
  return flat.map(x => x.cfg);
}

// igv.js takes a key that is present in a track config even when its value
// is undefined (config.hasOwnProperty(key) ? config[key] : default), so an
// `showAlignments: undefined` hides every read. Drop undefined keys.
function _igvDefinedOnly(config) {
  return Object.fromEntries(Object.entries(config).filter(([, v]) => v !== undefined));
}

// A round y-axis maximum just above `value`.
function _igvNiceMax(value) {
  if (!(value > 0)) return undefined;
  const base = 10 ** Math.floor(Math.log10(value));
  for (const m of [1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10]) if (m * base >= value) return m * base;
  return 10 * base;
}

// Highest mosdepth depth inside [start, end) across samples (features
// already loaded for the event chromosome).
function _igvMaxDepthIn(featureLists, start, end) {
  let max = 0;
  for (const list of featureLists) {
    for (const f of list || []) {
      if (f.end > start && f.start < end && f.value > max) max = f.value;
    }
  }
  return max;
}

function _igvLocusRange(locus) {
  const m = /^([^:\s]+):(\d+)-(\d+)$/.exec(String(locus || "").replace(/,/g, ""));
  return m ? { chr: m[1], start: Number(m[2]) - 1, end: Number(m[3]) } : null;
}

function _igvVariantTitleFor(v) {
  if (!v) return { label: "", coordinate: "" };
  const build = state.data?.genome_build || "hg38";
  if ((v.source || "").toLowerCase() === "mito" || String(v.CHROM || "").replace(/^chr/i, "").toUpperCase() === "M") {
    const hgvs = v.HGVS_M || `m.${v.POS || "?"}${v.REF || ""}>${v.ALT || ""}`;
    const id = v.id || `${v.CHROM}-${v.POS}-${v.REF}-${v.ALT}`;
    return {
      label: hgvs,
      coordinate: `[${build}] ${id}`,
    };
  }
  if (v.igv_label) {
    return {
      label: v.igv_label,
      coordinate: `[${build}] ${_normalizeChrom(v.CHROM || "?")}:${v.POS || "?"}-${v.END || "?"}`,
    };
  }
  if (v.REF != null && v.ALT != null) {
    const id = v.id || `${v.CHROM}-${v.POS}-${v.REF}-${v.ALT}`;
    return {
      label: displaySnvHgvs(v, id),
      coordinate: `[${build}] ${id}`,
    };
  }
  const source = (v.source || "SV").toUpperCase();
  const svType = v.sv_type || "";
  const annotSvId = v.AnnotSV_ID || v.id || "";
  return {
    label: [source, svType, annotSvId].filter(Boolean).join(" "),
    coordinate: `[${build}] ${_normalizeChrom(v.CHROM || "?")}:${v.POS || "?"}-${v.END || "?"}`,
  };
}

function displaySnvHgvs(v, fallback = "") {
  const raw = String(v?.HGVS || fallback || "").trim();
  const transcript = String(v?.transcript || "").trim();
  const parts = raw.split(":");
  const txIndex = parts.findIndex(p => /^ENST\d+(?:\.\d+)?$/i.test(p));
  const enst = txIndex >= 0 ? parts[txIndex] : transcript;
  if (!/^ENST/i.test(enst || "")) return raw || fallback;
  const enstBase = enst.split(".")[0].toUpperCase();
  const mane = Array.isArray(v?.MANE_ALL) ? v.MANE_ALL : [];
  const hit = mane.find(row => {
    const type = String(row?.transcript_type || "").toUpperCase();
    const rowEnst = String(row?.enst || "").split(".")[0].toUpperCase();
    const nm = String(row?.transcript || "");
    return type === "MANE_SELECT" && rowEnst === enstBase && /^NM_/i.test(nm);
  });
  const nm = String(hit?.transcript || "");
  if (!nm) return raw || fallback;
  if (txIndex >= 0) {
    parts[txIndex] = nm;
    return parts.map((part) => {
      if (/^ENSP\d+(?:\.\d+)?$/i.test(part)) return "";
      return part;
    }).filter(Boolean).join(":");
  }
  if (!raw) return nm;
  return raw.replace(enst, nm);
}

function _maneDisplayTranscript(row) {
  const nm = String(row?.transcript || "").trim();
  const enst = String(row?.enst || "").trim();
  if (/^NM_/i.test(nm)) return nm;
  if (/^NM_/i.test(enst)) return enst;
  return nm || enst;
}

function _maneDisplayHgvs(row, key) {
  const value = String(row?.[key] || "").trim();
  const nm = String(row?.refseq_transcript || row?.transcript || "").trim();
  const enst = String(row?.ensembl_transcript || row?.enst || "").trim();
  if (/^NM_/i.test(nm) && enst && value.startsWith(`${enst}:`)) {
    return `${nm}:${value.split(":", 2)[1] || ""}`;
  }
  return value;
}

function _selectedTranscriptOption(v, id) {
  const options = Array.isArray(v?.transcript_options) ? v.transcript_options : [];
  if (!options.length) return null;
  const selected = String(getEdit(id, "selected_transcript_key") || "").trim();
  if (selected) {
    const hit = options.find(opt => String(opt?.key || "") === selected);
    if (hit) return hit;
  }
  const def = String(v?.default_transcript_key || v?.selected_transcript_key || "").trim();
  if (def) {
    const hit = options.find(opt => String(opt?.key || "") === def);
    if (hit) return hit;
  }
  return options[0] || null;
}

function _variantWithSelectedTranscript(v, id) {
  const opt = _selectedTranscriptOption(v, id);
  if (!opt) return v;
  return {
    ...v,
    gene_symbol: opt.gene_symbol || v.gene_symbol,
    transcript: opt.transcript || v.transcript,
    ensembl_transcript: opt.ensembl_transcript || v.ensembl_transcript,
    refseq_transcript: opt.refseq_transcript || v.refseq_transcript,
    refseq_protein: opt.refseq_protein || v.refseq_protein,
    mane_status: opt.mane_status || v.mane_status,
    transcript_type: opt.transcript_type || v.transcript_type,
    HGVS_C: opt.HGVS_C || v.HGVS_C,
    HGVS_P: opt.HGVS_P || v.HGVS_P,
    HGVS: opt.HGVS || v.HGVS,
    Consequence: opt.Consequence || v.Consequence,
    impact: opt.impact || v.impact,
    exon: opt.exon || v.exon,
    intron: opt.intron || v.intron,
    hgnc_id: opt.hgnc_id || v.hgnc_id,
    disease_associated: opt.disease_associated ?? v.disease_associated,
    selected_transcript_key: opt.key || v.selected_transcript_key,
  };
}

function _transcriptOptionLabel(opt) {
  const refseq = String(opt?.refseq_transcript || "").trim();
  const enst = String(opt?.ensembl_transcript || opt?.transcript || "").trim();
  const tx = refseq && enst && refseq !== enst ? `${refseq} / ${enst}` : (refseq || enst);
  const bits = [
    opt?.transcript_type || "",
    opt?.gene_symbol || "",
    tx,
    _maneDisplayHgvs(opt || {}, "HGVS_C") || opt?.HGVS_C || "",
    _maneDisplayHgvs(opt || {}, "HGVS_P") || opt?.HGVS_P || "",
    opt?.Consequence || "",
  ].filter(Boolean);
  return bits.join(" · ");
}

function renderTranscriptPicker(v, id) {
  const options = Array.isArray(v?.transcript_options) ? v.transcript_options : [];
  if (options.length <= 1) return "";
  const selected = _selectedTranscriptOption(v, id)?.key || "";
  const rows = options.map(opt => `
    <option value="${escapeAttr(opt.key || "")}" ${String(opt.key || "") === selected ? "selected" : ""}>
      ${escapeHtml(_transcriptOptionLabel(opt))}
    </option>`).join("");
  return `<span class="transcript-picker" title="選擇這張卡片與 DOCX 報告使用的 transcript">
    <span class="transcript-arrow" aria-hidden="true">▾</span>
    <select class="transcript-select" data-id="${escapeAttr(id)}">${rows}</select>
  </span>`;
}

function _sryIgvRegion() {
  // SRY gene coordinates from the reference assemblies used by the UI.
  // Keep this as a lightweight pseudo-variant so it follows the same
  // modal, BAM lookup, sibling-track and local-reference path as cards.
  return state.data?.genome_build === "hg19"
    ? { source: "gene", sv_type: "SRY", igv_label: "SRY", igv_mode: "sry", CHROM: "chrY", POS: 2654896, END: 2655723 }
    : { source: "gene", sv_type: "SRY", igv_label: "SRY", igv_mode: "sry", CHROM: "chrY", POS: 2786855, END: 2787682 };
}

async function openIgvModal(variant) {
  const modal = document.getElementById("igv-modal");
  if (!modal) return;
  const sid = state.data?.sample_id || state.currentLIS || "";
  _igvSampleId = sid;
  _igvVariant = variant;
  _igvIsSry = variant?.igv_mode === "sry";
  const cnvView = _igvIsCnvSvView(variant, _igvIsSry);
  const wgs = isWgsTestType(currentSampleTestType());
  _igvLocus = _igvLocusFor(variant, { wgs: cnvView && wgs });
  const openSeq = ++_igvOpenSeq;
  const variantTitle = _igvVariantTitleFor(variant);
  document.getElementById("igv-title").textContent = `IGV — ${sid || "?"}`;
  document.getElementById("igv-locus").textContent = _igvLocus ? `(${_igvLocus})` : "";
  document.getElementById("igv-variant-title").textContent = variantTitle.label;
  document.getElementById("igv-variant-coordinate").textContent =
    variantTitle.coordinate ? `(${variantTitle.coordinate})` : "";
  document.getElementById("igv-bam-hint").textContent = "";
  document.getElementById("igv-load-status").textContent = "";
  document.getElementById("igv-host").innerHTML = "";
  document.getElementById("igv-bam-folder-panel").hidden = true;
  document.getElementById("igv-bam-folder-dir-select").innerHTML = '<option value="">— 選擇 BAM 資料夾 —</option>';
  document.getElementById("igv-bam-folder-select").innerHTML = '<option value="">— 選擇要加入的 BAM —</option>';
  const loadBtn = document.getElementById("igv-load-btn");
  loadBtn.disabled = true;
  loadBtn.textContent = "載入 IGV";
  _igvInitSeq += 1;
  if (_igvBrowser && window.igv) {
    try { window.igv.removeBrowser(_igvBrowser); } catch {}
  }
  _igvBrowser = null;
  _igvBams.length = 0;
  _igvSiblings = [];
  _igvCoverage = [];
  const cnvDefaults = _igvCnvDefaults(wgs);
  _igvShowDepth = cnvView && cnvDefaults.showDepth;
  _igvShowReads = !cnvView || cnvDefaults.showReads;
  _igvCovDataCache.clear();
  _renderIgvCoverage({ cnvView, wgs, loading: cnvView });
  _igvUpdateBreakpointButtons();
  _igvFolderBams = [];
  _igvFolderDirs = [];
  modal.classList.remove("hidden");

  // Look up the primary BAM + sibling list for this sample.
  let bamIndex;
  try {
    const chromParam = _normalizeChrom(variant?.CHROM || "");
    bamIndex = await apiFetch(`/igv/bams?sample_id=${encodeURIComponent(sid)}`
      + (chromParam ? `&chrom=${encodeURIComponent(chromParam)}` : ""));
    if (variant?.somatic && variant.somatic_bam) {
      const somaticInfo = await somaticApi(sid);
      const selectedBam = somaticInfo.bams.find(b => b.path === variant.somatic_bam);
      if (!selectedBam) throw new Error("本次 Somatic 分析的 BAM 已無法讀取");
      bamIndex = { ...bamIndex, primary: selectedBam, siblings: [] };
    }
  } catch (e) {
    document.getElementById("igv-bam-hint").textContent = "BAM 查詢失敗：" + (e.message || e);
    _renderIgvBamList();
    return;
  }
  if (bamIndex?.primary) {
    _igvBams.push(bamIndex.primary_sex ? { ...bamIndex.primary, sex: bamIndex.primary_sex } : bamIndex.primary);
  }
  // SRY and WGS CNV/SV: only the sample's own BAM is listed by default; WGS
  // CNV/SV compares siblings through their coverage tracks instead. WES
  // CNV/SV lists the siblings' BAMs too (reads stay hidden until ticked and
  // then show only their coverage).
  if (_igvIsSry || (cnvView && wgs)) {
    _igvSiblings = [...(bamIndex?.siblings || [])];
  } else {
    for (const sib of (bamIndex?.siblings || [])) _igvBams.push(sib);
  }
  const batch = bamIndex?.primary?.batch;
  if (Array.isArray(bamIndex?.batch_samples)) {
    // Already the whole batch, closest numbers first (same sex first on chrX/Y).
    const resolvedSid = bamIndex?.resolved_sample_id || sid;
    const candidates = [..._igvSiblings, ...bamIndex.batch_samples].filter(s => s.sample_id !== resolvedSid);
    _igvSiblings = Array.from(new Map(candidates.map(s => [s.path, s])).values());
  } else if (batch) {
    try {
      const more = await apiFetch(`/igv/batch-samples?batch=${encodeURIComponent(batch)}`);
      const resolvedSid = bamIndex?.resolved_sample_id || sid;
      const candidates = [..._igvSiblings, ...(more?.samples || [])]
        .filter(s => s.sample_id !== resolvedSid);
      _igvSiblings = Array.from(new Map(candidates.map(s => [s.path, s])).values());
    } catch {
      if (!_igvIsSry && !cnvView) _igvSiblings = [];
    }
  }
  _renderIgvBamList();
  if (cnvView) {
    const covBams = [_igvBams[0], ...(bamIndex?.siblings || [])].filter(Boolean);
    await _igvAddCoverage(covBams, openSeq);
    if (openSeq !== _igvOpenSeq) return;
    _renderIgvCoverage({ cnvView, wgs });
  }

  if (!_igvBams.length) {
    document.getElementById("igv-bam-hint").textContent =
      "找不到對應的 BAM（搜尋路徑：" + (bamIndex?.roots || []).join(", ") + "）";
    return;
  }
  loadBtn.disabled = false;
  document.getElementById("igv-load-status").textContent = "確認 BAM 列表後按「載入 IGV」開始載入";
}

function closeIgvModal() {
  document.getElementById("igv-modal")?.classList.add("hidden");
  _igvInitSeq += 1;
  _igvOpenSeq += 1;
  if (_igvBrowser && window.igv) {
    try { window.igv.removeBrowser(_igvBrowser); } catch {}
  }
  _igvBrowser = null;
  _igvVariant = null;
  _igvIsSry = false;
  document.getElementById("igv-host").innerHTML = "";
}

async function _initIgvBrowser() {
  const seq = ++_igvInitSeq;
  const igv = await _loadIgvScript();
  if (seq !== _igvInitSeq) return;
  // Release the previous browser (and every read it cached) before
  // building a new one; clearing the DOM alone kept it in memory.
  if (_igvBrowser) {
    try { igv.removeBrowser(_igvBrowser); } catch {}
    _igvBrowser = null;
    _igvUpdateBreakpointButtons();
  }
  const host = document.getElementById("igv-host");
  host.innerHTML = "";
  const cnvView = _igvIsCnvSvView(_igvVariant, _igvIsSry);
  const wgs = isWgsTestType(currentSampleTestType());
  const build = state.data?.genome_build === "hg19" ? "hg19" : "hg38";
  // A shared y-axis (autoscaleGroup) makes igv.js load every read in view
  // even past the visibility window (Browser.updateViews → getInViewFeatures),
  // which is what exhausted memory on large CNVs. CNV/SV views compare
  // samples with the coverage tracks instead (only SRY keeps it).
  const coverageAutoscaleGroup = _igvRoiFor(_igvVariant) && !cnvView
    ? "ngs-ui-cnv-sv-coverage"
    : undefined;
  const variantSource = String(_igvVariant?.source || "").toLowerCase();
  // CNV/SV reads only appear zoomed in (one BAM by default): give them room.
  const alignmentTrackHeight = variantSource === "cnv" || variantSource === "sv"
    ? (cnvView ? 150 : 50)
    : 300;
  const showReads = !cnvView || _igvShowReads;
  // WES CNV/SV reads: coverage only, one fixed scale for every sample (from
  // the samples' mosdepth depth in view). A shared autoscaleGroup would load
  // every read in view regardless of the visibility window.
  const coverageOnly = cnvView && !wgs;
  const readsMax = coverageOnly && showReads ? await _igvReadsCoverageMax() : undefined;
  if (seq !== _igvInitSeq) return;
  const tracks = (showReads ? _igvBams : []).map(b => _igvDefinedOnly({
    name: b.label,
    type: "alignment",
    format: "bam",
    displayMode: "SQUISHED",
    height: coverageOnly ? 50 : alignmentTrackHeight,
    showAlignments: coverageOnly ? false : undefined,
    coverageTrackHeight: coverageOnly ? 50 : undefined,
    visibilityWindow: _igvAlignmentWindow(cnvView, wgs),
    autoscaleGroup: coverageAutoscaleGroup,
    autoscale: _igvIsSry || readsMax ? false : undefined,
    max: _igvIsSry ? 100 : readsMax,
    url: _bamUrl(b.path),
    indexURL: _bamIndexUrl(b),
  }));
  // igv.js's default hg38 reference is hosted on AWS S3, which is
  // blocked on the hospital intranet. Ask the backend for a custom
  // genome config pointing at our proxied local fasta + fai. hg19 is
  // not in scope yet — falls through to the default string config.
  let genomeOpt = build;
  if (build === "hg38") {
    try {
      const g = await apiFetch(`/igv/genome?build=hg38`);
      if (g?.ok && g.config) genomeOpt = g.config;
      else throw new Error(g?.reason || "no local hg38 reference");
    } catch (e) {
      throw new Error("無法載入本機 hg38 reference：" + (e.message || e)
        + "（在伺服器設 NGS_UI_IGV_REF_DIR 指向 hg38.fa + hg38.fa.fai）");
    }
  }
  const coverageTracks = cnvView ? await _igvCoverageTracksForView() : [];
  if (seq !== _igvInitSeq) return;
  const browser = await igv.createBrowser(host, {
    reference: typeof genomeOpt === "string" ? undefined : genomeOpt,
    genome:    typeof genomeOpt === "string" ? genomeOpt : undefined,
    locus:     _igvLocus || undefined,
    roi:       _igvRoiFor(_igvVariant) || undefined,
    tracks:    [...coverageTracks, ...tracks],
  });
  if (seq !== _igvInitSeq) {
    try { igv.removeBrowser(browser); } catch {}
    return;
  }
  _igvBrowser = browser;
  _igvUpdateBreakpointButtons();
}

function _igvCovData(path, chr) {
  const key = `${path}|${chr}`;
  if (!_igvCovDataCache.has(key)) {
    const p = apiFetch(`/igv/cnv-data?path=${encodeURIComponent(path)}&chr=${encodeURIComponent(chr)}`)
      .then(res => (res?.starts || []).map((s, i) => ({ chr, start: s, end: res.ends[i], value: res.values[i] })))
      .catch((e) => {
        _igvCovDataCache.delete(key);
        const status = document.getElementById("igv-load-status");
        if (status) status.textContent = `coverage 讀取失敗：${e.message || e}`;
        return [];
      });
    _igvCovDataCache.set(key, p);
  }
  return _igvCovDataCache.get(key);
}

function _igvBafData(path, chr) {
  const key = `baf|${path}|${chr}`;
  if (!_igvCovDataCache.has(key)) {
    const p = apiFetch(`/igv/baf-data?path=${encodeURIComponent(path)}&chr=${encodeURIComponent(chr)}`)
      .then(res => ({
        points: (res?.points?.starts || []).map((s, i) => ({ chr, start: s, end: s + 1, value: res.points.values[i] })),
        het: (res?.het?.starts || []).map((s, i) => ({ chr, start: s, end: res.het.ends[i], value: res.het.values[i] })),
      }))
      .catch((e) => {
        _igvCovDataCache.delete(key);
        const status = document.getElementById("igv-load-status");
        if (status) status.textContent = `BAF 讀取失敗：${e.message || e}`;
        return { points: [], het: [] };
      });
    _igvCovDataCache.set(key, p);
  }
  return _igvCovDataCache.get(key);
}

async function _igvCoverageTracksForView() {
  const chr = _normalizeChrom(_igvVariant?.CHROM || "");
  if (!chr || !_igvCoverage.length) return [];
  const { showBaf } = _igvCnvDefaults(isWgsTestType(currentSampleTestType()));
  const textTracks = _igvCoverage.flatMap(s => s.tracks || [])
    .filter(t => t.format !== "bigwig" && (t.role !== "depth" || _igvShowDepth)
      && (t.role !== "baf" || showBaf));
  const loaded = new Map();
  await Promise.all(textTracks.map(async t => loaded.set(t.path,
    await (t.format === "baf" ? _igvBafData(t.path, chr) : _igvCovData(t.path, chr)))));
  return _igvOrderCoverageTracks(
    _igvCoverage.map(s => _igvCoverageTrackConfigs(s, t => loaded.get(t.path), _igvShowDepth, { showBaf })));
}

// y-axis maximum shared by every sample's read coverage (WES CNV/SV),
// from the samples' mosdepth depth in the opening view.
async function _igvReadsCoverageMax() {
  const range = _igvLocusRange(_igvLocus);
  const chr = _normalizeChrom(_igvVariant?.CHROM || "");
  if (!range || !chr) return undefined;
  const depthTracks = _igvCoverage.flatMap(s => s.tracks || []).filter(t => t.role === "depth");
  if (!depthTracks.length) return undefined;
  const lists = await Promise.all(depthTracks.map(t => _igvCovData(t.path, chr)));
  // Per-base read depth runs above the per-target mosdepth mean: leave room.
  return _igvNiceMax(_igvMaxDepthIn(lists, range.start, range.end) * 1.5);
}

async function _igvAddCoverage(bams, openSeq = _igvOpenSeq) {
  const want = bams.filter(b => b?.path && !_igvCoverage.some(c => c.bam_path === b.path));
  if (!want.length) return false;
  let res;
  try {
    res = await apiFetch(`/igv/cnv-tracks?${want.map(b => `bam=${encodeURIComponent(b.path)}`).join("&")}`);
  } catch (e) {
    if (openSeq === _igvOpenSeq) {
      document.getElementById("igv-cov-hint").textContent = "coverage 查詢失敗：" + (e.message || e);
    }
    return false;
  }
  if (openSeq !== _igvOpenSeq) return false;
  let added = false;
  for (const b of want) {
    const hit = (res?.samples || []).find(s => s.bam === b.path);
    if (!hit?.tracks?.length || _igvCoverage.some(c => c.bam_path === b.path)) continue;
    _igvCoverage.push({ sample_id: b.sample_id, label: b.sample_id || b.label, sex: b.sex || "", bam_path: b.path, tracks: hit.tracks });
    added = true;
  }
  return added;
}

const IGV_COV_KIND_SHORT = {
  dragen_tn: "DRAGEN tn", dragen_seg: "DRAGEN seg", dragen_baf: "BAF", vcf_baf: "BAF（SNV VCF）",
  gatk_cr: "GATK copy ratio", cnvkit_cnr: "CNVkit bins", cnvkit_cns: "CNVkit seg", mosdepth: "mosdepth depth",
};

function _renderIgvCoverage({ cnvView, wgs, loading = false } = {}) {
  const section = document.getElementById("igv-cov-section");
  if (!section) return;
  section.hidden = !cnvView;
  document.getElementById("igv-cov-add-btn").hidden = !cnvView;
  if (!cnvView) return;
  const ul = document.getElementById("igv-cov-list");
  const { showBaf } = _igvCnvDefaults(wgs);
  ul.innerHTML = _igvCoverage.map((c, i) => `
    <li>
      <span class="igv-bam-label">${escapeHtml(c.label + _igvSexTag(c))}</span>
      <span class="igv-bam-path">${escapeHtml((c.tracks || []).filter(t => showBaf || t.role !== "baf")
        .map(t => IGV_COV_KIND_SHORT[t.kind] || t.kind).join(" · "))}</span>
      <button type="button" class="igv-cov-remove" data-idx="${i}" title="移除">×</button>
    </li>`).join("");
  const hasDepth = _igvCoverage.some(c => (c.tracks || []).some(t => t.role === "depth"));
  const depthLabel = document.getElementById("igv-cov-depth-label");
  depthLabel.hidden = !hasDepth;
  document.getElementById("igv-cov-depth").checked = _igvShowDepth;
  document.getElementById("igv-cov-reads").checked = _igvShowReads;
  const reads = !wgs
    ? (_igvShowReads
      ? `reads 只顯示 coverage（各樣本同一刻度），放大到 ${IGV_ALIGNMENT_VISIBILITY_WINDOW / 1000000} Mb 以內才載入。`
      : "reads 預設不載入（深度已在 mosdepth 軌），需要時勾選「顯示 reads」。")
    : !_igvShowReads
      ? "reads 未載入，需要時勾選「顯示 reads」。"
      : `reads 只在放大到 ${IGV_CNV_WGS_ALIGNMENT_WINDOW / 1000} kb 以內時載入，可按「左斷點／右斷點」直接看斷點附近。`;
  document.getElementById("igv-cov-hint").textContent = loading
    ? "查詢 coverage 檔中…"
    : (_igvCoverage.length
      ? `整段以 coverage 曲線呈現（log2，0 為正常）；${reads}`
      : `找不到這個個案的 coverage 檔（舊批次可能沒有）；${reads}`);
}

function _igvUpdateBreakpointButtons() {
  const row = document.getElementById("igv-bp-buttons");
  if (!row) return;
  const show = _igvIsCnvSvView(_igvVariant, _igvIsSry) && !!_igvBreakpointLoci(_igvVariant);
  row.hidden = !show;
  for (const btn of row.querySelectorAll("button")) btn.disabled = !_igvBrowser;
}

// "· 男" / "· 女" after a sample label (set for chrX/chrY events only).
function _igvSexTag(s) {
  return s?.sex === "XY" ? " · 男" : s?.sex === "XX" ? " · 女" : "";
}

function _renderIgvBamList() {
  const ul = document.getElementById("igv-bam-list");
  ul.innerHTML = "";
  _igvBams.forEach((b, i) => {
    const li = document.createElement("li");
    li.innerHTML = `
      <span class="igv-bam-label">${escapeHtml(b.label + _igvSexTag(b))}</span>
      <span class="igv-bam-path">${escapeHtml(b.path)}</span>
      <button type="button" class="igv-bam-remove" data-idx="${i}" title="移除">×</button>
    `;
    ul.appendChild(li);
  });
  // Refresh the add-dropdown excluding already-loaded BAMs.
  const sel = document.getElementById("igv-bam-add-select");
  const loaded = new Set(_igvBams.map(b => b.path));
  const opts = ["<option value=\"\">— 加入同 batch 的 sample —</option>"];
  for (const s of _igvSiblings) {
    if (loaded.has(s.path)) continue;
    opts.push(`<option value="${escapeAttr(s.path)}">${escapeHtml(s.label + _igvSexTag(s))}</option>`);
  }
  sel.innerHTML = opts.join("");
}

async function _loadIgvBamFolders() {
  const select = document.getElementById("igv-bam-folder-dir-select");
  const hint = document.getElementById("igv-bam-hint");
  hint.textContent = "讀取 BAM 路徑中…";
  try {
    const payload = await apiFetch("/igv/bam-folders");
    _igvFolderDirs = payload?.folders || [];
    if (!_igvFolderDirs.length) {
      select.innerHTML = '<option value="">— 沒有可用 BAM 資料夾 —</option>';
      hint.textContent = "找不到可用 BAM 資料夾";
      return;
    }
    select.innerHTML = ['<option value="">— 選擇 BAM 資料夾 —</option>']
      .concat(_igvFolderDirs.map((f) =>
        `<option value="${escapeAttr(f.dir)}">${escapeHtml(f.label)} — ${escapeHtml(f.dir)}</option>`
      )).join("");
    hint.textContent = payload?.truncated
      ? `顯示前 ${_igvFolderDirs.length} 個 BAM 資料夾`
      : `找到 ${_igvFolderDirs.length} 個 BAM 資料夾`;
  } catch (e) {
    _igvFolderDirs = [];
    select.innerHTML = '<option value="">— 選擇 BAM 資料夾 —</option>';
    hint.textContent = "讀取 BAM 路徑失敗：" + (e.message || e);
  }
}

async function _loadIgvBamFolder() {
  const dirSelect = document.getElementById("igv-bam-folder-dir-select");
  const select = document.getElementById("igv-bam-folder-select");
  const hint = document.getElementById("igv-bam-hint");
  const dir = (dirSelect?.value || "").trim();
  if (!dir) {
    hint.textContent = "請先選擇 BAM 資料夾";
    return;
  }
  hint.textContent = "讀取 BAM 清單中…";
  try {
    const payload = await apiFetch(`/igv/bam-folder?dir=${encodeURIComponent(dir)}`);
    _igvFolderBams = payload?.samples || [];
    if (!_igvFolderBams.length) {
      select.innerHTML = '<option value="">— 此資料夾沒有可用 BAM —</option>';
      hint.textContent = "此資料夾沒有可用 BAM（會排除 .repeats.bam）";
      return;
    }
    const sid = String(_igvSampleId || "").replace(/-(dragen|nckuh|inhouse|WES|WGS)$/i, "");
    const preferred = _igvFolderBams.find(b => b.sample_id === sid) || _igvFolderBams[0];
    select.innerHTML = ['<option value="">— 選擇要加入的 BAM —</option>']
      .concat(_igvFolderBams.map((b) =>
        `<option value="${escapeAttr(b.path)}" ${b.path === preferred.path ? "selected" : ""}>${escapeHtml(b.label)} — ${escapeHtml(b.path)}</option>`
      )).join("");
    hint.textContent = `找到 ${_igvFolderBams.length} 個 BAM`;
  } catch (e) {
    _igvFolderBams = [];
    select.innerHTML = '<option value="">— 選擇要加入的 BAM —</option>';
    hint.textContent = "讀取資料夾失敗：" + (e.message || e);
  }
}

function _addIgvBamFolderSelection() {
  const select = document.getElementById("igv-bam-folder-select");
  const hint = document.getElementById("igv-bam-hint");
  const path = select?.value || "";
  const selected = _igvFolderBams.find(b => b.path === path);
  if (!selected) {
    hint.textContent = "請先選擇要加入的 BAM";
    return;
  }
  if (_igvBams.some(b => b.path === selected.path)) {
    hint.textContent = "此 BAM 已在比較清單中";
    return;
  }
  _igvBams.push(selected);
  _renderIgvBamList();
  _igvAfterBamAdded(selected);
  document.getElementById("igv-load-btn").disabled = false;
  document.getElementById("igv-load-status").textContent = "確認 BAM 列表後按「載入 IGV」開始載入";
  hint.textContent = "已加入其他路徑 BAM，可與原個案比較";
  if (_igvBrowser && !_igvIsCnvSvView(_igvVariant, _igvIsSry)) _initIgvBrowser().catch(() => {});
}

// CNV/SV: a BAM added for comparison also brings its coverage tracks.
async function _igvAfterBamAdded(bam) {
  const cnvView = _igvIsCnvSvView(_igvVariant, _igvIsSry);
  if (!cnvView) return;
  const openSeq = _igvOpenSeq;
  await _igvAddCoverage([bam], openSeq);
  if (openSeq !== _igvOpenSeq) return;
  _renderIgvCoverage({ cnvView, wgs: isWgsTestType(currentSampleTestType()) });
  if (_igvBrowser) _initIgvBrowser().catch(() => {});
}

document.addEventListener("click", (ev) => {
  if (ev.target.closest("#igv-bam-list .igv-bam-remove")) {
    const idx = Number(ev.target.dataset.idx);
    if (!Number.isFinite(idx)) return;
    _igvBams.splice(idx, 1);
    _renderIgvBamList();
    // If IGV is already loaded, reflect the change live; otherwise the
    // edit only affects the next 載入 IGV click.
    if (_igvBrowser) _initIgvBrowser().catch(() => {});
    return;
  }
  if (ev.target.id === "igv-bam-add-btn") {
    const sel = document.getElementById("igv-bam-add-select");
    const path = sel.value;
    if (!path) return;
    const found = _igvSiblings.find(s => s.path === path);
    if (!found || _igvBams.some(b => b.path === path)) return;
    _igvBams.push(found);
    _renderIgvBamList();
    if (_igvIsCnvSvView(_igvVariant, _igvIsSry)) _igvAfterBamAdded(found);
    else if (_igvBrowser) _initIgvBrowser().catch(() => {});
    return;
  }
  if (ev.target.id === "igv-cov-add-btn") {
    const path = document.getElementById("igv-bam-add-select").value;
    const found = _igvSiblings.find(s => s.path === path);
    const hint = document.getElementById("igv-cov-hint");
    if (!found) { hint.textContent = "請先在上方選一個同 batch 的 sample"; return; }
    if (_igvCoverage.some(c => c.bam_path === found.path)) { hint.textContent = "此 sample 的 coverage 已在清單中"; return; }
    const openSeq = _igvOpenSeq;
    _igvAddCoverage([found], openSeq).then((added) => {
      if (openSeq !== _igvOpenSeq) return;
      _renderIgvCoverage({ cnvView: true, wgs: isWgsTestType(currentSampleTestType()) });
      if (!added) hint.textContent = `${found.sample_id || found.label} 找不到 coverage 檔`;
      else if (_igvBrowser) _initIgvBrowser().catch(() => {});
    });
    return;
  }
  if (ev.target.closest("#igv-cov-list .igv-cov-remove")) {
    const idx = Number(ev.target.dataset.idx);
    if (!Number.isFinite(idx)) return;
    _igvCoverage.splice(idx, 1);
    _renderIgvCoverage({ cnvView: true, wgs: isWgsTestType(currentSampleTestType()) });
    if (_igvBrowser) _initIgvBrowser().catch(() => {});
    return;
  }
  const bpBtn = ev.target.closest("#igv-bp-buttons button[data-bp]");
  if (bpBtn) {
    if (!_igvBrowser) return;
    const loci = _igvBreakpointLoci(_igvVariant);
    const target = bpBtn.dataset.bp === "full" ? _igvLocus : loci?.[bpBtn.dataset.bp];
    if (target) _igvBrowser.search(target);
    return;
  }
  if (ev.target.id === "igv-bam-folder-toggle") {
    const panel = document.getElementById("igv-bam-folder-panel");
    panel.hidden = !panel.hidden;
    if (!panel.hidden) {
      if (!_igvFolderDirs.length) _loadIgvBamFolders();
      document.getElementById("igv-bam-folder-dir-select")?.focus();
    }
    return;
  }
  if (ev.target.id === "igv-bam-folder-refresh-btn") {
    _loadIgvBamFolders();
    return;
  }
  if (ev.target.id === "igv-bam-folder-add-btn") {
    _addIgvBamFolderSelection();
    return;
  }
  if (ev.target.id === "igv-load-btn") {
    const btn = ev.target;
    if (btn.disabled) return;
    btn.disabled = true;
    const status = document.getElementById("igv-load-status");
    status.textContent = "載入中…";
    _initIgvBrowser()
      .then(() => {
        status.textContent = "已載入 ✓";
        btn.textContent = "重新載入";
        btn.disabled = false;
      })
      .catch((e) => {
        document.getElementById("igv-host").textContent =
          "IGV 初始化失敗：" + (e.message || e);
        status.textContent = "";
        btn.disabled = false;
      });
    return;
  }
  if (ev.target.id === "btn-igv-sry") {
    openIgvModal(_sryIgvRegion());
    return;
  }
  // IGV launch buttons on variant / CNV-SV cards.
  const igvBtn = ev.target.closest(".btn-igv");
  if (igvBtn) {
    ev.preventDefault();
    const id = igvBtn.dataset.id;
    const variant = _findVariantById(id);
    openIgvModal(variant);
  }
});

document.addEventListener("keydown", (ev) => {
  if (ev.target.id === "igv-bam-folder-dir-select" && ev.key === "Enter") {
    _loadIgvBamFolder();
  }
});

document.addEventListener("change", (ev) => {
  if (ev.target.id === "igv-bam-folder-dir-select") {
    _loadIgvBamFolder();
  }
  if (ev.target.id === "igv-cov-depth") {
    _igvShowDepth = ev.target.checked;
    if (_igvBrowser) _initIgvBrowser().catch(() => {});
  }
  if (ev.target.id === "igv-cov-reads") {
    _igvShowReads = ev.target.checked;
    _renderIgvCoverage({ cnvView: true, wgs: isWgsTestType(currentSampleTestType()) });
    if (_igvBrowser) _initIgvBrowser().catch(() => {});
  }
});

function _findVariantById(id) {
  // Keep IGV launch lookup aligned with the report renderers. CNV/SV
  // staged loading merges flat `cnv_variants` / `sv_variants` maps
  // into state.data; older nested cnv_sv maps are no longer used.
  return lookupAnyVariant(id).v;
}

function variantUrls(v) {
  const tag = `${v.CHROM}-${v.POS}-${v.REF}-${v.ALT}`;
  // Route Varsome / Franklin / GeneBe to the matching genome build so
  // hg19 samples don't land on an hg38 coordinate page. Build info
  // comes from the R webdata writer (state.data.genome_build); falls
  // back to hg38 for older samples that predate the field.
  const build = state.data?.genome_build === "hg19" ? "hg19" : "hg38";
  const omimId = String(v.OMIM_id || v.omim_ids || "")
    .split(/[;,|\s]+/)
    .map(x => x.trim())
    .find(Boolean);
  const gene = String(v.gene_symbol || "").trim();
  return {
    varsome:  `https://varsome.com/variant/${build}/${tag}`,
    franklin: `https://franklin.genoox.com/clinical-db/variant/snp/${tag}-${build}`,
    genebe:   `https://genebe.net/variant/${build}/${tag}`,
    omim:     v.OMIM_link
      || (omimId ? `https://www.omim.org/entry/${encodeURIComponent(omimId)}` : null)
      || (gene ? `https://www.omim.org/search?index=geneMap&search=${encodeURIComponent(gene)}` : null),
  };
}

function _safeLitvar2Url(value) {
  try {
    const url = new URL(String(value || ""));
    return (
      url.protocol === "https:"
      && url.hostname === "www.ncbi.nlm.nih.gov"
      && url.pathname === "/research/litvar2/docsum"
    ) ? url.href : "";
  } catch (_e) {
    return "";
  }
}

function _normalizeClinvarVariationId(value) {
  const variationId = String(value ?? "").trim();
  if (!/^\d+$/.test(variationId)) return "";
  return variationId.replace(/^0+(?=\d)/, "");
}

function _clinvarExternalLinkHtml(v) {
  const hasBaselineField = Object.prototype.hasOwnProperty.call(
    v || {}, "clinvar_variation_id_old",
  );
  const baselineId = _normalizeClinvarVariationId(
    hasBaselineField ? v?.clinvar_variation_id_old : v?.clinvar_variation_id,
  );
  const latestId = _normalizeClinvarVariationId(v?.clinvar_latest_variation_id);
  const variationId = baselineId || latestId;
  if (!variationId) return "";
  const title = baselineId ? "在 ClinVar 開啟" : "在最新版 ClinVar 開啟";
  const url = `https://www.ncbi.nlm.nih.gov/clinvar/variation/${encodeURIComponent(variationId)}/`;
  return `<a class="clinvar-external-link" href="${escapeAttr(url)}" target="_blank" rel="noopener" title="${title}" aria-label="${title}">${EXTERNAL_LINK_ICON_SVG}</a>`;
}

function _litvar2TitleHtml(v, id) {
  const data = v?.litvar2 || {};
  const url = _safeLitvar2Url(data.url);
  const externalUrl = url || LITVAR2_HOME_URL;
  const externalTitle = url ? "在 LitVar2 開啟此 variant" : "開啟 LitVar2 首頁";
  const date = String(data.dataset_date || "").trim();
  const titleText = `LitVar2${date ? ` (${date})` : ""}`;
  const externalLink = `<a class="litvar2-external-link" href="${escapeAttr(externalUrl)}" target="_blank" rel="noopener" title="${externalTitle}" aria-label="${externalTitle}">${EXTERNAL_LINK_ICON_SVG}</a>`;
  const pending = Boolean(id) && _litvar2PendingIds.has(String(id));
  const refreshButton = id
    ? `<button type="button" class="litvar2-refresh-btn${pending ? " is-refreshing" : ""}" data-id="${escapeAttr(id)}" title="以目前本地 LitVar2 資料庫重新查詢" aria-label="以目前本地 LitVar2 資料庫重新查詢"${pending ? " disabled" : ""}>${LITVAR2_REFRESH_ICON_SVG}</button>`
    : "";
  return `${escapeHtml(titleText)}${externalLink}${refreshButton}`;
}

function _litvar2PmidsHtml(data, url) {
  const pmids = Array.from(new Set(
    (Array.isArray(data?.pmids) ? data.pmids : [])
      .map(value => String(value || "").trim())
      .filter(value => /^\d+$/.test(value))
  )).slice(0, 5);
  const total = Math.max(0, Number.parseInt(data?.pmid_count, 10) || 0);
  const links = pmids.map(pmid =>
    `<a class="litvar2-pmid-link" href="https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(pmid)}/" target="_blank" rel="noopener">PMID:${escapeHtml(pmid)}</a>`
  );
  const remaining = Math.max(0, total - pmids.length);
  if (remaining && url) {
    links.push(`<a class="litvar2-others-link" href="${escapeAttr(url)}" target="_blank" rel="noopener">and ${remaining} others</a>`);
  }
  if (links.length) return links.join(", ");
  return total ? `${total} PMID records` : "No PMID";
}

function _litvar2SourcesHtml(data) {
  const sources = [];
  const seen = new Set();
  for (const raw of Array.isArray(data?.source_records) ? data.source_records : []) {
    if (!raw || typeof raw !== "object") continue;
    const id = String(raw.id || "").trim();
    const url = _safeLitvar2Url(raw.url);
    const key = id || url;
    if (!key || seen.has(key)) continue;
    seen.add(key);
    sources.push({
      id,
      url,
      pmidCount: Math.max(0, Number.parseInt(raw.pmid_count, 10) || 0),
    });
  }
  const mergedCount = Math.max(
    sources.length,
    Number.parseInt(data?.merged_record_count, 10) || 0
  );
  if (mergedCount <= 1) return "";
  const links = sources.map((source, index) => {
    const label = source.id ? `LitVar ID: ${source.id}` : `Source ${index + 1}`;
    const suffix = source.pmidCount ? ` (${source.pmidCount} PMIDs)` : "";
    if (!source.url) return `<span>${escapeHtml(label + suffix)}</span>`;
    return `<a href="${escapeAttr(source.url)}" target="_blank" rel="noopener">${escapeHtml(label + suffix)}${EXTERNAL_LINK_ICON_SVG}</a>`;
  }).join("");
  return `<details class="litvar2-merged-sources">
    <summary>Merged from ${mergedCount} LitVar2 records</summary>
    ${links ? `<div class="litvar2-source-links">${links}</div>` : ""}
  </details>`;
}

function _litvar2AmbiguousHtml(data) {
  const candidates = Array.isArray(data?.candidates)
    ? data.candidates.filter(candidate => candidate && typeof candidate === "object")
    : [];
  if (!candidates.length) return "Ambiguous match（請按重新整理取得候選明細）";
  const rows = candidates.map((candidate, index) => {
    const url = _safeLitvar2Url(candidate.url);
    const externalUrl = url || LITVAR2_HOME_URL;
    const recordLabel = String(candidate.id || "").trim()
      ? `LitVar ID: ${candidate.id}`
      : `Record ${index + 1}`;
    const identifiers = [candidate.rsid, candidate.gene, candidate.name || candidate.hgvs]
      .map(value => String(value || "").trim())
      .filter(Boolean);
    return `<div class="litvar2-candidate-record">
      <a class="litvar2-candidate-link" href="${escapeAttr(externalUrl)}" target="_blank" rel="noopener" title="開啟這筆 LitVar2 record">${escapeHtml(recordLabel)}${EXTERNAL_LINK_ICON_SVG}</a>
      ${identifiers.length ? `<div class="litvar2-candidate-identifiers">${identifiers.map(escapeHtml).join(" · ")}</div>` : ""}
      <div class="litvar2-candidate-pmids">${_litvar2PmidsHtml(candidate, url)}</div>
      ${_litvar2SourcesHtml(candidate)}
    </div>`;
  }).join("");
  return `<details class="litvar2-ambiguous-details">
    <summary>Ambiguous match (${candidates.length} variants)</summary>
    <div class="litvar2-candidate-list">${rows}</div>
  </details>`;
}

const LITVAR2_MATCH_NOTES = {
  name_differs: "LitVar2 名稱與本變異的 HGVS 不同，只依 rsID 對到，請確認是否為同一變異",
  synonym: "只由 LitVar2 文字探勘的別名對到，可能是其他變異，請確認",
};

function _litvar2MatchedNameHtml(data) {
  const name = String(data?.name || "").trim();
  const gene = String(data?.gene || "").trim();
  const note = LITVAR2_MATCH_NOTES[String(data?.match_note || "").trim()] || "";
  if (!name && !note) return "";
  const label = [gene, name].filter(Boolean).join(" ");
  const warn = note
    ? `<span class="litvar2-match-warning" title="${escapeAttr(note)}" aria-label="${escapeAttr(note)}">⚠ 請確認</span>`
    : "";
  return `<div class="litvar2-matched-name${note ? " is-uncertain" : ""}" title="${escapeAttr(note || "LitVar2 對到的變異名稱")}">${label ? escapeHtml(label) : ""}${warn}</div>`;
}

function _litvar2ValueHtml(v, id) {
  const data = v?.litvar2 || {};
  const url = _safeLitvar2Url(data.url);
  let value = "NA (請重跑三級)";
  if (data.status === "hit") {
    value = `${_litvar2MatchedNameHtml(data)}<div>${_litvar2PmidsHtml(data, url)}</div>${_litvar2SourcesHtml(data)}`;
  } else if (data.status === "no_match") {
    value = "No reference";
  } else if (data.status === "ambiguous") {
    value = _litvar2AmbiguousHtml(data);
  }
  if ((!data.status || data.status === "") && id && _litvar2PendingIds.has(String(id))) {
    value = "查詢中…";
  }
  return value;
}

function renderLitvar2(v, id) {
  const idAttr = id ? ` data-litvar2-id="${escapeAttr(id)}"` : "";
  return `<span class="k litvar2-key"${idAttr}>${_litvar2TitleHtml(v, id)}</span><div class="v litvar2-references"${idAttr}>${_litvar2ValueHtml(v, id)}</div>`;
}

// ---------- Render: sample header / phenotype ----------------------

function renderPloidySexStatus(reportedSex) {
  const ploidy = state.data?.ploidy || {};
  const ploidyCall = String(ploidy.karyotype || "").trim().toUpperCase();
  const sex = String(reportedSex || "").trim().toUpperCase();
  const sexControl = document.getElementById("m-sex-control");
  const ploidyLabel = document.getElementById("m-ploidy-call");
  const hasPloidy = !!ploidy.exists;
  const alertLevel = ploidyAlertLevel(ploidy);
  const signalLines = (ploidy.abnormal_chromosomes || []).map(row => {
    const rawChrom = String(row.chrom || "").trim();
    const chrom = rawChrom && !/^chr/i.test(rawChrom) ? `chr${rawChrom}` : rawChrom;
    const finding = String(row.call_label || row.dosage_call || "").trim().toLowerCase();
    return [chrom, finding].filter(Boolean).join(" ");
  }).filter(Boolean);
  const matches = (
    (sex === "M" && ploidyCall === "XY") ||
    (sex === "F" && ploidyCall === "XX")
  );
  sexControl?.classList.toggle("ploidy-aneuploid", alertLevel === "high");
  sexControl?.classList.toggle("ploidy-review", alertLevel === "review");
  sexControl?.classList.toggle("ploidy-match", hasPloidy && alertLevel === "none" && matches);
  sexControl?.classList.toggle("ploidy-mismatch", hasPloidy && alertLevel === "none" && !matches);
  if (ploidyLabel) {
    ploidyLabel.textContent = hasPloidy
      ? `ploidy VCF: ${ploidyCall || "—"}${signalLines.length ? `\n${signalLines.join("\n")}` : ""}`
      : "";
    ploidyLabel.hidden = !hasPloidy;
  }
}

function ploidyAlertLevel(ploidy) {
  if (!ploidy?.exists) return "none";
  if (ploidy.alert_level === "high" || ploidy.alert_level === "review") return ploidy.alert_level;
  return ploidy.aneuploidy_suspected ? "high" : "none";
}

function ploidyPipelineLabel(ploidy) {
  if (ploidy.pipeline_kind === "dragen") return "DRAGEN";
  if (ploidy.pipeline_kind === "nckuh") {
    return `NCKUH${ploidy.seq_type ? ` · ${ploidy.seq_type}` : ""}`;
  }
  return ploidy.pipeline_source || "—";
}

function ploidySexSummary(karyotype, reportedSex) {
  const call = String(karyotype || "").trim().toUpperCase();
  const sex = String(reportedSex || "").trim().toUpperCase();
  if (!sex || sex === "U") {
    return { text: "病歷性別未輸入", cls: "ploidy-fact-warn" };
  }
  if ((sex === "M" && call === "XY") || (sex === "F" && call === "XX")) {
    return { text: "✓ 相符", cls: "ploidy-fact-pass" };
  }
  if (call && !["XX", "XY"].includes(call)) {
    return { text: "需人工核對", cls: "ploidy-fact-alert" };
  }
  return { text: "不符，待核對", cls: "ploidy-fact-warn" };
}

function ploidyDosageSignal(row) {
  const ndc = (row?.NDC != null && Number.isFinite(Number(row.NDC)))
    ? `NDC ${fmtNum(row.NDC)}`
    : (row?.observed_ratio != null && Number.isFinite(Number(row.observed_ratio)))
      ? `Ratio ${fmtNum(row.observed_ratio)}`
      : "—";
  const arrow = row?.dosage_call === "gain" ? " ↑"
              : row?.dosage_call === "loss" ? " ↓"
              : "";
  return `${ndc}${arrow}`;
}

function ploidyQualityBadge(row) {
  const filter = String(row?.filter || "—");
  const confidence = String(row?.confidence || "");
  const cls = confidence === "pass" ? "ploidy-quality-pass"
            : confidence === "low" ? "ploidy-quality-low"
            : confidence === "suspect" ? "ploidy-quality-suspect"
            : "ploidy-quality-warning";
  return `<span class="ploidy-quality ${cls}">${escapeHtml(filter)}</span>`;
}

function renderPloidyReviewRow(row) {
  const abnormal = !!row?.is_abnormal;
  const rowClass = row?.alert_level === "review" ? "ploidy-row-review" : abnormal ? "ploidy-row-warn" : "";
  const interpretation = abnormal && row.interpretation
    ? `<small>${escapeHtml(row.interpretation)}</small>`
    : "";
  return `<tr class="${rowClass}">
    <td>${escapeHtml(row?.chrom || "—")}</td>
    <td><strong>${escapeHtml(row?.call_label || "—")}</strong>${interpretation}</td>
    <td title="NDC 正常預期約為 1.0">${escapeHtml(ploidyDosageSignal(row))}</td>
    <td>${ploidyQualityBadge(row)}</td>
  </tr>`;
}

function openPloidyModal() {
  const ploidy = state.data?.ploidy || {};
  if (!ploidy.exists) return;
  const modal = document.getElementById("ploidy-modal");
  const summary = document.getElementById("ploidy-summary");
  const alertBody = document.getElementById("ploidy-alert-table-body");
  const allBody = document.getElementById("ploidy-all-table-body");
  const rawBody = document.getElementById("ploidy-raw-table-body");
  const alertWrap = document.getElementById("ploidy-alert-wrap");
  const alertEmpty = document.getElementById("ploidy-alert-empty");
  const alertCount = document.getElementById("ploidy-alert-count");
  const rows = Array.isArray(ploidy.chromosomes) ? ploidy.chromosomes : [];
  const alerts = Array.isArray(ploidy.abnormal_chromosomes)
    ? ploidy.abnormal_chromosomes
    : Array.isArray(ploidy.warnings) ? ploidy.warnings : [];
  const qcWarnings = Array.isArray(ploidy.qc_warnings) ? ploidy.qc_warnings : [];
  const reportedSex = state.data?.meta?.Sex || "";
  const sexSummary = ploidySexSummary(ploidy.karyotype, reportedSex);
  const interpretation = [
    ploidy.karyotype_interpretation,
    ...alerts.map(row => row.interpretation),
  ].filter(Boolean).filter((value, index, all) => all.indexOf(value) === index);
  const alertLevel = ploidyAlertLevel(ploidy);
  const statusText = alertLevel === "high" ? "Aneuploidy signal detected"
    : alertLevel === "review" ? "Sex chromosome signal for review"
    : "No aneuploidy signal";
  const statusClass = alertLevel === "high" ? "ploidy-status-warn"
    : alertLevel === "review" ? "ploidy-status-review"
    : "ploidy-status-pass";
  const qcClass = !qcWarnings.length ? "ploidy-fact-pass"
    : alertLevel === "review" ? "ploidy-fact-warn"
    : "ploidy-fact-alert";
  if (summary) {
    summary.innerHTML = `
      <div class="ploidy-status-banner ${statusClass}">
        <span>Chromosome dosage</span>
        <strong>${statusText}</strong>
        <small>${escapeHtml(interpretation.join(" · ") || "No chromosome-level dosage call")}</small>
      </div>
      <div class="ploidy-facts">
        <div><span>Estimated karyotype</span><strong>${escapeHtml(ploidy.karyotype || "—")}</strong></div>
        <div><span>病歷性別</span><strong>${escapeHtml(reportedSex || "—")}</strong><small class="${sexSummary.cls}">${escapeHtml(sexSummary.text)}</small></div>
        <div><span>Pipeline</span><strong>${escapeHtml(ploidyPipelineLabel(ploidy))}</strong><small class="${qcClass}">${qcWarnings.length ? `${qcWarnings.length} non-PASS QC` : "QC records PASS"}</small></div>
      </div>`;
  }
  if (alertBody) alertBody.innerHTML = alerts.map(renderPloidyReviewRow).join("");
  if (alertWrap) alertWrap.classList.toggle("hidden", !alerts.length);
  if (alertEmpty) alertEmpty.classList.toggle("hidden", !!alerts.length);
  if (alertCount) alertCount.textContent = alerts.length ? `${alerts.length} 個` : "";
  if (allBody) allBody.innerHTML = rows.map(renderPloidyReviewRow).join("");
  if (rawBody) {
    rawBody.innerHTML = rows.map(row => {
      const ratio = row.observed_ratio == null
        ? "—"
        : `${fmtNum(row.observed_ratio)}${row.ratio_source === "derived" ? " (derived)" : ""}`;
      const ratioTitle = row.ratio_source === "derived"
        ? "Derived ratio = DC / autosomeDepthOfCoverage；非 DRAGEN 原始欄位"
        : row.ratio_source === "native"
          ? "來源 VCF 的原始 RATIO"
          : "";
      return `<tr class="${row.alert_level === "review" ? "ploidy-row-review" : row.is_abnormal ? "ploidy-row-warn" : ""}">
        <td>${escapeHtml(row.chrom || "—")}</td>
        <td>${escapeHtml(row.alt || "—")}</td>
        <td>${escapeHtml(row.filter || "—")}</td>
        <td>${escapeHtml(fmtTxt(row.qual))}</td>
        <td>${escapeHtml(fmtTxt(row.DC))}</td>
        <td>${escapeHtml(fmtTxt(row.NDC))}</td>
        <td title="${escapeAttr(ratioTitle)}">${escapeHtml(ratio)}</td>
        <td>${escapeHtml(fmtTxt(row.end))}</td>
      </tr>`;
    }).join("");
  }
  modal?.classList.remove("hidden");
}

document.addEventListener("click", (ev) => {
  if (ev.target.closest("#m-ploidy-call")) openPloidyModal();
});

function renderSampleMeta() {
  const m = state.data.meta || {};
  document.getElementById("m-lis").textContent       = m.LIS_ID || "—";
  document.getElementById("m-name").textContent      = m.Name || "—";
  document.getElementById("m-mrn").textContent       = m.MRN || "—";
  // "日期" prefers LIS 簽收時間 from the patient list xlsx; falls back
  // to the pipeline-generated timestamp for samples uploaded before the
  // roster carried that column. Strip the time-of-day suffix — the
  // reviewer only cares about the date.
  const dateRaw = m.SignReceivedAt || state.data.generated_at || "";
  document.getElementById("m-generated").textContent = dateRaw ? dateRaw.slice(0, 10) : "—";

  // Copy buttons next to LIS_ID / Name / MRN. Hide when the value is
  // missing so the icon doesn't dangle next to an em-dash.
  const setCopy = (btnId, value) => {
    const btn = document.getElementById(btnId);
    if (!btn) return;
    if (value) {
      btn.dataset.copy = value;
      btn.innerHTML = COPY_ICON_SVG;
      btn.hidden = false;
    } else {
      delete btn.dataset.copy;
      btn.hidden = true;
    }
  };
  setCopy("m-lis-copy",  m.LIS_ID);
  setCopy("m-name-copy", m.Name);
  setCopy("m-mrn-copy",  m.MRN);

  // EMR link is hospital-internal; only build it when MRN is present.
  const emr = document.getElementById("m-emr-link");
  if (m.MRN) {
    emr.href = emrPatientUrl(m.MRN);
    emr.hidden = false;
  } else {
    emr.removeAttribute("href"); emr.hidden = true;
  }
  // 🔄 EMR sync button only appears when the server has a client_id
  // configured AND the sample carries an MRN to look up.
  const sync = document.getElementById("btn-emr-sync");
  if (sync) sync.hidden = !(state.emrEnabled && m.MRN);

  // Editable selects backed by sample_metadata.json
  document.getElementById("m-test").value  = m.Test || "";
  document.getElementById("m-build").value = state.data.genome_build || "";
  document.getElementById("m-sex").value   = m.Sex || "";
  renderPloidySexStatus(m.Sex || "");
  document.getElementById("m-sry-confirmed").checked = !!state.reports.sry_confirmed;
  // 科別 / 開單醫師 — <select> populated from /api/patient_list/options
  // (cached). Reviewer picks an existing value or "＋ 新增…" which
  // prompts for a free-text value; the new value is added in-place
  // and persisted via _saveSampleMeta.
  _populateRosterOptions(m.Department || "", m.Physician || "");

  populateCategorySelect(document.getElementById("m-category"), state.reports.category || "");

  document.getElementById("sample-card").classList.remove("hidden");
  applyDiagnosticAnalysisVisibility();
  renderQcWarnings();
}

// QC blacklist banner. The pipeline emits qc_summary.json with at most
// a top-level `blacklist` array of {gene, level, reason}; we hide the
// whole card when it's empty.
function renderQcWarnings() {
  const qc = state.data.qc_summary || {};
  const items = Array.isArray(qc.blacklist) ? qc.blacklist : [];
  const card = document.getElementById("qc-card");
  const ul   = document.getElementById("qc-warnings");
  if (!items.length) { card.classList.add("hidden"); ul.innerHTML = ""; return; }
  ul.innerHTML = items.map(w => `
    <li class="qc-warning qc-warning-${escapeAttr(w.level || "")}">
      <span class="qc-gene">${escapeHtml(w.gene || "?")}</span>
      <span class="qc-level">${escapeHtml(w.level || "")}</span>
      <span class="qc-reason">${escapeHtml(w.reason || "")}</span>
    </li>`).join("");
  card.classList.remove("hidden");
}

// Sample-metadata edit: save on change for Test / Build (Category goes
// via the legacy reports flow). Debounced so rapid keypresses don't
// produce a flurry of writes.
let _metaSaveTimer = null;
function _saveSampleMeta(patch) {
  if (!state.currentLIS) return;
  const row = (state.index || []).find(r => r.LIS_ID === state.currentLIS);
  const sid = row?.sample_id || state.currentLIS;
  const hint = document.getElementById("m-meta-hint");
  clearTimeout(_metaSaveTimer);
  hint.textContent = "儲存中…";
  _metaSaveTimer = setTimeout(async () => {
    try {
      await apiPut(`/samples/${encodeURIComponent(sid)}/metadata`, patch);
      hint.textContent = `已儲存 ${new Date().toLocaleTimeString()}`;
    } catch (e) {
      hint.textContent = "儲存失敗：" + e.message;
    }
  }, 300);
}

document.addEventListener("change", ev => {
  if (ev.target.id === "m-test") {
    const meta = state.data?.meta || {};
    const testType = normalizeSampleTestType(
      ev.target.value,
      meta.LIS_ID || meta.lis_id || state.currentLIS || "",
    );
    ev.target.value = testType;
    if (state.data?.meta) state.data.meta.Test = testType;
    const row = (state.index || []).find(r => r.LIS_ID === state.currentLIS);
    if (row) row.Test = testType;
    state.diagnosticAnalysisVisible = testType !== "TITAN-WGS";
    applyDiagnosticAnalysisVisibility();
    _saveSampleMeta({ test_type: testType });
  }
  if (ev.target.id === "m-build") _saveSampleMeta({ genome_build: ev.target.value });
  if (ev.target.id === "m-sex") {
    if (state.data.meta) state.data.meta.Sex = ev.target.value;
    renderPloidySexStatus(ev.target.value);
    _saveSampleMeta({ sex: ev.target.value });
  }
  if (ev.target.id === "m-department") _onRosterSelectChange("department", "科別");
  if (ev.target.id === "m-physician")  _onRosterSelectChange("physician",  "開單醫師");
});

function _onRosterSelectChange(field, label) {
  const sel = document.getElementById(`m-${field}`);
  if (!sel) return;
  if (sel.value === "__new__") {
    const v = (prompt(`新增${label}：`, "") || "").trim();
    if (!v) {
      // Cancelled — revert to whatever was set when the sample loaded.
      const m = state.data?.meta || {};
      sel.value = field === "department" ? (m.Department || "") : (m.Physician || "");
      return;
    }
    // Add the new value to the cached options + the live <select> so
    // it's pickable next time without a roundtrip.
    const bucket = field === "department" ? "departments" : "physicians";
    _rosterOptions = _rosterOptions || { departments: [], physicians: [] };
    if (!_rosterOptions[bucket].includes(v)) {
      _rosterOptions[bucket] = [..._rosterOptions[bucket], v].sort();
    }
    const opt = document.createElement("option");
    opt.value = v; opt.text = v;
    sel.insertBefore(opt, sel.querySelector('option[value="__new__"]'));
    sel.value = v;
    _saveSampleMeta({ [field]: v });
  } else {
    _saveSampleMeta({ [field]: sel.value });
  }
}

// /api/patient_list/options returns {departments, physicians} unioned
// across the roster. Cache on first fetch — refresh on each upload
// (handled by setting _rosterOptions = null in the upload flow).
let _rosterOptions = null;
async function _populateRosterOptions(curDept, curPhys) {
  const deps = document.getElementById("m-department");
  const docs = document.getElementById("m-physician");
  if (!deps || !docs) return;
  if (_rosterOptions == null) {
    try { _rosterOptions = await apiFetch("/patient_list/options") || {}; }
    catch { _rosterOptions = {}; }
  }
  const fill = (sel, opts, current) => {
    // Always include the current value (even if it isn't in roster) so
    // a manually-entered value survives a re-render.
    const seen = new Set();
    const items = ["", ...(opts || [])];
    if (current && !items.includes(current)) items.push(current);
    sel.innerHTML = items.map(v => {
      if (seen.has(v)) return "";
      seen.add(v);
      const label = v === "" ? "—" : escapeHtml(v);
      const sel_ = v === current ? "selected" : "";
      return `<option value="${escapeAttr(v)}" ${sel_}>${label}</option>`;
    }).join("") + `<option value="__new__">＋ 新增…</option>`;
  };
  fill(deps, _rosterOptions.departments, curDept || "");
  fill(docs, _rosterOptions.physicians,  curPhys || "");
}

// Generic renderer for collapsible free-text cards. User-toggled state is
// remembered across re-renders via toggledBlocks.
function renderCollapsibleCard(cardId, headerId, bodyId, taId, value, defaultOpen = false) {
  const card   = document.getElementById(cardId);
  const header = document.getElementById(headerId);
  const body   = document.getElementById(bodyId);
  const ta     = document.getElementById(taId);

  ta.value = value || "";
  const open = toggledBlocks.has(cardId)
    ? card.dataset.wasOpen === "1"
    : defaultOpen;
  card.dataset.wasOpen = open ? "1" : "0";
  header.classList.toggle("open", open);
  body.classList.toggle("open", open);
  card.classList.remove("hidden");
  // After the body becomes display:block, run autoGrow so the
  // textarea matches the loaded content. Doing this synchronously
  // while the body is still display:none would yield scrollHeight=0.
  if (open && ["clinical-text", "counseling-text", "comment-text"].includes(taId)) {
    requestAnimationFrame(() => autoGrow(ta));
  }
}

function renderClinicalDescription() {
  renderCollapsibleCard("clinical-card", "clinical-header", "clinical-body",
                        "clinical-text", state.reports.clinical_description);
}

function renderGeneticCounseling() {
  // Counseling text lives in state.reports.genetic_counseling (also
  // mirrored in state.data.genetic_counseling on load). The header
  // shows the last EMR sync timestamp so reviewers know whether the
  // text is auto-pulled or hand-edited.
  const value = state.reports.genetic_counseling
              ?? state.data.genetic_counseling ?? "";
  renderCollapsibleCard("counseling-card", "counseling-header", "counseling-body",
                        "counseling-text", value);
  const syncedEl = document.getElementById("counseling-synced");
  const synced = state.data.emr_synced_at || "";
  if (syncedEl) {
    syncedEl.textContent = synced ? `EMR synced: ${synced.slice(0, 10)}` : "";
  }
}

function renderComment() {
  renderCollapsibleCard("comment-card", "comment-header", "comment-body",
                        "comment-text", state.reports.comment, true);
  renderTagPicker();
}

function renderDeadZoneCard() {
  const card = document.getElementById("dead-zone-card");
  const header = document.getElementById("dead-zone-header");
  const body = document.getElementById("dead-zone-body");
  const thrEl = document.getElementById("dead-zone-threshold");
  if (!card || !header || !body) return;
  const dz = state.data?.dead_zone || {};
  const threshold = dz.threshold || "";
  const entries = sortDeadZoneEntries(Array.isArray(dz.entries) ? dz.entries : []);
  if (thrEl) {
    thrEl.textContent = threshold ? `clinical threshold: ${threshold}X` : "";
  }
  card.classList.remove("hidden");
  const open = toggledBlocks.has(card.id) && card.dataset.wasOpen === "1";
  card.dataset.wasOpen = open ? "1" : "0";
  header.classList.toggle("open", open);
  body.classList.toggle("open", open);
  const unevaluated = Array.isArray(dz.unevaluated) ? dz.unevaluated : [];
  const unevaluatedHtml = unevaluated.length
    ? `<div class="muted dead-zone-unevaluated">未評估 dead zone（不在 cohort coverage 範圍）：${unevaluated.map(escapeHtml).join("、")}</div>`
    : "";
  if (!entries.length) {
    body.innerHTML = `<div class="muted">目前 HPO / panel 基因沒有 cohort dead-zone 註記。</div>${unevaluatedHtml}`;
    body.dataset.expanded = "0";
    body.dataset.deadZoneKey = "";
    return;
  }
  const key = entries.map(e => `${e.gene || ""}:${e.exons_label || ""}:${e.cds_dead_pct || ""}`).join("|");
  if (body.dataset.deadZoneKey !== key) {
    body.dataset.deadZoneKey = key;
    body.dataset.expanded = "0";
  }
  const expanded = body.dataset.expanded === "1";
  const collapsedEntries = entries.filter(e => Number(e?.cds_dead_pct || 0) >= 50);
  const visibleEntries = expanded ? entries : collapsedEntries;
  const collapsedHiddenCount = Math.max(0, entries.length - collapsedEntries.length);
  const hasToggle = collapsedHiddenCount > 0;
  const toggleLabel = expanded ? "收合" : `展開全部（另 ${collapsedHiddenCount} 列）`;
  const toggleHtml = hasToggle ? `
    <button id="dead-zone-toggle" class="dead-zone-toggle" type="button" aria-expanded="${expanded ? "true" : "false"}">
      <span class="dead-zone-toggle-arrow">${expanded ? "▾" : "▸"}</span>
      ${toggleLabel}
    </button>` : "";
  body.innerHTML = `<ul class="dead-zone-list">${visibleEntries.map(e => {
    const gene = e.gene || "";
    const label = e.exons_label || (Array.isArray(e.exons) ? e.exons.join(", ") : "");
    const pct = Number(e.cds_dead_pct || 0);
    const pctClass = deadZonePctClass(pct);
    const pctLabel = Number.isFinite(pct) ? `${pct.toFixed(1).replace(/\\.0$/, "")}%` : "";
    const pheno = Number(e.pheno_score || 0);
    const phenoLabel = Number.isFinite(pheno) && pheno > 0
      ? `<span class="dead-zone-pheno">Pheno ${pheno.toFixed(1).replace(/\\.0$/, "")}</span>`
      : "";
    return `<li class="${pctClass}"><span class="dead-zone-gene">${escapeHtml(gene)}</span>
      <span class="dead-zone-exons">exon ${escapeHtml(label)}</span>
      ${pctLabel ? `<span class="dead-zone-cds">CDS ${escapeHtml(pctLabel)}</span>` : ""}
      ${phenoLabel}</li>`;
  }).join("")}</ul>${!expanded && !visibleEntries.length && entries.length
    ? `<div class="muted">沒有 CDS ≥50% 的 dead-zone；可展開全部查看其他 ${entries.length} 列。</div>`
    : ""}${toggleHtml}${unevaluatedHtml}`;
  const toggleExpanded = () => {
    body.dataset.expanded = expanded ? "0" : "1";
    renderDeadZoneCard();
  };
  document.getElementById("dead-zone-toggle")?.addEventListener("click", toggleExpanded);
}

function deadZoneBucket(pct) {
  const n = Number(pct || 0);
  if (n >= 70) return 0;
  if (n >= 50) return 1;
  if (n >= 30) return 2;
  return 3;
}

function deadZonePctClass(pct) {
  const n = Number(pct || 0);
  if (n >= 70) return "dead-zone-pct-high";
  if (n >= 50) return "dead-zone-pct-mid";
  if (n >= 30) return "dead-zone-pct-low";
  return "dead-zone-pct-base";
}

function sortDeadZoneEntries(entries) {
  return (entries || []).slice().sort((a, b) => {
    const pctA = Number(a?.cds_dead_pct || 0);
    const pctB = Number(b?.cds_dead_pct || 0);
    const phenoA = Number(a?.pheno_score || 0);
    const phenoB = Number(b?.pheno_score || 0);
    return (deadZoneBucket(pctA) - deadZoneBucket(pctB))
      || (phenoB - phenoA)
      || (pctB - pctA)
      || String(a?.gene || "").localeCompare(String(b?.gene || ""));
  });
}

function _reportedOutOfDiseaseAssociatedSnvs() {
  const variants = state.data?.variants || {};
  const status = state.reports?.status || {};
  const rows = [];
  for (const [id, rawStatus] of Object.entries(status)) {
    const vals = _statusValues(rawStatus).filter(v => v === "1" || v === "2" || v === "C");
    if (!vals.length) continue;
    const v = _variantWithSelectedTranscript(variants[id], id);
    if (!v || v.disease_associated) continue;
    rows.push({ id, gene: v.gene_symbol || "?", status: vals.join("/") });
  }
  rows.sort((a, b) => a.gene.localeCompare(b.gene) || a.id.localeCompare(b.id));
  return rows;
}

function renderDiseaseAssociatedReportWarning() {
  const el = document.getElementById("disease-associated-warning");
  if (!el) return;
  const rows = _reportedOutOfDiseaseAssociatedSnvs();
  el.classList.toggle("hidden", rows.length === 0);
  if (!rows.length) {
    el.innerHTML = "";
    return;
  }
  const genes = Array.from(new Set(rows.map(r => r.gene))).join(", ");
  el.innerHTML = `<strong>提醒：</strong>已標記的 SNV/Indel 有基因不在疾病相關基因清單，因此 DOCX 的「本次檢測基因包括」不會列出：${escapeHtml(genes)}`;
}

// Known tag suggestions = tags pulled from the Tag column of every loaded
// NGS_list row, plus anything the user has added during this session.
const sessionTags = new Set();
function getAllKnownTags() {
  const set = new Set(sessionTags);
  if (Array.isArray(state.index)) {
    for (const r of state.index) {
      const raw = r.Tag ?? r.tag ?? "";
      if (!raw) continue;
      String(raw).split(/[,;]\s*/).forEach(t => {
        const v = t.trim();
        if (v) set.add(v);
      });
    }
  }
  return Array.from(set).sort((a, b) => a.localeCompare(b));
}

function renderTagPicker() {
  const wrap = document.getElementById("tag-picker");
  if (!wrap) return;
  const tags = state.reports.tags || [];
  // Track selected ones in sessionTags so they remain auto-completable
  // when the user moves between samples without saving in between.
  tags.forEach(t => sessionTags.add(t));
  const dlOpts = getAllKnownTags()
    .filter(t => !tags.includes(t))
    .map(t => `<option value="${escapeAttr(t)}"></option>`)
    .join("");
  wrap.innerHTML = `
    <div class="tag-label">Tag</div>
    <div class="tag-chips">
      ${tags.map(t => `
        <span class="tag-chip">${escapeHtml(t)}<button class="tag-remove" data-tag="${escapeAttr(t)}" type="button" title="移除">×</button></span>
      `).join("")}
      <input class="tag-input" list="tag-options-dl" placeholder="新增…" autocomplete="off" />
    </div>
    <datalist id="tag-options-dl">${dlOpts}</datalist>
  `;
}

function addTag(value) {
  const v = String(value || "").trim();
  if (!v) return;
  if (!Array.isArray(state.reports.tags)) state.reports.tags = [];
  if (state.reports.tags.includes(v)) return;
  state.reports.tags.push(v);
  sessionTags.add(v);
  state.dirty = true;
  renderTagPicker();
  updateSaveHint();
}

function removeTag(value) {
  if (!Array.isArray(state.reports.tags)) return;
  state.reports.tags = state.reports.tags.filter(x => x !== value);
  state.dirty = true;
  renderTagPicker();
  updateSaveHint();
}

// ---------- Phenotype + panel editor (Phase A/B) ------------------

// Editable working copy. We don't mutate state.data.patient_phenotype
// directly so a "reload sample" cleanly resets the form to whatever
// the server currently has on disk.
const phenoEdit = {
  hpo:    [],   // [{phenotype, label, weight}]
  panels: [],   // [panel_name]
};

function renderPhenotype() {
  // Seed working copy from sample payload. Panels persist as {name, weight}
  // dicts; legacy server payloads where it was a flat list of strings are
  // upgraded to weight=1.
  phenoEdit.hpo = (state.data.patient_phenotype || []).map(r => ({
    phenotype: r.phenotype || "",
    label:     r.label || "",
    weight:    Number.isFinite(Number(r.weight)) ? Number(r.weight) : 1,
  }));
  const rawPanels = Array.isArray(state.data.selected_panels)
    ? state.data.selected_panels
    : [];
  phenoEdit.panels = rawPanels.map(p => typeof p === "string"
    ? { name: p, weight: 1 }
    : { name: p.name, weight: Number(p.weight) || 1 });

  renderHpoChips();
  renderPanelChips();
  document.getElementById("phenotype-stats").textContent = "";
  document.getElementById("phenotype-hint").textContent  = "";
  document.getElementById("phenotype-top10").classList.add("hidden");
  document.getElementById("phenotype-card").classList.remove("hidden");
  _initPhenoPanelTabs();
  renderFixedPanelHosts();  // async, but the chip area updates on its own.
  // If there's a queued/running job for this sample, pick up polling.
  _resumeJobPollingIfAny();
}

async function _resumeJobPollingIfAny() {
  const context = _toolJobContext();
  const generation = _stopJobPolling();
  _setJobStatus("");
  if (!context || !Array.isArray(phenoEdit.hpo) || !phenoEdit.hpo.length) return;
  try {
    const jobs = await apiFetch(`/samples/${encodeURIComponent(context.sid)}/jobs`) || [];
    if (!_toolJobCurrent(context, generation)) return;
    // Only this version's latest job is relevant; another version can run
    // in the background without changing the current review.
    const latest = jobs.find(j => _toolJobMatches(j, context));
    if (!latest) return;
    if (["queued", "running", "succeeded"].includes(latest.status)) {
      _startJobPolling(context.sid, latest.job_id, context.version, latest);
    } else {
      _setJobStatus(latest.status);
    }
  } catch (e) { /* ignore */ }
}

function renderHpoChips() {
  const ul = document.getElementById("phenotype-list");
  ul.innerHTML = "";
  phenoEdit.hpo.forEach((row, idx) => {
    const li = document.createElement("li");
    li.className = "chip chip-hpo";
    li.innerHTML = `
      <span class="chip-label">${escapeHtml(row.label || row.phenotype)}</span>
      <span class="chip-id">${escapeHtml(row.phenotype)}</span>
      <select class="chip-weight" data-idx="${idx}" title="Weight">
        ${[1,2,3,4,5].map(n => `<option value="${n}" ${n===row.weight?"selected":""}>w=${n}</option>`).join("")}
      </select>
      <button class="chip-remove" data-idx="${idx}" type="button" title="移除">×</button>`;
    ul.appendChild(li);
  });
  updatePhenotypeCopy();
}

function renderPanelChips() {
  const ul = document.getElementById("panel-chips");
  ul.innerHTML = "";
  phenoEdit.panels.forEach((row, idx) => {
    const li = document.createElement("li");
    li.className = "chip chip-panel";
    // Fixed-panel keys are wide; show the pretty "WES-I · 皮膚科 · EB"
    // form when we know about it. Free-text panels render as-is.
    const label = _fixedPanelMeta.has(row.name)
      ? _fixedPanelDisplayName(row.name) : row.name;
    li.innerHTML = `
      <span class="chip-label" title="${escapeAttr(row.name)}">${escapeHtml(label)}</span>
      <select class="chip-weight" data-panel-idx="${idx}" title="Weight">
        ${[1,2,3,4,5].map(n => `<option value="${n}" ${n===row.weight?"selected":""}>w=${n}</option>`).join("")}
      </select>
      <button class="chip-remove" data-panel-idx="${idx}" type="button" title="移除">×</button>`;
    ul.appendChild(li);
  });
  // Fixed-panel chip-checkbox state mirrors phenoEdit.panels — keep in sync.
  syncFixedPanelChipState();
  updatePhenotypeCopy();
}

// Match the standalone phenotype tool's reviewer-facing preview: one
// name + HP:ID per line, then fixed panel display names and other panels.
function patientPhenotypeCopyText() {
  const lines = phenoEdit.hpo.filter(row => row.phenotype).map(row =>
    row.label && row.label !== row.phenotype ? `${row.label} ${row.phenotype}` : row.phenotype);
  const panels = phenoEdit.panels.filter(row => row.name);
  for (const row of panels.filter(row => _fixedPanelMeta.has(row.name))) {
    lines.push(_fixedPanelDisplayName(row.name));
  }
  for (const row of panels.filter(row => !_fixedPanelMeta.has(row.name))) {
    lines.push(row.name);
  }
  return lines.join("\n");
}

function patientPhenotypePredictTerms() {
  return phenoEdit.hpo.filter(row => row.phenotype).map(row => ({
    phenotype: row.phenotype,
    weight: Number(row.weight) > 0 ? Number(row.weight) : 1,
  }));
}

document.addEventListener("click", (event) => {
  if (!event.target.closest("#phenotype-predict")) return;
  if (window.PhenoPredict) window.PhenoPredict.open(patientPhenotypePredictTerms());
});

function updatePhenotypeCopy() {
  const predict = document.getElementById("phenotype-predict");
  if (predict) predict.hidden = !patientPhenotypePredictTerms().length;
  const button = document.getElementById("phenotype-copy");
  if (!button) return;
  const text = patientPhenotypeCopyText();
  button.hidden = !text;
  if (text) {
    button.dataset.copy = text;
    button.innerHTML = COPY_ICON_SVG;
  } else {
    delete button.dataset.copy;
  }
}

// Cached panel list from /api/panels — fetched once per session.
let _panelOptions = null;
async function loadPanelOptions() {
  if (_panelOptions) return _panelOptions;
  _panelOptions = await apiFetch("/panels") || [];
  return _panelOptions;
}

// ── Fixed gene-panel tabs (WES-I / WES-II / WGS / Other) ─────────
// Index file written by scripts/import_fixed_panels.py. Each fixed
// panel's `key` matches a file in GENE_PANELS_DIR, so phenotype_scorer
// consumes them via the same `phenoEdit.panels[].name` path as
// reviewer-typed panels — toggling a chip just adds/removes the key
// from phenoEdit.panels with weight=1.
let _fixedPanelIndex = null;        // { series: [{key, label, groups: [...]}] }
const _fixedPanelKeys = new Set();
const _fixedPanelMeta = new Map();  // key → {series, category, name}

async function loadFixedPanelIndex() {
  if (_fixedPanelIndex) return _fixedPanelIndex;
  try {
    const resp = await fetch(`${API_BASE}/phenotype-tool/fixed-panels`,
                             { credentials: "same-origin" });
    _fixedPanelIndex = resp.ok ? await resp.json() : { series: [] };
  } catch { _fixedPanelIndex = { series: [] }; }
  _fixedPanelKeys.clear();
  _fixedPanelMeta.clear();
  for (const s of (_fixedPanelIndex.series || [])) {
    for (const g of (s.groups || [])) {
      for (const p of (g.panels || [])) {
        _fixedPanelKeys.add(p.key);
        _fixedPanelMeta.set(p.key, { series: s.key, category: g.category, name: p.name });
      }
    }
  }
  return _fixedPanelIndex;
}

function _initPhenoPanelTabs() {
  document.querySelectorAll("#phenotype-card .panel-tab").forEach((btn) => {
    if (btn.dataset.wired === "1") return;
    btn.dataset.wired = "1";
    btn.addEventListener("click", () => {
      const target = btn.dataset.phenoTab;
      const isOpen = btn.classList.contains("is-active");
      // Toggle: click the open tab to collapse, click any tab to switch.
      document.querySelectorAll("#phenotype-card .panel-tab").forEach((b) =>
        b.classList.toggle("is-active", !isOpen && b === btn));
      document.querySelectorAll("#phenotype-card .panel-tab-body").forEach((body) =>
        body.classList.toggle("is-active", !isOpen && body.dataset.phenoTabBody === target));
    });
  });
}

function _fixedPanelHostHtml(series) {
  if (!series || !(series.groups || []).length) {
    return '<div class="muted">尚未匯入此系列的 panel</div>';
  }
  return series.groups.map((g) => `
    <div class="fp-group">
      <div class="fp-group-title">${escapeHtml(g.category)}</div>
      <div class="fp-chips">
        ${(g.panels || []).map((p) => `
          <label class="fp-chip" data-key="${escapeAttr(p.key)}" title="${escapeAttr(p.key)}">
            <input type="checkbox" class="fp-chip-cb" value="${escapeAttr(p.key)}">
            <span class="fp-chip-label">${escapeHtml(p.name)}</span>
            <span class="fp-chip-count">(${p.gene_count || 0})</span>
          </label>
        `).join("")}
      </div>
    </div>
  `).join("");
}

async function renderFixedPanelHosts() {
  await loadFixedPanelIndex();
  const seriesByKey = {};
  for (const s of (_fixedPanelIndex.series || [])) seriesByKey[s.key] = s;
  document.querySelectorAll("#phenotype-card .fixed-panel-host").forEach((host) => {
    host.innerHTML = _fixedPanelHostHtml(seriesByKey[host.dataset.series]);
  });
  document.querySelectorAll("#phenotype-card .fp-chip-cb").forEach((cb) => {
    cb.addEventListener("change", () => {
      const key = cb.value;
      if (cb.checked) addPanel(key);
      else {
        const idx = phenoEdit.panels.findIndex(p => p.name === key);
        if (idx >= 0) removePanel(idx);
      }
      // renderPanelChips already called inside add/remove — re-sync chip state.
      syncFixedPanelChipState();
    });
  });
  syncFixedPanelChipState();
  // renderPhenotype() may have drawn selected chips before the async
  // fixed-panel index arrived. Refresh them now so reviewer-facing
  // labels use the corrected display name instead of the stored key.
  renderPanelChips();
}

function syncFixedPanelChipState() {
  const picked = new Set(phenoEdit.panels.map(p => p.name));
  document.querySelectorAll("#phenotype-card .fp-chip-cb").forEach((cb) => {
    const on = picked.has(cb.value);
    cb.checked = on;
    cb.closest(".fp-chip").classList.toggle("is-selected", on);
  });
}

function _initNewCasePanelTabs() {
  document.querySelectorAll("#new-case-form .panel-tab").forEach((btn) => {
    if (btn.dataset.wired === "1") return;
    btn.dataset.wired = "1";
    btn.addEventListener("click", () => {
      const target = btn.dataset.ncPhenoTab;
      const isOpen = btn.classList.contains("is-active");
      document.querySelectorAll("#new-case-form .panel-tab").forEach((b) =>
        b.classList.toggle("is-active", !isOpen && b === btn));
      document.querySelectorAll("#new-case-form .panel-tab-body").forEach((body) =>
        body.classList.toggle("is-active", !isOpen && body.dataset.ncPhenoTabBody === target));
    });
  });
}

function _resetNewCasePanelTabs() {
  document.querySelectorAll("#new-case-form .panel-tab").forEach((btn) =>
    btn.classList.toggle("is-active", btn.dataset.ncPhenoTab === "other"));
  document.querySelectorAll("#new-case-form .panel-tab-body").forEach((body) =>
    body.classList.toggle("is-active", body.dataset.ncPhenoTabBody === "other"));
}

async function renderNewCaseFixedPanelHosts() {
  await loadFixedPanelIndex();
  const seriesByKey = {};
  for (const s of (_fixedPanelIndex.series || [])) seriesByKey[s.key] = s;
  document.querySelectorAll("#new-case-form .fixed-panel-host").forEach((host) => {
    host.innerHTML = _fixedPanelHostHtml(seriesByKey[host.dataset.series]);
  });
  document.querySelectorAll("#new-case-form .fp-chip-cb").forEach((cb) => {
    cb.addEventListener("change", () => {
      const key = cb.value;
      const idx = newCaseEdit.panels.findIndex(p => p.name === key);
      if (cb.checked && idx < 0) newCaseEdit.panels.push({ name: key, weight: 1 });
      if (!cb.checked && idx >= 0) newCaseEdit.panels.splice(idx, 1);
      _markNewCaseEdited();
      renderNewCasePhenoEditor();
    });
  });
  syncNewCaseFixedPanelChipState();
  // Existing phenotype files can seed selected panels before the
  // index request completes. Re-render once metadata is available.
  renderNewCasePhenoEditor();
}

function syncNewCaseFixedPanelChipState() {
  const picked = new Set((newCaseEdit.panels || []).map(p => p.name));
  document.querySelectorAll("#new-case-form .fp-chip-cb").forEach((cb) => {
    const on = picked.has(cb.value);
    cb.checked = on;
    cb.closest(".fp-chip").classList.toggle("is-selected", on);
  });
}

function _fixedPanelDisplayName(key) {
  const m = _fixedPanelMeta.get(key);
  return m ? `${m.series} · ${m.category} · ${m.name}` : key;
}

// HPO + panel typeaheads use delegated listeners on `document` so they
// keep working even if the phenotype-card is re-rendered. Per-element
// addEventListener was racing the legacy global handlers; delegated
// dispatch sidesteps it entirely.
let _hpoSearchAbort = null;
let _hpoSearchTimer = null;
const _comboActive = new WeakMap();

function _hpoOpen()  { document.getElementById("hpo-search-dropdown")?.classList.remove("hidden"); }
function _hpoClose() {
  const drop = document.getElementById("hpo-search-dropdown");
  drop?.classList.add("hidden");
  if (drop) _comboClearActive(drop);
}
function _panelOpen()  { document.getElementById("panel-search-dropdown")?.classList.remove("hidden"); }
function _panelClose() {
  const drop = document.getElementById("panel-search-dropdown");
  drop?.classList.add("hidden");
  if (drop) _comboClearActive(drop);
}

function _comboOptions(dropdown) {
  return Array.from(dropdown?.querySelectorAll(".combobox-option") || []);
}

function _comboSetActive(dropdown, idx) {
  if (!dropdown) return;
  const opts = _comboOptions(dropdown);
  opts.forEach((opt, i) => opt.classList.toggle("active", i === idx));
  if (idx >= 0 && opts[idx]) {
    _comboActive.set(dropdown, idx);
    opts[idx].scrollIntoView({ block: "nearest" });
  } else {
    _comboActive.delete(dropdown);
  }
}

function _comboClearActive(dropdown) {
  _comboSetActive(dropdown, -1);
}

function _comboMove(dropdown, delta) {
  if (!dropdown) return;
  const opts = _comboOptions(dropdown);
  if (!opts.length) return;
  const cur = _comboActive.has(dropdown) ? _comboActive.get(dropdown) : -1;
  const next = Math.max(0, Math.min(opts.length - 1, cur + delta));
  _comboSetActive(dropdown, next);
}

function _pickHpoOption(opt) {
  if (!opt) return false;
  addHpo(opt.dataset.id, opt.dataset.name);
  const inp = document.getElementById("hpo-search");
  if (inp) inp.value = "";
  _hpoClose();
  return true;
}

function _pickPanelOption(opt) {
  if (!opt) return false;
  addPanel(opt.dataset.name);
  const inp = document.getElementById("panel-search");
  if (inp) inp.value = "";
  _panelClose();
  return true;
}

function _pickNewCaseHpoOption(opt) {
  if (!opt?.dataset.ncHpoPick) return false;
  const id = opt.dataset.id || "";
  if (!id) return false;
  if (!newCaseEdit.hpo.some(h => h.phenotype === id)) {
    newCaseEdit.hpo.push({phenotype: id, label: opt.dataset.name || id, weight: 1});
    _markNewCaseEdited();
  }
  document.getElementById("new-case-hpo-search").value = "";
  document.getElementById("new-case-hpo-search-dropdown").classList.add("hidden");
  _comboClearActive(document.getElementById("new-case-hpo-search-dropdown"));
  renderNewCasePhenoEditor();
  return true;
}

function _pickNewCasePanelOption(opt) {
  if (!opt?.dataset.ncPanelPick) return false;
  const r = JSON.parse(opt.dataset.ncPanelPick);
  const name = r.name || "";
  if (!name) return false;
  if (!newCaseEdit.panels.some(p => p.name === name)) {
    newCaseEdit.panels.push({name, weight: 1});
    _markNewCaseEdited();
  }
  document.getElementById("new-case-panel-search").value = "";
  document.getElementById("new-case-panel-search-dropdown").classList.add("hidden");
  _comboClearActive(document.getElementById("new-case-panel-search-dropdown"));
  renderNewCasePhenoEditor();
  return true;
}

function _comboPickActive(dropdown, fallbackFirst = true) {
  const opts = _comboOptions(dropdown);
  if (!opts.length) return false;
  const idx = _comboActive.has(dropdown) ? _comboActive.get(dropdown) : (fallbackFirst ? 0 : -1);
  const opt = opts[idx];
  if (!opt) return false;
  if (dropdown.id === "hpo-search-dropdown") return _pickHpoOption(opt);
  if (dropdown.id === "panel-search-dropdown") return _pickPanelOption(opt);
  if (dropdown.id === "new-case-lis-id-dropdown") return _pickNewCaseLisOption(opt);
  if (dropdown.id === "new-case-hpo-search-dropdown") return _pickNewCaseHpoOption(opt);
  if (dropdown.id === "new-case-panel-search-dropdown") return _pickNewCasePanelOption(opt);
  return false;
}

function _handleComboKeydown(ev, dropdown) {
  if (!dropdown || dropdown.classList.contains("hidden")) return false;
  if (ev.key === "ArrowDown") {
    ev.preventDefault();
    ev.stopPropagation();
    _comboMove(dropdown, 1);
    return true;
  }
  if (ev.key === "ArrowUp") {
    ev.preventDefault();
    ev.stopPropagation();
    _comboMove(dropdown, -1);
    return true;
  }
  if (ev.key === "Enter") {
    ev.preventDefault();
    ev.stopPropagation();
    _comboPickActive(dropdown, true);
    return true;
  }
  if (ev.key === "Escape") {
    ev.preventDefault();
    ev.stopPropagation();
    dropdown.classList.add("hidden");
    _comboClearActive(dropdown);
    return true;
  }
  return false;
}

function setupHpoSearchInput() {
  // No-op now; kept so boot() doesn't throw if the call site is still here.
  // Real work lives in the document-level handler at the bottom of this
  // file (search for "Phase B delegated typeahead").
}

function setupPanelSearchInput() {
  // No-op; see setupHpoSearchInput().
}

function _hpoSearchOptionHtml(term, { parent = false, newCase = false } = {}) {
  const id = term?.hpo_id || term?.phenotype || "";
  const name = term?.name || term?.label || id;
  if (!id) return "";
  const geneCount = Number(term?.gene_count || 0);
  const geneLabel = term?.excluded_from_scoring
    ? "不參與表型排序"
    : (geneCount > 0 ? `${geneCount} genes` : "");
  const parentClass = parent ? " hpo-parent-option" : "";
  const newCaseMarker = newCase ? ' data-nc-hpo-pick="1"' : "";
  const parentArrow = parent ? '<span class="hpo-parent-arrow" aria-hidden="true">⤴</span>' : "";
  return `
    <li class="combobox-option hpo-combobox-option${parentClass}"
        data-id="${escapeAttr(id)}" data-name="${escapeAttr(name)}"${newCaseMarker}>
      <span class="opt-lis">${parentArrow}${escapeHtml(id)}</span>
      <span class="opt-name">${escapeHtml(name)}</span>
      <span class="opt-mrn">${escapeHtml(geneLabel)}</span>
    </li>`;
}

function _renderHpoSearchResults(dropdown, list, { newCase = false } = {}) {
  if (!dropdown) return false;
  if (!Array.isArray(list) || !list.length) {
    dropdown.innerHTML = '<li class="muted" style="padding:6px 10px">（無結果）</li>';
    _comboClearActive(dropdown);
    dropdown.classList.remove("hidden");
    return false;
  }
  const seen = new Set();
  const rows = [];
  list.forEach(term => {
    const id = term?.hpo_id || term?.phenotype || "";
    if (id && !seen.has(id)) {
      seen.add(id);
      rows.push(_hpoSearchOptionHtml(term, { newCase }));
    }
    (term?.parents || []).forEach(parent => {
      const parentId = parent?.hpo_id || "";
      if (!parentId || seen.has(parentId)) return;
      seen.add(parentId);
      rows.push(_hpoSearchOptionHtml(parent, { parent: true, newCase }));
    });
  });
  dropdown.innerHTML = rows.join("");
  _comboClearActive(dropdown);
  dropdown.classList.remove("hidden");
  return true;
}

async function _runHpoSearch(q) {
  const dropdown = document.getElementById("hpo-search-dropdown");
  if (!dropdown) return;
  if (_hpoSearchAbort) _hpoSearchAbort.abort();
  _hpoSearchAbort = new AbortController();
  try {
    const url  = `${API_BASE}/hpo/search?q=${encodeURIComponent(q)}&limit=20`;
    const resp = await fetch(url, { signal: _hpoSearchAbort.signal });
    if (!resp.ok) { _hpoClose(); return; }
    const list = await resp.json();
    _renderHpoSearchResults(dropdown, list);
  } catch (e) {
    if (e.name !== "AbortError") console.error("HPO search failed", e);
  }
}

async function _runPanelSearch(q) {
  const dropdown = document.getElementById("panel-search-dropdown");
  if (!dropdown) return;
  const opts = await loadPanelOptions();
  await loadFixedPanelIndex();   // populates _fixedPanelKeys
  const ql = (q || "").trim().toLowerCase();
  const picked = new Set(phenoEdit.panels.map(p => p.name));
  const matches = opts
    .filter(p => !picked.has(p.name) && !_fixedPanelKeys.has(p.name)
                 && (!ql || p.name.toLowerCase().includes(ql)))
    .slice(0, 30);
  if (!matches.length) {
    dropdown.innerHTML = '<li class="muted" style="padding:6px 10px">（無結果）</li>';
  } else {
    dropdown.innerHTML = matches.map(p => `
      <li class="combobox-option" data-name="${escapeAttr(p.name)}">
        <span class="opt-lis">${escapeHtml(p.name)}</span>
        <span class="opt-name">${p.gene_count} genes</span>
        <span class="opt-mrn"></span>
      </li>`).join("");
  }
  _comboClearActive(dropdown);
  _panelOpen();
}

// Phase B delegated typeahead: catch input/focus/blur on the two
// search boxes and clicks on their dropdown options at the document
// level so we don't depend on element-specific listeners.
document.addEventListener("input", ev => {
  const t = ev.target;
  if (t.id === "hpo-search") {
    clearTimeout(_hpoSearchTimer);
    const q = t.value.trim();
    if (!q) { _hpoClose(); return; }
    _hpoSearchTimer = setTimeout(() => _runHpoSearch(q), 200);
  } else if (t.id === "panel-search") {
    _runPanelSearch(t.value);
  }
});

document.addEventListener("focusin", ev => {
  if (ev.target.id === "hpo-search") {
    if (ev.target.value.trim()) _runHpoSearch(ev.target.value.trim());
  } else if (ev.target.id === "panel-search") {
    _runPanelSearch(ev.target.value);
  }
});

document.addEventListener("focusout", ev => {
  if (ev.target.id === "hpo-search")     setTimeout(_hpoClose,   150);
  if (ev.target.id === "panel-search")   setTimeout(_panelClose, 150);
});

document.addEventListener("keydown", ev => {
  if (ev.target.id === "hpo-search") {
    _handleComboKeydown(ev, document.getElementById("hpo-search-dropdown"));
  } else if (ev.target.id === "panel-search") {
    _handleComboKeydown(ev, document.getElementById("panel-search-dropdown"));
  } else if (ev.target.id === "new-case-lis-id-search") {
    _handleComboKeydown(ev, document.getElementById("new-case-lis-id-dropdown"));
  } else if (ev.target.id === "new-case-hpo-search") {
    _handleComboKeydown(ev, document.getElementById("new-case-hpo-search-dropdown"));
  } else if (ev.target.id === "new-case-panel-search") {
    _handleComboKeydown(ev, document.getElementById("new-case-panel-search-dropdown"));
  }
});

// Mousedown so the option fires before the input's blur kills the dropdown.
document.addEventListener("mousedown", ev => {
  const opt = ev.target.closest(".combobox-option");
  if (!opt) return;
  const dropdown = opt.parentElement;
  if (dropdown?.id === "hpo-search-dropdown") {
    ev.preventDefault();
    _pickHpoOption(opt);
  } else if (dropdown?.id === "panel-search-dropdown") {
    ev.preventDefault();
    _pickPanelOption(opt);
  }
});

function addHpo(id, label) {
  if (!id) return;
  if (phenoEdit.hpo.some(r => r.phenotype === id)) return;
  // Default weight = 1; user adjusts via the chip's own select.
  phenoEdit.hpo.push({ phenotype: id, label: label || id, weight: 1 });
  renderHpoChips();
}

function removeHpo(idx) {
  phenoEdit.hpo.splice(idx, 1);
  renderHpoChips();
}

function setHpoWeight(idx, weight) {
  if (phenoEdit.hpo[idx]) {
    phenoEdit.hpo[idx].weight = Number(weight) || 1;
  }
}

function addPanel(name) {
  if (!name || phenoEdit.panels.some(p => p.name === name)) return;
  phenoEdit.panels.push({ name, weight: 1 });
  renderPanelChips();
}

function removePanel(idx) {
  phenoEdit.panels.splice(idx, 1);
  renderPanelChips();
}

function setPanelWeight(idx, weight) {
  if (phenoEdit.panels[idx]) {
    phenoEdit.panels[idx].weight = Number(weight) || 1;
  }
}

async function apiPost(path, body) {
  const resp = await fetch(`${API_BASE}${path}`, {
    method: "POST",
    credentials: "same-origin",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  });
  if (resp.status === 401) { showLoginModal(); throw new Error("not authenticated"); }
  if (!resp.ok) throw new Error(`${resp.status} ${resp.statusText} on ${path}`);
  return await resp.json();
}

// ---------- Auth flow ----------------------------------------------

function showLoginModal(msg) {
  const m = document.getElementById("login-modal");
  if (!m) return;
  const err = document.getElementById("login-error");
  if (msg) { err.textContent = msg; err.classList.remove("hidden"); }
  else     { err.classList.add("hidden"); }
  // Background polling (e.g. the 15 s job recovery) also lands here on
  // 401 while nobody is signed in — don't yank someone who is filling in
  // the register form back to the login form, or steal focus.
  const reg = document.getElementById("register-form");
  if (!m.classList.contains("hidden") && reg && !reg.classList.contains("hidden")) return;
  const wasHidden = m.classList.contains("hidden");
  _showLoginForm("login");
  m.classList.remove("hidden");
  if (wasHidden || !m.contains(document.activeElement)) {
    document.getElementById("login-username").focus();
  }
}
function hideLoginModal() {
  document.getElementById("login-modal")?.classList.add("hidden");
  _showLoginForm("login");
}
// Toggle the login modal between the sign-in form and the
// self-registration form (accounts are usable immediately).
function _showLoginForm(which) {
  const login = document.getElementById("login-form");
  const reg = document.getElementById("register-form");
  if (!login || !reg) return;
  const isReg = which === "register";
  login.classList.toggle("hidden", isReg);
  reg.classList.toggle("hidden", !isReg);
  if (isReg) {
    document.getElementById("register-error")?.classList.add("hidden");
    const u = document.getElementById("login-username")?.value.trim() || "";
    const ru = document.getElementById("register-username");
    if (ru && !ru.value && u) ru.value = u;
    (ru && !ru.value ? ru : document.getElementById("register-name"))?.focus();
  }
}

// ---------- Gene search modal -------------------------------------
//
// The SNV / Indel and CNV / SV card headers each carry a gene search
// box. Typing one or more symbols + Enter opens a modal listing every
// matching variant as cards — the same renderers (renderVariantCard /
// renderCnvSvCard) the tier tables use, so the cards are fully
// interactive (status dropdown, disease list, comment, …). The
// modal's own input lets the reviewer pivot to another gene without
// closing it.

function _parseGeneSearch(raw) {
  return Array.from(new Set(
    String(raw || "").toUpperCase().split(/[,，、或\s]+/)
      .map(g => g.trim()).filter(Boolean)
  ));
}

function _numericValue(raw) {
  const s = String(raw ?? "").trim();
  if (!s || s === "." || s.toUpperCase() === "NA" || s.toUpperCase() === "N/A") return null;
  const n = Number(s);
  return Number.isFinite(n) ? n : null;
}

function _passesGnomadAfFilter(v) {
  const af = _numericValue(v?.AF);
  return af == null || af < 0.01;
}

function _isReferenceZygosity(v) {
  return ["ref", "hom_ref", "hom-ref", "0/0", "0|0"].includes(
    String(v?.zygosity || "").trim().toLowerCase()
  );
}

// In-house prioritization (V′ + P + C) orders SNV/Indel when the case has
// usable HPO terms; otherwise ("old" mode: panel only, no knowledge base) the
// old total_score keeps the order. The backend sorts the tiers the same way.
function _prioMode() {
  return state.data?.prioritization?.mode === "prio";
}

function _snvSortScore(v) {
  const n = Number(_prioMode() && v?.prio ? v.prio_total : v?.total_score);
  return Number.isFinite(n) ? n : -Infinity;
}

async function _geneSearchSnv(genesUpper, { filterGnomad = true } = {}) {
  const data = state.data;
  const sid = data?.sample_id || state.currentLIS;
  if (sid && genesUpper.length) {
    const params = new URLSearchParams({ genes: genesUpper.join(",") });
    if (data?.active_analysis) params.set("version", data.active_analysis);
    const payload = await apiFetch(`/samples/${encodeURIComponent(sid)}/snv-search?${params}`);
    if (data !== state.data) return [];
    if (payload?.variants) {
      _applyToolScoresToVariants(payload.variants);
      state.snvSearchVariants = state.snvSearchVariants || {};
      Object.assign(state.snvSearchVariants, payload.variants);
    }
    if (payload?.litvar2_lookup && state.data) {
      state.data.litvar2_lookup = payload.litvar2_lookup;
    }
  }
  const genes = new Set(genesUpper);
  const all = {
    ...(state.data?.variants || {}),
    ...(state.snvSearchVariants || {}),
  };
  const matches = Object.entries(all)
    .filter(([, v]) => genes.has((v.gene_symbol || "").toUpperCase()))
    .filter(([, v]) => !filterGnomad || _passesGnomadAfFilter(v));
  matches.sort((a, b) => _snvSortScore(b[1]) - _snvSortScore(a[1]));
  return matches;
}

function _geneSearchCnvSv(genesUpper) {
  const genes = new Set(genesUpper);
  const all = [
    ...Object.entries(state.data?.cnv_variants || {}),
    ...Object.entries(state.data?.sv_variants  || {}),
  ];
  const matches = all.filter(([, v]) =>
    (v.gene_list || []).some(g => genes.has(String(g).toUpperCase()))
  );
  matches.sort((a, b) => {
    const ra = Number(a[1].cnv_sv_sort_score), rb = Number(b[1].cnv_sv_sort_score);
    return (Number.isFinite(rb) ? rb : -Infinity) - (Number.isFinite(ra) ? ra : -Infinity);
  });
  return matches;
}

let _geneSearchToken = 0;

function _currentBackendSampleId() {
  const row = (state.index || []).find(item => item.LIS_ID === state.currentLIS);
  return state.data?.sample_id || row?.sample_id || state.currentLIS || "";
}

function _setLitvar2Result(variantId, payload) {
  for (const variants of [state.data?.variants, state.snvSearchVariants]) {
    if (variants?.[variantId]) variants[variantId].litvar2 = { ...payload };
  }
}

function _refreshLitvar2Dom(variantId) {
  const variant = currentSnvVariant(variantId);
  if (!variant) return;
  const touchedCards = new Set();
  document.querySelectorAll(".litvar2-key[data-litvar2-id]").forEach(el => {
    if (el.dataset.litvar2Id === variantId) {
      el.innerHTML = _litvar2TitleHtml(variant, variantId);
      if (el.closest(".variant-card")) touchedCards.add(el.closest(".variant-card"));
    }
  });
  document.querySelectorAll(".litvar2-references[data-litvar2-id]").forEach(el => {
    if (el.dataset.litvar2Id === variantId) {
      el.innerHTML = _litvar2ValueHtml(variant, variantId);
      if (el.closest(".variant-card")) touchedCards.add(el.closest(".variant-card"));
    }
  });
  touchedCards.forEach(card => _scheduleInSilicoPredictorFit(card));
}

async function _lookupLitvar2Variants(
  variantIds,
  { trigger = "gene_search", force = false, silent = true, geneSearchToken = null } = {},
) {
  const sid = _currentBackendSampleId();
  const ids = Array.from(new Set(
    (variantIds || []).map(value => String(value || "").trim()).filter(Boolean),
  ));
  if (!sid || !ids.length) return;
  ids.forEach(id => {
    _litvar2PendingIds.add(id);
    _refreshLitvar2Dom(id);
  });
  try {
    for (let start = 0; start < ids.length; start += 500) {
      const chunk = ids.slice(start, start + 500);
      const payload = await apiPost(`/samples/${encodeURIComponent(sid)}/litvar2/lookup`, {
        variant_ids: chunk,
        trigger,
        force,
      });
      if (_currentBackendSampleId() !== sid) return;
      if (geneSearchToken != null && geneSearchToken !== _geneSearchToken) return;
      if (payload?.status && state.data) state.data.litvar2_lookup = payload.status;
      Object.entries(payload?.results || {}).forEach(([id, result]) => {
        _setLitvar2Result(id, result);
        _refreshLitvar2Dom(id);
      });
      if (!silent && payload?.missing?.length) {
        throw new Error("找不到這個 variant 的三級 SNV index；請重跑三級分析");
      }
    }
  } catch (error) {
    if (!silent) alert(`LitVar2 查詢失敗：${error.message || error}`);
    else console.warn("LitVar2 background lookup failed", error);
  } finally {
    if (_currentBackendSampleId() === sid) {
      ids.forEach(id => {
        _litvar2PendingIds.delete(id);
        _refreshLitvar2Dom(id);
      });
    }
  }
}

function _queueGeneSearchLitvar2(matches, token) {
  if (!state.data?.litvar2_lookup?.automatic_enabled) return;
  const ids = (matches || [])
    .filter(([, variant]) => !String(variant?.litvar2?.status || "").trim())
    .map(([id]) => id)
    .filter(id => !_litvar2PendingIds.has(id));
  if (ids.length) {
    void _lookupLitvar2Variants(ids, {
      trigger: "gene_search",
      force: false,
      silent: true,
      geneSearchToken: token,
    });
  }
}

async function renderGeneSearchResults(kind, rawGenes) {
  const token = ++_geneSearchToken;
  const titleEl = document.getElementById("gene-search-title");
  const host    = document.getElementById("gene-search-results");
  if (!titleEl || !host) return;
  host.innerHTML = "";
  const genesUpper = _parseGeneSearch(rawGenes);
  const geneLabel = genesUpper.join("、");
  if (!genesUpper.length) {
    titleEl.textContent = "基因變異搜尋";
    host.innerHTML = `<div class="muted" style="padding:12px">輸入基因名稱以搜尋。</div>`;
    return;
  }
  const filterGnomad = document.getElementById("gene-search-filter-gnomad-af")?.checked ?? true;
  if (kind === "all") {
    host.innerHTML = `<div class="muted" style="padding:12px">搜尋中…</div>`;
    let snvMatches;
    try {
      snvMatches = await _geneSearchSnv(genesUpper, { filterGnomad });
    } catch (e) {
      if (token === _geneSearchToken) {
        host.innerHTML = `<div class="muted" style="padding:12px">搜尋失敗：${escapeHtml(e.message || String(e))}</div>`;
      }
      return;
    }
    if (token !== _geneSearchToken) return;
    host.innerHTML = "";
    const cnvMatches = _geneSearchCnvSv(genesUpper);
    titleEl.textContent = `${geneLabel} 的所有變異（SNV/Indel: ${snvMatches.length}，CNV/SV: ${cnvMatches.length}）`;
    if (!snvMatches.length && !cnvMatches.length) {
      host.innerHTML = `<div class="muted" style="padding:12px">找不到 ${escapeHtml(geneLabel)} 的變異。</div>`;
      return;
    }
    if (snvMatches.length) {
      const h = document.createElement("h3");
      h.className = "gene-search-section";
      h.textContent = `SNV / Indel（${snvMatches.length}）`;
      host.appendChild(h);
      snvMatches.forEach(([id, v], i) =>
        host.appendChild(renderVariantCard(v, id, "candidate", { index: i + 1, diseaseCheckbox: true })));
    }
    if (cnvMatches.length) {
      const h = document.createElement("h3");
      h.className = "gene-search-section";
      h.textContent = `CNV / SV（${cnvMatches.length}）`;
      host.appendChild(h);
      cnvMatches.forEach(([id, v], i) =>
        host.appendChild(renderCnvSvCard(v, id, { index: i + 1 })));
    }
    _queueGeneSearchLitvar2(snvMatches, token);
    return;
  }
  const label = kind === "snv" ? "SNV/Indel" : "CNV/SV";
  if (kind === "snv") {
    host.innerHTML = `<div class="muted" style="padding:12px">搜尋中…</div>`;
    let matches;
    try {
      matches = await _geneSearchSnv(genesUpper, { filterGnomad });
    } catch (e) {
      if (token === _geneSearchToken) {
        host.innerHTML = `<div class="muted" style="padding:12px">搜尋失敗：${escapeHtml(e.message || String(e))}</div>`;
      }
      return;
    }
    if (token !== _geneSearchToken) return;
    host.innerHTML = "";
    titleEl.textContent = `${geneLabel} 的 ${label} 變異（${matches.length}）`;
    if (!matches.length) {
      host.innerHTML = `<div class="muted" style="padding:12px">找不到 ${escapeHtml(geneLabel)} 的變異。</div>`;
      return;
    }
    matches.forEach(([id, v], i) => {
      host.appendChild(renderVariantCard(v, id, "candidate", { index: i + 1, diseaseCheckbox: true }));
    });
    _queueGeneSearchLitvar2(matches, token);
  } else {
    const matches = _geneSearchCnvSv(genesUpper);
    titleEl.textContent = `${geneLabel} 的 ${label} 變異（${matches.length}）`;
    if (!matches.length) {
      host.innerHTML = `<div class="muted" style="padding:12px">找不到涵蓋 ${escapeHtml(geneLabel)} 的 CNV/SV。</div>`;
      return;
    }
    matches.forEach(([id, v], i) => {
      host.appendChild(renderCnvSvCard(v, id, { index: i + 1 }));
    });
  }
}

// Combined SNV/Indel + CNV/SV search for one gene — the "搜尋同基因"
// button on each variant card. Used to spot compound-het / mixed-mode
// hits while reviewing an AR candidate.
function openSameGeneModal(gene) {
  openGeneSearchModal("all", gene);
}

function openGeneSearchModal(kind, gene) {
  const modal = document.getElementById("gene-search-modal");
  if (modal) delete modal.dataset.rankTool;
  document.querySelector("#gene-search-modal .gene-search-card")?.classList.remove("prio-wide");
  const inp = document.getElementById("gene-search-modal-input");
  document.getElementById("gene-search-filter-row")
    ?.classList.toggle("hidden", kind === "cnv-sv");
  document.getElementById("gene-search-filter-gnomad-label")
    ?.classList.remove("hidden");
  document.getElementById("gene-search-filter-lowvaf-label")?.classList.add("hidden");
  if (inp) {
    inp.style.display = "";
    inp.value = gene || "";
    inp.dataset.kind = kind;
  }
  renderGeneSearchResults(kind, gene || "");
  showModal("gene-search-modal");
  inp?.focus();
}

// LIRICAL / Exomiser top-20 list, sharing the gene-search modal
// shell. Variants with a per-variant rank 1–20 for the chosen tool,
// sorted by rank ascending; the card's #N marker shows the rank.
function openToolRankModal(tool) {
  _geneSearchToken += 1;
  const modal = document.getElementById("gene-search-modal");
  if (modal) modal.dataset.rankTool = tool;
  document.querySelector("#gene-search-modal .gene-search-card")?.classList.remove("prio-wide");
  const inp = document.getElementById("gene-search-modal-input");
  document.getElementById("gene-search-filter-row")?.classList.remove("hidden");
  document.getElementById("gene-search-filter-gnomad-label")?.classList.add("hidden");
  document.getElementById("gene-search-filter-lowvaf-label")?.classList.add("hidden");
  if (inp) inp.style.display = "none";
  _renderToolRankList(tool);
  showModal("gene-search-modal");
}

// Reuse cards still in the top 20; only membership/order can change.
// In particular, never replace an existing comment input just to update a rank.
function _renderToolRankList(tool, { preserve = false } = {}) {
  const titleEl = document.getElementById("gene-search-title");
  const host = document.getElementById("gene-search-results");
  const rankKey = tool === "lirical" ? "rank_lirical_variant" : "rank_exomiser_variant";
  const toolName = tool === "lirical" ? "LIRICAL" : "Exomiser";
  const matches = Object.entries(state.data?.variants || {})
    .map(([id, v]) => [id, v, Number(v[rankKey])])
    .filter(([, , r]) => Number.isFinite(r) && r >= 1 && r <= 20)
    .sort((a, b) => a[2] - b[2]);
  if (titleEl) titleEl.textContent = `${toolName} rank 1–20（${matches.length}）`;
  if (!host) return;
  const scroll = host.scrollTop;
  const focused = preserve && host.contains(document.activeElement) ? document.activeElement : null;
  const selection = focused && typeof focused.selectionStart === "number"
    ? [focused.selectionStart, focused.selectionEnd, focused.selectionDirection] : null;
  if (!preserve) host.innerHTML = "";
  const existing = new Map([...host.children].map(card => [card.dataset.variantId, card]));
  if (!matches.length) {
    host.innerHTML = `<div class="muted" style="padding:12px">沒有 ${toolName} rank 1–20 的變異（可能還沒跑分析）。</div>`;
  } else {
    const wanted = new Set(matches.map(([id]) => id));
    for (const card of [...host.children]) {
      if (!wanted.has(card.dataset.variantId)) card.remove();
    }
    matches.forEach(([id, v, rank], i) => {
      const card = existing.get(id) || renderVariantCard(v, id, "candidate", { index: rank, diseaseCheckbox: true });
      const badge = card.querySelector(".card-idx");
      if (badge) badge.textContent = `#${rank}`;
      if (host.children[i] !== card) host.insertBefore(card, host.children[i] || null);
    });
  }
  if (preserve) {
    if (focused && host.contains(focused) && document.activeElement !== focused) {
      focused.focus({ preventScroll: true });
      if (selection) focused.setSelectionRange(...selection);
    }
    host.scrollTop = scroll;
  }
}

// In-house prioritization candidate diagnoses (plan §10.11, phase 5a): one
// row per gene — its best combination of disease, inheritance mode and
// variant(s); a recessive pair shows both cards under one header.
const PRIO_CAND_PAGE = 20;
let _prioCandShown = PRIO_CAND_PAGE;

function updatePrioCandidatesButton() {
  // Same state for the SNV/Indel title-bar button and the copy next to 「預測基因／疾病」.
  const info = state.data?.prioritization || {};
  const ok = info.mode === "prio" && Array.isArray(info.candidates);
  const title = ok
    ? "In-house prioritization 候選診斷（一個基因一列，依總分排序；依已儲存的 HPO 計算）"
    : (info.reason || "需要 HPO 才能列出候選診斷");
  for (const id of ["btn-prio-candidates", "phenotype-candidates"]) {
    const btn = document.getElementById(id);
    if (!btn) continue;
    btn.disabled = !ok;
    btn.title = title;
  }
}

document.addEventListener("click", (event) => {
  const btn = event.target.closest("#phenotype-candidates");
  if (btn && !btn.disabled) openPrioCandidatesModal();
});

// Candidate list → HPO tree picture of one disease against the case's saved HPO terms.
document.addEventListener("click", (event) => {
  const btn = event.target.closest(".prio-hpo-graph[data-graph-disease]");
  if (!btn || !window.HpoGraph) return;
  const disease = btn.dataset.graphDisease;
  const sid = state.data?.sample_id || state.currentLIS;
  if (!disease || !sid) return;
  const entry = _prioExplain.diseases[disease] || {};
  const gene = btn.closest(".prio-cand")?.querySelector(".prio-cand-gene")?.textContent || "";
  window.HpoGraph.open({
    title: `${gene ? `${gene} · ` : ""}${entry.name || disease}`,
    subtitle: `${disease} · 病人的 HPO 與這個疾病的註記在 HPO 樹上的位置（依已儲存的 HPO）`,
    load: all => apiFetch(`/samples/${encodeURIComponent(sid)}/prioritization/graph?disease=${encodeURIComponent(disease)}&all=${all ? "true" : "false"}`),
  });
});

function _prioDiseaseLink(id) {
  const m = String(id || "").match(/^(OMIM|ORPHA):(\d+)$/);
  if (!m) return "";
  return m[1] === "OMIM"
    ? `https://omim.org/entry/${m[2]}`
    : `https://www.orpha.net/en/disease/detail/${m[2]}`;
}

// Short inheritance labels for the candidate list (the ⓘ keeps the long text).
const PRIO_MODE_SHORT = {
  dominant: "AD",
  xld: "XLD",
  other: "MT/YL",
  unknown: "遺傳模式未知",
  hom: "AR，同型合子",
  pair: "AR，兩個變異",
  single: "AR，一個變異",
  hemi: "XLR，男性半合子",
  xlr_female_single: "XLR，一個變異",
  somatic: "Somatic",
};

function _prioModeShort(c) {
  if (c.cnv_pair) return c.moi_class === "xlr" ? "XLR，SNV＋CNV 缺失" : "AR，SNV＋CNV 缺失";
  if (c.mode === "pair" && c.moi_class === "xlr") return "XLR，兩個變異";
  if (c.mode === "hom" && c.moi_class === "xlr") return "XLR，同型合子";
  return PRIO_MODE_SHORT[c.mode] || c.mode || "";
}

function _prioCandidateSummary(c) {
  const parts = `${_prioNum(c.v)}${_prioSigned(c.p)}${_prioSigned(c.c)}`;
  const disease = c.no_disease
    ? "沒有已知疾病"
    : `${c.disease_name || c.disease_id}${c.disease_id ? `（${c.disease_id}${c.disease_rank ? `，疾病第 ${Math.round(c.disease_rank)} 名` : ""}）` : ""}`;
  return {
    score: `${_prioNum(c.total)} (${parts})`,
    disease,
    mode: _prioModeShort(c),
  };
}

function _prioVariantLabel(id) {
  const v = state.data?.variants?.[id];
  if (v) return displaySnvHgvs(v, id);
  const ev = state.data?.cnv_variants?.[id];
  if (ev) return `CNV ${ev.sv_type || ""} ${ev.CHROM || ""}:${ev.POS ?? ""}-${ev.END ?? ""}${ev.copy_number != null ? ` (CN ${ev.copy_number})` : ""}`;
  return id;
}

// Combined points of two recessive alleles, phase unknown (plan §5.3; same as
// prioritization.pair_points): the weaker one is the second allele (points of the
// stronger), or benign with the second allele missed (stronger + single-het C),
// weighted by the weaker one's probability.
function _prioPairPoints(v1, v2, singleC) {
  const L0 = Math.log(0.1 / 0.9), K = 0.733;
  const prob = v => 1 / (1 + Math.exp(-(L0 + K * v)));
  const a = Math.max(v1, v2), pb = prob(Math.min(v1, v2));
  const p = Math.min(Math.max(pb * prob(a) + (1 - pb) * prob(a + singleC), 1e-300), 1 - 1e-15);
  return (Math.log(p / (1 - p)) - L0) / K;
}

// VAF < 0.2 (non-somatic): artefact or low-level mosaic, not a germline het
// (2026-12-05; same threshold as prioritization.LOW_VAF).  Left out of the
// candidate list and never a second allele unless "顯示低 VAF" is ticked.
const PRIO_LOW_VAF = 0.2;
function _prioIsLowVaf(v) {
  if (!v || v.somatic) return false;
  const vaf = _numericValue(v.alt_af);
  return vaf != null && vaf < PRIO_LOW_VAF;
}
function _prioShowLowVaf() {
  return !!document.getElementById("gene-search-filter-lowvaf")?.checked;
}

// CNV deletions enter the candidate list only as the second allele of a
// recessive gene with an SNV (2026-11-24 user decision): pair the deletion
// with the strongest heterozygous SNV of that gene; C = 0 as for SNV pairs.
function _prioCnvPairs() {
  const hets = {};
  const showLow = _prioShowLowVaf();
  for (const [id, v] of Object.entries(state.data?.variants || {})) {
    const p = v?.prio;
    if (!p || !p.gene || v.somatic || p.mode === "somatic") continue;
    if (!showLow && _prioIsLowVaf(v)) continue;
    if (!String(v.zygosity || "").toLowerCase().startsWith("het")) continue;
    const cls = String(effectiveAcmgClass(v)).toLowerCase();
    if (cls.includes("benign") && !cls.includes("pathogenic")) continue;   // VUS or above only
    const val = Number(p.v_single ?? p.v);
    if (!Number.isFinite(val)) continue;
    if (!hets[p.gene] || val > hets[p.gene].v || (val === hets[p.gene].v && id < hets[p.gene].id)) hets[p.gene] = { id, v: val };
  }
  const best = {};
  for (const [eid, ev] of Object.entries(state.data?.cnv_variants || {})) {
    const ep = ev?.prio;
    if (!ep || !Array.isArray(ep.ar_genes)) continue;
    for (const ag of ep.ar_genes) {
      const snv = hets[ag.gene];
      if (!snv) continue;
      const vc = Number(ep.v) || 0;
      for (const d of ag.diseases || []) {
        const p = Number(d.p);
        if (!Number.isFinite(p)) continue;
        const info = state.data?.prioritization || {};
        const singleC = Number(d.moi_class === "xlr" ? (info.xlr_female_het ?? -3) : (info.single_het ?? -3));
        const pairV = _prioPairPoints(snv.v, vc, singleC);
        if (pairV - (Math.max(snv.v, vc) + singleC) < 0.05) continue;   // a benign partner adds nothing
        const cand = {
          gene: ag.gene, total: pairV + p, v: pairV, p, c: 0, mode: "pair", moi_class: d.moi_class,
          disease_id: d.disease_id, disease_name: d.disease_name, disease_rank: d.disease_rank,
          moi: d.moi, moi_source: d.moi_source, variants: vc > snv.v ? [eid, snv.id] : [snv.id, eid], v_each: { [snv.id]: snv.v, [eid]: vc },
          cnv_pair: true, gene_rank: ag.gene_rank, gene_points: ag.gene_points, others: [], n_combinations: 1,
        };
        const cur = best[ag.gene];
        if (!cur || cand.total > cur.total + 1e-9 || (Math.abs(cand.total - cur.total) < 1e-9 && cand.p > cur.p)) best[ag.gene] = cand;
      }
    }
  }
  return best;
}

// Other heterozygous SNVs (VUS or above) of a recessive gene, strongest first, shown under its candidate row.
function _prioSameGeneHets(gene, exclude = []) {
  const skip = new Set(exclude);
  const showLow = _prioShowLowVaf();
  const out = [];
  for (const [id, v] of Object.entries(state.data?.variants || {})) {
    const p = v?.prio;
    if (!p || p.gene !== gene || skip.has(id) || v.somatic || p.mode === "somatic") continue;
    if (!showLow && _prioIsLowVaf(v)) continue;
    if (!String(v.zygosity || "").toLowerCase().startsWith("het")) continue;
    const cls = String(effectiveAcmgClass(v)).toLowerCase();
    if (cls.includes("benign") && !cls.includes("pathogenic")) continue;   // VUS or above only
    const val = Number(p.v_single ?? p.v);
    out.push({ id, v: Number.isFinite(val) ? val : -1e9 });
  }
  return out.sort((a, b) => b.v - a.v || (a.id < b.id ? -1 : 1)).slice(0, 5).map(x => x.id);
}

function _prioCandidateList() {
  const info = state.data?.prioritization || {};
  let base = Array.isArray(info.candidates) ? info.candidates : [];
  let total = Number(info.candidate_count) || base.length;
  const lowRows = _prioShowLowVaf() && Array.isArray(info.low_vaf_candidates) ? info.low_vaf_candidates : [];
  if (lowRows.length) {
    // rows that use a low-VAF call replace the gene's row, or add a gene that has only low-VAF calls
    const byGene = new Map(lowRows.map(c => [c.gene, c]));
    base = [...base.filter(c => !byGene.has(c.gene)), ...lowRows];
    total += Number(info.low_vaf_added) || 0;
  }
  const pairs = _prioCnvPairs();
  if (!Object.keys(pairs).length && !lowRows.length) return { list: base, total };
  const list = base.map(c => ({ ...c }));
  for (const [gene, pc] of Object.entries(pairs)) {
    const i = list.findIndex(c => c.gene === gene);
    if (i < 0) {
      list.push({ ...pc, same_gene: _prioSameGeneHets(gene, pc.variants) });
      total += 1;
      continue;
    }
    const row = list[i];
    const n = (Number(row.n_combinations) || 1) + 1;
    if (pc.total > row.total + 1e-9) {
      const { others = [], ...prev } = row;
      list[i] = { ...pc, others: [prev, ...others].slice(0, 5), n_combinations: n,
        same_gene: _prioSameGeneHets(gene, pc.variants) };
    } else {
      const others = [...(row.others || []), pc].sort((a, b) => b.total - a.total).slice(0, 5);
      list[i] = { ...row, others, n_combinations: n };
    }
  }
  list.sort((a, b) => Math.round(b.total * 1000) - Math.round(a.total * 1000)
    || (b.p ?? -1e9) - (a.p ?? -1e9) || Math.round(b.v * 1000) - Math.round(a.v * 1000)
    || String(a.gene).localeCompare(String(b.gene)));
  let prev = null, pos = 0;
  list.forEach((c, i) => {
    const shown = Math.round(c.total * 10) / 10;
    if (prev === null || shown !== prev) { pos = i + 1; prev = shown; }
    c.rank = pos;
  });
  return { list, total };
}

function renderPrioCandidates() {
  const host = document.getElementById("gene-search-results");
  const titleEl = document.getElementById("gene-search-title");
  const { list, total } = _prioCandidateList();
  const shown = list.slice(0, _prioCandShown);
  if (titleEl) titleEl.textContent = `候選診斷（${shown.length}／${total} 個基因）`;
  if (!host) return;
  host.innerHTML = "";
  if (!list.length) {
    host.innerHTML = `<div class="muted" style="padding:12px">沒有候選診斷。</div>`;
    return;
  }
  const note = document.createElement("div");
  note.className = "prio-cand-note muted";
  note.textContent = "總分 = 變異 V′ + 表型 P + 遺傳模式 C（暫定參數，尚未以院內個案校準）；一個基因一列，取該基因最高分的疾病與基因型組合。"
    + "CNV 只有與 SNV 配成隱性一對的缺失會列入；SV、粒線體暫不列入。"
    + (_prioShowLowVaf() ? "已列入 VAF < 0.2 的點（標示「低 VAF」）。" : "VAF < 0.2 的點（假訊號或低比例鑲嵌）不列入、也不當隱性配對；勾選「顯示低 VAF」才列入。")
    + (state.cnvPending ? "（CNV 仍在載入，載入後會補上 SNV＋CNV 配對）" : "");
  host.appendChild(note);
  for (const c of shown) {
    const box = document.createElement("section");
    box.className = "prio-cand";
    const sum = _prioCandidateSummary(c);
    const link = _prioDiseaseLink(c.disease_id);
    const others = (c.others || []).map(o => {
      const s = _prioCandidateSummary(o);
      const vars = (o.variants || []).map(_prioVariantLabel).join(" ＋ ");
      const hpo = o.disease_id ? `<span class="prio-cand-hpo-mini" data-disease="${escapeAttr(o.disease_id)}"></span>` : "";
      return `<li><span class="prio-cand-score">${escapeHtml(s.score)}</span> ${escapeHtml(s.disease)} · ${escapeHtml(s.mode)}${hpo} · <span class="muted">${escapeHtml(vars)}</span></li>`;
    }).join("");
    const more = Number(c.n_combinations) - 1;
    box.innerHTML = `
      <div class="prio-cand-head">
        <span class="prio-cand-rank">#${escapeHtml(c.rank)}</span>
        <span class="prio-cand-gene">${escapeHtml(c.gene)}</span>
        <span class="prio-cand-score">${escapeHtml(sum.score)}</span>
        <span class="prio-cand-disease">${link ? `<a href="${escapeAttr(link)}" target="_blank" rel="noopener">${escapeHtml(sum.disease)}</a>` : escapeHtml(sum.disease)}</span>
        <span class="prio-cand-mode">${escapeHtml(sum.mode)}</span>
        ${c.gene_rank ? `<span class="prio-cand-generank muted">表型排名第 ${escapeHtml(c.gene_rank)}</span>` : ""}
        ${(c.low_vaf || []).some(id => (c.variants || []).includes(id)) ? `<span class="prio-cand-lowvaf" title="這個組合用到 VAF < 0.2 的點（非 Somatic）：ALT reads 太少，不像生殖細胞異合子">低 VAF，可能為鑲嵌或假訊號</span>` : ""}
      </div>
      ${c.disease_id && !c.no_disease ? `<div class="prio-cand-hpo" data-disease="${escapeAttr(c.disease_id)}"><span class="muted">HPO 符合：載入中…</span></div>` : ""}
      ${others ? `<details class="prio-cand-others"><summary>其他組合（${more}）</summary><ul>${others}</ul>${more > (c.others || []).length ? `<div class="muted">只列前 ${(c.others || []).length} 個</div>` : ""}</details>` : ""}
      <div class="prio-cand-cards"></div>`;
    const cards = box.querySelector(".prio-cand-cards");
    for (const id of c.variants || []) {
      const v = state.data?.variants?.[id];
      if (v) {
        cards.appendChild(renderVariantCard(v, id, "candidate", { index: c.rank, diseaseCheckbox: true }));
        continue;
      }
      const ev = state.data?.cnv_variants?.[id];
      if (ev) cards.appendChild(renderCnvSvCard(ev, id, { index: c.rank }));
    }
    // a possible second allele of a recessive gene is shown even when its combination scores lower
    for (const id of c.same_gene || []) {
      const v = state.data?.variants?.[id];
      if (!v || (c.variants || []).includes(id)) continue;
      const label = document.createElement("div");
      label.className = "prio-cand-same-label";
      label.textContent = _prioIsLowVaf(v) ? "同基因另一個變異（低 VAF）" : "同基因另一個變異";
      cards.appendChild(label);
      cards.appendChild(renderVariantCard(v, id, "candidate", { index: c.rank, diseaseCheckbox: true }));
    }
    host.appendChild(box);
  }
  if (shown.length < list.length) {
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = "btn btn-ghost prio-cand-more";
    btn.textContent = `顯示更多（再 ${Math.min(PRIO_CAND_PAGE, list.length - shown.length)} 個）`;
    host.appendChild(btn);
  } else if (total > list.length) {
    const tail = document.createElement("div");
    tail.className = "muted prio-cand-note";
    tail.textContent = `只列出前 ${list.length} 個基因；其餘請用 tier 清單或搜尋基因。`;
    host.appendChild(tail);
  }
  _prioLoadExplain(host);
}

// Which of the case's HPO terms each candidate disease explains (fetched for the rows shown).
let _prioExplain = { key: null, terms: [], diseases: {}, pending: new Set() };

function _prioExplainReset() {
  const key = state.data?.prioritization || null;
  if (_prioExplain.key !== key) _prioExplain = { key, terms: [], diseases: {}, pending: new Set() };
}

function _prioHpoSymbol(r) {
  switch (r && r.relation) {
    case "same": return "＝";
    case "patient_specific": return `↑${r.steps_patient}`;
    case "patient_broader": return `↓${r.steps_annotation}`;
    case "collateral": return `⋀${r.steps_patient}+${r.steps_annotation}`;
    default: return "✕";
  }
}

function _prioHpoChips(entry, terms, disease = "") {
  const names = Object.fromEntries((terms || []).map(t => [t.hpo_id, t.name]));
  const order = { match: 0, partial: 1, none: 2 };
  const rows = [...(entry.rows || [])].sort((a, b) => order[a.match] - order[b.match]);
  const chips = rows.map(r => {
    const name = names[r.hpo_id] || r.hpo_id;
    const where = {
      same: "疾病有同一個 HPO",
      patient_specific: `病人較具體：往上 ${r.steps_patient} 層就是疾病註記`,
      patient_broader: `病人較籠統：疾病註記在下面 ${r.steps_annotation} 層`,
      collateral: `旁系：病人往上 ${r.steps_patient} 層、疾病註記往上 ${r.steps_annotation} 層，在「${r.mica_name}」相遇`,
    }[r.relation] || "疾病沒有相關註記";
    const tip = [`病人：${name}（${r.hpo_id}）`,
      r.match === "none" ? "" : `疾病註記：${r.annotation_name}（${r.annotation}）`,
      where, `淨貢獻 ${Number(r.net).toFixed(2)}`].filter(Boolean).join("\n");
    return `<span class="prio-hpo-chip prio-hpo-${r.match}" title="${escapeAttr(tip)}"><b class="prio-hpo-sym">${escapeHtml(_prioHpoSymbol(r))}</b> ${escapeHtml(name)}</span>`;
  }).join("");
  const n = rows.length;
  const partial = entry.partial ? `、部分 ${entry.partial}` : "";
  return `<button type="button" class="prio-hpo-sum prio-hpo-graph" data-graph-disease="${escapeAttr(disease)}" title="開啟 HPO 樹狀圖。符合：疾病有這個 HPO、或它的上層／下層；部分：只有相關但不同的 HPO（旁系），且分數高於這個疾病的基準。＝ 相同；↑n 病人較具體；↓n 病人較籠統；⋀a+b 旁系；✕ 沒有相關註記">HPO 符合 ${entry.matched}／${n}${partial} <span class="prio-hpo-graph-icon">看樹狀圖 ›</span></button>${chips}`;
}

function _prioFillExplain(host) {
  host.querySelectorAll(".prio-cand-hpo[data-disease]").forEach(el => {
    const entry = _prioExplain.diseases[el.dataset.disease];
    if (entry) el.innerHTML = _prioHpoChips(entry, _prioExplain.terms, el.dataset.disease);
    else if (!_prioExplain.pending.has(el.dataset.disease)) el.innerHTML = `<span class="muted">HPO 符合：無資料</span>`;
  });
  host.querySelectorAll(".prio-cand-hpo-mini[data-disease]").forEach(el => {
    const entry = _prioExplain.diseases[el.dataset.disease];
    el.innerHTML = entry
      ? ` · <button type="button" class="prio-hpo-graph prio-hpo-mini-btn" data-graph-disease="${escapeAttr(el.dataset.disease)}" title="開啟 HPO 樹狀圖">HPO 符合 ${entry.matched}／${(entry.rows || []).length}</button>`
      : "";
  });
}

async function _prioLoadExplain(host) {
  _prioExplainReset();
  const sid = state.data?.sample_id || state.currentLIS;
  const want = [...new Set([...host.querySelectorAll("[data-disease]")].map(el => el.dataset.disease))]
    .filter(id => id && !(id in _prioExplain.diseases) && !_prioExplain.pending.has(id));
  _prioFillExplain(host);
  if (!sid || !want.length) return;
  const key = _prioExplain.key;
  want.forEach(id => _prioExplain.pending.add(id));
  try {
    const qs = want.slice(0, 300).map(id => `disease=${encodeURIComponent(id)}`).join("&");
    const out = await apiFetch(`/samples/${encodeURIComponent(sid)}/prioritization/explain?${qs}`);
    if (_prioExplain.key !== key) return;                       // another case or reload meanwhile
    _prioExplain.terms = out?.terms || _prioExplain.terms;
    Object.assign(_prioExplain.diseases, out?.diseases || {});
  } catch (_e) {
    // leave the rows as "無資料"; the list itself still works
  } finally {
    if (_prioExplain.key === key) want.forEach(id => _prioExplain.pending.delete(id));
  }
  if (_prioExplain.key === key) _prioFillExplain(document.getElementById("gene-search-results") || host);
}

function openPrioCandidatesModal() {
  if (state.data?.prioritization?.mode !== "prio") return;
  const modal = document.getElementById("gene-search-modal");
  if (modal) delete modal.dataset.rankTool;
  _geneSearchToken += 1;
  const inp = document.getElementById("gene-search-modal-input");
  document.getElementById("gene-search-filter-row")?.classList.remove("hidden");
  document.getElementById("gene-search-filter-gnomad-label")?.classList.add("hidden");
  document.getElementById("gene-search-filter-lowvaf-label")?.classList.remove("hidden");
  if (inp) inp.style.display = "none";
  const card = modal?.querySelector(".gene-search-card");
  card?.classList.add("prio-wide");
  _prioCandShown = PRIO_CAND_PAGE;
  renderPrioCandidates();
  showModal("gene-search-modal");
  // Both areas can scroll. Reset after showing the modal so they have layout boxes.
  if (card) card.scrollTop = 0;
  const results = document.getElementById("gene-search-results");
  if (results) results.scrollTop = 0;
}

function setupGeneSearch() {
  // Delegated: per-card "搜尋同基因" buttons (SNV + CNV/SV cards live
  // both in the main view and in the modal, plus they're re-rendered
  // a lot, so capture-phase delegation is simpler than per-render
  // binding).
  document.addEventListener("click", ev => {
    const btn = ev.target.closest(".same-gene-btn");
    if (!btn) return;
    const g = btn.getAttribute("data-gene");
    if (g) openSameGeneModal(g);
  });
  document.querySelectorAll(".gene-search-input").forEach(inp => {
    inp.addEventListener("keydown", ev => {
      if (ev.key !== "Enter") return;
      ev.preventDefault();
      const g = inp.value.trim();
      if (!g) return;
      openGeneSearchModal(inp.dataset.kind || "snv", g);
    });
  });
  document.querySelectorAll(".ac-tool-btn").forEach(btn => {
    btn.addEventListener("click", () => {
      if (btn.dataset.tool === "prio") openPrioCandidatesModal();
      else openToolRankModal(btn.dataset.tool || "exomiser");
    });
  });
  document.getElementById("gene-search-results")?.addEventListener("click", ev => {
    if (!ev.target.closest(".prio-cand-more")) return;
    _prioCandShown += PRIO_CAND_PAGE;
    renderPrioCandidates();
  });
  document.getElementById("gene-search-modal-input")?.addEventListener("keydown", ev => {
    if (ev.key !== "Enter") return;
    ev.preventDefault();
    const inp = ev.currentTarget;
    renderGeneSearchResults(inp.dataset.kind || "snv", inp.value);
  });
  document.getElementById("gene-search-filter-lowvaf")?.addEventListener("change", () => {
    _prioCandShown = PRIO_CAND_PAGE;
    renderPrioCandidates();
  });
  document.getElementById("gene-search-filter-gnomad-af")?.addEventListener("change", () => {
    const inp = document.getElementById("gene-search-modal-input");
    if (inp && inp.style.display !== "none") {
      renderGeneSearchResults(inp.dataset.kind || "snv", inp.value);
    }
  });
}

function setupLitvar2Lookup() {
  document.addEventListener("click", ev => {
    const btn = ev.target.closest(".litvar2-refresh-btn");
    if (!btn || btn.disabled) return;
    const variantId = String(btn.dataset.id || "").trim();
    if (!variantId) return;
    ev.preventDefault();
    void _lookupLitvar2Variants([variantId], {
      trigger: "manual",
      force: true,
      silent: false,
    });
  });
}

// 上傳個案清單: one file picker accepts a batch of xlsx files. Files are
// POSTed sequentially because every ingest merges and rewrites roster.json;
// concurrent requests could otherwise overwrite one another. The current
// batch stays visible, while past uploads load only when their <details>
// section is expanded.
function _fmtUploadTime(iso) {
  if (!iso) return "—";
  try { return new Date(iso).toLocaleString(); } catch { return iso; }
}

async function _renderPatientListHistory() {
  const host = document.getElementById("patient-list-history");
  if (!host) return;
  host.innerHTML = `<div class="muted">載入中…</div>`;
  try {
    const rows = await apiFetch("/patient_list/uploads") || [];
    if (!rows.length) {
      host.innerHTML = `<div class="muted" style="padding:10px">（尚無上傳記錄）</div>`;
      return;
    }
    const head = `
      <tr>
        <th>時間</th>
        <th>檔名</th>
        <th class="num">解析</th>
        <th class="num">新增</th>
        <th class="num">更新</th>
        <th class="num">roster</th>
        <th>封存檔</th>
      </tr>`;
    const body = rows.map(r => `
      <tr>
        <td>${escapeHtml(_fmtUploadTime(r.uploaded_at))}</td>
        <td class="fn" title="${escapeAttr(r.original_filename || "")}">${escapeHtml(r.original_filename || "—")}</td>
        <td class="num">${r.parsed ?? "—"}</td>
        <td class="num">${r.added ?? "—"}</td>
        <td class="num">${r.updated ?? "—"}</td>
        <td class="num">${r.total_after ?? "—"}</td>
        <td class="fn muted" title="${escapeAttr(r.archive_name || "")}">${escapeHtml(r.archive_name || "—")}</td>
      </tr>`).join("");
    host.innerHTML = `<table>${head}${body}</table>`;
  } catch (e) {
    host.innerHTML = `<div class="muted" style="padding:10px">載入失敗：${escapeHtml(String(e))}</div>`;
  }
}

function _renderPatientListCurrentUpload(rows) {
  const section = document.getElementById("patient-list-current-upload");
  const host = document.getElementById("patient-list-current-results");
  if (!section || !host) return;
  if (!rows.length) {
    section.hidden = true;
    host.innerHTML = "";
    return;
  }
  section.hidden = false;
  const head = `
    <tr>
      <th>檔名</th>
      <th>狀態</th>
      <th class="num">解析</th>
      <th class="num">新增</th>
      <th class="num">更新</th>
      <th class="num">roster</th>
    </tr>`;
  const body = rows.map(r => {
    const statusClass = r.ok ? "patient-list-upload-ok" : "patient-list-upload-error";
    const statusText = r.ok ? "✓ 完成" : `✕ ${r.error || "上傳失敗"}`;
    return `
      <tr>
        <td class="fn" title="${escapeAttr(r.filename || "")}">${escapeHtml(r.filename || "—")}</td>
        <td class="${statusClass}" title="${escapeAttr(statusText)}">${escapeHtml(statusText)}</td>
        <td class="num">${escapeHtml(String(r.parsed ?? "—"))}</td>
        <td class="num">${escapeHtml(String(r.added ?? "—"))}</td>
        <td class="num">${escapeHtml(String(r.updated ?? "—"))}</td>
        <td class="num">${escapeHtml(String(r.total ?? "—"))}</td>
      </tr>`;
  }).join("");
  host.innerHTML = `<table>${head}${body}</table>`;
}

function setupPatientListUpload() {
  const btn  = document.getElementById("btn-upload-list");
  const file = document.getElementById("upload-list-file");
  const pick = document.getElementById("patient-list-pick-btn");
  const status = document.getElementById("patient-list-status");
  const historyDetails = document.getElementById("patient-list-history-details");
  if (!btn || !file) return;
  btn.addEventListener("click", () => {
    showModal("patient-list-modal");
    if (status) status.textContent = "";
    _renderPatientListCurrentUpload([]);
    if (historyDetails) historyDetails.open = false;
  });
  historyDetails?.addEventListener("toggle", () => {
    if (historyDetails.open) _renderPatientListHistory();
  });
  pick?.addEventListener("click", () => { file.value = ""; file.click(); });
  file.addEventListener("change", async () => {
    const files = Array.from(file.files || []);
    if (!files.length) return;
    if (historyDetails) historyDetails.open = false;
    const results = [];
    let successCount = 0;
    let stoppedForAuth = false;
    _renderPatientListCurrentUpload([]);
    if (pick) { pick.disabled = true; pick.textContent = `上傳中 0/${files.length}…`; }
    if (status) status.textContent = `上傳中 0/${files.length}…`;

    for (let index = 0; index < files.length; index += 1) {
      const current = files[index];
      if (pick) pick.textContent = `上傳中 ${index + 1}/${files.length}…`;
      if (status) status.textContent = `上傳中 ${index + 1}/${files.length}：${current.name}`;
      try {
        const fd = new FormData();
        fd.append("file", current, current.name);
        const resp = await fetch(`${API_BASE}/patient_list`, {
          method: "POST",
          credentials: "same-origin",
          body: fd,
        });
        const body = await resp.json().catch(() => ({}));
        if (resp.status === 401) {
          showLoginModal();
          stoppedForAuth = true;
          throw new Error("尚未登入");
        }
        if (!resp.ok) throw new Error(body.detail || `${resp.status} ${resp.statusText}`);
        results.push({
          filename: current.name,
          ok: true,
          parsed: body.parsed,
          added: body.added,
          updated: body.updated,
          total: body.total,
        });
        successCount += 1;
      } catch (e) {
        results.push({
          filename: current.name,
          ok: false,
          error: e?.message || String(e),
        });
      }
      _renderPatientListCurrentUpload(results);
      if (stoppedForAuth) {
        for (const skipped of files.slice(index + 1)) {
          results.push({ filename: skipped.name, ok: false, error: "未上傳（尚未登入）" });
        }
        _renderPatientListCurrentUpload(results);
        break;
      }
    }

    const failureCount = results.length - successCount;
    if (status) {
      status.textContent = `本次完成：成功 ${successCount}、失敗 ${failureCount}，共 ${results.length} 個檔案`;
    }
    if (successCount) {
      _unregisteredById = {};
      _rosterOptions = null;          // refresh 科別/開單醫師 datalists
    }
    if (pick) { pick.disabled = false; pick.textContent = "選擇多個 xlsx 上傳"; }
  });
}

// 個案清單: lists registered NGS-UI samples and lets reviewers remove
// registration/report state while keeping local tertiary outputs available.
let _caseListRows = [];
const _caseListTestFilters = new Set(SAMPLE_TEST_TYPES);

async function loadCaseListRows() {
  const rows = await apiFetch("/samples/case-summary") || [];
  return rows.map(row => ({
    ...row,
    test_type: normalizeSampleTestType(
      row.test_type || "",
      row.lis_id || row.sample_id || "",
    ),
  }));
}

function _caseListVisibleRows() {
  const query = (document.getElementById("case-list-search")?.value || "").trim().toLowerCase();
  return _caseListRows.filter(row => {
    const testType = (row.test_type || "").toUpperCase();
    if (!_caseListTestFilters.has(testType)) return false;
    if (!query) return true;
    return Object.values(row).some(value => String(value ?? "").toLowerCase().includes(query));
  });
}

async function _renderCaseList({ refresh = true } = {}) {
  const host = document.getElementById("case-list-table");
  const status = document.getElementById("case-list-status");
  if (!host) return;
  if (refresh) host.innerHTML = `<div class="muted" style="padding:10px">載入中…</div>`;
  try {
    if (refresh) _caseListRows = await loadCaseListRows();
    const rows = _caseListVisibleRows();
    if (!_caseListRows.length) {
      host.innerHTML = `<div class="muted" style="padding:10px">（尚無已載入個案）</div>`;
      return;
    }
    if (!rows.length) {
      host.innerHTML = `<div class="muted" style="padding:10px">（沒有符合篩選條件的個案）</div>`;
      return;
    }
    const head = `
      <tr>
        <th>LIS_ID</th>
        <th>姓名</th>
        <th>病歷號</th>
        <th>Test type</th>
        <th>Phenotype</th>
        <th>Causative variant</th>
        <th>Disease</th>
        <th>Other variant</th>
        <th>Comment</th>
        <th>簽收時間</th>
        <th>載入時間</th>
        <th class="admin-only"></th>
      </tr>`;
    const body = rows.map(r => `
      <tr>
        <td class="case-list-id">${escapeHtml(r.lis_id || r.sample_id || "")}</td>
        <td class="case-list-id">${escapeHtml(r.name || "—")}</td>
        <td class="case-list-id">${escapeHtml(r.mrn || "—")}</td>
        <td class="case-list-test">${escapeHtml(r.test_type || "—")}</td>
        <td class="case-list-long case-list-phenotype">${escapeHtml(r.phenotype_summary || "—")}</td>
        <td class="case-list-long case-list-variant">${escapeHtml(r.causative_variants || "—")}</td>
        <td class="case-list-long case-list-disease">${escapeHtml(r.diseases || "—")}</td>
        <td class="case-list-long case-list-variant">${escapeHtml(r.other_variants || "—")}</td>
        <td class="case-list-long">${escapeHtml(r.comment || "—")}</td>
        <td class="case-list-date">${escapeHtml(_fmtUploadTime(r.sign_received_at))}</td>
        <td class="case-list-date">${escapeHtml(_fmtUploadTime(r.created_at))}</td>
        <td class="admin-only"><button type="button" class="btn btn-danger case-list-delete"
          data-sample-id="${escapeAttr(r.lis_id || r.sample_id || "")}">刪除</button></td>
      </tr>`).join("");
    host.innerHTML = `<table>${head}${body}</table>`;
    if (status) status.textContent = "";
  } catch (e) {
    host.innerHTML = `<div class="muted" style="padding:10px">載入失敗：${escapeHtml(String(e))}</div>`;
  }
}

function setupCaseList() {
  const btn = document.getElementById("btn-case-list");
  const host = document.getElementById("case-list-table");
  const status = document.getElementById("case-list-status");
  const search = document.getElementById("case-list-search");
  let pendingSid = "";
  let pendingDeleteButton = null;
  if (!btn || !host) return;
  btn.addEventListener("click", async () => {
    showModal("case-list-modal");
    if (status) status.textContent = "";
    if (!await flushPendingSave()) {
      if (status) status.textContent = `儲存失敗：${_saveError || "尚未完成儲存"}`;
      return;
    }
    await _renderCaseList();
  });
  search?.addEventListener("input", () => _renderCaseList({ refresh: false }));
  document.querySelectorAll(".case-list-test-filters input").forEach(filter => {
    filter.addEventListener("change", () => {
      if (filter.checked) _caseListTestFilters.add(filter.value);
      else _caseListTestFilters.delete(filter.value);
      _renderCaseList({ refresh: false });
    });
  });
  document.querySelectorAll(".case-list-test-filters .sample-test-only").forEach(button => {
    button.addEventListener("click", () => {
      const selected = button.dataset.testType || "";
      _caseListTestFilters.clear();
      if (selected) _caseListTestFilters.add(selected);
      document.querySelectorAll(".case-list-test-filters input").forEach(filter => {
        filter.checked = filter.value === selected;
      });
      _renderCaseList({ refresh: false });
    });
  });
  host.addEventListener("click", async ev => {
    const del = ev.target.closest?.(".case-list-delete");
    if (!del) return;
    const sid = del.dataset.sampleId || "";
    if (!sid) return;
    pendingSid = sid;
    pendingDeleteButton = del;
    document.getElementById("case-delete-sid").textContent = sid;
    document.getElementById("case-delete-ui-path").textContent = `NGS_UI/tertiary_output/${sid}/sample_metadata.json`;
    showModal("case-delete-modal");
  });

  const cancelDelete = () => {
    pendingSid = "";
    pendingDeleteButton = null;
    hideModal("case-delete-modal");
  };

  async function deletePendingCase() {
    const sid = pendingSid;
    const del = pendingDeleteButton;
    if (!sid) return;
    hideModal("case-delete-modal");
    pendingSid = "";
    pendingDeleteButton = null;
    if (del) del.disabled = true;
    if (status) status.textContent = `刪除 ${sid} 中…`;
    try {
      const resp = await fetch(
        `${API_BASE}/samples/${encodeURIComponent(sid)}?delete_pipeline_output=false`,
        { method: "DELETE", credentials: "same-origin" },
      );
      if (resp.status === 401) { showLoginModal(); throw new Error("尚未登入"); }
      const body = await resp.json().catch(() => ({}));
      if (!resp.ok) throw new Error(body.detail || `${resp.status} ${resp.statusText}`);
      if (state.currentLIS === sid) {
        window.location.reload();
        return;
      }
      await loadIndex();
      _unregisteredCache.loadedAt = 0;
      _unregisteredCache.list = null;
      _caseListRows = await loadCaseListRows();
      await _renderCaseList({ refresh: false });
      if (status) {
        status.textContent = `已刪除 ${sid} 的載入狀態，三級分析輸出檔案已保留，可重新載入。`;
      }
    } catch (e) {
      if (status) status.textContent = `刪除失敗：${e.message || e}`;
      if (del) del.disabled = false;
    }
  }

  document.getElementById("case-delete-cancel")?.addEventListener("click", cancelDelete);
  document.getElementById("case-delete-confirm")?.addEventListener("click", () => {
    deletePendingCase();
  });
}

// Signed-in account and role. Admin-only buttons carry class
// "admin-only" and are hidden (CSS) unless <body> has "is-admin"; the
// backend checks the role again on every request.
const CURRENT_USER = { username: "", role: "" };
function isAdminUser() { return CURRENT_USER.role === "admin"; }
// Job cancel: the account that started the job, or an admin. Jobs from
// before roles existed have no owner and anyone signed in may cancel.
function canManageJob(owner) {
  return isAdminUser() || !owner || owner === CURRENT_USER.username;
}
window.NgsUser = { current: CURRENT_USER, isAdmin: isAdminUser, canManageJob };

function setLoggedInUser(username, role = "") {
  CURRENT_USER.username = username || "";
  CURRENT_USER.role = username ? (role || "user") : "";
  document.body.classList.toggle("is-admin", isAdminUser());
  document.dispatchEvent(new CustomEvent("ngs-user-changed", { detail: { ...CURRENT_USER } }));
  const span = document.getElementById("topbar-user");
  const btn  = document.getElementById("btn-logout");   // doubles as the 登入 button when signed out
  if (span) { span.textContent = username; span.hidden = !username; }
  if (btn) {
    btn.hidden = false;                                  // always visible — toggles label/action
    btn.textContent = username ? "登出" : "登入";
    btn.dataset.loggedIn = username ? "1" : "0";
  }
  const up = document.getElementById("btn-upload-list");
  if (up) up.hidden = !username;
  const cases = document.getElementById("btn-case-list");
  if (cases) cases.hidden = !username;
  const secondary = document.getElementById("btn-secondary-launch");
  if (secondary) secondary.hidden = !username;
  const dr = document.getElementById("btn-dragen-launch");
  if (dr) dr.hidden = !username;
  const files = document.getElementById("btn-file-inventory");
  if (files) files.hidden = !username;
  const omimCapture = document.getElementById("btn-omim-capture");
  if (omimCapture) omimCapture.hidden = !username;
  const hostSettings = document.getElementById("btn-host-settings");
  if (hostSettings) hostSettings.hidden = !isAdminUser();
  if (username) checkOmimUpdateReminder();
  if (!username) resetFileInventory();
  const pipelineList = document.getElementById("btn-pipeline-list");
  if (pipelineList) pipelineList.hidden = !username;
  // #btn-phenotype-tool is intentionally always visible — the HPO/panel
  // tool needs no login (it runs on the intranet), so the link stays
  // reachable even before sign-in.
}

// Dark-red OMIM button while last month's OMIM Update List has not been
// read into the platform yet (monthly reminder).
async function checkOmimUpdateReminder() {
  const btn = document.getElementById("btn-omim-capture");
  if (!btn) return;
  try {
    const res = await fetch(`${API_BASE}/omim/updates/reminder`, { credentials: "same-origin" });
    if (!res.ok) return;
    const data = await res.json();
    btn.classList.toggle("btn-omim-due", !!data.due);
    btn.title = data.due
      ? `${data.month} 的 OMIM Update List 還沒擷取：到 OMIM 頁按「開啟 OMIM Update List」，用擴充功能擷取缺少的月份`
      : "OMIM：查詢基因、待補清單、擷取與更新清單";
  } catch (_) { /* reminder only */ }
}

async function handleLogin(ev) {
  ev?.preventDefault();
  const u = document.getElementById("login-username").value.trim();
  const p = document.getElementById("login-password").value;
  try {
    const me = await fetch(`${API_BASE}/auth/login`, {
      method: "POST",
      credentials: "same-origin",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ username: u, password: p }),
    }).then(async r => {
      if (r.status === 401) throw new Error("帳號或密碼錯誤");
      if (r.status === 403) {
        let detail = "";
        try { detail = (await r.json())?.detail || ""; } catch (_) { /* ignore */ }
        throw new Error(typeof detail === "string" && detail ? detail : "此帳號已停用");
      }
      if (!r.ok) throw new Error(`登入失敗 (${r.status})`);
      return r.json();
    });
    document.getElementById("login-password").value = "";
    hideLoginModal();
    setLoggedInUser(me.username, me.role);
    await bootAfterAuth();
  } catch (e) {
    showLoginModal(e.message);
  }
}

async function handleRegister(ev) {
  ev?.preventDefault();
  const err = document.getElementById("register-error");
  const show = msg => { err.textContent = msg; err.classList.remove("hidden"); };
  const username = document.getElementById("register-username").value.trim();
  const name = document.getElementById("register-name").value.trim();
  const password = document.getElementById("register-password").value;
  const confirm = document.getElementById("register-confirm").value;
  if (!/^[A-Za-z0-9._-]{3,32}$/.test(username)) { show("帳號需為 3–32 個英文字母、數字或 . _ -"); return; }
  if (!name) { show("請輸入姓名"); return; }
  if (!password) { show("請輸入密碼"); return; }
  if (password !== confirm) { show("兩次輸入的密碼不一致"); return; }
  const btn = ev?.submitter || document.querySelector("#register-form button[type=submit]");
  if (btn) btn.disabled = true;
  try {
    const r = await fetch(`${API_BASE}/auth/register`, {
      method: "POST",
      credentials: "same-origin",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ username, name, password }),
    });
    if (!r.ok) {
      let detail = "";
      try { detail = (await r.json())?.detail || ""; } catch (_) { /* ignore */ }
      throw new Error(typeof detail === "string" && detail ? detail : `註冊失敗 (${r.status})`);
    }
    const me = await r.json();
    document.getElementById("register-form")?.reset();
    const lp = document.getElementById("login-password");
    if (lp) lp.value = "";
    hideLoginModal();
    setLoggedInUser(me.username, me.role);
    await bootAfterAuth();
  } catch (e) {
    show(e.message);
  } finally {
    if (btn) btn.disabled = false;
  }
}

// Download diagnostic DOCX. First asks the reviewer how 「本次檢測
// 基因包括」(§五.4) should be rendered — per-panel/HPO sections, or
// a single deduped flat list. The backend saves an archived copy under
// NGS_UI/report/ and also streams it back as a download.
async function exportDiagnosticDocx() {
  if (!state.currentLIS) return;
  if (_stalePloidyFindingIds().length) {
    alert("已標記的染色體劑量訊號與目前 ploidy VCF 不符，請在 CNV / SV 的 Ploidy VCF 分頁清除舊標記並重新核對。");
    return;
  }
  const row = (state.index || []).find(r => r.LIS_ID === state.currentLIS);
  const sid = row?.sample_id || state.currentLIS;

  const mode = await _pickGeneListMode();
  if (!mode) return;   // cancelled

  try {
    if (!await flushPendingSave()) throw new Error(_saveError || "尚未完成儲存");
    const url = `${API_BASE}/samples/${encodeURIComponent(sid)}/report.docx?gene_list_mode=${mode}`;
    const resp = await fetch(url, { credentials: "same-origin" });
    if (resp.status === 401) { showLoginModal(); return; }
    if (!resp.ok) throw new Error(`匯出失敗 (${resp.status})`);
    const blob = await resp.blob();
    downloadBlob(blob, `${sid}_diagnosis.docx`);
  } catch (e) {
    alert("匯出失敗：" + e.message);
  }
}

function _pickHealthReportSections(prsReadiness = {}) {
  const options = [
    { key: "acmg_sf", title: "ACMG 疾病風險基因（ACMG SF）", checked: true },
    { key: "hereditary_cancer", title: "遺傳癌症 v2.0", checked: false },
    { key: "stroke", title: "中風相關基因", checked: false },
    { key: "carrier", title: "帶因者篩查", checked: false },
    { key: "prs", title: "多基因風險評估（PRS）", checked: prsReadiness.available === true,
      disabled: prsReadiness.available !== true, reason: prsReadiness.reason || "需先完成 PRS 分析與風險計算" },
    { key: "pgx", title: "藥物基因體學（PGx）", checked: !state.data?.pgx?.review_blocked,
      disabled: !!state.data?.pgx?.review_blocked, reason: "需先完成 PGx 更新或恢復原結果" },
  ];
  return new Promise((resolve) => {
    const wrap = document.createElement("div");
    wrap.className = "modal";
    wrap.innerHTML = `
      <div class="modal-card health-report-card">
        <h2>匯出健檢報告</h2>
        <p class="health-report-hint">選擇這次要放入報告的項目；未勾選的項目不會輸出至主文或附錄。</p>
        <div class="health-report-options">
          ${options.map(opt => `
            <label class="health-report-option${opt.disabled ? " is-disabled" : ""}">
              <input type="checkbox" value="${escapeAttr(opt.key)}"${opt.checked ? " checked" : ""}${opt.disabled ? " disabled" : ""} />
              <span>${escapeHtml(opt.title)}${opt.disabled ? `<small>${escapeHtml(opt.reason)}</small>` : ""}</span>
            </label>
          `).join("")}
        </div>
        <div class="modal-actions">
          <button type="button" class="btn btn-ghost" data-act="cancel">取消</button>
          <button type="button" class="btn btn-primary" data-act="ok">匯出</button>
        </div>
      </div>`;
    document.body.appendChild(wrap);
    const finish = (val) => { document.body.removeChild(wrap); resolve(val); };
    wrap.addEventListener("click", (ev) => {
      if (window.NgsModalBackdrop?.isClick(ev, wrap)) { finish(null); return; }
      const act = ev.target?.dataset?.act;
      if (act === "cancel") finish(null);
      if (act === "ok") {
        const selected = Array.from(wrap.querySelectorAll('input[type="checkbox"]:checked:not(:disabled)'))
          .map(input => input.value);
        if (!selected.length) {
          alert("請至少選擇一個報告項目。");
          return;
        }
        finish(selected);
      }
    });
  });
}

async function exportHealthDocx() {
  if (!state.currentLIS) return;
  if (_pgxChoiceSaving) { alert("PGx 選擇正在儲存，請稍後再匯出。"); return; }
  const row = (state.index || []).find(r => r.LIS_ID === state.currentLIS);
  const sid = row?.sample_id || state.currentLIS;
  const originalLIS = state.currentLIS;
  let prsReadiness = { available: false, reason: "暫時無法確認 PRS 資料完整性" };
  try { prsReadiness = await apiFetch(`/samples/${encodeURIComponent(sid)}/prs/report-readiness`) || prsReadiness; }
  catch (_e) { /* Other report sections remain available. */ }
  if (state.currentLIS !== originalLIS) return;
  if (prsClinicalInformationPending(sid)) prsReadiness = { available: false, reason: "PRS 臨床資訊已變更，請先重新計算風險" };
  const sections = await _pickHealthReportSections(prsReadiness);
  if (!sections) return;
  if (state.currentLIS !== originalLIS) return;
  if (sections.includes("prs") && prsClinicalInformationPending(sid)) {
    alert("PRS 臨床資訊已變更，請先重新計算風險。"); return;
  }

  const btns = document.querySelectorAll(".btn-export-health");
  const setBusy = b => btns.forEach(x => { x.disabled = b; });
  const hint = msg => {
    document.querySelectorAll(".js-save-hint").forEach(el => { el.textContent = msg; });
  };
  setBusy(true);
  hint("產生健檢報告…");
  try {
    if (!await flushPendingSave()) throw new Error(_saveError || "尚未完成儲存");
    if (sections.includes("pgx")) await _refreshPgxForExport();
    if (state.currentLIS !== originalLIS) throw new Error("個案已變更，請重新匯出。");
    const pgxFingerprint = state.data?.pgx?.review_fingerprint;
    const qs = encodeURIComponent(sections.join(","));
    const url = `${API_BASE}/samples/${encodeURIComponent(sid)}/health-report.docx?sections=${qs}`;
    const resp = await fetch(url, { credentials: "same-origin" });
    if (resp.status === 401) { showLoginModal(); return; }
    if (!resp.ok) {
      const error = await resp.json().catch(() => ({}));
      throw new Error(typeof error.detail === "string" ? error.detail : `匯出失敗 (${resp.status})`);
    }
    const blob = await resp.blob();
    if (sections.includes("pgx") && (_pgxChoiceSaving || pgxFingerprint !== state.data?.pgx?.review_fingerprint)) {
      throw new Error("PGx 選擇已變更，請重新匯出。");
    }
    downloadBlob(blob, `${sid}_health.docx`);
    hint("健檢報告已下載");
  } catch (e) {
    hint("");
    alert("匯出健檢報告失敗：" + e.message);
  } finally {
    setBusy(false);
  }
}

function _reportPrintBlock(sectionId, { omitWhenEmpty = false } = {}) {
  const source = document.getElementById(sectionId);
  if (!source) return "";
  const clone = source.cloneNode(true);
  const cards = clone.querySelectorAll(".variant-card");
  if (omitWhenEmpty && !cards.length) return "";

  // The PDF is a reviewer-facing card summary, not an editable copy of
  // the UI. Drop controls, comments, external links, and collapsed
  // drill-down content before serialising the print window.
  clone.querySelectorAll([
    ".status-radio", ".ihc-plus", ".ext-links", ".btn-copy", ".btn-more",
    ".more-extras", ".comment-row", ".cnv-sv-comment", ".transcript-picker",
    ".btn-add-manual", ".btn-remove-manual", ".same-gene-btn",
    ".disease-detail", ".disease-collapse",
    ".disease-needs-description-star", ".disease-source-badges",
    ".cnv-sv-reasoning", ".cnv-sv-gene-overflow",
    ".block-header .count",
  ].join(",")).forEach(el => el.remove());
  clone.querySelectorAll(".cnv-sv-gene-table > tbody").forEach(body => {
    Array.from(body.rows).slice(5).forEach(row => row.remove());
  });
  clone.querySelectorAll(".cnv-sv-gene-table a").forEach(link => {
    const label = document.createElement("span");
    label.textContent = link.textContent || "";
    link.replaceWith(label);
  });
  clone.querySelectorAll(".disease-summary-text").forEach(summary => {
    const text = summary.textContent || "";
    const inheritance = text.match(
      /\((?:AD|AR|XLD|XLR|XL|YL|MT|MI|DR|DD|SMU|MU|ISOL)(?:\s*[/,;]\s*(?:AD|AR|XLD|XLR|XL|YL|MT|MI|DR|DD|SMU|MU|ISOL))*\)/i,
    );
    if (inheritance) {
      summary.textContent = text.slice(0, inheritance.index + inheritance[0].length);
    }
  });
  clone.querySelectorAll(".manual-row").forEach(row => {
    if (row.querySelector(".manual-comment")) row.remove();
  });
  // PMID entries are links on screen, but the print copy intentionally
  // removes links. Freeze LitVar2 references as plain text first so the
  // generic link cleanup does not leave only the separating commas.
  clone.querySelectorAll(".litvar2-pmid-link, .litvar2-others-link").forEach(link => {
    const text = document.createElement("span");
    text.className = "litvar2-print-reference";
    text.textContent = link.textContent || "";
    link.replaceWith(text);
  });
  // ACMG and ERepo results are button labels on screen. Keep their values
  // in the print copy before removing the interactive controls.
  clone.querySelectorAll("button.acmg-summary-btn").forEach(button => {
    const value = document.createElement("span");
    value.className = "v acmg-summary-btn";
    while (button.firstChild) value.appendChild(button.firstChild);
    button.replaceWith(value);
  });
  clone.querySelectorAll("button, a").forEach(el => el.remove());
  clone.querySelectorAll("input, select, textarea").forEach(control => {
    if (control.matches('[type="checkbox"], [type="radio"]')) {
      control.remove();
      return;
    }
    const text = control.tagName === "SELECT"
      ? control.options[control.selectedIndex]?.textContent || ""
      : control.value || "";
    const span = document.createElement("span");
    span.className = "print-field";
    span.textContent = text;
    control.replaceWith(span);
  });
  clone.querySelectorAll("details").forEach(details => {
    details.removeAttribute("open");
    details.querySelectorAll(":scope > :not(summary)").forEach(el => el.remove());
  });
  return clone.outerHTML;
}

function _printReportTimestamp(now = new Date()) {
  const pad = n => String(n).padStart(2, "0");
  return `${now.getFullYear()}/${now.getMonth() + 1}/${now.getDate()} ${pad(now.getHours())}:${pad(now.getMinutes())}`;
}

function _reportGeneListPrintBlock(mode, data = {}) {
  const sections = Array.isArray(data.grouped) ? data.grouped : [];
  const merged = Array.isArray(data.merged) ? data.merged : [];
  if (!sections.length && !merged.length) {
    return `<section class="print-gene-list"><h2>本次檢測基因包括</h2><p>（未設定 HPO / panel — 無檢測基因清單）</p></section>`;
  }
  if (mode === "merged") {
    return `<section class="print-gene-list"><h2>本次檢測基因包括</h2><p>${escapeHtml(merged.join(", "))}</p></section>`;
  }
  const html = sections.map(section => `
    <div class="print-gene-section">
      <h3>${escapeHtml(section.name || "")}</h3>
      <p>${escapeHtml((section.genes || []).length ? section.genes.join(", ") : "（無對應基因）")}</p>
    </div>`).join("");
  return `<section class="print-gene-list"><h2>本次檢測基因包括</h2>${html}</section>`;
}

async function printReportCards() {
  if (!state.currentLIS || !state.data) return;
  const pgxExportLIS = state.currentLIS;
  try { await _refreshPgxForExport(); }
  catch (error) { alert(error.message); return; }
  const mode = await _pickGeneListMode({ title: "輸出 PDF", okLabel: "輸出 PDF" });
  if (!mode) return;
  if (state.currentLIS !== pgxExportLIS) return;
  const sampleRow = (state.index || []).find(r => r.LIS_ID === state.currentLIS);
  const sampleId = sampleRow?.sample_id || state.currentLIS;
  let reportGeneList = {};
  if (_stalePloidyFindingIds().length) {
    alert("已標記的染色體劑量訊號與目前 ploidy VCF 不符，請在 CNV / SV 的 Ploidy VCF 分頁清除舊標記並重新核對。");
    return;
  }
  try {
    reportGeneList = await apiFetch(`/samples/${encodeURIComponent(sampleId)}/report-gene-list`) || {};
    if (state.currentLIS !== pgxExportLIS) return;
    await _refreshPgxForExport();
  } catch (e) {
    alert("讀取基因清單失敗：" + e.message);
    return;
  }
  const popup = window.open("", "_blank");
  if (!popup) {
    alert("無法開啟列印視窗，請允許本站開啟彈出式視窗後再試一次。");
    return;
  }

  // Refresh the report sections so the print copy includes the newest
  // status choices even when auto-save has not fired yet.
  renderReportSections();
  const meta = state.data.meta || {};
  const sid = meta.LIS_ID || state.currentLIS;
  const printHeader = `${sid}_report_${_printReportTimestamp()}`;
  const printHeaderCss = JSON.stringify(printHeader);
  const stylesheet = document.querySelector('link[rel="stylesheet"]')?.href || "";
  const sections = [
    _reportPrintBlock("sec-causative"),
    _reportPrintBlock("sec-other"),
    _reportPrintBlock("sec-candidate", { omitWhenEmpty: true }),
  ].join("");
  const geneList = _reportGeneListPrintBlock(mode, reportGeneList);

  popup.document.open();
  popup.document.write(`<!doctype html>
<html lang="zh-Hant">
<head>
  <meta charset="utf-8" />
  <title>${escapeHtml(sid)}_report_${todayYmd()}</title>
  ${stylesheet ? `<link rel="stylesheet" href="${escapeAttr(stylesheet)}" />` : ""}
  <style>
    body { margin: 0; background: #fff; color: #24292f; font-family: Arial, "Noto Sans TC", sans-serif; }
    .print-page { max-width: 1180px; margin: 0 auto; padding: 16px 14px; }
    .print-toolbar { display: flex; justify-content: flex-end; margin-bottom: 12px; }
    .print-title { margin: 0 0 14px; font-size: 24px; }
    .report-block { margin-bottom: 12px; }
    .print-report-content .info-grid {
      grid-template-columns: 0.9fr 1fr 1.2fr 1.5fr 0.8fr;
      gap: 6px;
    }
    .print-report-content .info-grid > .in-silico-column {
      grid-template-columns: minmax(0, 1.15fr) minmax(0, 0.85fr);
      min-width: 0;
    }
    .print-report-content .in-silico-column .k,
    .print-report-content .in-silico-column .v {
      min-width: 0;
      white-space: normal;
      overflow-wrap: anywhere;
    }
    .block-header, .block-body { display: block !important; }
    .block-header { pointer-events: none; }
    .block-header .arrow { display: none; }
    .variant-card { break-inside: avoid; page-break-inside: avoid; }
    .print-gene-list { break-inside: avoid; page-break-inside: avoid; margin-top: 18px; }
    .print-gene-list h2 { font-size: 16px; margin: 0 0 8px; }
    .print-gene-section { margin: 0 0 10px; }
    .print-gene-section h3 { font-size: 13px; margin: 0 0 3px; }
    .print-gene-list p { margin: 0; font-size: 11px; line-height: 1.45; overflow-wrap: anywhere; }
    .print-field { display: inline-block; white-space: pre-wrap; overflow-wrap: anywhere; }
    .litvar2-references { white-space: normal; overflow-wrap: anywhere; }
    .litvar2-print-reference { color: inherit; text-decoration: none; }
    .print-report-content .cnv-sv-overlap-content {
      display: block; -webkit-line-clamp: unset; line-clamp: unset; overflow: visible;
    }
    .print-report-content .cnv-sv-overlap-row .cnv-disease-extra { display: flex; }
    .disease-row summary { line-height: 1.15; padding-top: 1px; padding-bottom: 1px; }
    details > summary { list-style: none; }
    details > summary::before { display: none !important; }
    @media print {
      @page {
        size: A4;
        margin: 12mm 5mm 10mm;
        @top-right { content: ${printHeaderCss}; color: #57606a; font-size: 9px; }
        @bottom-right { content: counter(page); color: #57606a; font-size: 9px; }
      }
      .print-page { max-width: none; padding: 3mm 0 0; }
      .print-report-content {
        zoom: 80%;
        -webkit-print-color-adjust: exact;
        print-color-adjust: exact;
      }
      .print-toolbar { display: none; }
      .variant-card { box-shadow: none; }
    }
  </style>
</head>
<body>
  <main class="print-page">
    <div class="print-toolbar"><button type="button" onclick="window.print()">列印 / 儲存 PDF</button></div>
    <h1 class="print-title">${escapeHtml(sid)} Report</h1>
    <div class="print-report-content">${sections}</div>
    ${geneList}
  </main>
  <script>window.addEventListener("load", () => setTimeout(() => window.print(), 250));<\/script>
</body>
</html>`);
  popup.document.close();
}

// Small inline modal asking how the 檢測基因清單 should appear in §五.4.
// Returns "grouped" | "merged" | null (cancelled).
function _pickGeneListMode(opts = {}) {
  const isWes = currentSampleTestType() === "WES";
  return new Promise((resolve) => {
    // One-shot modal — built on the fly, removed after pick.
    const wrap = document.createElement("div");
    wrap.className = "modal";
    wrap.innerHTML = `
      <div class="modal-card" style="max-width:520px">
        <h2>${escapeHtml(opts.title || "匯出診斷報告")}</h2>
        <p style="margin:8px 0 12px;font-size:13px;color:#555">
          「本次檢測基因包括」要怎麼呈現？
        </p>
        <label class="gene-list-mode-opt" style="display:block;margin:8px 0;padding:8px;border:1px solid var(--border);border-radius:6px;cursor:pointer">
          <input type="radio" name="gene-list-mode" value="grouped" checked />
          <strong>按 panel / HPO 分組</strong>
          <div style="font-size:12px;color:#777;margin-left:22px">每一個 HPO term 或 panel 各自一段，標題後接該組基因清單</div>
        </label>
        <label class="gene-list-mode-opt" style="display:block;margin:8px 0;padding:8px;border:1px solid var(--border);border-radius:6px;cursor:pointer">
          <input type="radio" name="gene-list-mode" value="merged" />
          <strong>全部合併（去重）</strong>
          <div style="font-size:12px;color:#777;margin-left:22px">所有 HPO + panel 的基因取聯集，去重後列成一行</div>
        </label>
        ${isWes ? `<p class="wes-gene-list-exclusions" style="margin:12px 0 0;font-size:13px;color:#555;text-align:left">WES 基因清單排除：mtDNA、SMN1/SMN2、STRC、CYP21A2、NCF1、IKBKG、OPN1LW/OPN1MW、MUC1</p>` : ""}
        <div class="dragen-actions" style="margin-top:14px;display:flex;gap:8px;justify-content:flex-end">
          <button type="button" class="btn btn-ghost" data-act="cancel">取消</button>
          <button type="button" class="btn btn-primary" data-act="ok">${escapeHtml(opts.okLabel || "匯出")}</button>
        </div>
      </div>`;
    document.body.appendChild(wrap);
    const finish = (val) => { document.body.removeChild(wrap); resolve(val); };
    wrap.addEventListener("click", (ev) => {
      if (window.NgsModalBackdrop?.isClick(ev, wrap)) { finish(null); return; }
      const act = ev.target?.dataset?.act;
      if (act === "cancel") finish(null);
      if (act === "ok") {
        const sel = wrap.querySelector('input[name="gene-list-mode"]:checked');
        finish(sel?.value || "grouped");
      }
    });
  });
}

async function handleLogout() {
  await apiPost("/auth/logout", {}).catch(() => {});
  setLoggedInUser("");
  // Easiest reset: full reload returns to a clean state with the modal up.
  location.reload();
}

// ---- Phase C: Exomiser/LIRICAL rerun --------------------------------

let _jobPollTimer = null;
let _jobPollGeneration = 0;

const TOOL_SCORE_FIELDS = [
  "total_score_exomiser_variant", "pheno_score_exomiser", "exomiser_variant_score", "rank_exomiser_variant",
  "lirical_variant_score", "rank_lirical_variant", "lirical_disease_name", "lirical_disease_curie",
];

function _fmtToolScoreRank(score, rank) {
  if (!_hasNum(score) && !_hasNum(rank)) return "—";
  const s = _hasNum(score) ? fmtInt(score) : "—";
  return _hasNum(rank) ? `${s} (rank ${Number(rank)})` : s;
}

function _withToolScores(v, id) {
  if (!state.toolScores) return v;
  const fresh = state.toolScores[id] || {};
  const updated = { ...v };
  // The snapshot is complete, not a delta: clear old scores missing on rerun.
  for (const field of TOOL_SCORE_FIELDS) {
    if (Object.hasOwn(fresh, field)) updated[field] = fresh[field];
    else delete updated[field];
  }
  return updated;
}

function _applyToolScoresToVariants(variants) {
  if (!state.toolScores || !variants) return;
  for (const [id, v] of Object.entries(variants)) {
    const fresh = state.toolScores[id] || {};
    // Keep existing variant objects (the review UI may hold references).
    for (const field of TOOL_SCORE_FIELDS) {
      if (Object.hasOwn(fresh, field)) v[field] = fresh[field];
      else delete v[field];
    }
  }
}

function _applyToolScoreSnapshot(scores) {
  state.toolScores = scores;
  _applyToolScoresToVariants(state.data?.variants);
  _applyToolScoresToVariants(state.snvSearchVariants);
  for (const card of document.querySelectorAll(".variant-card[data-variant-id]")) {
    const v = scores[card.dataset.variantId] || {};
    const exo = card.querySelector('[data-tool-score="exomiser"]');
    const lir = card.querySelector('[data-tool-score="lirical"]');
    if (exo) exo.textContent = _fmtToolScoreRank(v.total_score_exomiser_variant, v.rank_exomiser_variant);
    if (lir) lir.textContent = _fmtToolScoreRank(v.lirical_variant_score, v.rank_lirical_variant);
  }
  const modal = document.getElementById("gene-search-modal");
  if (modal && !modal.classList.contains("hidden") && modal.dataset.rankTool) {
    _renderToolRankList(modal.dataset.rankTool, { preserve: true });
  }
}

function _toolJobContext() {
  const data = state.data;
  if (!data || !state.currentLIS) return null;
  const row = (state.index || []).find(r => r.LIS_ID === state.currentLIS);
  return { data, sid: data.sample_id || row?.sample_id || state.currentLIS, version: data.active_analysis ?? null };
}

function _stopJobPolling() {
  clearTimeout(_jobPollTimer);
  _jobPollTimer = null;
  return ++_jobPollGeneration;
}

function _toolJobCurrent(context, generation) {
  const current = _toolJobContext();
  return generation === _jobPollGeneration && current?.data === context.data
    && current.sid === context.sid && current.version === context.version;
}

function _toolJobMatches(job, context) {
  return job.sample_id === context.sid && (job.version ?? null) === context.version
    && (!job.kind || job.kind === "exomiser_lirical");
}

async function _refreshToolScores(context, generation) {
  const params = context.version === null ? "" : `?version=${encodeURIComponent(context.version)}`;
  const fresh = await apiFetch(`/samples/${encodeURIComponent(context.sid)}/tool-scores${params}`);
  if (!_toolJobCurrent(context, generation)) return false;
  if (!fresh || fresh.sample_id !== context.sid || (fresh.version ?? null) !== context.version
      || !fresh.variants || typeof fresh.variants !== "object" || Array.isArray(fresh.variants)) {
    throw new Error("分析結果的個案或版本不符");
  }
  _applyToolScoreSnapshot(fresh.variants);
  return true;
}

// Map a worker step like "exomiser:run" / "lirical:render" to the
// short tool name shown in the status pill. Anything else (parse,
// queued, done, …) becomes empty so the pill just shows the status.
function _stepTool(step) {
  const s = String(step || "");
  if (s.startsWith("exomiser")) return "exomiser";
  if (s.startsWith("lirical"))  return "lirical";
  return "";
}

function _setJobStatus(text, busy = false) {
  const el = document.getElementById("job-status");
  if (el) el.textContent = text || "";
  const btn = document.getElementById("btn-rerun-tools");
  if (btn) btn.disabled = !!busy;
}

// 「開始分析」: instant in-house pheno_score; Exomiser/LIRICAL is queued
// only when the analysis contains at least one HPO term.
// The phenotype POST returns immediately so cards can apply the fresh
// pheno_score.tsv-derived in-panel state; Exomiser/LIRICAL runs in the
// background and the polling loop refreshes the sample once it lands.
//
// `opts.version` selects which analysis version to write into; `opts.mode`
// is "overwrite" (clear sidecars first) or "new" (create fresh version).
// Defaults: overwrite the currently-active version and clear its old outputs.
async function startAnalysis(opts = {}) {
  if (!state.currentLIS) return;
  const row = (state.index || []).find(r => r.LIS_ID === state.currentLIS);
  const sid = row?.sample_id || state.currentLIS;
  const hint = document.getElementById("phenotype-hint");
  const version = opts.version || state.data?.active_analysis || "default";
  const mode    = opts.mode    || "overwrite";
  const hasHpo  = Array.isArray(phenoEdit.hpo) && phenoEdit.hpo.length > 0;

  _setJobStatus("送出工作中…", true);
  hint.textContent = "計算中…";

  // One request writes the chosen version, clears stale outputs if needed,
  // and (only for default) synchronizes both phenotype TXT files.
  const lis = state.currentLIS;
  try {
    const result = await apiPost(`/samples/${encodeURIComponent(sid)}/phenotype`, {
      hpo:    phenoEdit.hpo,
      panels: phenoEdit.panels,
      version,
      clear_sidecars: mode === "overwrite",
    });
    if (result.patient_phenotype_synced && typeof BroadcastChannel === "function") {
      try {
        const channel = new BroadcastChannel("ngs-ui-phenotype-updated");
        channel.postMessage("updated");
        channel.close();
      } catch { /* An open tool also refreshes when it receives focus. */ }
    }
    if (state.currentLIS !== lis) return;
    // Refresh first: renderPhenotype clears the old stats/status text.
    await loadSample(lis);
    if (state.currentLIS !== lis) return;
    renderAll();
    document.getElementById("phenotype-stats").textContent =
      `${result.n_hpo} HPO + ${result.n_panels} panels → ${result.n_in_panel_genes} genes in panel · top ${(result.top_score ?? 0).toFixed(0)}`;
    const top10El = document.getElementById("phenotype-top10");
    const top10Ul = document.getElementById("phenotype-top10-list");
    top10Ul.innerHTML = (result.top10 || []).map(x =>
      `<li><span class="mane-tx">${escapeHtml(x.gene)}</span> &nbsp; ${x.score.toFixed(2)}</li>`
    ).join("");
    top10El.classList.toggle("hidden", !(result.top10 && result.top10.length));
    hint.textContent = result.patient_phenotype_synced
      ? `已重算並同步病人 phenotype (${new Date().toLocaleTimeString()})`
      : `已重算；此組合不影響病人 default phenotype (${new Date().toLocaleTimeString()})`;
  } catch (e) {
    hint.textContent = "失敗：" + e.message;
    _setJobStatus("失敗", false);
    return;
  }
  if (!hasHpo) {
    _setJobStatus("", false);
    return;
  }
  try {
    const job = await apiPost(`/samples/${encodeURIComponent(sid)}/jobs/exomiser_lirical`, {
      version,
    });
    _startJobPolling(sid, job.job_id, version);
  } catch (e) {
    _setJobStatus("Exomiser 排入失敗：" + e.message, false);
  }
}

function _startJobPolling(sid, jobId, version, initialJob = null) {
  const context = _toolJobContext();
  if (!context || context.sid !== sid || context.version !== version) return false;
  const generation = _stopJobPolling();
  // Sequential polling avoids overlapping requests and prevents an old tick
  // from clearing a newer job's timer after case/version changes.
  const tick = async (knownJob = null) => {
    if (!_toolJobCurrent(context, generation)) return;
    let retry = true;
    try {
      const j = knownJob || await apiFetch(`/jobs/${encodeURIComponent(jobId)}`);
      if (!_toolJobCurrent(context, generation)) return;
      if (!j) return;
      if (!_toolJobMatches(j, context) || j.job_id !== jobId) {
        retry = false;
        _setJobStatus("分析工作與目前版本不符", false);
        return;
      }
      const status = j.status || j.rq_status || "?";
      const tool = _stepTool(j.step);
      _setJobStatus(tool ? `${status} ${tool}` : status,
                    status === "queued" || status === "running");
      if (status === "succeeded") {
        try {
          if (!await _refreshToolScores(context, generation)) return;
          if (!_toolJobCurrent(context, generation)) return;
          _setJobStatus(`完成 · Exomiser ${j.n_exomiser_variants ?? 0} / LIRICAL ${j.n_lirical_variants ?? 0} variants`, false);
          retry = false;
        } catch (e) {
          if (_toolJobCurrent(context, generation)) _setJobStatus("完成 · 結果更新失敗，稍後重試", false);
        }
      } else if (status === "failed") {
        _setJobStatus(`失敗 (${j.step || ""}) — 看 analysis_files/rerun.log`, false);
        retry = false;
      }
    } catch (e) {
      // Network blip — keep polling.
    } finally {
      if (retry && _toolJobCurrent(context, generation)) {
        _jobPollTimer = setTimeout(tick, 5000);
      }
    }
  };
  if (initialJob) void tick(initialJob);
  else {
    _setJobStatus(`已排入：${jobId}`, true);
    _jobPollTimer = setTimeout(tick, 5000);
  }
  return true;
}

// ---------- Render: variant card -----------------------------------

function statusOptions(kind) {
  // kind: "candidate" → 1 / 2 / C / 0
  //                     1 = Causative · 2 = Other · C = Candidate · 0 = reviewed
  //       "panel"     → secondary finding panels → selected ✓ only
  // X was dropped — reviewers asked to mark-only, not hide.
  if (kind === "panel") return ["✓"];
  return ["1", "2", "C", "0"];
}

// Render the four status options as radio chips (clickable circles)
// instead of a dropdown — saves a click per status change and the
// available choices are visible at a glance. `panelAttr` carries the
// optional data-panel="..." string for panel-scoped statuses.
let _statusRadioSeq = 0;
function _renderStatusRadio(id, curStatus, opts, panelAttr = "") {
  // A variant can be rendered in both the analysis area and report
  // sections. Candidate widgets use checkboxes because C and 0 may
  // coexist; secondary-finding widgets are also checkboxes because
  // reviewers must be able to unselect a default ClinVar P/LP pick.
  const groupName = `status-${id}-${++_statusRadioSeq}${panelAttr ? "-" + panelAttr.replace(/[^A-Za-z0-9]/g, "") : ""}`;
  const inputType = "checkbox";
  return `<span class="status-radio" data-id="${escapeAttr(id)}" ${panelAttr}>` +
    opts.map(o => {
      const checked = _statusHas(curStatus, o) ? " checked" : "";
      const clsKey = o === "✓" ? "check" : o.toLowerCase();
      const cls = `status-radio-chip status-radio-${clsKey}`;
      return `<label class="${cls}"><input type="${inputType}" name="${escapeAttr(groupName)}" value="${escapeAttr(o)}"${checked} /><span>${escapeHtml(o)}</span></label>`;
    }).join("") +
  `</span>`;
}

function _statusValues(raw) {
  if (Array.isArray(raw)) return raw.map(String);
  const text = String(raw || "").trim();
  if (!text) return [];
  return text.split(",").map(s => s.trim()).filter(Boolean);
}

function _statusHas(raw, option) {
  return _statusValues(raw).includes(option);
}

function getStatus(id) {
  return (state.reports.status && state.reports.status[id]) || "";
}

function _syncStatusRadios(id, panel, val) {
  document.querySelectorAll(".status-radio").forEach(wrap => {
    if (wrap.dataset.id !== id) return;
    if (panel ? !wrap.dataset.panel : !!wrap.dataset.panel) return;
    wrap.querySelectorAll('input[type="radio"], input[type="checkbox"]').forEach(input => {
      input.checked = _statusHas(val, input.value);
    });
  });
}

function setStatus(id, val) {
  state.reports.status = state.reports.status || {};
  if (val) state.reports.status[id] = val;
  else     delete state.reports.status[id];
  state.dirty = true;
  // Scoped re-render: status only affects which Causative / Other /
  // Candidate section the variant lands in. Skip the full renderAll
  // (which re-builds sample meta, phenotype, every tier panel, etc.)
  // so flipping a status pill feels instant instead of taking ~1 s.
  renderReportSections();
  renderDiseaseAssociatedReportWarning();
  const { v, kind } = lookupAnyVariant(id);
  if (_isNckuhCommon(v)) {
    // Reviewer 1/2/C is a common-filter rescue. Re-render the affected
    // analysis card immediately when that status is added or removed.
    if (kind === "mito") {
      renderMitoTabBar();
    } else if (kind === "snv") {
      renderTierTabBar();
      renderActiveSnvTier();
      updateInPanelCount();
    }
  }
  if (kind === "cnv" || kind === "sv" || kind === "ploidy") renderCnvSvTabBar();
  _syncStatusRadios(id, "", val);
  updateSaveHint();
}

function toggleStatus(id, option, checked) {
  let next = "";
  if (option === "1" || option === "2") {
    next = checked ? option : "";
  } else {
    const values = new Set(_statusValues(getStatus(id)).filter(v => v === "C" || v === "0"));
    if (checked) values.add(option);
    else values.delete(option);
    next = ["C", "0"].filter(v => values.has(v)).join(",");
  }
  setStatus(id, next);
}

function _isPlpClass(text) {
  return ["sig-p", "sig-lp"].includes(classifySignificance(text));
}

function _isClinvarPlp(v) {
  return _isPlpClass(v?.CLNSIG || "");
}

const NCKUH_COMMON_AF_THRESHOLD = 0.02;   // 2026-12-05: was 0.05
const NCKUH_COMMON_AC_THRESHOLD = 50;

// 院內常見: AF_NCKUH ≥ 0.02 & AC ≥ 50, or (WES cases) ≥ 2% of WES patients
// carry the variant (backend sets inhouse_common.hide_wes), or the variant is on
// the administrators' 院內常見清單 for this case's assay (WES / WGS).  Variants on
// 真實致病變異清單 are never hidden; variants marked Causative in another case are
// brought back by _isNckuhCommonRescued (unless on 院內常見清單).
function _isNckuhCommon(v) {
  if (v?.inhouse_common_list === "keep") return false;     // 真實致病變異清單: never hidden as 院內常見
  if (v?.inhouse_common_list === "common" || v?.inhouse_common?.manual) return true;
  if (v?.inhouse_common?.hide_wes) return true;
  const af = _numericValue(v?.inhouse_af);
  const ac = _numericValue(v?.inhouse_ac);
  return af != null && ac != null
    && af >= NCKUH_COMMON_AF_THRESHOLD
    && ac >= NCKUH_COMMON_AC_THRESHOLD;
}

// ---------- 院內常見清單／真實致病變異清單 (admin-only "+" menu next to 1/2/C/0) ----------
// Both lists are kept separately for WES and WGS cases (WGS includes TITAN-WGS).
// The menu reads GET /api/inhouse-common-lists/membership and shows, for each
// list, a WES and a WGS chip (filled when listed; this case's assay first and
// bold).  A chip adds or removes the variant for that assay
// (POST /api/inhouse-common-lists/{common|keep} {seq}, DELETE …?seq=).  The
// badge and hiding update at once when the chip is this case's assay; the
// ranking (computed by the backend) follows the next load.
const INHOUSE_LIST_LABEL = { common: "院內常見清單", keep: "真實致病變異清單" };
const INHOUSE_LIST_HINT = {
  common: "比照院內常見：隱藏、排序扣 8 點",
  keep: "確認為真實、常見的致病變異：排序不扣分、不隱藏",
};
const INHOUSE_SEQ_LABEL = { wes: "WES", wgs: "WGS" };
const _INHOUSE_LIST_ID = /^(?:chr)?(?:[0-9]{1,2}|[XY])-\d+-[ACGTN]+-[ACGTN]+$/i;
let _inhouseMenuSeq = 0;

function _caseSeq() {
  return isWgsTestType(currentSampleTestType()) ? "wgs" : "wes";
}

function _inhouseListButton(id, v) {
  if (!v || v.somatic || !_INHOUSE_LIST_ID.test(String(id || ""))) return "";
  const listed = v.inhouse_common_list;
  const seq = INHOUSE_SEQ_LABEL[_caseSeq()];
  const title = listed ? `已在${INHOUSE_LIST_LABEL[listed]}（${seq}；管理者）` : "院內常見清單／真實致病變異清單（管理者）";
  return `<button type="button" class="ihc-plus admin-only${listed ? ` ihc-listed-${listed}` : ""}" data-id="${escapeAttr(id)}" title="${escapeAttr(title)}" aria-haspopup="menu">+</button>`;
}

function _closeInhouseListMenu() {
  _inhouseMenuSeq += 1;
  document.getElementById("ihc-menu")?.remove();
}

function _placeInhouseListMenu(menu, button) {
  const rect = button.getBoundingClientRect();
  menu.style.top = `${rect.bottom + 4}px`;
  menu.style.left = `${Math.max(8, Math.min(rect.left, document.documentElement.clientWidth - menu.offsetWidth - 8))}px`;
}

async function _openInhouseListMenu(button) {
  _closeInhouseListMenu();
  const token = _inhouseMenuSeq;
  const id = button.dataset.id;
  const { v } = lookupAnyVariant(id);
  if (!v) return;
  const menu = document.createElement("div");
  menu.id = "ihc-menu";
  menu.className = "ihc-menu";
  menu.dataset.for = id;
  menu.setAttribute("role", "menu");
  menu.textContent = "讀取中…";
  document.body.append(menu);
  _placeInhouseListMenu(menu, button);
  let member;
  try {
    member = await apiFetch(`/inhouse-common-lists/membership?variant_id=${encodeURIComponent(id)}`);
  } catch (err) {
    if (token !== _inhouseMenuSeq) return;
    menu.textContent = `無法讀取清單：${err.message || err}`;
    return;
  }
  if (token !== _inhouseMenuSeq) return;
  const caseSeq = _caseSeq();
  const order = caseSeq === "wes" ? ["wes", "wgs"] : ["wgs", "wes"];
  menu.replaceChildren();
  for (const name of ["common", "keep"]) {
    const row = document.createElement("div");
    row.className = "ihc-menu-row";
    const label = document.createElement("span");
    label.className = "ihc-menu-label";
    label.textContent = INHOUSE_LIST_LABEL[name];
    label.title = INHOUSE_LIST_HINT[name];
    row.append(label);
    for (const seq of order) {
      const on = (member?.[name] || []).includes(seq);
      const chip = document.createElement("button");
      chip.type = "button";
      chip.setAttribute("role", "menuitemcheckbox");
      chip.setAttribute("aria-checked", on ? "true" : "false");
      chip.className = `ihc-menu-chip ihc-chip-${name}${on ? " ihc-chip-on" : ""}${seq === caseSeq ? " ihc-chip-case" : ""}`;
      chip.dataset.list = name;
      chip.dataset.seq = seq;
      chip.textContent = INHOUSE_SEQ_LABEL[seq];
      chip.title = `${on ? "移出" : "加入"}${INHOUSE_LIST_LABEL[name]}（${INHOUSE_SEQ_LABEL[seq]}）：${INHOUSE_LIST_HINT[name]}`;
      chip.addEventListener("click", () => {
        _closeInhouseListMenu();
        _changeInhouseList(id, name, on ? "remove" : "add", seq);
      });
      row.append(chip);
    }
    menu.append(row);
  }
  const foot = document.createElement("div");
  foot.className = "ihc-menu-foot";
  foot.textContent = `本個案為 ${INHOUSE_SEQ_LABEL[caseSeq]}；WES 與 WGS 分開設定`;
  menu.append(foot);
  _placeInhouseListMenu(menu, button);
  menu.querySelector("button")?.focus();
}

async function _changeInhouseList(id, name, action, seq) {
  const { v } = lookupAnyVariant(id);
  if (!v) return;
  const where = `${INHOUSE_LIST_LABEL[name]}（${INHOUSE_SEQ_LABEL[seq]}）`;
  let note = "";
  if (action === "add") {
    const entered = window.prompt(`加入${where}：備註（可留白，例如 BAM 多數檢體可見）`, "");
    if (entered === null) return;
    note = entered.trim();
  } else if (!window.confirm(`把 ${v.gene_symbol || ""} ${id} 移出${where}？`)) {
    return;
  }
  try {
    if (action === "add") {
      await apiFetch(`/inhouse-common-lists/${name}`, {
        method: "POST", headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ variant_id: id, seq, note, gene: v.gene_symbol || "", hgvs: v.HGVS || "" }),
      });
    } else {
      await apiFetch(`/inhouse-common-lists/${name}/${encodeURIComponent(id)}?seq=${seq}`, { method: "DELETE" });
    }
  } catch (err) {
    alert(`更新${where}失敗：${err.message || err}`);
    return;
  }
  if (seq !== _caseSeq()) return;      // the other assay's list does not change this case
  if (action === "add") _applyInhouseListLocally(v, name, note, seq);
  else if (v.inhouse_common_list === name) _applyInhouseListLocally(v, null, "", seq);
  renderTierTabBar();
  renderActiveSnvTier();
  renderReportSections();
  updateInPanelCount();
}

// Mirror the backend for the badge and the hiding; the ranking needs a reload.
function _applyInhouseListLocally(v, name, note, seq = _caseSeq()) {
  const before = v.inhouse_common_list;
  if (name) v.inhouse_common_list = name;
  else delete v.inhouse_common_list;
  const info = v.inhouse_common ? { ...v.inhouse_common } : null;
  if (name === "common") {
    v.inhouse_common = { ...(info || {}), level: 2, target: 8, manual: true, keep: false, pending: true,
                         basis: [`手動院內常見清單（${INHOUSE_SEQ_LABEL[seq] || ""}）` + (note ? `：${note}` : ""), info?.basis].filter(Boolean).join("；") };
  } else if (info) {
    info.keep = name === "keep";
    info.pending = true;
    if (before === "common") info.manual = false;
    v.inhouse_common = info;
  }
}

document.addEventListener("click", ev => {
  const plus = ev.target.closest?.(".ihc-plus");
  if (plus) {
    ev.preventDefault();
    ev.stopPropagation();
    if (document.getElementById("ihc-menu") && document.getElementById("ihc-menu").dataset.for === plus.dataset.id) {
      _closeInhouseListMenu();
      return;
    }
    _openInhouseListMenu(plus);
    return;
  }
  if (!ev.target.closest?.("#ihc-menu")) _closeInhouseListMenu();
}, true);

document.addEventListener("keydown", ev => {
  if (ev.key === "Escape" && document.getElementById("ihc-menu")) {
    ev.stopPropagation();
    _closeInhouseListMenu();
  }
}, true);
document.addEventListener("scroll", _closeInhouseListMenu, { passive: true, capture: true });

function _wesRecurrenceText(rec) {
  const pct = (Number(rec.fraction) * 100).toFixed(1);
  return `${rec.count}/${rec.patients} (${pct}%)`;
}

function _inhouseCommonMarkedText(info) {
  const n = Number(info?.marked_count) || 0;
  if (!n) return "";
  const ids = (info.marked || []).join("、");
  return `其他個案標為 Causative：${n} 例${ids ? `（${ids}${n > (info.marked || []).length ? "…" : ""}）` : ""}，照常顯示`;
}

function _inhouseCommonTip(v) {
  const info = v.inhouse_common || {};
  const lines = [`院內常見：${info.basis || ""}`];
  const marked = _inhouseCommonMarkedText(info);
  if (marked) lines.push(marked);
  if (info.pending) lines.push("清單已更新；重新載入個案後排序才會改變");
  else if (info.exempt) lines.push(`排序不扣分（${info.exempt}）`);
  else if (Number(info.penalty) > 0) lines.push(`排序扣 ${info.penalty} 點（ACMG 分類不變）`);
  else lines.push(`已含 BS1／BA1 ${info.already || 0} 點，排序不再另扣`);
  return lines.join("\n");
}

function _inhouseCommonScoreLines(v) {
  const info = v.inhouse_common;
  if (!info) return [];
  const head = `院內常見（${info.basis || ""}）：排序點數扣 4 點（WES ≥2% 病人／WGS AF ≥2%）或 8 點（≥5%／AF ≥5%；手動院內常見清單一律 8 點），已含的 BS1／BA1 點數抵扣；gnomAD 東亞 AF 可解釋院內頻率（院內 < 3 倍）、在真實致病變異清單或其他個案標為 Causative 者不扣`;
  if (info.pending) return [head, "清單已更新；重新載入個案後排序才會改變"];
  const marked = _inhouseCommonMarkedText(info);
  if (info.exempt) return [head, `本變異不扣分：${info.exempt}`, marked].filter(Boolean);
  return [head, `本變異扣 ${Number(info.penalty) || 0} 點；ACMG 分類與 tier 不變`];
}

function _clinvarRankScoreLines(v) {
  // Ranking is fixed (In-house: the rule's own call, or a ClinGen VCEP call → GeneBe);
  // reviewer ACMG does not move it.  Since rule v1.13 a ClinVar ≥2★ call no longer
  // moves it either; results of older rules may still carry that adopt until recomputed.
  const rank = _numericValue(v?.effective_rank_score);
  const shown = _numericValue(v?.effective_acmg_score);
  if (rank == null || rank === shown) return [];
  const adopted = ["adopt", "floor"].includes(v?.inhouse_clinvar_action) && !v?.inhouse_from_vcep;
  const src = v?.effective_rank_source === "genebe" ? "GeneBe"
    : (adopted ? "In-house（舊版規則，含 ClinVar ≥2★ 分級）" : "In-house");
  if (["sample", "global"].includes(v?.effective_acmg_scope)) {
    return [`排序固定採用 ${src} 的 ${rank} 點，不隨手動判讀改變；畫面 ACMG 為手動判讀的 ${shown ?? "—"} 點`];
  }
  if (v?.effective_acmg_scope === "in_house" && adopted) {
    return [`排序採用 ClinVar ≥2★ 分級換算的 ${rank} 點（舊版規則的結果，重算後改用規則自算）；`
      + `畫面 ACMG 為 In-house 規則自行計算的 ${shown ?? "—"} 點`];
  }
  if (v?.effective_rank_source !== "genebe") {
    return [`排序以 P-KNN LLR 實際數值取代 PP3／BP4 點數：排序 ${rank} 點；畫面 ACMG ${shown ?? "—"} 點`];
  }
  return [];
}

const PRIO_MODE_ZH = {
  dominant: "顯性，單一變異即相容",
  xld: "X 性聯顯性，相容",
  other: "粒線體／Y 性聯等，不扣分",
  unknown: "遺傳模式未知，不扣分",
  hom: "隱性，同型合子",
  hemi: "X 性聯隱性，男性半合子",
  pair: "隱性，與同基因另一個變異配成一對（phase 未知不扣分；另一個若是良性，就當成只找到一個）",
  single: "隱性，只找到一個異合子；需找第二個變異（CNV、深層內含子、低覆蓋區、dead zone）",
  xlr_female_single: "X 性聯隱性，女性異合子（保留 skewed X-inactivation 的可能）",
  somatic: "Somatic 點位，不套遺傳模式",
  no_gene: "沒有受影響的基因，不扣分",
  mito: "粒線體變異，不套遺傳模式",
};

const PRIO_KIND_LABEL = { snv: "SNV/Indel", cnv: "CNV", sv: "SV", mito: "粒線體" };

function _prioInfo(kind = "snv") {
  if (kind === "snv") return state.data?.prioritization || {};
  return state.data?.[`${kind}_prioritization`] || {};
}

function _prioNum(x) {
  if (x === null || x === undefined || x === "" || !Number.isFinite(Number(x))) return "—";
  const r = Math.round(Number(x) * 10) / 10;
  return (Object.is(r, -0) ? 0 : r).toString();
}

function _prioSigned(x) {
  const t = _prioNum(x);
  if (t === "—") return " + —";
  return Number(x) < 0 && t !== "0" ? ` − ${t.replace(/^-/, "")}` : ` + ${t}`;
}

function _prioScoreText(v, rankOverride) {
  const p = v?.prio;
  if (!p) return "—";
  const parts = `${_prioNum(p.v)}${_prioSigned(p.p)}${_prioSigned(p.c)}`;
  const r = rankOverride !== undefined ? rankOverride : p.rank;
  const rank = r != null && Number.isFinite(Number(r)) ? ` (rank ${Number(r)})` : "";
  return `${_prioNum(p.total)} (${parts})${rank}`;
}

function _prioHintLines(v, kind = "snv") {
  const p = v?.prio;
  const info = _prioInfo(kind);
  const lines = [
    "總分 = 變異 V′ + 表型 P + 遺傳模式 C（1 點 ≈ 可能性 ×2.08；數值為暫定、尚未以院內個案校準）",
  ];
  if (!p) return lines.concat(["此點位沒有計算結果"]);
  if (kind === "cnv" || kind === "sv") {
    const score = p.annotsv_score == null ? "—" : Number(p.annotsv_score).toFixed(2);
    lines.push(`變異 V′ ${_prioNum(p.v)}：AnnotSV ranking score ${score} 換算（≥0.99 → 10、0.90–0.98 → 6–9、0–0.89 → 0–5、負分 → −1 到 −7）${p.v_missing ? "；沒有 AnnotSV 分數，以 0 計" : ""}`);
    if (v.is_merged_parent) lines.push("合併事件：取各片段中總分最高者");
    if (p.n_genes) lines.push(`受影響基因 ${p.n_genes} 個（編碼／剪接或位置不明，不含只影響 UTR／內含子者），取總分最高的 ${p.gene || "—"}`);
  } else if (kind === "mito") {
    lines.push(`變異 V′ ${_prioNum(p.v)}：${p.v_basis || ""}（ClinVar P/LP＋MITOMAP 確認 10、其一 7、VUS／有報告 2、罕見無報告 1、gnomAD-mito ≥1% −4、ClinVar B/LB −7；heteroplasmy 只供參考，不計分）`);
  } else if (p.mode === "pair") {
    const partner = state.data?.variants?.[p.partner] || state.snvSearchVariants?.[p.partner];
    const label = partner ? displaySnvHgvs(partner, p.partner) : p.partner;
    lines.push(`變異 V′ ${_prioNum(p.v)}：與 ${label} 配成隱性一對的合成點數（本變異 ${_prioNum(p.v_single)}、另一個 ${_prioNum(p.partner_v)}；較弱的那個若是致病，等於兩個都找到，若是良性，等於只找到較強的一個並扣分，依它致病的機率合併）`);
  } else {
    lines.push(`變異 V′ ${_prioNum(p.v)}：In-house 排序點數（含 ClinVar 規則、P-KNN LLR、院內常見扣分；無 In-house 時用 GeneBe）${p.v_missing ? "；沒有 ACMG 點數，以 0 計" : ""}${p.type_prior ? "，含變異類型先驗" : ""}`);
  }
  const tp = (kind === "snv" || !kind) ? p.type_prior : null;
  if (tp) {
    lines.push(`變異類型先驗 ${_prioNum(tp.points)}：${tp.label}，剪接預測 ${Number(tp.splice).toFixed(2)} ≤ 0.1（陰性）；這類罕見變異在 ${tp.source || "ClinVar"} 中為 P/LP 的比例比 missense 低，排序時先扣分（不改 ACMG 分類）`);
  }
  if (!p.pheno_counted) {
    lines.push(`表型 P —：${info.reason || "表型分數不計"}`);
  } else if (p.mode === "no_gene") {
    lines.push(`表型 P ${_prioNum(p.p)}：事件沒有影響任何基因的編碼或剪接位置，給最低分`);
  } else if (p.no_disease) {
    lines.push(`表型 P ${_prioNum(p.p)}：${p.gene || "此基因"} 沒有已知疾病（或疾病沒有表型註記），給最低分`);
  } else {
    const gene = p.gene_rank ? `${p.gene} 表型排名第 ${p.gene_rank}（基因點數 ${_prioNum(p.gene_points)}）` : p.gene;
    const dis = p.disease_name ? `${p.disease_name}（${p.disease_id}${p.disease_rank ? `，疾病第 ${Math.round(p.disease_rank)} 名` : ""}）` : p.disease_id;
    lines.push(`表型 P ${_prioNum(p.p)}：${gene}；採用疾病 ${dis}`);
  }
  const MOI_LABEL = { dominant: "AD", ar: "AR", xlr: "XLR", xld: "XLD", other: "MT/YL" };
  const moi = (p.moi || []).length
    ? `${p.moi.map(m => MOI_LABEL[m] || m).join("/")}${p.moi_source ? `，來源 ${p.moi_source}` : ""}` : "未知";
  lines.push(`遺傳模式 C ${_prioNum(p.c)}：${PRIO_MODE_ZH[p.mode] || p.mode}（遺傳模式 ${moi}）`);
  const what = PRIO_KIND_LABEL[kind] || kind;
  lines.push(info.mode === "prio"
    ? `tier 內依此總分排序；rank 為本個案全部 ${what} 中的名次`
    : `本個案排序沿用${kind === "snv" ? " Score (old)" : "原本排序"}；rank 仍為依此總分的名次，供比較`);
  if (kind !== "snv") lines.push(`${what} 暫不列入候選診斷清單${kind === "cnv" ? "（只有與 SNV 配成隱性一對的缺失會列入）" : ""}`);
  return lines;
}

function _hasPrimaryReviewerStatus(id) {
  return _statusValues(getStatus(id)).some(status =>
    status === "1" || status === "2" || status === "C"
  );
}

function _isNckuhCommonRescued(v, id, kind) {
  if (_hasPrimaryReviewerStatus(id)) return true;
  // 院內常見清單: an administrator judged it an artefact; only a reviewer mark brings it back.
  if (v?.inhouse_common_list === "common" || v?.inhouse_common?.manual) return false;
  // Marked Causative (1) in another case: shown, as for CNV (2 / C do not count).
  if (Number(v?.inhouse_common?.marked_count) > 0) return true;
  if (_isClinvarPlp(v)) return true;
  if (kind === "mito") {
    return !!(v?.mitomap_pathogenic || v?.mitomap_reported)
      || _isPlpClass(getEdit(id, "ACMG_classification_mito"));
  }
  return _isPlpClass(
    getEdit(id, "ACMG_classification")
      || v?.effective_acmg_class
      || v?.ACMG_classification
      || v?.genebe_acmg_class
  );
}

function _passesNckuhCommonFilter(v, id, kind) {
  if (!_isNckuhCommon(v)) return true;
  if (document.getElementById("filter-nckuh-common")?.checked) return true;
  return _isNckuhCommonRescued(v, id, kind);
}

// On the 院內常見清單 (manual artefact list) and not marked 1/2/C in this case.
// Such a variant is hidden on the main screen even when ClinVar calls it P/LP,
// so Secondary findings do not pick it by default either.
function _isManualCommonHidden(v, id) {
  if (!(v?.inhouse_common_list === "common" || v?.inhouse_common?.manual)) return false;
  return !_hasPrimaryReviewerStatus(id);
}

function _secondaryExplicitlySelected(id) {
  return _secondaryPanelsForVariant(id).some(key =>
    _secondarySection(key).selected.includes(String(id)) || _legacyPanelSelected(id, key));
}

// Secondary findings follow the main screen's 院內常見 rule; a variant the
// reviewer ticked (✓) stays visible so it can still be unticked.
function _passesSecondaryCommonFilter(id) {
  if (_secondaryExplicitlySelected(id)) return true;
  return _passesNckuhCommonFilter(state.data?.variants?.[id], id, "snv");
}

function _isSecondaryEligible(id) {
  const v = state.data?.variants?.[id];
  // Secondary analysis mirrors the main SNV retrieval buckets: retain all
  // existing ClinVar P/LP calls plus 1A/1B/1C (LOFTEE HC, ACMG points >=4,
  // P-KNN LLR >=1, and the other predictor triggers). isSecondarySelected()
  // below still defaults to ClinVar P/LP only, so the broader candidates are
  // not silently added to the report.
  return _isClinvarPlp(v) || ["1A", "1B", "1C"].includes(String(v?.tier || "").toUpperCase());
}

function _secondarySection(panel) {
  state.reports.secondary_findings = state.reports.secondary_findings || {};
  const section = state.reports.secondary_findings[panel] || {};
  const selected = Array.isArray(section.selected) ? section.selected.map(String) : [];
  const dismissed = Array.isArray(section.dismissed) ? section.dismissed.map(String) : [];
  return { selected, dismissed };
}

function _legacyPanelSelected(id, panel) {
  const m = state.reports.panels && state.reports.panels[id];
  return (m && m[panel]) === "V";
}

function _legacyPanelDismissed(id, panel) {
  const m = state.reports.panels && state.reports.panels[id];
  return (m && m[panel]) === "0";
}

function _secondaryPanelsForVariant(id) {
  const categories = state.data?.categories || {};
  return SECONDARY_PANEL_DEFS
    .map(def => def.key)
    .filter(panel => (categories[panel] || []).map(String).includes(String(id)));
}

function isSecondarySelected(id, panel) {
  const panels = _secondaryPanelsForVariant(id);
  if (!panels.length && panel) panels.push(panel);

  // A secondary finding has one global review state even when its gene is
  // present in multiple panels. Explicit dismissal wins so previously saved
  // ACMG/stroke disagreements resolve to the reviewer's opt-out.
  if (panels.some(key => {
    const section = _secondarySection(key);
    return section.dismissed.includes(String(id)) || _legacyPanelDismissed(id, key);
  })) return false;
  if (panels.some(key => {
    const section = _secondarySection(key);
    return section.selected.includes(String(id)) || _legacyPanelSelected(id, key);
  })) return true;
  const v = state.data?.variants?.[id];
  return _isClinvarPlp(v) && !_isManualCommonHidden(v, id);
}

// Secondary status is variant-specific across all retained panels. New state
// lives in reports.secondary_findings; reports.panels is read only for legacy
// V/0 values.
function getPanelStatus(id, panel) {
  return isSecondarySelected(id, panel) ? "✓" : "";
}

function setPanelStatus(id, panel, val) {
  state.reports.secondary_findings = state.reports.secondary_findings || {};
  const panels = _secondaryPanelsForVariant(id);
  if (!panels.length && panel) panels.push(panel);
  panels.forEach(key => {
    const current = _secondarySection(key);
    const selected = new Set(current.selected);
    const dismissed = new Set(current.dismissed);
    if (val) {
      selected.add(String(id));
      dismissed.delete(String(id));
    } else {
      selected.delete(String(id));
      dismissed.add(String(id));
    }
    state.reports.secondary_findings[key] = {
      selected: Array.from(selected).sort(),
      dismissed: Array.from(dismissed).sort(),
    };
  });
  state.dirty = true;
  renderReportSections();
  renderCandidateSections();
  _syncStatusRadios(id, panel, val ? "✓" : "");
  updateSaveHint();
}

function getEdit(id, field) {
  const e = (state.reports.edits && state.reports.edits[id]) || {};
  return e[field];
}

function setEdit(id, field, val) {
  state.reports.edits = state.reports.edits || {};
  state.reports.edits[id] = state.reports.edits[id] || {};
  state.reports.edits[id][field] = val;
  state.dirty = true;
}

function _syncEditControls(id, field, val, source = null) {
  const selectorsByField = {
    comment: [".variant-comment", ".cnv-sv-comment-text"],
    disease: [".cnv-sv-disease-text"],
    ACMG_class_sv: [".cnv-sv-acmg-select"],
  };
  const selectors = selectorsByField[field];
  if (!selectors) return;
  const selector = selectors.map(s => `${s}[data-id="${CSS.escape(id)}"]`).join(", ");
  document.querySelectorAll(selector).forEach(el => {
    if (el === source) return;
    el.value = val ?? "";
    if (field === "ACMG_class_sv") {
      el.classList.remove("sig-p", "sig-lp", "sig-vus", "sig-lb", "sig-b");
      const next = SV_ACMG_SIG_CLASS[Number(val)];
      if (next) el.classList.add(next);
    }
  });
}

function _syncVariantCheckboxes(selector, id, idx, checked, source = null) {
  document.querySelectorAll(
    `${selector}[data-id="${CSS.escape(id)}"][data-idx="${CSS.escape(String(idx))}"]`
  ).forEach(input => {
    if (input !== source) input.checked = checked;
  });
}

function _syncDiseasePickCheckboxes(id, key, checked, source = null) {
  document.querySelectorAll(`.disease-pick[data-id="${CSS.escape(id)}"]`).forEach(input => {
    if (input !== source && input.dataset.pickKey === key) input.checked = checked;
  });
}

function normalizeSomaticValidation(value) {
  return ({ "未驗證": "未確認", "已驗證": "通過" })[String(value || "")] || String(value || "未確認");
}

function somaticValidationClass(value) {
  return ({ "通過": "somatic-validation-pass", "不通過": "somatic-validation-fail" })[normalizeSomaticValidation(value)]
    || "somatic-validation-unconfirmed";
}

function updateSomaticValidationStyle(select) {
  select.classList.remove("somatic-validation-unconfirmed", "somatic-validation-pass", "somatic-validation-fail");
  select.classList.add(somaticValidationClass(select.value));
}

function renderVariantCard(v, id, dropdownKind, opts = {}) {
  const isPanel    = dropdownKind === "panel";
  const panelKey   = isPanel ? (opts.category || "") : "";
  const panelAttr  = isPanel ? `data-panel="${escapeAttr(panelKey)}"` : "";
  const curStatus  = isPanel ? getPanelStatus(id, panelKey) : getStatus(id);
  const options    = statusOptions(dropdownKind);
  const idxTxt     = opts.index ? `#${opts.index}` : "";

  if (!v) {
    // Marked variant no longer present in current variants payload
    const card = document.createElement("div");
    card.className = "variant-card missing";
    card.dataset.variantId = id;
    card.innerHTML = `
      <div class="variant-head">
        ${idxTxt ? `<span class="card-idx">${idxTxt}</span>` : ""}
        <span class="muted">⚠️ 此 variant 在最新分析結果中不存在</span>
        <span class="hgvs">${escapeHtml(id)}</span>
        ${_renderStatusRadio(id, curStatus, options, panelAttr)}
      </div>`;
    return card;
  }

  const urls = variantUrls(v);
  const card = document.createElement("div");
  card.className = "variant-card";
  card.dataset.variantId = id;
  card.dataset.inPanel = v.in_panel ? "true" : "false";
  v = _variantWithSelectedTranscript(v, id);
  if (state.toolScores) v = _withToolScores(v, id);

  const links = [
    v.POS ? `<a href="#" class="btn-igv" data-id="${escapeAttr(id)}" title="在 IGV 內檢視">IGV</a>` : "",
    !(v.gba || v.specialized) || (v.REF && v.ALT) ? `<a href="${urls.varsome}"  target="_blank" rel="noopener">Varsome</a>` : "",
    !(v.gba || v.specialized) || (v.REF && v.ALT) ? `<a href="${urls.franklin}" target="_blank" rel="noopener">Franklin</a>` : "",
    !(v.gba || v.specialized) || (v.REF && v.ALT) ? `<a href="${urls.genebe}"   target="_blank" rel="noopener">GeneBe</a>` : "",
    urls.omim ? `<a href="${urls.omim}"     target="_blank" rel="noopener">OMIM</a>` : "",
  ].join("");

  // Backend resolves per-sample manual > global manual > In-house (rule
  // engine) > GeneBe, then recalculates score/tier/order. Keep a compatibility
  // fallback for payloads loaded from an older backend during a rolling deployment.
  const firstNonBlank = (...values) => values.find(x => x !== null && x !== undefined && x !== "") ?? "";
  const editAcmgClass = firstNonBlank(v.effective_acmg_class,
                                      getEdit(id, "ACMG_classification"),
                                      v.ACMG_classification, v.genebe_acmg_class);
  const editAcmgScore = firstNonBlank(v.effective_acmg_score,
                                      getEdit(id, "ACMG_score"),
                                      v.ACMG_score, v.genebe_acmg_score);
  const editAcmgDisplayClass = acmgDisplayClassification(
    editAcmgClass, editAcmgScore, v.effective_acmg_vus_subclass,
  );
  const acmgSource = v.effective_acmg_source
    || (getEdit(id, "ACMG_classification") ? "manual"
      : (v.ACMG_classification ? "in-house" : (v.genebe_acmg_class ? "GeneBe" : "in-house")));
  const genebeAlt = acmgSource === "GeneBe" ? "" : renderGeneBeAcmgComparison(v);
  const hasErepo = !!(
    v.clingen_vcep_class || v.clingen_vcep_criteria || v.clingen_vcep_panel
  );
  const erepoDisplayClass = acmgDisplayClassification(
    v.clingen_vcep_class, v.clingen_vcep_score,
  );
  const editComment   = getEdit(id, "comment")             ?? "";
  const somaticValidation = normalizeSomaticValidation(
    getEdit(id, "somatic_validation") || v.somatic_validation,
  );

  const latestClinvarDate = formatClinvarDate(state.data?.clinvar_latest_date);
  const clinvarExternalLink = _clinvarExternalLinkHtml(v);
  const clinvarChange = (() => {
    const direction = String(v.clinvar_change || "").toUpperCase();
    if (!direction) return "";
    const isUp = direction === "UP_TO_PLP";
    const isDown = direction === "DOWN_FROM_PLP";
    if (!isUp && !isDown) return "";
    const latestClassification = v.clinvar_latest_sig
      ? formatClinvar(v.clinvar_latest_sig, v.clinvar_latest_sigconf, null)
      : "no record";
    const reviewStatusText = String(v.clinvar_latest_review_status || "")
      .replace(/_/g, " ")
      .replace(/,\s*/g, ", ")
      .trim();
    const latestStars = v.clinvar_latest_stars;
    const reviewStatus = reviewStatusText
      ? `${reviewStatusText}${latestStars !== null && latestStars !== undefined && latestStars !== "" ? ` (${latestStars}★)` : ""}`
      : (latestStars !== null && latestStars !== undefined && latestStars !== ""
        ? `${latestStars}★`
        : "no record");
    const title = [
      `最新版分類：${latestClassification}`,
      `Review status：${reviewStatus}`,
      `最新版日期：${latestClinvarDate || "未提供"}`,
    ].join("\n");
    return `<span class="clinvar-change ${isUp ? "upgrade" : "downgrade"}" title="${escapeAttr(title)}" aria-label="${escapeAttr(title)}">${isUp ? "↑" : "↓"}</span>`;
  })();
  const prioHint = _annotationHint("In-house prioritization", _prioHintLines(v));
  const scoreHint = _annotationHint("Score (old)", [
    "Total score = Variant score + Phenotype score",
    "Variant score：ACMG score 轉換成 0–100",
    "Phenotype score：100 ×（此 gene 命中的 HPO/panel 權重總和）÷（全部有效輸入的 HPO/panel 權重總和）",
    ..._clinvarRankScoreLines(v),
    ..._inhouseCommonScoreLines(v),
  ]);
  const hgvsLabel = displaySnvHgvs(v, id);

  // Extras shown only when the user clicks the "More" button. Each row is
  // pushed only when the underlying field is present in the webdata, so a
  // sample with none of these fields has the More button hidden too.
  const extras = [];
  if (v.in_silico_prediction != null && v.in_silico_prediction !== "") {
    extras.push({ key: "In silico prediction",
                  html: fmtInSilico(v.in_silico_prediction),
                  hint: _annotationHint("In silico prediction", [
                    "格式：pathogenic tool count - VUS tool count - benign tool count",
                    "此為工具計數摘要，不等同 PP3/BP4 evidence strength；請以各工具註解的 calibrated threshold 為準",
                  ]) });
  }
  if (v.LoGoFunc != null && v.LoGoFunc !== "" && v.LoGoFunc !== "NA") {
    extras.push({ key: "LoGoFunc", text: String(v.LoGoFunc),
                  cls: classifyLoGoFunc(v.LoGoFunc),
                  hint: _annotationHint("LoGoFunc", [
                    "GOF/LOF: model-predicted functional direction",
                    "*：probability 超過作者定義的 gene-level significance cutoff",
                    "尚無通用 PP3/BP4 strength calibration",
                  ], IN_SILICO_REFERENCES.logofunc) });
  }
  if (v.MaxEntScan_diff != null && v.MaxEntScan_diff !== "") {
    extras.push({ key: "MaxEntScan", text: fmtNum(v.MaxEntScan_diff),
                  cls: classifyMaxEntScan(v.MaxEntScan_diff),
                  hint: _annotationHint("MaxEntScan difference", [
                    "顯示 alternate 與 reference splice-site score 的差值",
                    "尚無可靠的通用 PP3/BP4 strength calibration，因此以黃色標示為 contextual evidence",
                  ], IN_SILICO_REFERENCES.maxentscan) });
  }
  if (v.PDIVAS_score != null && v.PDIVAS_score !== "") {
    extras.push({ key: "PDIVAS", text: fmtNum(v.PDIVAS_score),
                  cls: classifyPDIVAS(v.PDIVAS_score),
                  hint: _annotationHint("PDIVAS", [
                    "80%-sensitivity benchmark: ≥ 0.501",
                    "95%-sensitivity benchmark: ≥ 0.082",
                    "適用 deep-intronic splice-altering variants；不是 PP3/BP4 calibration",
                  ], IN_SILICO_REFERENCES.pdivas) });
  }
  // The in-silico predictor row follows the reviewer-defined order in
  // IN_SILICO_TOOLS. At least six populated values are shown directly; the
  // rendered LitVar2 height may promote more before the remainder stay in More.
  if (v.loftee_hc || v.loftee_filter || v.loftee_flags) {
    const parts = [v.loftee_hc, v.loftee_filter, v.loftee_flags]
      .filter(Boolean).join(" / ");
    extras.push({ key: "LOFTEE", text: parts,
                  hint: _annotationHint("LOFTEE", [
                    "HC 表示 high-confidence predicted loss-of-function",
                    "此欄是 LoF transcript QC/filter，不是 PP3/BP4 score",
                  ]) });
  }
  const extrasHtml = extras.map(x => {
    const valHtml = x.html != null ? x.html : escapeHtml(x.text);
    return `<span class="k">${escapeHtml(x.key)}${x.hint || ""}</span>`
         + `<span class="v ${x.cls || ''}">${valHtml}</span>`;
  }).join("");

  // Score line: total (variant + pheno). Variant score is ACMG_POINTS
  // clamped to [-10, 10] then mapped to 0–100 (in backend); pheno
  // score is the in-house gene-level score (0–100). Total = sum, may
  // exceed 100 by design — the parens make it clear it's a composition.
  const _hasNum = x => x !== null && x !== undefined && x !== "" && Number.isFinite(Number(x));
  const _i = x => _hasNum(x) ? fmtInt(x) : "—";
  const scoreLine = (() => {
    const t = v.total_score, g = v.geno_score, p = v.pheno_score;
    if (![t, g, p].some(_hasNum)) return "—";
    const rank = _hasNum(v.old_rank) ? ` (rank ${Number(v.old_rank)})` : "";
    return `${_i(t)} (${_i(g)} + ${_i(p)})${rank}`;
  })();

  card.innerHTML = `
    <div class="variant-head">
      ${idxTxt ? `<span class="card-idx">${idxTxt}</span>` : ""}
      ${_renderStatusRadio(id, curStatus, options, panelAttr)}${isPanel ? "" : _inhouseListButton(id, v)}
      <span class="hgvs">${escapeHtml(hgvsLabel)}<button class="btn-copy" data-copy="${escapeAttr(hgvsLabel)}" title="複製 HGVS">${COPY_ICON_SVG}</button>${renderTranscriptPicker(v, id)} ${(v.gba || v.specialized) ? `<span class="gba-composition-header">${escapeHtml(v.specialized_composition || v.gba_composition || v.gba?.name || v.specialized?.name || "specialized caller allele")}</span>` : `<span class="variant-tag">([${escapeHtml(state.data?.genome_build || "hg38")}] ${escapeHtml(id)}<button class="btn-copy" data-copy="${escapeAttr(id)}" title="複製 chr-pos-ref-alt">${COPY_ICON_SVG}</button>)</span>`}</span>
      <span class="ext-links">${links}</span>
    </div>
    ${renderVariantBadges(v, id)}
    ${renderGbaEvidence(v)}${renderSpecializedEvidence(v, id)}
    ${v.somatic ? `<div class="somatic-card-evidence">Somatic pipeline · Mutect2 · FILTER ${escapeHtml(v.somatic_filter || "—")}
      ${v.somatic_historical ? " · 先前分析保留的已標記點位" : ""}
      <span class="somatic-qc-metrics">品質：${Object.entries(v.somatic_qc || {}).map(([k, val]) => `${escapeHtml(k)} ${escapeHtml(val || "—")}`).join(" · ")}</span>
      <button type="button" class="btn btn-ghost somatic-run-detail" data-run="${escapeAttr(v.somatic_run_id)}">分析紀錄</button>
      <label class="somatic-validation-field">IGV 驗證 <select class="somatic-validation ${somaticValidationClass(somaticValidation)}" data-id="${escapeAttr(id)}">${["未確認", "通過", "不通過"].map(s => `<option ${s === somaticValidation ? "selected" : ""}>${s}</option>`).join("")}</select></label></div>` : ""}
    <div class="comment-row">
      <label>Comment:
        <input class="variant-comment" data-id="${escapeAttr(id)}" type="text" value="${escapeAttr(editComment)}" />
      </label>
    </div>
    <div class="info-grid">
      <div>
        <span class="k">In-house prioritization${prioHint}</span><span class="v prio-score">${escapeHtml(_prioScoreText(v))}</span>
        <span class="k">Score (old)${scoreHint}</span><span class="v">${escapeHtml(scoreLine)}</span>
        <span class="k">Exomiser</span><span class="v" data-tool-score="exomiser">${escapeHtml(_fmtToolScoreRank(v.total_score_exomiser_variant, v.rank_exomiser_variant))}</span>
        <span class="k">LIRICAL</span><span class="v" data-tool-score="lirical">${escapeHtml(_fmtToolScoreRank(v.lirical_variant_score, v.rank_lirical_variant))}</span>
      </div>
      <div>
        <span class="k">Zygosity</span><span class="v ${snvZygosityClass(v.zygosity)}">${escapeHtml(snvZygosityDisplay(v.zygosity))}</span>
        <span class="k">Read support</span><span class="v ${(v.low_depth || v.low_alt_support) ? "sig-lp" : ""}" ${v.gba ? "" : `title="${escapeAttr(depthSupportHint(v))}"`}>${v.specialized ? renderSpecializedSupport(v) : v.gba ? renderGbaJointSupport(v) : escapeHtml(fmtDepthSupport(v))}</span>
        <span class="k">Consequence</span><span class="v">${_renderConsequenceCell(v.Consequence)}</span>
        <div class="more-extras hidden">
          <span class="k">Exon / Intron</span><span class="v">${fmtExonIntron(v)}</span>
          <span class="k">Phase</span><span class="v">${fmtPhase(v)}</span>
        </div>
      </div>
      <div class="snv-annotation-column">
        ${v.gba?.clinical_assertion ? `<span class="k">ClinVar (allele)${clinvarExternalLink}</span>` : v.somatic ? `<span class="k">ClinVar (${escapeHtml(v.somatic_clinvar_release || "版本未提供")})${clinvarExternalLink}</span>` : `<span class="k">ClinVar (2026-07-20)${clinvarExternalLink}${clinvarChange}</span>`}<span class="v">${renderClinvarValue(v.CLNSIG, v.CLNSIGCONF, v.clinvar_stars)}</span>
        ${hasErepo ? `<span class="k">ERepo</span>
        <button type="button" class="v acmg-summary-btn js-acmg-open" data-id="${escapeAttr(id)}" title="開啟 ACMG/AMP criteria；ERepo 為 ClinGen VCEP experts 評估">
          <span class="acmg-summary-value ${classifySignificance(erepoDisplayClass) || ""}">${escapeHtml(erepoDisplayClass || "—")} (${escapeHtml(v.clingen_vcep_score == null ? "—" : v.clingen_vcep_score)})</span>
        </button>` : ""}
        <span class="k">ACMG${genebeAlt}</span>
        <button type="button" class="v acmg-summary-btn js-acmg-open" data-id="${escapeAttr(id)}" title="開啟 manual ACMG/AMP criteria">
          <span class="acmg-summary-value ${classifySignificance(editAcmgDisplayClass) || ""}">${escapeHtml(editAcmgDisplayClass || "—")} (${escapeHtml(editAcmgScore === "" ? "—" : editAcmgScore)})</span>
          <span class="acmg-summary-source">${escapeHtml(acmgSource)}</span>
        </button>
        ${renderLitvar2(v, id)}
      </div>
      <div class="in-silico-column">
        ${(() => {
          // Only render tools that actually have a numeric value;
          // first N → primary, rest → More.
          const populated = _populatedInSilicoTools(v);
          const minimum = _inSilicoMinimumCount(populated.map(t => t.key));
          const primary = populated.slice(0, minimum)
            .map(t => _renderInSilicoCell(v, t)).join("");
          const secondary = populated.slice(minimum)
            .map(t => _renderInSilicoCell(v, t)).join("");
          const more = secondary + extrasHtml;
          return primary + (more
            ? `<div class="more-extras in-silico-more hidden">${secondary}<span class="in-silico-extras-start hidden"></span>${extrasHtml}</div>`
            : "");
        })()}
      </div>
      <div>
        <span class="k">AF</span><span class="v">${fmtNum(v.AF, 5)}</span>
        <span class="k">AF_eas</span><span class="v">${fmtNum(v.AF_eas, 5)}</span>
        <span class="k">AF_nckuh</span><span class="v">${fmtNum(v.inhouse_af, 5)}${
          (v.inhouse_af != null && v.inhouse_ac != null && v.inhouse_an != null)
            ? ` (${v.inhouse_ac}/${v.inhouse_an})` : ""}</span>
        ${v.wes_recurrence
          ? `<span class="k">WES_nckuh</span><span class="v" title="院內 WES 個案中帶有此變異的病人數（不含本個案病人）">${
              escapeHtml(_wesRecurrenceText(v.wes_recurrence))}</span>`
          : ""}
        ${Number.isFinite(Number(v.TG_eas_af))
          ? `<div class="more-extras hidden">
              <span class="k">1000G EAS</span><span class="v">${fmtNum(v.TG_eas_af, 5)}</span>
            </div>`
          : ""}
      </div>
    </div>
    <button class="btn-more" type="button">▾ More</button>
    <div class="more-extras hidden">${renderManeAll(v, id)}</div>
    ${renderDiseaseList(v, id, !!opts.diseaseCheckbox)}
  `;

  _observeInSilicoLitvar2(card);
  _scheduleInSilicoPredictorFit(card);

  return card;
}

// ---- helpers used by renderVariantCard (Phase 4) -----------------

function renderGeneBeAcmgComparison(v) {
  const classification = v.genebe_acmg_class;
  if (!classification) return "";
  const score = v.genebe_acmg_score;
  const hasScore = score != null && score !== "";
  const displayClass = acmgDisplayClassification(classification, hasScore ? score : undefined);
  const color = classifySignificance(displayClass) || "";
  const title = hasScore ? `GeneBe：${classification} (${score})` : `GeneBe：${classification}`;
  return `<span class="acmg-genebe-alt" title="${escapeAttr(title)}">GeneBe: <span class="acmg-summary-value ${color}">${escapeHtml(acmgShortClass(classification))}</span></span>`;
}

function renderGbaJointSupport(v) {
  const records = [...new Map((v.gba?.evidence || []).map(r => [r.id, r])).values()];
  const hint = "JDP／JAD／JAF 為 GBA1 與 GBAP1 合併證據，不等同 GBA1 的 DP／AD／VAF。";
  return ["JDP", "JAD", "JAF"].map(key => {
    const values = records.map(r => {
      const value = r.format?.[key];
      return value == null || value === "" ? "—" : String(value);
    });
    return `<span class="gba-joint-metric"><span class="gba-joint-label" title="${escapeAttr(hint)}">${key}</span> ${escapeHtml(values.length ? values.join(" / ") : "—")}</span>`;
  }).join(" · ");
}

function renderGbaEvidence(v) {
  const g = v.gba;
  if (!g) return "";
  const breakpoint = g.deletion_breakpoint_in_gene === true ? "是"
    : g.deletion_breakpoint_in_gene === false ? "否" : "未知";
  const warnings = (g.review_required || []).map(escapeHtml).join("；");
  return `<div class="somatic-card-evidence gba-evidence-line">GBA1 specialized caller 證據：GBA1/GBAP1 combined CN: ${escapeHtml(String(g.total_copy_number ?? "—"))} · deletion breakpoint in gene: ${breakpoint} · Allele copies: ${escapeHtml(String(g.allele_copy_number ?? "—"))} · FILTER: ${escapeHtml(g.filter || "—")}</div>${warnings ? `<div class="gba-review-warning sig-lp">待複核：${warnings}</div>` : ""}`;
}

function renderSpecializedSupport(v) {
  const d = v.specialized;
  if (!d) return "";
  if (d.kind === "copy_number" || d.kind === "locus_genotype") {
    return escapeHtml(d.locus === "smn" ? `SMN1 CN ${d.smn1_copy_number ?? "—"} · SMN2 CN ${d.smn2_copy_number ?? "—"}`
      : `CN ${d.total_copy_number ?? "—"} · GQ ${d.genotype_quality ?? "—"}`);
  }
  const rows = [...new Map((d.evidence || []).map(r => [r.id, r])).values()];
  const joint = rows.some(r => ["JDP", "JAD", "JAF"].some(k => r.format?.[k] != null));
  const keys = joint ? ["JDP", "JAD", "JAF"] : ["DP", "AD", "AF"];
  const hint = joint ? `${d.locus.toUpperCase()} 同源區合併證據，不等同目標基因的 DP／AD／VAF。` : "Caller 原始 read support；缺值不推算。";
  return keys.map(k => `<span title="${escapeAttr(hint)}">${k} ${escapeHtml(rows.map(r => r.format?.[k] ?? "—").join(" / ") || "—")}</span>`).join(" · ");
}

function renderSpecializedEvidence(v, id) {
  const d = v.specialized;
  if (!d) return "";
  const values = d.locus === "smn"
    ? `SMN1 CN: ${d.smn1_copy_number ?? "未知"} · SMN2 CN: ${d.smn2_copy_number ?? "未知"} · SMN2Δ7–8 CN: ${d.smn2_delta78_copy_number ?? "未知"} · c.*3+80T>G ALT CN: ${d.marker?.altCopyNumber ?? "未知"}`
    : d.locus === "hba" ? `Genotype: ${d.genotype ?? "未知"} · combined CN: ${d.total_copy_number ?? "未知"} · FILTER: ${d.filter ?? "未提供"} · GQ: ${d.genotype_quality ?? "未提供"}`
    : `CYP21A2/CYP21A1P combined CN: ${d.total_copy_number ?? "未知"} · deletion breakpoint in gene: ${d.deletion_breakpoint_in_gene === true ? "是" : d.deletion_breakpoint_in_gene === false ? "否" : "未知"} · Allele copies: ${d.allele_copy_number ?? "未知"} · FILTER: ${d.filter ?? "未提供"} · GQ: ${d.genotype_quality ?? "未提供"}`;
  const warning = (d.review_required || []).join("；");
  return `<div class="somatic-card-evidence gba-evidence-line">${escapeHtml(d.locus.toUpperCase())} specialized caller 證據：${escapeHtml(values)}</div>`
    + (warning ? `<div class="gba-review-warning sig-lp">待複核：${escapeHtml(warning)}</div>` : "")
    + (warning && !d.hard_blocked && d.kind !== "risk_marker" ? `<label class="gba-review-warning"><input type="checkbox" class="specialized-review" data-id="${escapeAttr(id)}" data-token="${escapeAttr(d.review_token || "")}" ${getEdit(id, "specialized_review") === d.review_token ? "checked" : ""}> 已核對定位／品質與驗證證據（請於 Comment 記錄依據）</label>` : "")
    + ((d.kind === "copy_number" || d.kind === "locus_genotype") ? `<div class="gba-review-warning muted">此為 locus／拷貝數結果；健檢回報前請完成變異分類。</div>` : "")
    + (d.locus === "hba" && !d.hard_blocked ? `<label class="gba-review-warning">HBA 健檢分類 <select class="specialized-health-category" data-id="${escapeAttr(id)}" data-token="${escapeAttr(d.review_token || "")}">${[["", "依完整 genotype（複合結果須指定）"], ["risk", "第一類"], ["carrier", "第二類：帶因者／trait"]].map(([value, label]) => `<option value="${value}" ${getEdit(id, "specialized_health_category") === value ? "selected" : ""}>${label}</option>`).join("")}</select> 指定時請於 Comment 記錄完整 locus 判讀依據。</label>` : "");
}

function renderSpecializedSummary() {
  const host = document.getElementById("specialized-summary");
  if (!host) return;
  const summary = state.data?.specialized || {};
  const loci = summary.loci || {};
  const show = summary.pipeline_type === "dragen" && Object.keys(loci).length > 0;
  host.classList.toggle("hidden", !show);
  if (!show) { host.innerHTML = ""; return; }
  const labels = {gba: "GBA1", cyp21a2: "CYP21A2", smn: "SMN1／SMN2", hba: "HBA1／HBA2"};
  host.innerHTML = `<details><summary>Specialized caller 結果摘要</summary><table class="specialized-summary-table"><thead><tr><th>Locus</th><th>結果</th><th>狀態／限制</th></tr></thead><tbody>`
    + Object.entries(loci).map(([key, loc]) => {
      const raw = loc.raw || {};
      const text = loc.summary || (key === "hba" ? `${raw.genotype ?? "未判定"} · CN ${raw.totalCopyNumber ?? "未知"}`
        : `combined CN ${raw.totalCopyNumber ?? "未知"} · recombinant haplotypes: ${(raw.recombinantHaplotypes || []).map(x => x === "" ? "無已命名重組" : x ?? "未判定").join(" / ")}`);
      const status = {complete: "已完成", review_required: "待複核／未完整判定", not_available: "未提供"}[loc.status] || "未知狀態";
      const note = [status, ...(loc.warnings || []), loc.note || "", loc.evidence_status === "not_provided" ? "未提供區域 VCF 證據" : "", "未列出變異不等同排除全部致病變異"].filter(Boolean).join("；");
      return `<tr><td>${escapeHtml(labels[key] || key)}</td><td>${escapeHtml(loc.status === "not_available" ? "未提供結果" : text)}</td><td>${escapeHtml(note)}</td></tr>`;
    }).join("") + `</tbody></table></details>`;
}

// GIAB stratification label → badge text + tooltip. Labels come from the
// TSV GIAB_STRATA column (written by scripts/annotate_giab_strata.py, which
// maps each BED to a label via strata_manifest.json). Unknown labels fall
// back to the raw label so adding a new stratum needs no frontend change.
const GIAB_STRATA_DISPLAY = {
  homopolymer:     { display: "Homopolymer",    tip: "GIAB: homopolymer region — low-confidence indel calls" },
  tandem_repeat:   { display: "Tandem repeat",  tip: "GIAB: tandem / simple repeat region" },
  segdup:          { display: "Segdup",         tip: "GIAB: segmental duplication — possible mismapping / false positives" },
  low_mappability: { display: "Low mappability",tip: "GIAB: low-mappability region — reads hard to place uniquely" },
  gc_extreme:      { display: "GC extreme",     tip: "GIAB: extreme GC content — coverage / calling bias" },
  other_difficult: { display: "Other difficult",tip: "GIAB: other difficult region (MHC/KIR/VDJ, false dup, gaps, ...)" },
};

// "替代轉錄本更嚴重": the card defaults to the MANE transcript of the gene
// (the In-house ACMG rule evaluates the same row), but another transcript of
// that gene has a more severe consequence.  Hidden once the reviewer switches
// to another transcript with the ▾ picker.
function renderAltTranscriptBadge(v, id) {
  const keys = Array.isArray(v?.alt_transcript_more_severe_keys) ? v.alt_transcript_more_severe_keys : [];
  if (!v?.alt_transcript_more_severe || !keys.length) return "";
  const shown = String(_selectedTranscriptOption(v, id)?.key || "");
  const def = String(v.default_transcript_key || "");
  if (def && shown && shown !== def) return "";
  const options = Array.isArray(v.transcript_options) ? v.transcript_options : [];
  const worse = keys.map(k => options.find(opt => String(opt?.key || "") === String(k))).filter(Boolean);
  const lines = worse.map(opt => "• " + _transcriptOptionLabel(opt));
  const tip = ["預設顯示 MANE 轉錄本（In-house ACMG 也以此評估）；同一基因的其他轉錄本 consequence 更嚴重：",
               ...lines, "可用 HGVS 旁的 ▾ 切換查看。"].join("\n");
  return `<span class="badge badge-alt-transcript" title="${escapeAttr(tip)}">替代轉錄本更嚴重</span>`;
}

// Top-of-card chip row: TRANSCRIPT_TYPE / CALLERS / panel/ROH/blacklist
// hits / LOFTEE HC / GIAB strata. Empty-string entries are filtered out so
// the row hides itself when nothing is worth showing.
function renderVariantBadges(v, id) {
  const chips = [];
  if (v.somatic) chips.push('<span class="badge badge-somatic">Somatic pipeline</span>');
  if (v.transcript_type) {
    const cls = "badge-tx badge-" + v.transcript_type.toLowerCase().replace(/_/g, "-");
    chips.push(`<span class="badge ${cls}" title="Transcript type">${escapeHtml(v.transcript_type)}</span>`);
  }
  if (v.callers) {
    const cls = v.callers === "DV+HC" ? "badge-callers-both"
              : v.callers === "DV"    ? "badge-callers-dv"
              : v.callers === "HC"    ? "badge-callers-hc"
              :                          "badge-callers";
    chips.push(`<span class="badge ${cls}" title="Variant callers">${escapeHtml(v.callers)}</span>`);
  }
  if (v.flank_rescue) {
    chips.push(`<span class="badge badge-flank-rescue" title="flank rescue（Research-only）：二級只在 capture BED 內呼叫變異；這個 ClinVar P/LP 位點在 target 外 100 bp 內，由三級以 HaplotypeCaller＋DeepVariant 在此位置重新呼叫。只在 ClinVar P/LP 位點呼叫，target 旁的其他變異不會列出。target 邊緣深度較低，請以 IGV 確認">flank rescue</span>`);
  }
  if (v.haploid_het) {
    const callers = String(v.haploid_het_callers || "").replace(/,/g, "+");
    const label = callers ? `Haploid het · ${callers}` : "Haploid het";
    chips.push(`<span class="badge badge-haploid-het" title="男性 chrX 非 PAR 原始 heterozygous call；可能是比對假象、體細胞嵌合或 47,XXY，請核對 VAF、位置與 IGV">⚠ ${escapeHtml(label)}</span>`);
  }
  const altBadge = renderAltTranscriptBadge(v, id);
  if (altBadge) chips.push(altBadge);
  if (v.in_panel)     chips.push(`<span class="badge badge-panel"     title="Gene is in the requested panel">In panel</span>`);
  if (v.in_roh)       chips.push(`<span class="badge badge-roh"       title="Variant falls inside an ROH region">In ROH</span>`);
  if (v.in_blacklist) chips.push(`<span class="badge badge-blacklist" title="Variant or gene flagged on the QC blacklist">⚠ Blacklist</span>`);
  if (v.loftee_hc === "HC") {
    chips.push(`<span class="badge badge-loftee-hc" title="LOFTEE high-confidence LoF">LOFTEE HC</span>`);
  }
  if (v.strand_bias_status === "pass") {
    chips.push(`<span class="badge badge-strand-pass" title="${escapeAttr(`Strand bias PASS; ${v.strand_bias_threshold || ""}`)}">Strand bias PASS</span>`);
  } else if (v.strand_bias_status === "warn") {
    const detail = v.strand_bias_raw || [
      v.strand_bias_fs != null ? `FS=${v.strand_bias_fs}` : "",
      v.strand_bias_sor != null ? `SOR=${v.strand_bias_sor}` : "",
    ].filter(Boolean).join(", ");
    chips.push(`<span class="badge badge-strand-alert" title="${escapeAttr(`${detail || "Strand bias warning"}; ${v.strand_bias_threshold || ""}`)}">Strand bias WARN</span>`);
  } else if (v.strand_bias_status === "manual") {
    chips.push(`<span class="badge badge-strand-alert" title="無 FS/SOR（常見於 DeepVariant-only 位點）；需 IGV／人工複核">Strand bias MANUAL</span>`);
  }
  if (v.low_alt_support) {
    chips.push(`<span class="badge badge-alt-support" title="${escapeAttr(`ALT AD ${v.alt_depth ?? "?"} < 10；建議 IGV 複核，必要時 Sanger 確認`)}">Low ALT support</span>`);
  }
  if (v.inhouse_common) {
    chips.push(`<span class="badge badge-inhouse-common" title="${escapeAttr(_inhouseCommonTip(v))}">院內常見</span>`);
  }
  if (Number(v.observed_count) > 0) {
    chips.push(`<button type="button" class="badge badge-observed js-observed-open" data-id="${escapeAttr(id)}">Observed (${Number(v.observed_count)})</button>`);
  }
  // GIAB genome-stratification flags — difficult regions where short-read
  // calls are less reliable (homopolymers, repeats, segdups, ...). One
  // amber badge per label so reviewers treat the call with care.
  for (const label of (v.giab_strata || [])) {
    const meta = GIAB_STRATA_DISPLAY[label] || { display: label, tip: "GIAB difficult region" };
    chips.push(`<span class="badge badge-giab" title="${escapeAttr(meta.tip)}">${escapeHtml(meta.display)}</span>`);
  }
  // Right-aligned "搜尋同基因" — lists every SNV/Indel + CNV/SV that
  // touches this gene. Mainly for spotting compound-het / mixed-mode
  // hits when the AR diagnosis is on the table.
  const sameGeneBtn = v.gene_symbol
    ? `<button class="same-gene-btn" data-gene="${escapeAttr(v.gene_symbol)}" type="button" title="列出此基因的所有 SNV/Indel + CNV/SV 變異">搜尋同基因</button>`
    : "";
  if (!chips.length && !sameGeneBtn) return "";
  return `<div class="variant-badges">
    <span class="variant-badges-chips">${chips.join("")}</span>
    ${sameGeneBtn}
  </div>`;
}

// ---- Structured ACMG editor + separate observed-case modal -------

let _acmgCatalog = null;
let _acmgEditor = null;

async function ensureAcmgCatalog() {
  if (!_acmgCatalog) _acmgCatalog = await apiFetch("/acmg/catalog");
  return _acmgCatalog;
}

function parseAcmgCriteriaText(raw, catalog) {
  const defaults = Object.fromEntries(
    (catalog?.criteria || []).map(item => [item.code, item.default_strength]),
  );
  const criteria = {};
  const unknown = [];
  String(raw || "").split(/[,|;\s]+/).filter(Boolean).forEach(token => {
    const match = token.match(/^(PVS1|PS[1-4]|PM[1-6]|PP[1-5]|BA1|BS[1-4]|BP[1-7])(?:[_-](supporting|moderate|strong|very[_-]?strong|stand[_-]?alone))?$/i);
    if (!match) {
      unknown.push(token);
      return;
    }
    const code = match[1].toUpperCase();
    let strength = (match[2] || defaults[code] || "supporting").toLowerCase().replaceAll("-", "_");
    strength = strength.replace("verystrong", "very_strong").replace("standalone", "stand_alone");
    criteria[code] = { enabled: true, strength };
  });
  return { criteria, unknown };
}

function sourceCriteria(source, catalog) {
  const structured = source?.apply_criteria || source?.reusable_criteria || source?.criteria;
  if (structured && typeof structured === "object") {
    return {
      criteria: Object.fromEntries(
        Object.entries(structured).map(([code, evidence]) => [
          code, { ...evidence },
        ]),
      ),
      unknown: [],
    };
  }
  return parseAcmgCriteriaText(source?.criteria_text || "", catalog);
}

function formatAcmgCriteriaSummary(source, catalog) {
  const fromText = parseAcmgCriteriaText(source?.criteria_text || "", catalog);
  const structured = source?.criteria;
  const criteria = Object.keys(fromText.criteria).length
    ? fromText.criteria
    : (structured && typeof structured === "object" ? structured : {});
  const strengthLabels = Object.fromEntries(
    (catalog?.strengths || []).map(item => [item.value, item.label]),
  );
  const tokens = Object.entries(criteria)
    .filter(([, evidence]) => evidence?.enabled)
    .map(([code, evidence]) => {
      const strength = String(evidence?.strength || "supporting");
      const label = String(strengthLabels[strength] || strength)
        .trim()
        .replace(/[\s-]+/g, "_");
      return `${code}_${label}`;
    });
  tokens.push(...fromText.unknown);
  return tokens.join(",") || "無 criteria";
}

function calculateAcmgPreview(criteria) {
  const points = { supporting: 1, moderate: 2, strong: 4, very_strong: 8, stand_alone: 8 };
  let score = 0;
  let pathogenic = false;
  let benign = false;
  Object.entries(criteria || {}).forEach(([code, evidence]) => {
    if (!evidence?.enabled) return;
    const value = points[evidence.strength] ?? 0;
    if (/^(BA|BS|BP)/.test(code)) {
      score -= value;
      benign = true;
    } else {
      score += value;
      pathogenic = true;
    }
  });
  const classification = score >= 10 ? "Pathogenic"
    : score >= 6 ? "Likely pathogenic"
    : score >= 0 ? "Uncertain significance"
    : score >= -6 ? "Likely benign"
    : "Benign";
  const variantScore = Math.round(((Math.max(-10, Math.min(10, score)) + 10) / 20) * 100);
  return { score, classification, variantScore, conflict: pathogenic && benign };
}

function formatAcmgDateTime(value) {
  if (!value) return "";
  const date = new Date(value);
  return Number.isNaN(date.getTime()) ? String(value) : date.toLocaleString();
}

// What the Manual card shows.  With this case's own judgement ("sample") it
// is that judgement, applied in full.  Otherwise ("global") it is the part of
// the latest judgement from another case that carries over: case/family
// criteria (PS2, PP1, PP4, …) are left out, the same as the classification the
// card and report use, and the other case's full call is shown below it.
function acmgManualSource(snapshot, current) {
  const audit = item => ({
    reviewer_username: item?.reviewer_username || "",
    source_sample_id: item?.source_sample_id || "",
    created_at: item?.created_at || "",
  });
  if (snapshot && (snapshot.classification || snapshot.criteria || snapshot.criteria_text)) {
    const newer = current && current.revision_id && current.revision_id !== snapshot.revision_id
      && String(current.created_at || "") > String(snapshot.created_at || "")
      ? current : null;
    return {
      scope: "sample",
      classification: snapshot.classification || "",
      score: snapshot.score,
      vus_subclass: snapshot.vus_subclass,
      criteria: snapshot.criteria,
      criteria_text: snapshot.criteria_text || "",
      apply_criteria: snapshot.criteria,
      ...audit(snapshot),
      newer,
    };
  }
  if (!current) return {};
  const reusable = current.reusable_criteria || {};
  const hasReusable = Object.values(reusable).some(ev => ev?.enabled);
  const full = current.criteria || {};
  const excluded = Object.keys(full).filter(code => full[code]?.enabled && !reusable[code]);
  return {
    scope: "global",
    classification: hasReusable ? current.reusable_classification || "" : "",
    score: hasReusable ? current.reusable_score : "",
    vus_subclass: current.reusable_vus_subclass,
    criteria: reusable,
    criteria_text: hasReusable ? current.reusable_criteria_text || "" : "",
    apply_criteria: reusable,
    ...audit(current),
    full: excluded.length ? current : null,
    excluded,
    has_reusable: hasReusable,
  };
}

function renderAcmgSourceSummaries() {
  const host = document.getElementById("acmg-source-summaries");
  if (!host || !_acmgEditor) return;
  const items = [
    ["manual", "Manual"],
    ...(_acmgEditor.sources.erepo ? [["erepo", "ERepo"]] : []),
    ["inhouse", "In-house"],
    ["genebe", "GeneBe"],
  ];
  host.classList.toggle("has-erepo", !!_acmgEditor.sources.erepo);
  host.innerHTML = items.map(([key, label]) => {
    const source = _acmgEditor.sources[key] || {};
    const parsed = sourceCriteria(source, _acmgCatalog);
    const canApply = Object.keys(parsed.criteria).length > 0
      || (key !== "erepo" && !!source.classification);
    const manualWho = item => [
      item.reviewer_username ? `reviewer: ${item.reviewer_username}` : "",
      item.source_sample_id ? `case: ${item.source_sample_id}` : "",
      item.created_at ? formatAcmgDateTime(item.created_at) : "",
    ].filter(Boolean).join(" · ");
    const audit = key === "manual" && source.scope
      ? `${source.scope === "sample" ? "本個案的判讀" : "沿用其他個案的判讀"} · ${manualWho(source)}`
      : "";
    const applyNote = key === "manual" && source.scope === "global"
      ? (source.has_reusable
          ? "個案／家族資料（PS2、PM6、PP1、PP4、BS4、BP2、BP5）不帶入其他個案"
          : "原個案只有個案／家族資料的 criteria，沒有可沿用的部分")
      : key === "inhouse" && source.origin === "pipeline"
        ? "本個案尚未以平台規則重新計算，暫時顯示 pipeline 分類"
      : key === "erepo"
        ? "ClinGen VCEP experts 評估；括號分數由 criteria 推導。僅供對照，Apply 後仍須儲存才成為 manual 判讀"
        : "";
    const fullCall = item => `${acmgDisplayClassification(item.classification, item.score, item.vus_subclass) || "—"} (${item.score ?? "—"}) · ${formatAcmgCriteriaSummary({ criteria_text: item.criteria_text, criteria: item.criteria }, _acmgCatalog)}`;
    const reusableLine = key !== "manual" ? ""
      : source.scope === "global" && source.full
        ? `原個案完整判讀：${fullCall(source.full)}（不帶入 ${source.excluded.join("、")}）`
      : source.scope === "sample" && source.newer
        ? `其他個案之後的判讀（${manualWho(source.newer)}）可沿用部分：${fullCall({
            classification: source.newer.reusable_classification,
            score: source.newer.reusable_score,
            vus_subclass: source.newer.reusable_vus_subclass,
            criteria: source.newer.reusable_criteria,
            criteria_text: source.newer.reusable_criteria_text,
          })}`
      : "";
    const displayClass = acmgDisplayClassification(
      source.classification, source.score, source.vus_subclass,
    );
    const significanceClass = classifySignificance(displayClass) || "";
    const erepoAudit = key === "erepo"
      ? [
          source.panel ? `VCEP panel: ${source.panel}` : "",
          source.agreement ? `與 pipeline ACMG: ${source.agreement}` : "",
        ].filter(Boolean).join(" · ")
      : "";
    return `<div class="acmg-source-card">
      <div class="acmg-source-card-head">
        <strong>${label}</strong>
        <button type="button" class="btn btn-ghost acmg-apply-source" data-acmg-source="${key}" ${canApply ? "" : "disabled"}>Apply</button>
      </div>
      <div class="acmg-source-result"><span class="${significanceClass}">${escapeHtml(displayClass || "—")}${source.score !== null && source.score !== undefined && source.score !== "" ? ` (${escapeHtml(source.score)})` : ""}</span></div>
      <div class="acmg-source-criteria">${escapeHtml(formatAcmgCriteriaSummary(source, _acmgCatalog))}</div>
      ${audit ? `<div class="acmg-source-audit">${escapeHtml(audit)}</div>` : ""}
      ${erepoAudit ? `<div class="acmg-source-audit">${escapeHtml(erepoAudit)}</div>` : ""}
      ${reusableLine ? `<div class="acmg-source-audit">${escapeHtml(reusableLine)}</div>` : ""}
      ${applyNote ? `<div class="acmg-source-audit">${escapeHtml(applyNote)}</div>` : ""}
      ${parsed.unknown.length ? `<div class="acmg-retired-warning">無法辨識：${escapeHtml(parsed.unknown.join(", "))}</div>` : ""}
    </div>`;
  }).join("");
}

const ACMG_INHOUSE_STATUS = { met: "符合", not_met: "不符合", not_evaluated: "未評估" };

// In-house rule reasons for one criterion, shown under its description in the modal.
function _acmgInhouseReasonHtml(code) {
  const info = _acmgEditor?.inhouseEvidence;
  if (!info) return "";
  const items = (info.evidence || []).filter(ev => ev.code === code);
  if (!items.length) return "";
  const order = { met: 0, not_met: 1, not_evaluated: 2 };
  return items.sort((a, b) => (order[a.status] ?? 3) - (order[b.status] ?? 3)).map(ev => {
    const status = ACMG_INHOUSE_STATUS[ev.status] || ev.status || "";
    let head = `In-house：${status}`;
    if (ev.status === "met") {
      const meta = (_acmgCatalog?.strengths || []).find(x => x.value === ev.strength) || {};
      const pts = Number(ev.points);
      head += ` ${meta.label || ev.strength || ""}${Number.isFinite(pts) ? `（${pts > 0 ? "+" : ""}${pts}）` : ""}`;
    }
    return `<div class="acmg-inhouse-reason acmg-inhouse-${escapeAttr(ev.status || "")}"><b>${escapeHtml(head)}</b>`
      + `${ev.reason ? `：${escapeHtml(ev.reason)}` : ""}</div>`;
  }).join("");
}

function _acmgInhouseHeaderHtml() {
  const info = _acmgEditor?.inhouseEvidence;
  if (!info) return "";
  const notes = [];
  if (info.status === "stale") notes.push("這是舊版規則的已存結果，重算後可能不同");
  if (info.status === "on_demand") notes.push("這個點位不在 review 清單，理由是開啟時當場計算");
  if (info.vcep?.vcep) notes.push(`套用 ClinGen ${info.vcep.vcep}（${info.vcep.svi || ""}）規格`);
  if (info.clinvar_action === "adopt" && info.rank_classification
      && info.rank_classification !== info.classification) {
    const vcep = info.clinvar_source === "ClinGen VCEP";
    notes.push(`${vcep ? "分類與排序採用" : "排序改用（舊版規則）"} ${info.clinvar_source || "ClinVar"} 的 `
      + `${info.clinvar_category || info.rank_classification}${vcep ? "" : `（${info.clinvar_stars || 0}★）`}`);
  }
  if (info.clinvar_action === "overridden") {
    const flag = (info.flags || []).find(f => f.code === "clinvar_overridden");
    notes.push(flag?.message || "族群頻率超過 BA1，不採用 ClinVar");
  }
  return notes.length ? `<div class="acmg-inhouse-header">${notes.map(escapeHtml).join("；")}</div>` : "";
}

function renderAcmgCriteriaEditor() {
  const host = document.getElementById("acmg-criteria-list");
  if (!host || !_acmgEditor || !_acmgCatalog) return;
  const criteria = _acmgCatalog.criteria || [];
  const groups = _acmgCatalog.evidence_groups || [];
  const renderCriterion = item => {
    const evidence = _acmgEditor.criteria[item.code] || {
      enabled: false,
      strength: item.default_strength,
    };
    const strengthValues = item.code === "BA1"
      ? ["stand_alone", "supporting", "moderate", "strong", "very_strong"]
      : ["supporting", "moderate", "strong", "very_strong"];
    const options = strengthValues.map(value => {
      const meta = (_acmgCatalog.strengths || []).find(x => x.value === value) || {};
      const signedPoints = item.direction === "benign" ? -(meta.points || 0) : (meta.points || 0);
      return `<option value="${value}" ${evidence.strength === value ? "selected" : ""}>${escapeHtml(meta.label || value)} (${signedPoints > 0 ? "+" : ""}${signedPoints})</option>`;
    }).join("");
    const refs = (item.references || []).map(ref =>
      `<a href="${escapeAttr(ref.url)}" target="_blank" rel="noopener">${escapeHtml(ref.title)}</a>`
    ).join("");
    return `<div class="acmg-criterion ${item.direction} ${evidence.enabled ? "enabled" : ""}" data-code="${item.code}">
      <input class="acmg-criterion-enabled" type="checkbox" data-code="${item.code}" ${evidence.enabled ? "checked" : ""} aria-label="啟用 ${item.code}" />
      <span class="acmg-criterion-code">${item.code}</span>
      <select class="acmg-criterion-strength" data-code="${item.code}" ${evidence.enabled ? "" : "disabled"}>${options}</select>
      <div class="acmg-criterion-description">
        ${escapeHtml(item.description)}
        <div class="acmg-criterion-refs">${refs}</div>
        ${item.scope_note ? `<div class="acmg-case-scope">只套用目前個案：${escapeHtml(item.scope_note)}</div>` : ""}
        ${_acmgInhouseReasonHtml(item.code)}
        ${item.deprecated_warning ? `<div class="acmg-retired-warning">⚠ ${escapeHtml(item.deprecated_warning)}</div>` : ""}
      </div>
    </div>`;
  };
  const renderColumn = (direction, title) => {
    const groupHtml = groups.map(group => {
      const items = criteria
        .filter(item => item.direction === direction && item.evidence_group === group.value)
        .sort((a, b) => Number(a.evidence_order || 0) - Number(b.evidence_order || 0));
      if (!items.length) return "";
      return `<section class="acmg-evidence-group" data-evidence-group="${escapeAttr(group.value)}">
        <h4>${escapeHtml(group.label)}</h4>
        <div class="acmg-evidence-group-items">${items.map(renderCriterion).join("")}</div>
      </section>`;
    }).join("");
    return `<section class="acmg-criteria-column ${direction}">
      <h3>${escapeHtml(title)}</h3>
      ${groupHtml}
    </section>`;
  };
  host.innerHTML = _acmgInhouseHeaderHtml()
    + renderColumn("pathogenic", "Pathogenic criteria")
    + renderColumn("benign", "Benign criteria");
  updateAcmgPreview();
}

function updateAcmgPreview() {
  if (!_acmgEditor) return;
  const result = calculateAcmgPreview(_acmgEditor.criteria);
  const cls = document.getElementById("acmg-preview-class");
  const displayClass = acmgDisplayClassification(
    result.classification, result.score,
  );
  if (cls) {
    cls.textContent = displayClass;
    cls.className = classifySignificance(displayClass) || "";
  }
  const score = document.getElementById("acmg-preview-score");
  if (score) score.textContent = `ACMG points ${result.score}`;
  const variantScore = document.getElementById("acmg-preview-variant-score");
  if (variantScore) variantScore.textContent = `Variant score ${result.variantScore}`;
  document.getElementById("acmg-preview-conflict")?.classList.toggle("hidden", !result.conflict);
}

function currentSnvVariant(id) {
  return state.data?.variants?.[id] || state.snvSearchVariants?.[id] || null;
}

function captureAcmgCardOrigin(trigger) {
  const card = trigger?.closest?.(".variant-card");
  let zone = "other";
  if (card?.closest("#gene-search-modal")) zone = "gene-search";
  else if (card?.closest("#report-sections")) zone = "report";
  else if (card?.closest("#tier-tab-panels")) zone = "analysis-tier";
  else if (card?.closest("#category-sections")) zone = "analysis-other";
  const top = card?.getBoundingClientRect().top;
  return {
    zone,
    viewportTop: Number.isFinite(top) ? top : Math.min(160, window.innerHeight / 3),
  };
}

function findAcmgSavedCard(id, zone) {
  const selector = `.variant-card[data-variant-id="${CSS.escape(id)}"]`;
  const root = zone === "gene-search"
    ? document.getElementById("gene-search-modal")
    : zone === "report"
      ? document.getElementById("report-sections")
      : zone.startsWith("analysis")
        ? document.getElementById("category-sections")
        : document;
  return root?.querySelector(selector) || document.querySelector(selector);
}

function restoreAcmgSavedCard(id, origin, updatedTier) {
  requestAnimationFrame(() => {
    let target = findAcmgSavedCard(id, origin?.zone || "other");
    if (!target && TIER_ORDER.includes(updatedTier)) {
      activeTierTab = updatedTier;
      renderCandidateSections();
      target = findAcmgSavedCard(id, "analysis-tier");
    }
    if (!target) return;
    const blockBody = target.closest(".block-body");
    if (blockBody && !blockBody.classList.contains("open")) {
      blockBody.classList.add("open");
      blockBody.previousElementSibling?.classList.add("open");
      const block = blockBody.parentElement;
      if (block?.id) {
        block.dataset.wasOpen = "1";
        toggledBlocks.add(block.id);
      }
    }
    const savedViewportTop = Number(origin?.viewportTop);
    const originalTop = Number.isFinite(savedViewportTop) ? savedViewportTop : 160;
    const geneSearchScroller = target.closest("#gene-search-results");
    if (geneSearchScroller) {
      const scrollerTop = geneSearchScroller.getBoundingClientRect().top;
      const desiredRelativeTop = Math.max(8, Math.min(
        originalTop - scrollerTop,
        Math.max(8, geneSearchScroller.clientHeight - Math.min(target.offsetHeight, 260) - 8),
      ));
      const currentRelativeTop = target.getBoundingClientRect().top - scrollerTop;
      geneSearchScroller.scrollTop += currentRelativeTop - desiredRelativeTop;
    } else {
      const desiredTop = Math.max(12, Math.min(
        originalTop,
        Math.max(12, window.innerHeight - Math.min(target.offsetHeight, 260) - 12),
      ));
      const delta = target.getBoundingClientRect().top - desiredTop;
      window.scrollBy({ top: delta, behavior: "auto" });
    }
  });
}

async function openAcmgModal(id, trigger = null) {
  const variant = currentSnvVariant(id);
  if (!variant || !state.currentLIS) return;
  const origin = captureAcmgCardOrigin(trigger);
  const status = document.getElementById("acmg-modal-status");
  if (status) status.textContent = "載入中…";
  showModal("acmg-modal");
  try {
    const catalog = await ensureAcmgCatalog();
    const row = (state.index || []).find(item => item.LIS_ID === state.currentLIS);
    const sampleId = row?.sample_id || state.currentLIS;
    const detail = await apiFetch(
      `/samples/${encodeURIComponent(sampleId)}/variants/${encodeURIComponent(id)}/acmg`,
    ) || {};
    const sources = {
      manual: acmgManualSource(
        detail.sample_snapshot || variant.sample_acmg_snapshot || null,
        detail.manual_current || variant.manual_acmg_current || null,
      ),
      ...(variant.clingen_vcep_class || variant.clingen_vcep_criteria || variant.clingen_vcep_panel
        ? { erepo: {
            classification: variant.clingen_vcep_class || "",
            score: variant.clingen_vcep_score,
            criteria_text: variant.clingen_vcep_criteria || "",
            panel: variant.clingen_vcep_panel || "",
            agreement: variant.clingen_vcep_agreement || "",
          } }
        : {}),
      inhouse: {
        classification: variant.ACMG_classification || "",
        score: variant.ACMG_score,
        criteria_text: variant.ACMG_criteria || "",
        origin: variant.inhouse_acmg_source || "",
      },
      genebe: {
        classification: variant.genebe_acmg_class || "",
        score: variant.genebe_acmg_score,
        criteria_text: variant.genebe_acmg_criteria || "",
      },
    };
    const initial = detail.sample_snapshot
      || variant.sample_acmg_snapshot
      || {
        classification: variant.effective_acmg_class,
        score: variant.effective_acmg_score,
        criteria_text: variant.effective_acmg_criteria,
      };
    const parsed = sourceCriteria(initial, catalog);
    _acmgEditor = {
      id,
      sampleId,
      sources,
      criteria: parsed.criteria,
      origin,
      inhouseEvidence: detail.inhouse_evidence || null,
    };
    document.getElementById("acmg-modal-variant").textContent =
      `${displaySnvHgvs(variant, id)} · ${detail.genome_build || state.data?.genome_build || "hg38"} · ${id}`;
    renderAcmgSourceSummaries();
    renderAcmgCriteriaEditor();
    if (status) {
      status.textContent = parsed.unknown.length
        ? `目前有無法辨識的舊 criteria：${parsed.unknown.join(", ")}；儲存時只保留上方已啟用項目。`
        : "";
    }
  } catch (error) {
    if (status) status.textContent = `載入失敗：${error.message}`;
  }
}

function applyAcmgSource(key) {
  if (!_acmgEditor || !_acmgCatalog) return;
  const parsed = sourceCriteria(_acmgEditor.sources[key], _acmgCatalog);
  _acmgEditor.criteria = parsed.criteria;
  renderAcmgCriteriaEditor();
  const status = document.getElementById("acmg-modal-status");
  if (status) {
    status.textContent = parsed.unknown.length
      ? `已套用可辨識 criteria；略過：${parsed.unknown.join(", ")}`
      : `已套用 ${key === "inhouse" ? "in-house" : key === "erepo" ? "ClinGen ERepo" : key} criteria，尚未儲存。`;
  }
}

async function refreshAcmgSearchCard(id) {
  const modal = document.getElementById("gene-search-modal");
  if (!modal || modal.classList.contains("hidden")) return;
  if (modal.dataset.rankTool || modal.querySelector(".gene-search-card.prio-wide")) {
    // ACMG edits leave candidate and tool rankings fixed.
    const host = document.getElementById("gene-search-results");
    const variant = currentSnvVariant(id);
    if (!host || !variant) return;
    const scroll = host.scrollTop;
    const selector = `.variant-card[data-variant-id="${CSS.escape(id)}"]`;
    for (const card of host.querySelectorAll(selector)) {
      const index = Number(card.querySelector(".card-idx")?.textContent.slice(1));
      const updated = renderVariantCard(variant, id, "candidate", { index, diseaseCheckbox: true });
      card.replaceWith(updated);
    }
    host.scrollTop = scroll;
    return;
  }
  const input = document.getElementById("gene-search-modal-input");
  if (input?.value) await renderGeneSearchResults(input.dataset.kind || "snv", input.value);
}

async function saveAcmgEditor() {
  if (!_acmgEditor) return;
  const editedId = _acmgEditor.id;
  const origin = _acmgEditor.origin;
  const buttons = Array.from(document.querySelectorAll(".js-acmg-save"));
  const status = document.getElementById("acmg-modal-status");
  buttons.forEach(button => { button.disabled = true; });
  if (status) status.textContent = "儲存並重新計算中…";
  try {
    const flushed = await flushPendingSave();
    if (!flushed) throw new Error("尚有其他個案編輯無法完成儲存");
    const result = await apiPut(
      `/samples/${encodeURIComponent(_acmgEditor.sampleId)}/variants/${encodeURIComponent(_acmgEditor.id)}/acmg`,
      { criteria: _acmgEditor.criteria },
    );
    const saved = result.saved || {};
    state.reports.edits ||= {};
    state.reports.edits[_acmgEditor.id] ||= {};
    Object.assign(state.reports.edits[_acmgEditor.id], {
      manual_acmg: saved,
      ACMG_classification: saved.classification,
      ACMG_score: saved.score,
      ACMG_criteria: saved.criteria_text,
    });
    if (_reportBase) {
      _reportBase.edits ||= {};
      _reportBase.edits[_acmgEditor.id] = JSON.parse(JSON.stringify(state.reports.edits[_acmgEditor.id]));
    }
    if (result.variant) {
      result.variant = _withToolScores(result.variant, _acmgEditor.id);
      state.data.variants[_acmgEditor.id] = result.variant;
      if (state.snvSearchVariants?.[_acmgEditor.id]) {
        state.snvSearchVariants[_acmgEditor.id] = result.variant;
      }
    } else {
      const existing = currentSnvVariant(_acmgEditor.id);
      if (existing) {
        existing.sample_acmg_snapshot = saved;
        existing.manual_acmg_current = saved;
        existing.effective_acmg_source = "manual";
        existing.effective_acmg_scope = "sample";
        existing.effective_acmg_class = saved.classification;
        existing.effective_acmg_score = saved.score;
        existing.effective_acmg_criteria = saved.criteria_text;
        existing.effective_acmg_vus_subclass = saved.vus_subclass
          || vusSubclassForScore(saved.classification, saved.score);
        // ranking (geno_score / total_score) stays fixed; manual changes the shown class only
        if (!["1A", "1B"].includes(existing.tier)) {
          existing.tier = Number(saved.score) >= 4 || existing.predicted_suspect_non_acmg
            ? "1C" : "2";
        }
      }
    }
    Object.entries(result.categories || {}).forEach(([key, ids]) => {
      state.data.categories[key] = ids;
    });
    state.dirty = false;
    _lastSavedAt = new Date();
    const updatedTier = result.variant?.tier || currentSnvVariant(editedId)?.tier || "";
    if (origin?.zone === "analysis-tier" && TIER_ORDER.includes(updatedTier)) {
      activeTierTab = updatedTier;
    }
    hideModal("acmg-modal");
    _acmgEditor = null;
    renderAll();
    await refreshAcmgSearchCard(editedId);
    restoreAcmgSavedCard(editedId, origin, updatedTier);
    updateSaveHint();
  } catch (error) {
    if (status) status.textContent = `儲存失敗：${error.message}`;
  } finally {
    buttons.forEach(button => { button.disabled = false; });
  }
}

async function openObservedModal(id) {
  if (!state.currentLIS) return;
  const row = (state.index || []).find(item => item.LIS_ID === state.currentLIS);
  const sampleId = row?.sample_id || state.currentLIS;
  const variant = currentSnvVariant(id);
  document.getElementById("observed-modal-variant").textContent =
    `${variant ? displaySnvHgvs(variant, id) : id} · ${id}`;
  const host = document.getElementById("observed-case-list");
  host.innerHTML = `<p class="muted">載入中…</p>`;
  showModal("observed-modal");
  try {
    const result = await apiFetch(
      `/samples/${encodeURIComponent(sampleId)}/variants/${encodeURIComponent(id)}/observed`,
    ) || { cases: [], count: 0 };
    if (variant) variant.observed_count = result.count;
    document.querySelectorAll(
      `.js-observed-open[data-id="${CSS.escape(id)}"]`,
    ).forEach(badge => {
      if (result.count > 0) badge.textContent = `Observed (${result.count})`;
      else badge.remove();
    });
    const cases = result.cases || [];
    host.innerHTML = cases.length
      ? `<table class="observed-table">
          <thead><tr><th>Sample ID</th><th>Status</th><th>Reviewer</th><th>Updated</th></tr></thead>
          <tbody>${cases.map(item => `<tr>
            <td>${escapeHtml(item.sample_id)}</td>
            <td class="observed-status">${escapeHtml(item.status_label)}</td>
            <td>${escapeHtml(item.reviewer_username || "—")}</td>
            <td>${escapeHtml(formatAcmgDateTime(item.updated_at) || "—")}</td>
          </tr>`).join("")}</tbody>
        </table>`
      : `<p class="muted">目前沒有其他仍標記為 Causative 或 Other 的個案。</p>`;
  } catch (error) {
    host.innerHTML = `<p class="muted">載入失敗：${escapeHtml(error.message)}</p>`;
  }
}

// "trans / cis / unphased" — show phase group too when present so the
// user can see which co-segregating variants share the same haplotype.
// VEP EXON/INTRON come through as "current/total" (e.g. "6/10"); show
// whichever the variant falls in, "—" when both are blank.

// Consequence cell — VEP joins multiple SO terms with "&"
// (e.g. "missense_variant&splice_region_variant"). Show only the
// first term by default + a tiny ▾ button to expand the rest;
// reviewers don't usually need to see every joined consequence and
// the column is narrow.
function _renderConsequenceCell(raw) {
  const s = (raw || "").toString().trim();
  if (!s) return "—";
  const parts = s.split("&").map(p => p.trim()).filter(Boolean);
  if (parts.length <= 1) return escapeHtml(s);
  const first = parts[0];
  const rest  = parts.slice(1).join(" & ");
  return `<span class="consequence-multi">
    <span class="consequence-first">${escapeHtml(first)}</span>
    <button class="consequence-toggle" type="button" title="展開其餘 ${parts.length - 1} 個 consequence">▾</button>
    <span class="consequence-rest hidden"> &amp; ${escapeHtml(rest)}</span>
  </span>`;
}

// Show actionable SNV/GBA1 warnings inside the SNV card. Missing GBA1
// specialized caller data is only a coverage status, not a global warning.
function _renderSnvTsvErrorBanner() {
  renderSpecializedSummary();
  const card = document.getElementById("card-snv");
  if (!card) return;
  const existing = card.querySelector(".snv-tsv-error");
  const gba = state.data?.gba;
  const gbaWarnings = gba?.status === "not_available" ? [] : (gba?.warnings || []);
  const msg = [state.data?.snv_tsv_error || "", ...gbaWarnings].filter(Boolean).join("；").trim();
  if (!msg) {
    if (existing) existing.remove();
    return;
  }
  if (existing) { existing.textContent = msg; return; }
  const banner = document.createElement("div");
  banner.className = "snv-tsv-error";
  banner.innerHTML = `<strong>⚠ ${escapeHtml(msg)}</strong>
    <div class="muted" style="margin-top:4px">reviewer 編輯狀態已保留；重跑後直接 reload 即可。</div>`;
  card.insertBefore(banner, card.firstChild);
}

function fmtExonIntron(v) {
  const cleanRank = value => {
    const text = String(value || "").trim();
    return ["", ".", "-", "NA", "N/A"].includes(text.toUpperCase()) ? "" : text;
  };
  const e = cleanRank(v.exon);
  if (e) return `exon ${e}`;
  const i = cleanRank(v.intron);
  if (i) return `intron ${i}`;
  return "—";
}

function fmtPhase(v) {
  if (v.gba?.kind === "haplotype") return "Caller-phased haplotype";
  const result = (v.phase_result || "").trim();
  const group  = (v.phase_group  || "").trim();
  if (!result && !group) return "—";
  if (!result) return group;
  if (!group)  return result;
  return `${result} <span class="muted">(PG=${escapeHtml(group)})</span>`;
}

// Inline <details> block listing transcript annotations carried by the
// grouped TSV rows (new pipeline) or legacy MANE_ALL payload.
function renderManeAll(v, id) {
  const optionRows = Array.isArray(v.transcript_options) && v.transcript_options.length
    ? v.transcript_options
    : [];
  const rows = optionRows.length
    ? optionRows
    : (Array.isArray(v.MANE_ALL) ? v.MANE_ALL : []);
  if (!rows.length) return "";
  const selectedKey = String(_selectedTranscriptOption(v, id)?.key || "");
  const cells = rows.map(r => {
    const key = String(r?.key || "");
    const selectable = !!(optionRows.length && id && key);
    const selected = selectable && key === selectedKey;
    const rowAttrs = selectable
      ? ` class="transcript-option-row${selected ? " is-selected" : ""}" data-id="${escapeAttr(id)}" data-transcript-key="${escapeAttr(key)}" role="button" tabindex="0" aria-pressed="${selected ? "true" : "false"}" title="${selected ? "目前卡片與報告使用的 transcript" : "切換卡片與報告使用的 transcript"}"`
      : "";
    return `
    <tr${rowAttrs}>
      <td><span class="badge badge-${(r.transcript_type || "").toLowerCase().replace(/_/g, "-")}">${escapeHtml(r.transcript_type || "")}</span>${selected ? '<span class="transcript-current-label">目前顯示</span>' : ""}</td>
      <td class="mane-tx">${escapeHtml(_maneDisplayTranscript(r))}</td>
      <td>${escapeHtml(_maneDisplayHgvs(r, "HGVS_C") || _maneDisplayHgvs(r, "hgvs_c"))}</td>
      <td>${escapeHtml(_maneDisplayHgvs(r, "HGVS_P") || _maneDisplayHgvs(r, "hgvs_p"))}</td>
      <td>${escapeHtml(r.Consequence || r.consequence || "")}</td>
    </tr>`;
  }).join("");
  return `
    <details class="mane-all">
      <summary>Transcripts (${rows.length})${optionRows.length > 1 ? '<span class="transcript-table-hint">點選列可切換顯示</span>' : ""}</summary>
      <table class="mane-table">
        <thead><tr><th>Type</th><th>Transcript</th><th>HGVS.c</th><th>HGVS.p</th><th>Consequence</th></tr></thead>
        <tbody>${cells}</tbody>
      </table>
    </details>`;
}

// Manual variant cards live in state.reports.manual_variants instead of
// state.data.variants — they have no upstream call, just three free-text
// fields the user fills in (typically for CNVs that the SNV pipeline
// doesn't touch). Sync targets:
//   position → Causative_variant or Other_variant cell in xlsx
//   disease  → appended into the Disease cell
//   comment  → kept on the report JSON only (helps the user, not exported)
function renderManualVariantCard(m) {
  const card = document.createElement("div");
  card.className = "variant-card variant-card-manual";
  card.dataset.mid = m.id;
  const pos = m.position || "";
  card.innerHTML = `
    <div class="manual-row manual-row-pos">
      <input class="manual-position" data-mid="${escapeAttr(m.id)}"
             placeholder="點位（如 chr2:123456-654321 del）"
             value="${escapeAttr(pos)}" />
      <button class="btn-copy" data-copy="${escapeAttr(pos)}" title="複製點位">${COPY_ICON_SVG}</button>
      <a class="btn-link" href="https://www.deciphergenomics.org/" target="_blank" rel="noopener">Decipher</a>
      <button class="btn-remove-manual" data-mid="${escapeAttr(m.id)}" title="刪除這個 variant" type="button">×</button>
    </div>
    <div class="manual-row">
      <label>Comment:
        <input class="manual-comment" data-mid="${escapeAttr(m.id)}"
               placeholder="備註"
               value="${escapeAttr(m.comment || "")}" />
      </label>
    </div>
    <div class="manual-row">
      <label>Disease:
        <input class="manual-disease" data-mid="${escapeAttr(m.id)}"
               placeholder="疾病名稱（可包含遺傳模式 e.g. (AD)）"
               value="${escapeAttr(m.disease || "")}" />
      </label>
    </div>
  `;
  return card;
}

function addManualVariant(status) {
  if (!Array.isArray(state.reports.manual_variants)) state.reports.manual_variants = [];
  const id = "m_" + Date.now() + "_" + Math.floor(Math.random() * 1e6);
  state.reports.manual_variants.push({
    id, status, position: "", comment: "", disease: "",
  });
  state.dirty = true;
  renderAll();
}

function removeManualVariant(mid) {
  if (!Array.isArray(state.reports.manual_variants)) return;
  state.reports.manual_variants = state.reports.manual_variants.filter(m => m.id !== mid);
  state.dirty = true;
  renderAll();
}

function updateManualVariant(mid, field, value) {
  const m = (state.reports.manual_variants || []).find(x => x.id === mid);
  if (!m) return;
  m[field] = value;
  state.dirty = true;
}

function diseaseAssociationSummary(a) {
  if (!a) return "";
  const name = a.display_name || "";
  const mim = a.phenotype_mim ? ` (${a.phenotype_mim})` : "";
  const inh = a.inheritance ? `(${a.inheritance})` : "";
  return `${name}${mim}${inh}`.trim();
}

function diseaseAssociationDetail(a) {
  if (!a) return "";
  if (a.detail) return String(a.detail);
  const lines = [diseaseAssociationSummary(a)].filter(Boolean);
  const evidence = Array.isArray(a.evidence) ? a.evidence.filter(Boolean) : [];
  const sources = Array.isArray(a.sources) ? a.sources.filter(Boolean) : [];
  if (evidence.length) lines.push(`來源：${evidence.join("；")}`);
  else if (sources.length) lines.push(`來源：${sources.join("；")}`);
  if (a.mondo_id) lines.push(`MONDO：${a.mondo_id}`);
  return lines.join("\n");
}

function diseaseSourceBadges(a, excludedLabels = []) {
  const labels = Array.isArray(a?.evidence) && a.evidence.length
    ? a.evidence
    : (Array.isArray(a?.sources) ? a.sources : []);
  const excluded = new Set(excludedLabels.map(label => String(label).toLowerCase()));
  return labels.filter(Boolean)
    .filter(label => !excluded.has(String(label).toLowerCase()))
    .slice(0, 3)
    .map(label => `<span class="disease-source-badge">${escapeHtml(label)}</span>`)
    .join("");
}

function hasOmimDescriptionText(a, d) {
  if (a && Object.prototype.hasOwnProperty.call(a, "needs_description")) {
    return !a.needs_description;
  }
  return String(d || "").split("\n").some((line, idx) => idx > 0 && line.trim());
}

// "*" = OMIM detail missing. It links to the phenotype entry (or the gene
// entry when the disease has no phenotype MIM) so the reviewer can press
// Capture there with the NGS OMIM Capture extension.
function omimMissingStar(phenotypeMim, v) {
  const geneMim = String((v && v.OMIM_id) || "").split(".")[0].trim();
  const mim = /^\d{6}$/.test(String(phenotypeMim || "")) ? phenotypeMim
    : (/^\d{6}$/.test(geneMim) ? geneMim : "");
  if (!mim) {
    return `<span class="disease-needs-description-star" aria-label="OMIM description missing">*</span>`;
  }
  const target = mim === phenotypeMim ? "疾病" : "基因";
  return `<a class="disease-needs-description-star" href="https://omim.org/entry/${mim}" target="_blank" rel="noopener" title="OMIM 說明待補：開啟 OMIM ${target}頁 ${mim}，用 NGS OMIM Capture 擴充功能擷取" aria-label="OMIM description missing; open OMIM ${mim}">*</a>`;
}

const OMIM_NO_RELATIONSHIPS_TEXT = "OMIM 頁面沒有 Gene-Phenotype Relationships";
const OMIM_NO_RELATIONSHIPS_HTML = `<div class="omim-no-relationships">${OMIM_NO_RELATIONSHIPS_TEXT}</div>`;

function renderDiseaseList(v, id, withCheckbox) {
  const rows = [];
  const resolvedPicks = resolveDiseasePicks(id, v);
  const pickedSlots = new Set(resolvedPicks.matched.map(m => m.slot));
  const pickAttrs = (idx, fallbackText) => {
    const text = (v && v[`Disease${idx}`]) || fallbackText || "";
    return `data-pick-key="${escapeAttr(diseasePickKey(text))}" data-pick-label="${escapeAttr(_diseaseFirstLine(text))}"`;
  };
  const associations = Array.isArray(v.disease_associations) ? v.disease_associations : null;

  if (associations && associations.length) {
    const orderedAssociations = associations
      .map((association, originalIndex) => ({ association, originalIndex }))
      .sort((left, right) => {
        const leftSupplemental = left.association?.source_kind === "omim" ? 0 : 1;
        const rightSupplemental = right.association?.source_kind === "omim" ? 0 : 1;
        return leftSupplemental - rightSupplemental || left.originalIndex - right.originalIndex;
      })
      .map(({ association }) => association);
    let supplementalStarted = false;
    for (const a of orderedAssociations) {
      const d = diseaseAssociationDetail(a);
      if (!d || d === "NA") continue;
      const summary = (diseaseAssociationSummary(a) || String(d).split("\n")[0] || "").slice(0, 120);
      const idx = Number(a.omim_slot || 0);
      const canPick = Boolean(idx && a.source_kind === "omim");
      const checked = canPick && pickedSlots.has(idx) ? "checked" : "";
      const checkbox = withCheckbox && canPick
        ? `<input type="checkbox" class="disease-pick" data-id="${escapeAttr(id)}" data-idx="${idx}" ${pickAttrs(idx, d)} ${checked} title="報告要發這個疾病" />`
        : "";
      const needsDescription = a.source_kind === "omim" && !hasOmimDescriptionText(a, d);
      const star = needsDescription ? omimMissingStar(a.phenotype_mim || _diseasePhenotypeMim(d), v) : "";
      const isOmim = a.source_kind === "omim";
      const badges = diseaseSourceBadges(a, isOmim ? ["OMIM"] : []);
      const isFirstSupplemental = !isOmim && !supplementalStarted;
      if (!isOmim) supplementalStarted = true;
      const extraClass = isOmim
        ? " disease-row-omim"
        : ` disease-row-supplemental${isFirstSupplemental ? " disease-row-supplemental-first" : ""}`;
      rows.push(`
        <details class="disease-row${extraClass}">
          <summary>${checkbox}<span class="disease-summary-text">${escapeHtml(summary)}${star}</span><span class="disease-source-badges">${badges}</span></summary>
          <div class="disease-detail">${escapeHtml(String(d))}<button type="button" class="disease-collapse">▴ 收合</button></div>
        </details>`);
    }
  } else {
    for (let i = 1; i <= OMIM_DISEASE_SLOT_COUNT; i++) {
      const d = v[`Disease${i}`];
      if (!d || d === "NA") continue;
      const summary = (String(d).split("\n")[0] || "").slice(0, 120);
      const checked = pickedSlots.has(i) ? "checked" : "";
      const checkbox = withCheckbox
        ? `<input type="checkbox" class="disease-pick" data-id="${escapeAttr(id)}" data-idx="${i}" ${pickAttrs(i, d)} ${checked} title="報告要發這個疾病" />`
        : "";
      const star = hasOmimDescriptionText(null, d) ? "" : omimMissingStar(_diseasePhenotypeMim(d), v);
      rows.push(`
        <details class="disease-row disease-row-omim">
          <summary>${checkbox}<span class="disease-summary-text">${escapeHtml(summary)}${star}</span></summary>
          <div class="disease-detail">${escapeHtml(String(d))}<button type="button" class="disease-collapse">▴ 收合</button></div>
        </details>`);
    }
  }
  // Ticked diseases that no longer exist in the current OMIM rows keep their
  // snapshot label so the report still names what the reviewer chose.
  for (const u of resolvedPicks.unmatched) {
    const label = u.label || u.key;
    const checkbox = withCheckbox
      ? `<input type="checkbox" class="disease-pick" data-id="${escapeAttr(id)}" data-idx="" data-pick-key="${escapeAttr(u.key)}" data-pick-label="${escapeAttr(u.label)}" checked title="報告要發這個疾病" />`
      : "";
    rows.push(`
        <div class="disease-row disease-row-omim disease-row-stale-pick">
          <div class="disease-stale-pick-summary">${checkbox}<span class="disease-summary-text">${escapeHtml(label)}</span><span class="disease-stale-pick-note">目前 OMIM 清單已無此疾病，報告沿用勾選時的名稱</span></div>
        </div>`);
  }
  // The gene's OMIM page has no Gene-Phenotype Relationships table (OMIM
  // lists no disease for it); say so where the OMIM diseases would be.
  if (v && v.OMIM_no_relationships) rows.unshift(OMIM_NO_RELATIONSHIPS_HTML);
  if (!rows.length) return "";
  return `<div class="disease-list">${rows.join("")}</div>`;
}

// ---------- Render: sections ---------------------------------------

const SECONDARY_PANEL_DEFS = [
  { key: "acmg_sf",            title: "ACMG SF" },
  { key: "hereditary_cancer",  title: "遺傳癌症 v2.0" },
  { key: "stroke",             title: "中風相關基因" },
  { key: "carrier",            title: "Carrier screening" },
];

const REPORT_SECTION_DEFS = [
  { el: "sec-causative", title: "Causative variants", match: id => getStatus(id) === "1", dropdown: "candidate", defaultOpen: true, diseaseCheckbox: true, manualStatus: "1" },
  { el: "sec-other",     title: "Other variants",     match: id => getStatus(id) === "2", dropdown: "candidate", defaultOpen: true, diseaseCheckbox: true, manualStatus: "2" },
  { el: "sec-candidate", title: "Candidate variants", match: id => _statusHas(getStatus(id), "C"), dropdown: "candidate", defaultOpen: true, diseaseCheckbox: true, manualStatus: "C" },
  // ACMG SF / health-screening panels / PharmCat all live inside the
  // Secondary findings collapsible group in the HTML; they render
  // the same way as before, just nested in a different container.
  ...SECONDARY_PANEL_DEFS.map(def => ({
    el: `sec-${def.key.replace(/_/g, "-")}`,
    title: def.title,
    category: def.key,
    dropdown: "panel",
    defaultOpen: def.key === "acmg_sf",
    diseaseCheckbox: true,
  })),
];

// Tier sections per 三級輸出計畫.md §2.3. Backend categorises each variant
// into 1A / 1B / 2 / 3 / 4 / 5 based on ClinVar / LOFTEE / ACMG points.
const CANDIDATE_SECTION_DEFS = [
  { el: "cat-tier-1a", title: "1A — ClinVar P/LP ≥ 1★",        category: "1A", dropdown: "candidate", tier: "1A", defaultOpen: true },
  { el: "cat-tier-1b", title: "1B — Frameshift / Nonsense (LOFTEE HC)", category: "1B", dropdown: "candidate", tier: "1B", defaultOpen: true },
  { el: "cat-tier-1c", title: "1C — Predicted suspect",        category: "1C", dropdown: "candidate", tier: "1C", defaultOpen: true },
  { el: "cat-tier-2",  title: "2 — Other",                     category: "2",  dropdown: "candidate", tier: "2"  },
  ...SECONDARY_PANEL_DEFS.map(def => ({
    el: `cat-${def.key.replace(/_/g, "-")}-c`,
    title: def.title,
    category: def.key,
    dropdown: "panel",
    defaultOpen: def.key === "acmg_sf",
  })),
];

// Look up a variant id across the SNV, Mito, Ploidy, CNV and SV maps
// so the Causative / Other report sections can render variants no
// matter which card the reviewer flipped the status on. Returns
// {v, kind} or {v: null, kind: null}.
function lookupAnyVariant(id) {
  const d = state.data || {};
  let v = (d.ploidy_findings || {})[id];
  if (v) return { v, kind: "ploidy" };
  // Mito variants can share the same chrM-pos-ref-alt id with raw SNV
  // rows. Report sections must keep the mito-specific card and m.HGVS
  // display instead of accidentally resolving to the SNV transcript row.
  v = (d.mito_variants || {})[id];
  if (v) return { v, kind: "mito" };
  v = (d.variants || {})[id];
  if (!v) v = (state.snvSearchVariants || {})[id];
  if (v) return { v, kind: "snv" };
  v = _cnvSvVariantById(id);
  if (v) return { v, kind: v.source === "sv" ? "sv" : "cnv" };
  return { v: null, kind: null };
}

function _annotSvSortScore(v) {
  const n = Number(v?.cnv_sv_sort_score);
  return Number.isFinite(n) ? n : -Infinity;
}

function _reportVariantSortScore(id) {
  const { v, kind } = lookupAnyVariant(id);
  if (kind === "ploidy") return 0;
  if (kind === "cnv" || kind === "sv") return _annotSvSortScore(v);
  return _snvSortScore(v);
}

function _reportVariantKindRank(id) {
  const kind = lookupAnyVariant(id).kind || "";
  if (kind === "snv") return 0;
  if (kind === "ploidy" || kind === "cnv" || kind === "sv") return 1;
  if (kind === "mito") return 2;
  return 3;
}

function idsForReportSection(def) {
  const d = state.data || {};
  const known = [
    ...Object.keys(d.variants      || {}),
    ...Object.keys(d.mito_variants || {}),
    ...Object.keys(d.ploidy_findings || {}),
    ...Object.keys(d.cnv_variants  || {}),
    ...Object.keys(d.sv_variants   || {}),
  ];
  const reported      = Object.keys(state.reports.status || {});
  const panelReported = Object.keys(state.reports.panels || {});
  const secondaryReported = Object.values(state.reports.secondary_findings || {})
    .flatMap(section => [
      ...(Array.isArray(section?.selected) ? section.selected : []),
      ...(Array.isArray(section?.dismissed) ? section.dismissed : []),
    ]);
  const all = Array.from(new Set([...known, ...reported, ...panelReported, ...secondaryReported]));

  if (def.match) {
    // Causative / Other / Candidate report sections: keep the visual order
    // stable by variant type (SNV/Indel → CNV/SV → Mito), then use each
    // adapter's score inside that type. Same-gene variants cluster within
    // their type.
    // The gene with the highest-scored variant leads; its lower-
    // scored siblings get pulled up directly behind it instead of
    // scattering down the list. Manual entries (no gene_symbol)
    // stay put as singleton clusters.
    const sorted = all.filter(id => !id.startsWith("PLOIDY-") || !!d.ploidy_findings?.[id])
      .filter(def.match).sort((a, b) => {
      const rankDiff = _reportVariantKindRank(a) - _reportVariantKindRank(b);
      if (rankDiff) return rankDiff;
      return _reportVariantSortScore(b) - _reportVariantSortScore(a);
    });
    const groups = new Map();
    for (const id of sorted) {
      const { v, kind } = lookupAnyVariant(id);
      const key = `${kind || "unknown"}:${v?.gene_symbol || `__${id}`}`;
      if (!groups.has(key)) groups.set(key, []);
      groups.get(key).push(id);
    }
    return Array.from(groups.values()).flat();
  }
  if (def.category) {
    const inCat = new Set(state.data.categories?.[def.category] || []);
    return all.filter(id =>
      inCat.has(id)
      && _isSecondaryEligible(id)
      && isSecondarySelected(id, def.category)
    );
  }
  return [];
}

function idsForCandidateSection(def, { ignoreInPanelOnly = false } = {}) {
  const ids = state.data.categories?.[def.category] || [];
  if (def.dropdown === "panel" && def.category) {
    return ids.filter(id => _isSecondaryEligible(id) && _passesSecondaryCommonFilter(id));
  }
  return ids.filter(id => _passesMainSnvDisplayFilters(
    state.data.variants?.[id],
    { id, ignoreInPanelOnly },
  ));
}

function candidateIdsForSection(def) {
  const countIds = idsForCandidateSection(def, { ignoreInPanelOnly: true });
  if (def.dropdown === "panel" && def.category) {
    return { displayIds: countIds, countIds };
  }
  const displayIds = countIds.filter(id =>
    _passesMainSnvDisplayFilters(state.data.variants?.[id], { id })
  );
  return { displayIds, countIds };
}

function _passesMainSnvDisplayFilters(
  v,
  { id = "", ignoreInPanelOnly = false, ignoreDiseaseAssociated = false } = {},
) {
  if (!v) return false;
  if (v.somatic) return document.getElementById("filter-somatic")?.checked !== false;
  if (!ignoreDiseaseAssociated
      && document.getElementById("filter-disease-associated")?.checked
      && !v.disease_associated) return false;
  if (!ignoreInPanelOnly
      && document.getElementById("filter-in-panel-only")?.checked
      && !v.in_panel) return false;
  if (!_passesNckuhCommonFilter(v, id, "snv")) return false;
  if (!document.getElementById("filter-vaf")?.checked) {
    const vaf = _numericValue(v.alt_af);
    if ((vaf != null && vaf < 0.2) || _isReferenceZygosity(v)) return false;
  }
  if (!document.getElementById("filter-impact-modifier")?.checked
      && String(v.impact || "").toUpperCase() === "MODIFIER"
      && !_isClinvarPlp(v)) return false;
  return true;
}

function renderBlock(def, ids, openKey, countIds = ids) {
  const host = document.getElementById(def.el);
  host.innerHTML = "";
  host.dataset.openKey = openKey;

  const isPanel = def.dropdown === "panel" && !!def.category;
  // Skip X-marked variants — panel sections use panel-specific X, others use global
  const visibleIds = ids.filter(id => isPanel
    ? getPanelStatus(id, def.category) !== "X"
    : getStatus(id) !== "X");
  const countVisibleIds = countIds.filter(id => isPanel
    ? getPanelStatus(id, def.category) !== "X"
    : getStatus(id) !== "X");
  const wasOpen = toggledBlocks.has(def.el)
    ? host.dataset.wasOpen === "1"
    : (!!def.defaultOpen || (isPanel && currentSampleTestType() === "TITAN-WGS"));
  host.dataset.wasOpen = wasOpen ? "1" : "0";

  const header = document.createElement("div");
  header.className = "block-header" + (wasOpen ? " open" : "");
  // Counts: "In panel X / Total Y" so reviewers can see at a glance how
  // much of the section overlaps the requested panel.
  const inPanelCount = countVisibleIds.filter(
    id => state.data.variants?.[id]?.in_panel
  ).length;
  const countLabel = isPanel
    ? `Total ${countVisibleIds.length}`
    : `In panel ${inPanelCount} / Total ${countVisibleIds.length}`;
  header.innerHTML = `
    <span><span class="arrow"></span><span class="title">${escapeHtml(def.title)}</span></span>
    <span class="count">${escapeHtml(countLabel)}</span>`;
  host.appendChild(header);

  const body = document.createElement("div");
  body.className = "block-body" + (wasOpen ? " open" : "");
  const manuals = def.manualStatus
    ? (state.reports.manual_variants || []).filter(m => m.status === def.manualStatus)
    : [];
  if (isPanel && state.data?.secondary_pending) {
    body.innerHTML = `<div class="muted">載入中…</div>`;
  } else if (!visibleIds.length && !manuals.length && !def.manualStatus) {
    body.innerHTML = `<div class="muted">（無符合點位）</div>`;
  } else {
    visibleIds.forEach((id, i) => {
      // Dispatch by variant kind so mito and CNV/SV variants tagged
      // status=1/2 render with their proper cards (heteroplasmy /
      // copy-number / cytoband, etc.) instead of the SNV-shaped
      // "missing variant" placeholder. Falls back to the SNV card's
      // missing-variant warning when the id is reported but not in
      // any current payload.
      const { v, kind } = lookupAnyVariant(id);
      const opts = {
        category: def.category,
        index: i + 1,
        diseaseCheckbox: !!def.diseaseCheckbox,
      };
      let card;
      if (v && kind === "mito") {
        card = renderMitoCard(v, id, opts);
      } else if (v && kind === "ploidy") {
        card = renderPloidyFindingCard(v, id, opts);
      } else if (v && (kind === "cnv" || kind === "sv")) {
        card = renderCnvSvCard(v, id, opts);
      } else {
        card = renderVariantCard(v, id, def.dropdown, opts);
      }
      body.appendChild(card);
    });
    manuals.forEach(m => body.appendChild(renderManualVariantCard(m)));
    if (def.manualStatus) {
      const addBtn = document.createElement("button");
      addBtn.type = "button";
      addBtn.className = "btn-add-manual";
      addBtn.dataset.status = def.manualStatus;
      addBtn.textContent = "＋ 新增 variant";
      body.appendChild(addBtn);
    }
    if (!visibleIds.length && !manuals.length) {
      const empty = document.createElement("div");
      empty.className = "muted";
      empty.textContent = "（無符合點位）";
      body.insertBefore(empty, body.firstChild);
    }
  }
  host.appendChild(body);

  header.addEventListener("click", () => {
    const open = body.classList.toggle("open");
    header.classList.toggle("open", open);
    host.dataset.wasOpen = open ? "1" : "0";
    toggledBlocks.add(def.el);
    if (open) _scheduleInSilicoPredictorFit(body);
  });
}

function renderReportSections() {
  for (const def of REPORT_SECTION_DEFS) {
    renderBlock(def, idsForReportSection(def), def.el);
  }
  renderPharmcatBlock("sec-pharmcat");
  document.getElementById("report-sections").classList.remove("hidden");
  document.getElementById("save-row-mid")?.classList.remove("hidden");
}

function renderCandidateSections() {
  // Select the active tab before building cards. Hidden SNV tiers stay
  // empty until clicked, avoiding thousands of unnecessary DOM nodes.
  renderTierTabBar();
  for (const def of CANDIDATE_SECTION_DEFS) {
    if (def.tier && def.tier !== activeTierTab) {
      const host = document.getElementById(def.el);
      if (host) host.innerHTML = "";
      continue;
    }
    const { displayIds, countIds } = candidateIdsForSection(def);
    renderBlock(
      def,
      displayIds,
      def.el,
      countIds,
    );
  }
  renderPharmcatBlock("cat-pharmcat-c");
  document.getElementById("category-sections").classList.remove("hidden");
  updateInPanelCount();
  renderCnvSvTabBar();
  renderMitoTabBar();
  renderStrTabBar();
}

function renderActiveSnvTier() {
  const def = CANDIDATE_SECTION_DEFS.find(d => d.tier === activeTierTab);
  if (!def) {
    applyTierTabActive();
    return;
  }
  const { displayIds, countIds } = candidateIdsForSection(def);
  renderBlock(def, displayIds, def.el, countIds);
  applyTierTabActive();
}

// Build the SNV/Indel tier tab bar from the same defs / counts as the
// panels themselves. Each tab carries the tier title + 'In panel X /
// Total Y' so the collapsed view still surfaces those numbers. The
// active panel is whatever was active before, falling back to the
// first tier with any visible variants, falling back to 1A.
const TIER_ORDER = ["1A", "1B", "1C", "2"];
let activeTierTab = null;

function renderTierTabBar() {
  updatePrioCandidatesButton();
  const bar = document.getElementById("tier-tab-bar");
  if (!bar) return;
  // Old-format TSV banner — sample_loader couldn't parse the SNV TSV
  // (lacks ACMG_CRITERIA). Render a single message in the SNV card so
  // the reviewer knows what to do; other side-channels (mito, CNV, …)
  // still render normally.
  _renderSnvTsvErrorBanner();

  const counts = {};
  for (const tier of TIER_ORDER) {
    const def = CANDIDATE_SECTION_DEFS.find(d => d.tier === tier);
    const { displayIds, countIds } = def
      ? candidateIdsForSection(def)
      : { displayIds: [], countIds: [] };
    const visible = countIds.filter(id => getStatus(id) !== "X");
    const displayTotal = displayIds.filter(id => getStatus(id) !== "X").length;
    const inPanel = visible.filter(
      id => state.data.variants?.[id]?.in_panel
    ).length;
    counts[tier] = { total: visible.length, inPanel, displayTotal };
  }

  // Pick the active tier: keep what was active if it still exists,
  // else first tier with variants, else 1A so the bar is never blank.
  if (!TIER_ORDER.includes(activeTierTab)) activeTierTab = null;
  if (!activeTierTab) {
    activeTierTab = TIER_ORDER.find(t => counts[t].displayTotal > 0) || "1A";
  }

  const titles = {
    "1A": "1A — ClinVar P/LP ≥ 1★",
    "1B": "1B — Frameshift / Nonsense",
    "1C": "1C — Predicted suspect",
    "2":  "2 — Other",
  };
  bar.innerHTML = TIER_ORDER.map(t => {
    const c = counts[t];
    const cls = "tier-" + t.toLowerCase();
    const active = t === activeTierTab ? " active" : "";
    return `<button type="button" class="tier-tab ${cls}${active}" data-tier="${t}">
              <span class="tier-tab-title">${escapeHtml(titles[t])}</span>
              <span class="tier-tab-count">In panel ${c.inPanel} / Total ${c.total}</span>
            </button>`;
  }).join("");

  applyTierTabActive();
}

function applyTierTabActive() {
  const panels = document.getElementById("tier-tab-panels");
  if (!panels) return;
  panels.querySelectorAll(".tier-panel").forEach(p => {
    p.classList.toggle("active", p.dataset.tier === activeTierTab);
  });
}

// CNV/SV tabs include a dedicated ploidy signal view alongside the
// AnnotSV clinical/pathogenic tiers.
const CNV_SV_TIER_ORDER = ["PLOIDY", "CNV-1A", "CNV-1B", "SV-2A", "SV-2B"];
const CNV_SV_TITLES = {
  "PLOIDY": "Ploidy VCF",
  "CNV-1A": "1A CNV Clinical",
  "CNV-1B": "1B CNV Pathogenic",
  "SV-2A":  "2A SV Clinical",
  "SV-2B":  "2B SV Pathogenic",
};
const CNV_SV_TIER_CLASS = {
  "PLOIDY": "tier-ploidy",
  "CNV-1A": "tier-cnv",
  "CNV-1B": "tier-cnv",
  "SV-2A":  "tier-sv",
  "SV-2B":  "tier-sv",
};
let activeCnvSvTab = null;

function _stalePloidyFindingIds() {
  const active = state.data?.ploidy_findings || {};
  return Object.entries(state.reports?.status || {})
    .filter(([id, status]) => id.startsWith("PLOIDY-")
      && _statusValues(status).some(value => ["1", "2", "C"].includes(value))
      && !active[id])
    .map(([id]) => id);
}

function renderPloidyFindingCard(v, id, opts = {}) {
  const card = document.createElement("div");
  card.className = "variant-card ploidy-finding-card";
  card.dataset.id = id;
  const chrom = String(v.CHROM || "");
  const isGain = v.dosage_call === "gain";
  const referenceLength = ROH_GRCH38_CHROM_LENGTHS[chrom];
  const referenceSpan = referenceLength
    ? `${chrom}（GRCh38 參考染色體範圍：${chrom}:1–${_fmtPos(referenceLength)}）`
    : chrom;
  const ratio = v.NDC != null ? `NDC ${fmtNum(v.NDC)}`
    : v.observed_ratio != null ? `Ratio ${fmtNum(v.observed_ratio)}` : "深度比未提供";
  const status = state.reports?.status?.[id] || "";
  const acmgVal = _cnvSvAcmgClassValue(id, v);
  card.innerHTML = `<div class="variant-head">
    ${opts.index ? `<span class="card-idx">#${opts.index}</span>` : ""}
    ${_renderStatusRadio(id, status, statusOptions("candidate"))}
    <span class="cnv-sv-source-tag">Ploidy VCF</span>
    <span class="sv-type-pill sv-type-ploidy">${isGain ? "Trisomy" : "Monosomy"}</span>
    <span class="cnv-sv-pos">${escapeHtml(referenceSpan)}</span>
  </div>
  <div class="ploidy-finding-evidence">${escapeHtml(ratio)} ${isGain ? "↑" : "↓"} · ${escapeHtml(v.filter || "—")}${v.pipeline_source ? ` · ${escapeHtml(v.pipeline_source)}` : ""}</div>
  <div class="cnv-sv-detail-box"><div class="cnv-sv-detail-row"><span><strong>ACMG:</strong> ${_renderCnvSvAcmgSelect(id, acmgVal)}</span></div></div>
  ${_renderCnvSvDisease(v, id)}
  ${_renderCnvSvComment(v, id)}`;
  return card;
}

// Reads cnv_variants/sv_variants/cnv_categories/sv_categories from
// state.data and dispatches each variant id to the right tier panel
// renderer. Tier counts on the tab bar reflect the actual list size.
function _cnvSvVariantById(id) {
  return _cnvSvBaseVariantById(id)
      || _cnvSvVirtualParents()[id]
      || null;
}

function _cnvSvBaseVariantById(id) {
  return (state.data?.cnv_variants?.[id])
      || (state.data?.sv_variants?.[id])
      || null;
}

function _confirmedCnvSvMerges() {
  return Array.isArray(state.reports?.cnv_sv_merges) ? state.reports.cnv_sv_merges : [];
}

function _cnvSvMergeId(source, chrom, start, end, svType) {
  return `MERGED-${String(source || "cnv").toUpperCase()}-${chrom}-${start}-${end}-${String(svType || "").toUpperCase()}`;
}

function _cnvSvMergePathogenicBlock(segments, key) {
  const diseases = [], sources = [], coords = [];
  const addUnique = (target, values) => (values || []).forEach(value => {
    const clean = String(value || "").trim();
    if (clean && !target.includes(clean)) target.push(clean);
  });
  segments.forEach(segment => {
    const block = segment?.[key] || {};
    addUnique(diseases, block.diseases || String(block.phens || "").split(/[;\n]+/)
      .map(value => value.replaceAll("_", " ").trim()).filter(Boolean));
    addUnique(sources, block.sources);
    addUnique(coords, block.coords);
  });
  return { phens: diseases.join(";"), diseases, sources, coords };
}

function _cnvSvBuildParent(merge) {
  const segments = (merge.member_ids || []).map(_cnvSvBaseVariantById).filter(Boolean);
  if (segments.length < 2) return null;
  const chrom = segments[0].CHROM || "";
  const svType = String(segments[0].sv_type || "").toUpperCase();
  const source = String(merge.source || segments[0].source || "cnv").toLowerCase();
  if (!chrom || !["DEL", "DUP"].includes(svType)) return null;
  if (segments.some(v => v.CHROM !== chrom || String(v.sv_type || "").toUpperCase() !== svType)) return null;
  const start = Math.min(...segments.map(v => Number(v.POS)));
  const end = Math.max(...segments.map(v => Number(v.END)));
  if (!Number.isFinite(start) || !Number.isFinite(end)) return null;
  const rep = segments.slice().sort((a, b) => Number(b.cnv_sv_sort_score || -999) - Number(a.cnv_sv_sort_score || -999))[0];
  const bestRank = Math.max(...segments.map(v => Number(v.ranking_score)).filter(Number.isFinite));
  const bestScaledRank = Math.max(0, ...segments.map(v => Number(v.ranking_score_scaled)).filter(Number.isFinite));
  const bestPheno = Math.max(0, ...segments.map(v => Number(v.max_pheno_score)).filter(Number.isFinite));
  const bestCombined = Math.max(...segments.map(v => Number(v.cnv_sv_sort_score)).filter(Number.isFinite));
  const prioSeg = segments.filter(v => v.prio).sort((a, b) => Number(b.prio.total) - Number(a.prio.total))[0];
  const genes = [];
  const seenGenes = new Set();
  segments.forEach(seg => [...(seg.genes || []), ...(seg.genes_overflow || [])].forEach(g => {
    if (!g?.gene || seenGenes.has(g.gene)) return;
    seenGenes.add(g.gene);
    genes.push(g);
  }));
  return {
    ...rep,
    id: merge.id || _cnvSvMergeId(source, chrom, start, end, svType),
    source, CHROM: chrom, POS: start, END: end, length: end - start,
    gene_count: genes.length, genes, genes_overflow: [], genes_compact: [],
    ranking_score: Number.isFinite(bestRank) ? bestRank : rep.ranking_score,
    ranking_score_scaled: bestScaledRank,
    max_pheno_score: bestPheno || rep.max_pheno_score,
    cnv_sv_sort_score: Number.isFinite(bestCombined) ? bestCombined : rep.cnv_sv_sort_score,
    genes_total: genes.length, merged_segment_ids: segments.map(v => v.id),
    is_merged_parent: true,
    prio: prioSeg ? prioSeg.prio : undefined,
    prio_total: prioSeg ? prioSeg.prio_total : undefined,
    impact_all: _cnvSvMergeImpacts(segments.map(s => s.impact_all || { category: "unknown" })),
    impact_clinical: _cnvSvMergeImpacts(segments.filter(s => s.in_panel)
      .map(s => s.impact_clinical || { category: "unknown" })),
    p_loss: _cnvSvMergePathogenicBlock(segments, "p_loss"),
    p_gain: _cnvSvMergePathogenicBlock(segments, "p_gain"),
    p_ins: _cnvSvMergePathogenicBlock(segments, "p_ins"),
    cnv_rescue_events: segments.flatMap(seg => seg.cnv_rescue_events || (seg.cnv_rescue ? [seg.cnv_rescue] : [])),
    cnv_recurrence: _cnvSvMergeRecurrence(merge.id || _cnvSvMergeId(source, chrom, start, end, svType),
      source, segments),
  };
}

function _cnvSvMergeRecurrence(id, source, segments) {
  // In-house CNV frequency of a merged event: the backend computes automatic
  // merges; for a reviewer's own merge only "all segments common" counts.
  if (source !== "cnv") return undefined;
  const computed = state.data?.cnv_recurrence?.merges?.[id];
  if (computed) return computed;
  const recs = segments.map(s => s.cnv_recurrence);
  if (!recs.length || recs.some(r => !r)) return undefined;
  const count = Math.min(...recs.map(r => Number(r.count) || 0));
  const patients = Number(recs[0].patients) || 0;
  const marked = [...new Set(recs.flatMap(r => r.marked || []))].sort();
  return { count, patients, fraction: patients ? count / patients : 0,
    common: recs.every(r => r.common), approximate: true, marked };
}

let _cnvSvMergeViewCache = null;

function _cnvSvMergeView() {
  const cnvVariants = state.data?.cnv_variants || null;
  const svVariants = state.data?.sv_variants || null;
  const savedMerges = state.reports?.cnv_sv_merges || null;
  if (_cnvSvMergeViewCache
      && _cnvSvMergeViewCache.cnvVariants === cnvVariants
      && _cnvSvMergeViewCache.svVariants === svVariants
      && _cnvSvMergeViewCache.savedMerges === savedMerges) {
    return _cnvSvMergeViewCache;
  }

  const merges = [];
  const consumed = new Set();
  [..._automaticCnvSvMerges(), ..._confirmedCnvSvMerges()].forEach(merge => {
    if ((merge.member_ids || []).some(id => consumed.has(id))) return;
    merges.push(merge);
    (merge.member_ids || []).forEach(id => consumed.add(id));
  });
  const parents = {};
  merges.forEach(merge => {
    const parent = _cnvSvBuildParent(merge);
    if (parent) parents[parent.id] = parent;
  });
  // In-house prioritization ranks over the events as displayed (merged
  // parents replace their segments): competition ranks on 1-decimal totals.
  const prioRanks = {};
  [["cnv", cnvVariants], ["sv", svVariants]].forEach(([source, base]) => {
    const values = [];
    Object.entries(base || {}).forEach(([id, v]) => {
      if (!consumed.has(id) && v?.prio) values.push([Math.round(Number(v.prio.total) * 10) / 10, id]);
    });
    Object.values(parents).forEach(parent => {
      if (parent.source === source && parent.prio) {
        values.push([Math.round(Number(parent.prio.total) * 10) / 10, parent.id]);
      }
    });
    values.sort((a, b) => b[0] - a[0] || String(a[1]).localeCompare(String(b[1])));
    let prev = null, pos = 0;
    values.forEach(([value, id], i) => {
      if (prev === null || value !== prev) { pos = i + 1; prev = value; }
      prioRanks[id] = pos;
    });
  });
  _cnvSvMergeViewCache = { cnvVariants, svVariants, savedMerges, merges, parents, prioRanks };
  return _cnvSvMergeViewCache;
}

function _cnvSvPrioRank(id) {
  const rank = _cnvSvMergeView().prioRanks?.[id];
  return rank === undefined ? null : rank;
}

function _cnvSvPrioMode(tier) {
  const kind = String(tier || "").startsWith("SV-") ? "sv" : "cnv";
  return _prioInfo(kind).mode === "prio";
}

function _cnvSvComparePrio(a, b) {
  const pa = _cnvSvVariantById(a)?.prio, pb = _cnvSvVariantById(b)?.prio;
  const t = x => (x ? Math.round(Number(x.total) * 1000) / 1000 : -Infinity);
  const n = (x, key) => (x && x[key] != null && Number.isFinite(Number(x[key])) ? Number(x[key]) : -Infinity);
  return (t(pb) - t(pa)) || (n(pb, "p") - n(pa, "p")) || (n(pb, "v") - n(pa, "v"))
    || String(a).localeCompare(String(b));
}

function _cnvSvVirtualParents() {
  return _cnvSvMergeView().parents;
}

// Display filters apply to every caller/test type; eligibility and reports are unchanged.
const CNV_SV_IMPACT_LABELS = {
  functional: "Exonic / splicing", noncoding: "Only UTR / intronic", unknown: "Insufficient annotation",
};
let cnvSvImpactSample = null;
let cnvSvImpactFilters = {};

function _cnvSvImpactFilter(tier) {
  const sample = state.data?.sample_id || state.currentLIS || "";
  if (sample !== cnvSvImpactSample) {
    cnvSvImpactSample = sample;
    cnvSvImpactFilters = {};
  }
  return cnvSvImpactFilters[tier] ||= { functional: true, noncoding: false, unknown: true, common: false };
}

function _cnvSvMergeImpacts(summaries) {
  const items = summaries.filter(Boolean);
  const category = ["functional", "unknown", "noncoding"].find(c => items.some(s => s.category === c)) || "unknown";
  const chosen = items.filter(s => s.category === category);
  return { category, reasons: chosen.flatMap(s => s.reasons || []).slice(0, 3),
    hpo_score: Math.max(0, ...chosen.map(s => Number(s.hpo_score) || 0)),
    mechanism: Math.max(0, ...chosen.map(s => Number(s.mechanism) || 0)) };
}

function _cnvSvImpact(v, tier) {
  const clinical = tier === "CNV-1A" || tier === "SV-2A";
  const key = clinical ? "impact_clinical" : "impact_all";
  return v?.[key] || { category: "unknown", reasons: [], hpo_score: null, mechanism: 0 };
}

function _cnvSvReviewMembers(v) {
  return [v, ...(v?.merged_segment_ids || []).map(_cnvSvBaseVariantById)].filter(Boolean);
}

function _cnvSvHasPlp(v) {
  // Keep both original P/LP evidence and a new reviewer P/LP override visible.
  return _cnvSvReviewMembers(v).some(s => [4, 5].includes(Number(s.acmg_class))
    || [4, 5].includes(_cnvSvAcmgClassValue(s.id, s)));
}

function _cnvSvImpactProtected(v, tier) {
  const clinical = !tier || tier.endsWith("A");
  return (clinical && _cnvSvHasPlp(v)) || _cnvSvReviewMembers(v).some(s =>
    _statusValues(state.reports?.status?.[s.id]).some(x => ["1", "2", "C"].includes(x)));
}

function _cnvSvPassesImpact(v, tier) {
  return _cnvSvPassesCommon(v, tier)
    && (_cnvSvImpactProtected(v, tier) || !!_cnvSvImpactFilter(tier)[_cnvSvImpact(v, tier).category]);
}

function _cnvSvIsCommon(v) {
  return !!(state.data?.cnv_recurrence?.enabled && v?.cnv_recurrence?.common);
}

function _cnvSvMarkedElsewhere(v) {
  // Other cases that marked the same event Causative (status 1).
  return v?.cnv_recurrence?.marked || [];
}

function _cnvSvCommonProtected(v) {
  // In-house common CNVs stay visible when the reviewer marked them (1/2/C) or
  // called them P/LP in this case, or another case marked the same event 1;
  // AnnotSV's own class 4/5 does not count (many are false).
  if (_cnvSvMarkedElsewhere(v).length) return true;
  return _cnvSvReviewMembers(v).some(s =>
    _statusValues(state.reports?.status?.[s.id]).some(x => ["1", "2", "C"].includes(x))
    || ["4", "5"].includes(String(getEdit(s.id, "ACMG_class_sv") ?? "")));
}

function _cnvSvPassesCommon(v, tier) {
  if (!_cnvSvIsCommon(v) || _cnvSvImpactFilter(tier).common) return true;
  return _cnvSvCommonProtected(v);
}

function _cnvSvRecurrenceText(rec) {
  const pct = (100 * (Number(rec.fraction) || 0)).toFixed(1);
  const marked = rec.marked || [];
  const shown = marked.slice(0, 3).join("、") + (marked.length > 3 ? ` 等 ${marked.length} 例` : "");
  return `${rec.count}/${rec.patients} (${pct}%)${rec.approximate ? "（合併前各片段）" : ""}`
    + (marked.length ? `；其他個案判為第一類：${shown}` : "");
}

function _cnvSvRecurrenceTip() {
  const info = state.data?.cnv_recurrence || {};
  const pct = (100 * (Number(info.fraction) || 0.02)).toFixed(0);
  return `院內 NCKUH WES（${info.group_label || ""}）中有同一事件的其他病人數／該群病人數。`
    + `同一事件：同方向（DEL／DUP），capture 範圍內鹼基相互重疊 ≥70%，或整個事件落在對方事件內。`
    + `≥${pct}% 且 ≥${info.min_carriers || 3} 人為院內常見。只計 2026-11-30 alt-aware 修正後二級與三級都重跑的個案。`
    + `院內常見預設隱藏；本個案標 1／2／C 或判為 P／LP，或其他個案把同一事件標為 1，則照常顯示。`;
}

function _cnvSvCompareImpact(a, b, tier) {
  // With usable HPO the In-house prioritization total replaces the old order.
  if (_cnvSvPrioMode(tier)) return _cnvSvComparePrio(a, b);
  const av = _cnvSvVariantById(a), bv = _cnvSvVariantById(b);
  const ai = _cnvSvImpact(av, tier), bi = _cnvSvImpact(bv, tier);
  const order = { functional: 0, unknown: 1, noncoding: 2 };
  const rank = v => v?.ranking_score == null ? -Infinity : Number(v.ranking_score);
  const ar = rank(av), br = rank(bv);
  return Number(_cnvSvHasPlp(bv)) - Number(_cnvSvHasPlp(av))
    || order[ai.category] - order[bi.category]
    || (Number(bi.hpo_score) || 0) - (Number(ai.hpo_score) || 0)
    || (bi.mechanism || 0) - (ai.mechanism || 0)
    || (ar === br ? 0 : br - ar)
    || String(a).localeCompare(String(b));
}

function _cnvSvImpactToolbar(tier, allIds) {
  const filter = _cnvSvImpactFilter(tier);
  const counts = { functional: 0, noncoding: 0, unknown: 0 };
  allIds.forEach(id => counts[_cnvSvImpact(_cnvSvVariantById(id), tier).category]++);
  const box = document.createElement("div");
  box.className = "cnv-sv-impact-toolbar";
  const hints = {
    functional: "編碼外顯子、完整基因或剪接位置受到影響；UTR 另列於下一類。",
    noncoding: "明確只有 UTR 或內含子受影響，沒有編碼外顯子或近剪接位置影響。",
    unknown: "位置或斷點註解不足，無法可靠歸類；這不代表 ACMG 的 VUS 分類。",
  };
  const commonCount = tier.startsWith("CNV-") && state.data?.cnv_recurrence?.enabled
    ? allIds.filter(id => _cnvSvIsCommon(_cnvSvVariantById(id))).length : 0;
  const commonBox = commonCount
    ? `<label class="cnv-sv-common-filter" title="${escapeAttr(_cnvSvRecurrenceTip() + "\n不勾選時隱藏院內常見事件。")}"><input type="checkbox" data-impact="common" ${filter.common ? "checked" : ""}>
        院內常見 <span>(${commonCount} / ${allIds.length})</span></label>`
    : "";
  box.innerHTML = `<fieldset aria-label="CNV/SV impact filters">
    ${Object.entries(CNV_SV_IMPACT_LABELS).filter(([key]) => key !== "unknown" || counts.unknown > 0)
      .map(([key, label]) => `<label title="${hints[key]}"><input type="checkbox" data-impact="${key}" ${filter[key] ? "checked" : ""}>
        ${label} <span>(${counts[key]} / ${allIds.length})</span></label>`).join("")}
    ${commonBox}
    </fieldset>`;
  box.addEventListener("change", event => {
    const key = event.target.dataset.impact;
    if (!(key in CNV_SV_IMPACT_LABELS) && key !== "common") return;
    filter[key] = event.target.checked;
    renderCnvSvTabBar();
  });
  return box;
}

function _renderCnvSvImpactReason(v, tier) {
  if (!CNV_SV_TIER_ORDER.includes(tier)) return "";
  const summary = _cnvSvImpact(v, tier);
  const clinical = tier.endsWith("A");
  const impactNames = {
    "編碼外顯子": "coding exon",
    "完整基因": "whole gene",
    "剪接位置（距離 ≤2 bp）": "splice site, ≤2 bp",
    "純內含子": "intronic",
    "僅 UTR／非編碼轉錄本": "UTR / noncoding transcript",
    "斷點影響待釐清": "unresolved breakpoint impact",
    "位置註解不足": "insufficient annotation",
  };
  const reasons = (summary.reasons || []).map(r =>
    `${r.gene} (${impactNames[r.impact] || r.impact})`).join("; ");
  return `<div class="cnv-sv-impact-reason">${escapeHtml(CNV_SV_IMPACT_LABELS[summary.category])}${reasons
    ? ` · ${clinical ? "臨床相關基因" : "事件涉及基因"}：${escapeHtml(reasons)}` : ""}${summary.hpo_score > 0
    ? ` · HPO match ${Number(summary.hpo_score).toFixed(1)} / 100` : ""}</div>`;
}

function _cnvSvTierDisplayIds(tier) {
  const cats = tier.startsWith("CNV-")
    ? state.data?.cnv_categories
    : state.data?.sv_categories;
  const ids = [...((cats && cats[tier]) || [])];
  const replacements = new Map();
  const suppressed = new Set();
  _effectiveCnvSvMerges().forEach(merge => {
    const tierMembers = (merge.member_ids || []).filter(id => ids.includes(id));
    if (!tierMembers.length) return;
    const parent = _cnvSvVirtualParents()[merge.id];
    if (!parent) return;
    tierMembers.forEach(id => suppressed.add(id));
    const anchor = tierMembers.reduce((best, id) => ids.indexOf(id) < ids.indexOf(best) ? id : best);
    replacements.set(anchor, parent.id);
  });
  const out = [];
  ids.forEach(id => {
    if (replacements.has(id)) out.push(replacements.get(id));
    if (!suppressed.has(id)) out.push(id);
  });
  return out;
}

function _cnvSvIdsForTier(tier, applyFilter = true) {
  let out = _cnvSvTierDisplayIds(tier);
  const clinicalTier = { "CNV-1B": "CNV-1A", "SV-2B": "SV-2A" }[tier];
  if (clinicalTier) {
    // Clinical is the primary display.  Keep backend tier membership intact,
    // but do not render the same event again in the corresponding Pathogenic
    // panel, even when an impact filter currently hides it in Clinical.
    const clinicalIds = new Set(_cnvSvTierDisplayIds(clinicalTier));
    out = out.filter(id => !clinicalIds.has(id));
  }
  return out.filter(id => !applyFilter || _cnvSvPassesImpact(_cnvSvVariantById(id), tier))
    .sort((a, b) => _cnvSvCompareImpact(a, b, tier));
}

// ---------- CNV/SV near-duplicate clustering ----------------------
//
// SV callers (Manta / DELLY / GRIDSS / cnvkit) routinely report the
// same biological event as several nearly-identical SVs whose
// breakpoints differ by a few hundred bp. This is a pure-visual
// display collapse: pick a representative per cluster (the first
// id, which carries the highest ranking_score because tiers are
// pre-sorted) and tuck the others inside an expandable "顯示同位點
// N 個近似 SV" detail block on the rep card. No edits / no data are
// lost — the alternatives are still full, interactive cards.
//
// Long-term fix is upstream: pipeline should run Truvari / SURVIVOR
// before AnnotSV so AnnotSV sees one SV per real event. When that
// ships this clustering naturally becomes a no-op.

const CNV_SV_CLUSTER_OVERLAP_THRESHOLD = 0.8;
const CNV_SV_MERGE_GAP_THRESHOLD = 250000;
const CNV_SV_MERGE_OVERLAP_BP_THRESHOLD = 10000;
const CNV_SV_MERGE_OVERLAP_RATIO_THRESHOLD = 0.10;

function _cnvSvSpan(v) {
  const s = Number(v?.POS);
  const e = Number(v?.END);
  if (!Number.isFinite(s) || !Number.isFinite(e) || e <= s) return null;
  return [s, e];
}

function _cnvSvReciprocalOverlap(a, b) {
  const sa = _cnvSvSpan(a);
  const sb = _cnvSvSpan(b);
  if (!sa || !sb) return 0;
  const ov = Math.max(0, Math.min(sa[1], sb[1]) - Math.max(sa[0], sb[0]));
  return ov / Math.max(sa[1] - sa[0], sb[1] - sb[0]);
}

function _cnvSvClusterIds(ids, tier) {
  // {reps: [repId, ...], members: {repId: [otherIds]}} preserving input
  // order so the first id of each cluster (= highest ranking_score
  // because tiers are pre-sorted) becomes the representative.
  const reps = [];
  const members = {};
  for (const id of ids) {
    const v = _cnvSvVariantById(id);
    if (!v) continue;
    let foundRep = null;
    for (const repId of reps) {
      const rv = _cnvSvVariantById(repId);
      if (!rv) continue;
      if ((rv.CHROM || "") !== (v.CHROM || "")) continue;
      if ((rv.sv_type || "") !== (v.sv_type || "")) continue;
      if (_cnvSvImpactProtected(v, tier) || _cnvSvImpactProtected(rv, tier)) continue;
      if (_cnvSvReciprocalOverlap(rv, v) >= CNV_SV_CLUSTER_OVERLAP_THRESHOLD) {
        foundRep = repId;
        break;
      }
    }
    if (foundRep) {
      members[foundRep].push(id);
    } else {
      reps.push(id);
      members[id] = [];
    }
  }
  return { reps, members };
}

function _cnvSvCompatibleSegments(a, b) {
  if (!a || !b) return false;
  if (!["DEL", "DUP"].includes(String(a.sv_type || "").toUpperCase())) return false;
  if ((a.source || "") !== (b.source || "")) return false;
  if ((a.CHROM || "") !== (b.CHROM || "")) return false;
  return String(a.sv_type || "").toUpperCase() === String(b.sv_type || "").toUpperCase();
}

function _cnvSvMergeDistanceCompatible(a, b) {
  const spanA = _cnvSvSpan(a);
  const spanB = _cnvSvSpan(b);
  if (!spanA || !spanB) return false;
  const gap = spanB[0] - spanA[1];
  if (gap >= 0) return gap <= CNV_SV_MERGE_GAP_THRESHOLD;
  const overlap = -gap;
  const shorterSpan = Math.min(spanA[1] - spanA[0], spanB[1] - spanB[0]);
  return spanB[1] > spanA[1]
    && overlap <= CNV_SV_MERGE_OVERLAP_BP_THRESHOLD
    && overlap <= shorterSpan * CNV_SV_MERGE_OVERLAP_RATIO_THRESHOLD;
}

function _cnvSvAdjacentMergeGroups(ids) {
  const sorted = ids.map(_cnvSvBaseVariantById).filter(Boolean)
    .sort((a, b) => String(a.source).localeCompare(String(b.source))
      || String(a.CHROM).localeCompare(String(b.CHROM))
      || String(a.sv_type).localeCompare(String(b.sv_type))
      || Number(a.POS) - Number(b.POS));
  const groups = [];
  let current = [];
  sorted.forEach(v => {
    const prev = current[current.length - 1];
    if (prev && _cnvSvCompatibleSegments(prev, v) && _cnvSvMergeDistanceCompatible(prev, v)) {
      current.push(v);
    } else {
      if (current.length >= 2) groups.push(current);
      current = [v];
    }
  });
  if (current.length >= 2) groups.push(current);
  return groups;
}

function _automaticCnvSvMerges() {
  const variants = [
    ...Object.values(state.data?.cnv_variants || {}),
    ...Object.values(state.data?.sv_variants || {}),
  ];
  return _cnvSvAdjacentMergeGroups(variants.map(v => v.id)).map(segments => {
    const first = segments[0], last = segments[segments.length - 1];
    const source = first.source || "cnv";
    const chrom = first.CHROM || "";
    const start = Number(first.POS), end = Number(last.END);
    const svType = first.sv_type || "";
    const id = _cnvSvMergeId(source, chrom, start, end, svType);
    const memberIds = segments.map(v => v.id);
    return { id, source, member_ids: memberIds };
  });
}

function _effectiveCnvSvMerges() {
  return _cnvSvMergeView().merges;
}

function renderCnvSvTabBar() {
  const bar = document.getElementById("cnv-sv-tab-bar");
  if (!bar) return;
  const ploidyIds = Object.keys(state.data?.ploidy_findings || {})
    .sort((a, b) => Number((state.data.ploidy_findings[a].CHROM || "").replace("chr", ""))
      - Number((state.data.ploidy_findings[b].CHROM || "").replace("chr", "")));
  const stalePloidyIds = _stalePloidyFindingIds();
  const hasPloidyTab = ploidyIds.length > 0 || stalePloidyIds.length > 0;
  const visibleTiers = CNV_SV_TIER_ORDER.filter(t => t !== "PLOIDY" || hasPloidyTab);
  if (!visibleTiers.includes(activeCnvSvTab)) activeCnvSvTab = null;
  if (!activeCnvSvTab) activeCnvSvTab = hasPloidyTab ? "PLOIDY" : "CNV-1A";

  bar.innerHTML = visibleTiers.map(t => {
    const active = t === activeCnvSvTab ? " active" : "";
    if (t === "PLOIDY") {
      return `<button type="button" class="tier-tab tier-ploidy${active}" data-tier="PLOIDY">
        <span class="tier-tab-title">${CNV_SV_TITLES.PLOIDY}</span>
        <span class="tier-tab-count">${ploidyIds.length}</span>
      </button>`;
    }
    const ids = _cnvSvIdsForTier(t);
    const total = _cnvSvIdsForTier(t, false).length;
    const loading = t.startsWith("CNV-") ? !!state.cnvPending : !!state.svPending;
    return `<button type="button" class="tier-tab ${CNV_SV_TIER_CLASS[t]}${active}" data-tier="${t}">
              <span class="tier-tab-title">${escapeHtml(CNV_SV_TITLES[t])}</span>
              <span class="tier-tab-count">${loading ? "…" : ids.length + " / " + total}</span>
            </button>`;
  }).join("");

  // Each tier panel wraps its cards in a .block-body so the SNV
  // tier-panel padding rule (`.tier-panel > .block-body { padding-top: 8px }`)
  // gives the same inset-card look. Without the wrapper the cards
  // would butt right up against the colored panel edge.
  CNV_SV_TIER_ORDER.forEach(tier => {
    const panel = document.querySelector(`#cnv-sv-tab-panels .tier-panel[data-tier="${tier}"]`);
    if (!panel) return;
    if (tier === "PLOIDY") {
      panel.innerHTML = "";
      if (!hasPloidyTab) return;
      const body = document.createElement("div");
      body.className = "block-body open";
      if (stalePloidyIds.length) {
        const warning = document.createElement("div");
        warning.className = "ploidy-finding-stale";
        warning.innerHTML = `先前標記的 ${stalePloidyIds.length} 筆染色體劑量訊號已與目前 ploidy VCF 不符；請清除舊標記並重新核對。
          <button type="button" class="btn btn-ghost" id="clear-stale-ploidy">清除舊標記</button>`;
        body.appendChild(warning);
      }
      ploidyIds.forEach((id, i) => body.appendChild(
        renderPloidyFindingCard(state.data.ploidy_findings[id], id, { index: i + 1 })
      ));
      panel.appendChild(body);
      return;
    }
    const ids = _cnvSvIdsForTier(tier);
    const allIds = _cnvSvIdsForTier(tier, false);
    const loading = tier.startsWith("CNV-") ? !!state.cnvPending : !!state.svPending;
    const isClinical = tier.endsWith("-1A") || tier.endsWith("-2A");
    panel.innerHTML = "";
    if (loading) {
      const wrap = document.createElement("div");
      wrap.className = "block-body";
      wrap.innerHTML = `<div class="analysis-card-empty">載入中…</div>`;
      panel.appendChild(wrap);
      return;
    }
    if (allIds.length) panel.appendChild(_cnvSvImpactToolbar(tier, allIds));
    if (!ids.length) {
      const empty = document.createElement("div");
      empty.className = "block-body";
      empty.innerHTML = (isClinical && !state.data?.has_phenotype)
        ? `<div class="analysis-card-empty">請先設定 phenotype（HPO / panel），才會有 Clinical 結果。</div>`
        : `<div class="analysis-card-empty">${allIds.length ? "目前選項沒有符合的事件，可勾選其他影響類型。" : "（無資料）"}</div>`;
      panel.appendChild(empty);
      return;
    }
    const body = document.createElement("div");
    body.className = "block-body open";
    const { reps, members } = _cnvSvClusterIds(ids, tier);
    reps.forEach((repId, i) => {
      const v = _cnvSvVariantById(repId);
      if (!v) return;
      body.appendChild(renderCnvSvCard(v, repId, { tier, index: i + 1 }));
      if (v.is_merged_parent) {
        const det = document.createElement("details");
        det.className = "cnv-sv-cluster-alts";
        det.innerHTML = `<summary>顯示自動整合前 ${v.merged_segment_ids.length} 個原始片段</summary>`;
        const altBody = document.createElement("div");
        altBody.className = "cnv-sv-cluster-alt-body";
        v.merged_segment_ids.forEach(mid => {
          const mv = _cnvSvBaseVariantById(mid);
          if (!mv) return;
          const altCard = renderCnvSvCard(mv, mid, { tier });
          altCard.classList.add("cnv-sv-cluster-alt");
          altBody.appendChild(altCard);
        });
        det.appendChild(altBody);
        body.appendChild(det);
      }
      const memberIds = members[repId] || [];
      if (memberIds.length) {
        const det = document.createElement("details");
        det.className = "cnv-sv-cluster-alts";
        const summary = document.createElement("summary");
        summary.textContent = `⤴ 顯示同位點 ${memberIds.length} 個近似 SV（不同 caller / breakpoint）`;
        det.appendChild(summary);
        const altBody = document.createElement("div");
        altBody.className = "cnv-sv-cluster-alt-body";
        memberIds.forEach(mid => {
          const mv = _cnvSvVariantById(mid);
          if (!mv) return;
          const altCard = renderCnvSvCard(mv, mid, { tier });
          altCard.classList.add("cnv-sv-cluster-alt");
          altBody.appendChild(altCard);
        });
        det.appendChild(altBody);
        body.appendChild(det);
      }
    });
    panel.appendChild(body);
  });
  applyCnvSvTabActive();
}

function applyCnvSvTabActive() {
  const panels = document.getElementById("cnv-sv-tab-panels");
  if (!panels) return;
  panels.querySelectorAll(".tier-panel").forEach(p => {
    p.classList.toggle("active", p.dataset.tier === activeCnvSvTab);
  });
}

// ---------- Mitochondria tier tabs --------------------------------
// MITO-1 = ClinVar P/LP or MITOMAP confirmed/pathogenic, MITO-2 =
// rare/not-observed or reported non-benign mtDNA variants, MITO-3 =
// other PASS mtDNA variants. MITOMAP is used for tiering but not shown
// on the card.
const MITO_TIER_ORDER = ["MITO-1", "MITO-2", "MITO-3"];
const MITO_TITLES = {
  "MITO-1": "1 Pathogenic",
  "MITO-2": "2 Rare / reported mtDNA variant",
  "MITO-3": "3 Other variant",
};
let activeMitoTab = null;

function _mitoIdsForTier(tier) {
  const ids = (state.data?.mito_categories && state.data.mito_categories[tier]) || [];
  return ids.filter(id =>
    _passesNckuhCommonFilter(state.data?.mito_variants?.[id], id, "mito")
  );
}

function renderMitoTabBar() {
  const bar = document.getElementById("mito-tab-bar");
  if (!bar) return;
  if (!MITO_TIER_ORDER.includes(activeMitoTab)) activeMitoTab = null;
  if (!activeMitoTab) activeMitoTab = "MITO-1";

  const loading = !!state.mitoPending;
  bar.innerHTML = MITO_TIER_ORDER.map(t => {
    const active = t === activeMitoTab ? " active" : "";
    const ids = _mitoIdsForTier(t);
    return `<button type="button" class="tier-tab tier-mito${active}" data-tier="${t}">
              <span class="tier-tab-title">${escapeHtml(MITO_TITLES[t])}</span>
              <span class="tier-tab-count">${loading ? "…" : "Total " + ids.length}</span>
            </button>`;
  }).join("");

  MITO_TIER_ORDER.forEach(tier => {
    const panel = document.querySelector(`#mito-tab-panels .tier-panel[data-tier="${tier}"]`);
    if (!panel) return;
    const ids = _mitoIdsForTier(tier);
    panel.innerHTML = "";
    if (loading) {
      const wrap = document.createElement("div");
      wrap.className = "block-body";
      wrap.innerHTML = `<div class="analysis-card-empty">載入中…</div>`;
      panel.appendChild(wrap);
      return;
    }
    if (!ids.length) {
      const empty = document.createElement("div");
      empty.className = "block-body";
      empty.innerHTML = `<div class="analysis-card-empty">${
        tier === "MITO-1" ? "（無 pathogenic mtDNA 變異）"
        : tier === "MITO-2" ? "（無 rare / reported mtDNA 變異）"
        : "（無其他 mtDNA 變異）"
      }</div>`;
      panel.appendChild(empty);
      return;
    }
    const body = document.createElement("div");
    body.className = "block-body open";
    ids.forEach((id, i) => {
      const v = state.data?.mito_variants?.[id];
      if (!v) return;
      body.appendChild(renderMitoCard(v, id, { index: i + 1 }));
    });
    panel.appendChild(body);
  });
  applyMitoTabActive();
}

function applyMitoTabActive() {
  const panels = document.getElementById("mito-tab-panels");
  if (!panels) return;
  panels.querySelectorAll(".tier-panel").forEach(p => {
    p.classList.toggle("active", p.dataset.tier === activeMitoTab);
  });
}

// ---------- STR tier tabs -----------------------------------------
const STR_TIER_ORDER = ["STR-P", "STR-I", "STR-N"];
const STR_TITLES = {
  "STR-P": "Pathogenic",
  "STR-I": "Intermediate / Borderline",
  "STR-N": "Normal / No threshold",
};
let activeStrTab = null;

function _strIdsForTier(tier) {
  return (state.data?.str_categories && state.data.str_categories[tier]) || [];
}

function renderStrTabBar() {
  const bar = document.getElementById("str-tab-bar");
  if (!bar) return;
  if (!STR_TIER_ORDER.includes(activeStrTab)) activeStrTab = null;
  if (!activeStrTab) activeStrTab = "STR-P";
  const loading = !!state.strPending;
  bar.innerHTML = STR_TIER_ORDER.map(t => {
    const active = t === activeStrTab ? " active" : "";
    const ids = _strIdsForTier(t);
    return `<button type="button" class="tier-tab tier-str${active}" data-tier="${t}">
              <span class="tier-tab-title">${escapeHtml(STR_TITLES[t])}</span>
              <span class="tier-tab-count">${loading ? "…" : "Total " + ids.length}</span>
            </button>`;
  }).join("");

  STR_TIER_ORDER.forEach(tier => {
    const panel = document.querySelector(`#str-tab-panels .tier-panel[data-tier="${tier}"]`);
    if (!panel) return;
    panel.innerHTML = "";
    if (loading) {
      const wrap = document.createElement("div");
      wrap.className = "block-body";
      wrap.innerHTML = `<div class="analysis-card-empty">載入中…</div>`;
      panel.appendChild(wrap);
      return;
    }
    const ids = _strIdsForTier(tier);
    if (!ids.length) {
      const empty = document.createElement("div");
      empty.className = "block-body";
      empty.innerHTML = `<div class="analysis-card-empty">${
        tier === "STR-P" ? "（無 pathogenic STR）"
        : tier === "STR-I" ? "（無 intermediate / borderline STR）"
        : "（無 normal / no-threshold STR 資料）"
      }</div>`;
      panel.appendChild(empty);
      return;
    }
    const body = document.createElement("div");
    body.className = "block-body open";
    ids.forEach((id, i) => {
      const v = state.data?.str_variants?.[id];
      if (!v) return;
      body.appendChild(renderStrCard(v, id, { index: i + 1 }));
    });
    panel.appendChild(body);
  });
  applyStrTabActive();
}

function applyStrTabActive() {
  const panels = document.getElementById("str-tab-panels");
  if (!panels) return;
  panels.querySelectorAll(".tier-panel").forEach(p => {
    p.classList.toggle("active", p.dataset.tier === activeStrTab);
  });
}

function _strClassificationClass(v) {
  const c = String(v?.CLASSIFICATION || "").toLowerCase();
  if (c === "pathogenic") return "str-class-pathogenic";
  if (c === "intermediate" || c === "borderline") return "str-class-intermediate";
  if (c === "no_threshold") return "str-class-no-threshold";
  return "str-class-normal";
}

function _strThresholdParts(v) {
  const parts = [];
  if (v.BENIGN_MIN || v.BENIGN_MAX) {
    parts.push(`Benign ${escapeHtml(v.BENIGN_MIN || "—")}–${escapeHtml(v.BENIGN_MAX || "—")}`);
  }
  if (v.INTERMEDIATE_MIN || v.INTERMEDIATE_MAX) {
    parts.push(`Intermediate ${escapeHtml(v.INTERMEDIATE_MIN || "—")}–${escapeHtml(v.INTERMEDIATE_MAX || "—")}`);
  }
  if (v.PATHOGENIC_MIN || v.PATHOGENIC_MAX) {
    parts.push(`Pathogenic ${escapeHtml(v.PATHOGENIC_MIN || "—")}–${escapeHtml(v.PATHOGENIC_MAX || "—")}`);
  }
  return parts.join(" · ");
}

function renderStrCard(v, id, opts = {}) {
  const card = document.createElement("div");
  card.className = `variant-card str-card ${_strClassificationClass(v)}`;
  card.dataset.variantId = id;
  const coord = [v.CHROM, v.POS && `${v.POS}-${v.END || v.POS}`].filter(Boolean).join(":");
  const threshold = _strThresholdParts(v) || "Threshold not available";
  card.innerHTML = `
    <div class="variant-card-header str-card-header">
      <div class="variant-title">
        ${opts.index ? `<span class="rank-badge">${opts.index}</span>` : ""}
        <span class="gene">${escapeHtml(v.GENE || "STR")}</span>
        <span class="muted">${escapeHtml(v.STR_ID || "")}</span>
      </div>
      <span class="str-class-badge">${escapeHtml(v.CLASSIFICATION || "normal")}</span>
    </div>
    <div class="str-subtitle">${escapeHtml(v.DISEASE || "—")} · ${escapeHtml(v.INHERITANCE || "—")} · ${escapeHtml(v.TYPE || "—")} · ${escapeHtml(v.MOTIF || "—")}</div>
    <div class="str-repeat-grid">
      <div><span class="label">Allele 1</span><strong>${escapeHtml(v.REPCN_A1 || "—")}</strong></div>
      <div><span class="label">Allele 2</span><strong>${escapeHtml(v.REPCN_A2 || "—")}</strong></div>
      <div><span class="label">CI</span><strong>${escapeHtml(v.REPCI || "—")}</strong></div>
      <div><span class="label">DP</span><strong>${escapeHtml(v.DP || "—")}</strong></div>
    </div>
    <div class="str-threshold">${threshold}</div>
    <details class="str-detail">
      <summary>詳細</summary>
      <div class="str-detail-grid">
        <div><span class="label">Locus structure</span><span>${escapeHtml(v.LOCUS_STRUCTURE || "—")}</span></div>
        <div><span class="label">Coordinate</span><span>${escapeHtml(coord || "—")}</span></div>
        <div><span class="label">Pipeline</span><span>${escapeHtml(v.PIPELINE || "—")}</span></div>
      </div>
    </details>`;
  return card;
}

// Click dispatch for all tier-tab groups (SNV, CNV/SV, Mito, STR).
// The tab's data-tier tells us which group, so the active-class toggle
// stays scoped to that group's bar.
document.addEventListener("click", ev => {
  const tab = ev.target.closest(".tier-tab");
  if (!tab) return;
  const tier = tab.dataset.tier;
  if (!tier) return;
  let barId, current, setActive, applyActive;
  if (CNV_SV_TIER_ORDER.includes(tier)) {
    barId = "cnv-sv-tab-bar"; current = activeCnvSvTab;
    setActive = t => { activeCnvSvTab = t; }; applyActive = applyCnvSvTabActive;
  } else if (MITO_TIER_ORDER.includes(tier)) {
    barId = "mito-tab-bar"; current = activeMitoTab;
    setActive = t => { activeMitoTab = t; }; applyActive = applyMitoTabActive;
  } else if (STR_TIER_ORDER.includes(tier)) {
    barId = "str-tab-bar"; current = activeStrTab;
    setActive = t => { activeStrTab = t; }; applyActive = applyStrTabActive;
  } else {
    barId = "tier-tab-bar"; current = activeTierTab;
    setActive = t => { activeTierTab = t; };
    applyActive = renderActiveSnvTier;
  }
  if (tier === current) return;
  setActive(tier);
  document.querySelectorAll(`#${barId} .tier-tab`).forEach(b => {
    b.classList.toggle("active", b.dataset.tier === tier);
  });
  applyActive();
});

// ---------- Mitochondria variant card -----------------------------
const MITO_LOCUS_LABELS = {
  protein: "protein-coding", tRNA: "tRNA", rRNA: "rRNA",
  control: "control region", intergenic: "intergenic", unknown: "—",
};

function _mitoExternalLinks(v) {
  // gnomAD v3 has a dedicated mtDNA dataset; M-<pos>-<ref>-<alt> works
  // for SNVs (gnomAD normalises).
  const links = [];
  if (v.REF && v.ALT) {
    links.push({
      label: "gnomAD-MT",
      href: `https://gnomad.broadinstitute.org/variant/M-${v.POS}-${escapeAttr(v.REF)}-${escapeAttr(v.ALT)}?dataset=gnomad_r3`,
    });
  }
  if (v.clinvar_variation_id) {
    links.push({
      label: "ClinVar",
      href: `https://www.ncbi.nlm.nih.gov/clinvar/variation/${encodeURIComponent(v.clinvar_variation_id)}/`,
    });
  }
  return links;
}

function _mitoReviewerStatusSel(id) {
  const status = (state.reports?.status?.[id]) || "";
  return _renderStatusRadio(id, status, statusOptions("candidate"));
}

function _mitoHeteroplasmy(v) {
  const h = v.heteroplasmy;
  if (h == null || !Number.isFinite(Number(h))) return "—";
  return `${(Number(h) * 100).toFixed(1)}%`;
}

function _mitoConsequenceLabel(v) {
  return (v.consequence || "—");
}

function _formatMitoAf(v) {
  const parts = [];
  const add = (label, val) => {
    if (val == null || val === "" || val === ".") return;
    const n = Number(val);
    parts.push(Number.isFinite(n) ? `${label} ${(n * 100).toPrecision(3)}%` : `${label} ${val}`);
  };
  add("hom", v.gnomad_mito_af_hom);
  add("het", v.gnomad_mito_af_het);
  add("AF", v.gnomad_mito_af);
  if (v.gnomad_mito_an) parts.push(`AN ${v.gnomad_mito_an}`);
  return parts.join(" · ") || "—";
}

function _formatMitoInhouseAf(v) {
  if (v.inhouse_af == null || !Number.isFinite(Number(v.inhouse_af))) return "—";
  let text = fmtNum(Number(v.inhouse_af), 5);
  if (v.inhouse_ac != null && v.inhouse_an != null) {
    text += ` (${v.inhouse_ac}/${v.inhouse_an}`;
    const carrierKinds = [];
    if (v.inhouse_nhom != null) carrierKinds.push(`hom ${v.inhouse_nhom}`);
    if (v.inhouse_het_mt != null) carrierKinds.push(`het ${v.inhouse_het_mt}`);
    if (carrierKinds.length) text += `; ${carrierKinds.join(" · ")}`;
    text += ")";
  }
  return text;
}

const _MITO_INHOUSE_AF_TITLE = "院內 WGS cohort 的 mtDNA carrier frequency：AC 是帶有此 ALT 的樣本數，AN 是該位點可判讀的粒線體樣本數；hom/het 分別為 homoplasmic/heteroplasmic carriers。此欄只供辨識院內常見或重現變異，不直接用於 ACMG 分級。";

function _mitoClinvarDiseaseList(v, id) {
  const diseases = Array.isArray(v.clinvar_diseases) ? v.clinvar_diseases : [];
  if (!diseases.length) return "";
  const picked = getEdit(id, "report_diseases_clinvar") || {};
  const rows = diseases.map((d, i) => {
    const key = String(i);
    const checked = picked[key] ? "checked" : "";
    return `<label class="disease-row mito-clinvar-disease">
      <input type="checkbox" class="mito-disease-pick" data-id="${escapeAttr(id)}" data-idx="${escapeAttr(key)}" ${checked} title="報告要發這個 ClinVar disease" />
      <span class="disease-summary-text">${escapeHtml(d)}</span>
    </label>`;
  });
  return `<div class="cnv-sv-section">
    <div class="cnv-sv-section-title">ClinVar disease</div>
    <div class="disease-list">${rows.join("")}</div>
  </div>`;
}

// Mutect2-mito FILTER flag → plain-Chinese gloss (shown as a tooltip).
const MITO_FILTER_GLOSS = {
  PASS:             "通過所有過濾",
  weak_evidence:    "變異訊號弱（likelihood 未達門檻）— 常見於低 heteroplasmy 雜訊位點",
  base_qual:        "alt allele 的中位 base quality 偏低",
  blacklisted_site: "落在 mtDNA 已知問題區（poly-C tract、NUMT 高相似區等黑名單）",
  possible_numt:    "疑似來自核基因組的 mtDNA 偽基因片段（NUMT）",
  contamination:    "疑似樣本污染",
  strand_bias:      "證據只來自單一 read 方向",
  strict_strand:    "alt allele 在兩個 read 方向都沒被代表到",
  slippage:         "STR 區域的 polymerase slippage",
  map_qual:         "mapping quality 異常（ref 與 alt 差異大）",
  position:         "alt 變異離 read 末端太近",
  clustered_events: "附近 somatic events 過多",
  haplotype:        "靠近同一 haplotype 上被過濾掉的變異",
  multiallelic:     "此位點 alt allele 過多",
  fragment:         "ref/alt 的中位 fragment length 差異過大",
};
function _mitoFilterTitle(filt) {
  const parts = (filt || "").split(";").map(s => s.trim()).filter(Boolean);
  if (!parts.length) return MITO_FILTER_GLOSS.PASS;
  return parts.map(p => `${p}：${MITO_FILTER_GLOSS[p] || "（未知旗標）"}`).join("\n");
}
const _MITO_TLOD_TITLE = "Mutect2 tumor LOD：log10(變異存在 / 不存在) 的 likelihood ratio。越高 = 越確定是真變異（非測序錯誤）；一般 >6 算可靠，1-2 多為雜訊。";

function _renderMitoDetailBox(v, id) {
  const filt = v.filter && v.filter !== "." ? v.filter : "";
  const tlod = (v.TLOD != null) ? Number(v.TLOD).toFixed(2) : "—";
  const ad   = v.AD || "—";
  const dp   = (v.depth != null) ? v.depth : "—";
  const consL = _mitoConsequenceLabel(v);
  // Mito ACMG override — the mito pipeline does not provide an ACMG class, so
  // the reviewer picks one manually here. Persisted to
  // state.reports.edits[id].ACMG_classification_mito and consumed by
  // the docx report (`_acmg_label` → mito column + note-2 wording).
  const mitoAcmg = (getEdit(id, "ACMG_classification_mito") || "").trim();
  const mitoAcmgSig = classifySignificance(mitoAcmg) || "";
  const acmgOpts = ["", "Pathogenic", "Likely pathogenic", "Uncertain significance",
                    "Likely benign", "Benign"];
  const acmgSelect = `
    <select class="mito-acmg-select ${mitoAcmgSig}" data-id="${escapeAttr(id)}">
      ${acmgOpts.map(o => `<option value="${escapeAttr(o)}" ${o===mitoAcmg?"selected":""}>${o || "—"}</option>`).join("")}
    </select>`;
  const prioRow = v.prio
    ? `<div class="cnv-sv-prio"><strong>In-house prioritization</strong>${_annotationHint("In-house prioritization", _prioHintLines(v, "mito"))}<strong>:</strong> <span class="prio-score">${escapeHtml(_prioScoreText(v))}</span></div>`
    : "";
  return `<div class="cnv-sv-detail-box">
    ${prioRow}
    <div class="cnv-sv-detail-row">
      <span><strong>ACMG:</strong> ${acmgSelect}</span>
      <span><strong>變化:</strong> ${escapeHtml(v.REF || "?")}→${escapeHtml(v.ALT || "?")}</span>
      <span><strong>類型:</strong> ${escapeHtml(MITO_LOCUS_LABELS[v.locus_type] || v.locus_type || "—")}</span>
      <span><strong>Heteroplasmy:</strong> ${_mitoHeteroplasmy(v)} <span class="muted">(AD ${escapeHtml(ad)} · DP ${dp})</span></span>
      ${v.genotype ? `<span><strong>GT:</strong> ${escapeHtml(v.genotype)}</span>` : ""}
      ${filt ? `<span data-tip="${escapeAttr(_mitoFilterTitle(filt))}"><strong>Filter:</strong> ${escapeHtml(filt)} <span class="muted" style="cursor:help">ⓘ</span></span>` : ""}
    </div>
    <div class="cnv-sv-detail-row">
      <span><strong>Consequence:</strong> ${escapeHtml(consL)}</span>
      ${v.impact ? `<span><strong>Impact:</strong> ${escapeHtml(v.impact)}</span>` : ""}
      ${v.biotype ? `<span><strong>Biotype:</strong> ${escapeHtml(v.biotype)}</span>` : ""}
      ${v.aa_change ? `<span><strong>Protein change:</strong> ${escapeHtml(v.aa_change)}</span>` : ""}
      <span><strong>ClinVar:</strong> ${renderClinvarValue(v.CLNSIG, v.CLNSIGCONF, v.clinvar_stars)}</span>
      ${v.TLOD != null ? `<span data-tip="${escapeAttr(_MITO_TLOD_TITLE)}"><strong>TLOD:</strong> ${tlod} <span class="muted" style="cursor:help">ⓘ</span></span>` : ""}
    </div>
    <div class="cnv-sv-detail-row mito-af-row">
      <span><strong>AF_gnomAD:</strong> ${escapeHtml(_formatMitoAf(v))}</span>
      <span data-tip="${escapeAttr(_MITO_INHOUSE_AF_TITLE)}"><strong>AF_nckuh:</strong> ${escapeHtml(_formatMitoInhouseAf(v))} <span class="muted" style="cursor:help">ⓘ</span></span>
    </div>
  </div>`;
}

function renderMitoCard(v, id, opts = {}) {
  const card = document.createElement("div");
  card.className = "variant-card mito-card";
  card.dataset.id = id;
  const idxTxt = opts.index ? `<span class="card-idx">#${opts.index}</span>` : "";
  const locusCls = `mito-locus-${(v.locus_type || "unknown")}`;
  const locusPill = `<span class="mito-locus-pill ${locusCls}">${escapeHtml(MITO_LOCUS_LABELS[v.locus_type] || v.locus_type || "—")}</span>`;
  const hgvs = v.HGVS_M || `m.${v.POS}${v.REF}>${v.ALT}`;
  const links = _mitoExternalLinks(v).map(l =>
    `<a href="${escapeAttr(l.href)}" target="_blank" rel="noopener">${escapeHtml(l.label)}</a>`
  ).join("");
  const igvLink = `<a href="#" class="btn-igv" data-id="${escapeAttr(id)}" title="在 IGV 內檢視">IGV</a>`;
  const comment = (getEdit(id, "comment") || "");
  card.innerHTML = `
    <div class="variant-head">
      ${idxTxt}
      ${_mitoReviewerStatusSel(id)}
      ${locusPill}
      <span class="cnv-sv-pos">${v.gene_symbol ? `${escapeHtml(v.gene_symbol)} ` : ""}${escapeHtml(hgvs)}<button class="btn-copy" data-copy="${escapeAttr((v.gene_symbol ? v.gene_symbol + " " : "") + hgvs)}" title="複製">${COPY_ICON_SVG}</button>
      </span>
      <span class="mito-het-badge" title="heteroplasmy fraction">${_mitoHeteroplasmy(v)}</span>
      <span style="flex:1"></span>
      <span class="ext-links">${igvLink}${links}</span>
    </div>
    ${_renderMitoDetailBox(v, id)}
    ${_mitoClinvarDiseaseList(v, id)}
    <div class="cnv-sv-section cnv-sv-comment">
      <div class="cnv-sv-section-title">Comment</div>
      <textarea class="cnv-sv-comment-text" data-id="${escapeAttr(id)}" rows="2" placeholder="備註">${escapeHtml(comment)}</textarea>
    </div>
  `;
  return card;
}

// ---------- CNV / SV variant card rendering ----------------------
//
// One card per AnnotSV record. Layout mirrors the SNV variant card's
// visual language (header pills + collapsible body + status dropdown
// + comment + disease list) but the fields are SV-specific:
//   • position / type / cytoband / length / copy-number
//   • AnnotSV's own ACMG class (1-5) and ranking score
//   • per-gene table built from split rows (Tx / Location / OMIM)
//   • pathogenic-region overlap (P_loss / P_gain) + benign AF
//   • AnnotSV reasoning text (collapsed)
//   • per-gene selectable disease rows joined from the platform OMIM data
//   • selectable pathogenic-region overlap diseases
//
// Edits (status / comment / report-disease checkbox) reuse the same
// state.reports.{status,edits} dicts as SNV cards — AnnotSV_IDs and
// SNV chr-pos-ref-alt ids never collide so one flat namespace works.

// ACMG_class 1..5 → human label (drives the per-card dropdown). The
// dropdown writes the integer back; the label only shows in the UI.
const SV_ACMG_LABELS = {
  1: "Benign",
  2: "Likely benign",
  3: "VUS",
  4: "Likely pathogenic",
  5: "Pathogenic",
};
// Mirror of SNV's classifySignificance(): map AnnotSV's 1..5 numeric
// scale onto the SNV sig-* colour classes so the dropdown reads the
// same way visually.
const SV_ACMG_SIG_CLASS = {
  5: "sig-p",
  4: "sig-lp",
  3: "sig-vus",
  2: "sig-lb",
  1: "sig-b",
};

function _renderCnvSvAcmgSelect(id, acmgVal) {
  const sigClass = SV_ACMG_SIG_CLASS[acmgVal] || "";
  return `<select class="cnv-sv-acmg-select ${sigClass}" data-id="${escapeAttr(id)}">
    <option value="" ${acmgVal==null ? "selected" : ""}>—</option>
    ${[5,4,3,2,1].map(n =>
      `<option value="${n}" ${acmgVal===n?"selected":""}>${escapeHtml(SV_ACMG_LABELS[n])}</option>`
    ).join("")}
  </select>`;
}

function _fmtPos(n) {
  if (n == null) return "?";
  return Number(n).toLocaleString();
}

function _fmtBp(n) {
  if (n == null) return "";
  const a = Math.abs(Number(n));
  if (a >= 1e6) return `${(a / 1e6).toFixed(2)}Mb`;
  if (a >= 1e3) return `${(a / 1e3).toFixed(1)}kb`;
  return `${a}bp`;
}

function _normalizeChrom(c) {
  if (!c) return "";
  return String(c).startsWith("chr") ? c : `chr${c}`;
}

function _chromNumber(c) {
  // "chr12" → "12"; "12" → "12"; used for cytoband prefix.
  return String(c || "").replace(/^chr/, "");
}

function _cnvSvExternalLinks(v) {
  const build = state.data?.genome_build === "hg19" ? "hg19" : "hg38";
  const chrom = _normalizeChrom(v.CHROM);
  const region = `${chrom}:${v.POS}-${v.END}`;
  const ucscDb = build === "hg19" ? "hg19" : "hg38";
  const links = [
    { label: "UCSC",     href: `https://genome.ucsc.edu/cgi-bin/hgTracks?db=${ucscDb}&position=${region}` },
    { label: "DECIPHER", href: `https://www.deciphergenomics.org/search/patients/results?q=${encodeURIComponent(region)}` },
    { label: "dbVar",    href: `https://www.ncbi.nlm.nih.gov/dbvar/?term=${encodeURIComponent(region)}` },
  ];
  if (v.gene_symbol) {
    links.push({ label: "GeneCards", href: `https://www.genecards.org/cgi-bin/carddisp.pl?gene=${encodeURIComponent(v.gene_symbol)}` });
  }
  return links;
}

function _cnvSvAcmgClassValue(id, v) {
  // Reviewer-edited override (numeric 1-5) takes precedence; falls
  // back to AnnotSV's own ACMG_class.
  const edited = getEdit(id, "ACMG_class_sv");
  if (edited != null && edited !== "") return Number(edited);
  return (v.acmg_class != null) ? Number(v.acmg_class) : null;
}

function _renderCnvSvHeader(v, id, opts) {
  const sourceLabel = v.source === "cnv" ? "CNV" : "SV";
  const typeChip = `<span class="sv-type-pill sv-type-${escapeAttr(v.sv_type || "")}">${escapeHtml(v.sv_type || "?")}</span>`;
  const chrom = _normalizeChrom(v.CHROM);
  const cytoBoth = v.cytoband ? `${_chromNumber(v.CHROM)}${v.cytoband}` : "";
  const lengthPart = v.length != null ? _fmtBp(v.length) : "";
  const region = `${chrom}:${_fmtPos(v.POS)}-${_fmtPos(v.END)}`;
  const regionRaw = `${chrom}:${v.POS}-${v.END}`;
  // SNV-card-style status dropdown (1/2/C/0/X). Reuses the same
  // state.reports.status dict + the same options as SNV — picking C
  // routes the variant into the Candidate variants report section.
  const status = (state.reports?.status?.[id]) || "";
  const statusSel = _renderStatusRadio(id, status, statusOptions("candidate"));
  const idxTxt = opts.index ? `<span class="card-idx">#${opts.index}</span>` : "";
  const extLinks = _cnvSvExternalLinks(v).map(l =>
    `<a href="${escapeAttr(l.href)}" target="_blank" rel="noopener">${escapeHtml(l.label)}</a>`
  ).join("");
  const igvLink = `<a href="#" class="btn-igv" data-id="${escapeAttr(id)}" title="在 IGV 內檢視">IGV</a>`;

  return `<div class="variant-head">
    ${idxTxt}
    ${statusSel}
    <span class="cnv-sv-source-tag">${sourceLabel}</span>
    ${typeChip}
    ${_cnvSvIsCommon(v) ? `<span class="badge badge-inhouse-common" title="${escapeAttr(_cnvSvRecurrenceTip())}">院內常見</span>` : ""}
    <span class="cnv-sv-pos">${escapeHtml(region)}<button class="btn-copy" data-copy="${escapeAttr(regionRaw)}" title="複製座標">${COPY_ICON_SVG}</button>
      ${lengthPart ? ` <span class="muted" style="font-size:11px">· ${escapeHtml(lengthPart)}</span>` : ""}
      ${cytoBoth ? ` <span class="muted" style="font-size:11px">· ${escapeHtml(cytoBoth)}</span>` : ""}
    </span>
    <span class="ext-links">${igvLink}${extLinks}</span>
  </div>`;
}

function _renderCnvRescueEvidence(v) {
  const events = v.cnv_rescue_events || (v.cnv_rescue ? [v.cnv_rescue] : []);
  if (!events.length) return "";
  const locus = r => r ? `${r.chrom}:${r.pos}-${r.end}` : "—";
  const integratedReview = events.some(e => e.policy_version >= 2);
  return `<details class="cnv-sv-reasoning cnv-rescue-evidence">
    <summary>${integratedReview ? "DRAGEN CNV evidence" : "SV-supported rescue"}${v.is_merged_parent ? ` · ${events.length} 個片段` : ""}</summary>
    ${events.map(e => `<div class="cnv-rescue-event">
      <div>${e.rule === "PASS" ? `<strong>DRAGEN PASS</strong> · ${e.svclaim === "DJ" ? "Depth + junction support" : "Depth support"}` : `<strong>Rule ${escapeHtml(e.rule)}:</strong> ${e.rule === "A" ? "DRAGEN 完整配對" : "斷點連結、同類型且雙向重疊 ≥50%"}`}</div>
      ${e.policy_version >= 2 || !e.original ? "" : `<div>原始 CNV（VCF POS–END）：${escapeHtml(locus(e.original))} · Filter: ${escapeHtml(e.original.filter)} · Qual: ${escapeHtml(e.original.qual)}</div>`}
      <div>整合後（VCF POS–END）：${escapeHtml(locus(e.integrated))}${e.policy_version >= 2 ? ` · Filter: ${escapeHtml(e.integrated.filter)} · Qual: ${escapeHtml(e.integrated.qual)}` : ""}</div>
      ${(e.sv_support || []).map(s => `<div>支持 SV：${escapeHtml(s.original_sv_id || s.id)}${s.chrom ? ` · ${escapeHtml(locus(s))}` : ""}${s.cnv_overlap != null ? ` · 重疊 CNV ${(100 * s.cnv_overlap).toFixed(2)}% / SV ${(100 * s.sv_overlap).toFixed(2)}%` : ""}</div>`).join("")}
    </div>`).join("")}
  </details>`;
}

function _renderCnvSvDetailBox(v, id) {
  const cn = (v.copy_number != null) ? ` · CN ${v.copy_number}` : "";
  const filter = v.filter && v.filter !== "." ? v.filter : "PASS";
  const qual = (v.qual != null) ? Number(v.qual).toFixed(2) : "—";
  const zyg = v.zygosity || "—";
  // ACMG dropdown borrows SNV's sig-* colour scale (sig-p…sig-b) so
  // the field colour matches the rest of the app — Pathogenic red,
  // VUS yellow, etc. AnnotSV's numeric class is the default; the
  // reviewer's override lives on state.reports.edits[id].ACMG_class_sv
  // (separate field from SNV's `ACMG_classification` so they don't
  // collide).
  const acmgVal = _cnvSvAcmgClassValue(id, v);
  const acmgSelect = _renderCnvSvAcmgSelect(id, acmgVal);
  const score = (v.ranking_score != null) ? Number(v.ranking_score).toFixed(2) : "—";
  const reasoning = v.ranking_criteria
    ? (() => {
        const items = v.ranking_criteria.split(";").map(s => s.trim()).filter(Boolean);
        return `<details class="cnv-sv-reasoning">
          <summary>AnnotSV 評分依據 <span class="cnv-sv-reasoning-score"><strong>Score:</strong> ${escapeHtml(score)}</span></summary>
          <ul class="cnv-sv-reasoning-list">${
            items.map(s => `<li><code>${escapeHtml(s)}</code></li>`).join("")
          }</ul>
        </details>`;
      })()
    : `<div class="cnv-sv-reasoning"><strong>Score:</strong> ${escapeHtml(score)}</div>`;

  // Disease-related gene count = genes with a non-empty OMIM
  // phenotype text. OMIM_morbid would be the strictest signal but we
  // don't always parse it; OMIM_phenotype non-empty is a reliable
  // proxy and is the same field we already render in the gene table.
  const totalGenes = (v.gene_count != null) ? v.gene_count : (v.genes || []).length;
  const diseaseGenes = (v.genes || []).filter(g => g.omim_phenotype).length;
  const geneCountText = totalGenes != null
    ? `${totalGenes}（疾病相關：${diseaseGenes}）`
    : "—";

  const recInfo = state.data?.cnv_recurrence;
  const recurrenceSpan = recInfo?.enabled && v.cnv_recurrence
    ? `<span class="cnv-sv-recurrence"><strong>院內頻率（${escapeHtml(recInfo.group_label || "")}）</strong>${_annotationHint("院內頻率", [_cnvSvRecurrenceTip()])}<strong>:</strong> ${escapeHtml(_cnvSvRecurrenceText(v.cnv_recurrence))}</span>`
    : "";
  const prioKind = String(v.source || "cnv").toLowerCase() === "sv" ? "sv" : "cnv";
  const prioRow = v.prio
    ? `<div class="cnv-sv-prio"><strong>In-house prioritization</strong>${_annotationHint("In-house prioritization", _prioHintLines(v, prioKind))}<strong>:</strong> <span class="prio-score">${escapeHtml(_prioScoreText(v, _cnvSvPrioRank(id)))}</span></div>`
    : "";
  return `<div class="cnv-sv-detail-box">
    ${prioRow}
    <div class="cnv-sv-detail-row">
      <span><strong>ACMG:</strong> ${acmgSelect}</span>
      <span><strong>涵蓋基因數:</strong> ${escapeHtml(geneCountText)}</span>
      <span><strong>基因型:</strong> ${escapeHtml(v.GT || "—")} (${escapeHtml(zyg)})${cn}</span>
      <span><strong>Filter:</strong> ${escapeHtml(filter)}</span>
      <span><strong>Qual:</strong> ${qual}</span>
      ${recurrenceSpan}
    </div>
    ${reasoning}
    ${_renderCnvRescueEvidence(v)}
  </div>`;
}

function _cnvReportDiseaseItems(id) {
  const picked = getEdit(id, "report_disease_items") || {};
  return (picked && typeof picked === "object" && !Array.isArray(picked)) ? picked : {};
}

function _cnvOmimDiseaseKey(g, association) {
  const slot = association?.omim_slot || association?.id || association?.display_name || "";
  return `omim:${g.gene || ""}:${g.omim_id || ""}:${slot}`;
}

function _renderCnvGeneDiseases(g, id) {
  const associations = (g.disease_associations || [])
    .filter(association => association?.source_kind === "omim");
  if (!associations.length) return "";
  const picked = _cnvReportDiseaseItems(id);
  const visibleLimit = 2;
  const rows = associations.map((association, rowIndex) => {
    const key = _cnvOmimDiseaseKey(g, association);
    const label = association.display_name || diseaseAssociationSummary(association);
    const summary = diseaseAssociationSummary(association) || label;
    const detail = diseaseAssociationDetail(association) || summary;
    const checked = picked[key] ? "checked" : "";
    const badges = diseaseSourceBadges(association, ["OMIM"]);
    const extraClass = rowIndex >= visibleLimit ? " cnv-disease-extra" : "";
    return `<details class="disease-row disease-row-omim cnv-gene-disease${extraClass}">
      <summary><input type="checkbox" class="cnv-report-disease-pick" data-id="${escapeAttr(id)}"
        data-idx="${escapeAttr(key)}" data-label="${escapeAttr(label)}" data-source="omim"
        data-gene="${escapeAttr(g.gene || "")}" data-phenotype-mim="${escapeAttr(association.phenotype_mim || "")}"
        data-inheritance="${escapeAttr(association.inheritance || "")}" ${checked}
        title="報告要發這個疾病" /><span class="disease-summary-text">${escapeHtml(summary)}</span><span class="disease-source-badges">${badges}</span></summary>
      <div class="disease-detail">${escapeHtml(detail)}<button type="button" class="disease-collapse">▴ 收合</button></div>
    </details>`;
  });
  const hiddenCount = Math.max(0, associations.length - visibleLimit);
  const toggle = hiddenCount
    ? `<button type="button" class="cnv-disease-list-toggle" aria-expanded="false"
         data-collapsed-label="▾ 展開其餘 ${hiddenCount} 個疾病" data-expanded-label="▴ 收合">▾ 展開其餘 ${hiddenCount} 個疾病</button>`
    : "";
  return `<div class="cnv-gene-disease-list cnv-disease-collapsible">${rows.join("")}${toggle}</div>`;
}

function _renderCnvSvGeneRow(g, id) {
  const pickedGenes = getEdit(id, "report_genes") || {};
  const checked = pickedGenes[g.gene] ? "checked" : "";
  const triggerMark = g.in_panel ? `<span class="pheno-star" title="HPO/panel match">★</span>` : "";
  const omimCell = g.omim_id
    ? `<a href="https://www.omim.org/entry/${escapeAttr(g.omim_id)}" target="_blank" rel="noopener">${escapeHtml(g.omim_id)}</a>`
    : "—";
  const cdsPct = (g.overlap_cds_pct != null)
    ? `${Math.round(Number(g.overlap_cds_pct))}%` : "—";
  const fmtWeight = w => (w % 1 === 0) ? String(w | 0) : Number(w).toFixed(1);
  const pheno = (g.pheno_total && g.pheno_total > 0)
    ? `${fmtWeight(g.pheno_matched || 0)}/${fmtWeight(g.pheno_total)}`
    : "—";
  const inh = g.omim_inheritance || "";
  const phenAll = g.omim_phenotype || "";
  const diseaseOptions = _renderCnvGeneDiseases(g, id);
  const noRelationships = g.omim_no_relationships ? OMIM_NO_RELATIONSHIPS_HTML : "";
  const phenotypeCell = noRelationships + (diseaseOptions || (noRelationships && !phenAll ? ""
    : `<span class="gene-clip-fallback">${escapeHtml((phenAll || "").split("\n")[0]) || "—"}</span>`));
  const phenotypeAttrs = diseaseOptions || (noRelationships && !phenAll)
    ? `class="cnv-gene-phenotype-cell"`
    : `class="cnv-gene-phenotype-cell gene-clip-cell" data-full="${escapeAttr(phenAll)}" title="點此展開"`;
  const sameGeneCell = g.gene
    ? `<button class="same-gene-btn" data-gene="${escapeAttr(g.gene)}" type="button" title="列出 ${escapeAttr(g.gene)} 的所有 SNV/Indel + CNV/SV 變異">搜尋同基因</button>`
    : "";
  return `<tr class="${g.in_panel ? "gene-row-in-panel" : ""}" data-gene="${escapeAttr(g.gene || "")}">
    <td class="gene-pick-cell"><input type="checkbox" class="gene-pick" data-id="${escapeAttr(id)}" data-gene="${escapeAttr(g.gene || "")}" ${checked} title="勾選=放進報告" /></td>
    <td><strong>${escapeHtml(g.gene || "?")}</strong>${triggerMark}</td>
    <td>${escapeHtml(g.tx || "")}</td>
    <td>${escapeHtml(g.location || "")}</td>
    <td>${cdsPct}</td>
    <td class="gene-clip-cell" data-full="${escapeAttr(inh)}" title="點此展開">${escapeHtml(inh) || "—"}</td>
    <td>${omimCell}</td>
    <td ${phenotypeAttrs}>${phenotypeCell}</td>
    <td>${pheno}</td>
    <td class="gene-search-cell">${sameGeneCell}</td>
  </tr>`;
}

function _cnvSvGeneTableHead() {
  return `<thead><tr>
    <th></th><th>Gene</th><th>Tx</th><th>Location</th><th>CDS%</th>
    <th>Inheritance</th><th>OMIM</th><th>Phenotype</th><th>Pheno</th><th></th>
  </tr></thead>`;
}

function _cnvSvVisibleGenes(v) {
  const full = [...(v.genes || []), ...(v.genes_overflow || [])];
  const relevant = full.filter(g => g.in_panel);
  const unrelated = full.filter(g => !g.in_panel).sort((a, b) =>
    Number(Boolean(b.omim_phenotype)) - Number(Boolean(a.omim_phenotype))
    || String(a.gene || "").localeCompare(String(b.gene || "")));
  const fillCount = Math.max(0, 5 - relevant.length);
  return {
    visible: [...relevant, ...unrelated.slice(0, fillCount)],
    hiddenFull: unrelated.slice(fillCount),
  };
}

function _renderCnvSvGeneTable(v, id) {
  // Backend trims `genes` to the visible-table set (≤10 rows + any
  // in-panel overflow), and ships the long tail in `genes_compact`
  // with only the chip-display fields. `genes_total` is the original
  // gene_count so the section header reads correctly.
  const genes = v.genes || [];
  const genesCompact = v.genes_compact || [];
  const genesOverflow = v.genes_overflow || [];
  const total = (v.genes_total != null) ? v.genes_total : genes.length + genesOverflow.length + genesCompact.length;
  if (!total) return "";

  const { visible, hiddenFull } = _cnvSvVisibleGenes(v);
  const visibleRows = visible.map(g => _renderCnvSvGeneRow(g, id)).join("");

  // Overflow body is rendered lazily on first <details> open. For
  // SVs that span 1500+ genes, eagerly building the chip DOM was
  // adding ~100 ms per card even though the panel was hidden.
  const overflowCount = hiddenFull.length + genesCompact.length;
  let overflowHtml = "";
  if (overflowCount) {
    overflowHtml = `<details class="cnv-sv-gene-overflow" data-id="${escapeAttr(id)}" data-rendered="0">
      <summary class="muted">展開其餘 ${overflowCount} 個基因…</summary>
      <div class="gene-overflow-body"></div>
    </details>`;
  }

  return `<div class="cnv-sv-section">
    <div class="cnv-sv-section-title">基因 (${total})</div>
    <table class="cnv-sv-gene-table">${_cnvSvGeneTableHead()}<tbody>${visibleRows}</tbody></table>
    ${overflowHtml}
  </div>`;
}

function _renderCnvSvOverlap(v, id) {
  // Type-specific filter: a deletion only meaningfully overlaps loss
  // pathogenic regions; a duplication only gain regions; everything
  // else (INV / INS / TRA) shows all three so reviewers can pick.
  const allowed = new Set();
  if (v.sv_type === "DEL") allowed.add("p_loss");
  else if (v.sv_type === "DUP") allowed.add("p_gain");
  else { allowed.add("p_loss"); allowed.add("p_gain"); allowed.add("p_ins"); }

  // Pathogenic disease choices use a count-based collapse so the first five
  // are always readable regardless of line wrapping. Benign evidence keeps
  // the older line-clamp treatment in `_renderCnvSvBenign` below.
  const groups = [];
  for (const [key, label] of [["p_loss", "P_loss"], ["p_gain", "P_gain"], ["p_ins", "P_ins"]]) {
    if (!allowed.has(key)) continue;
    const p = v[key];
    if (!p || (!p.phens && !(p.sources || []).length)) continue;
    const diseases = (p.diseases || String(p.phens || "").split(/[;\n]+/)
      .map(value => value.replaceAll("_", " ").trim()).filter(Boolean));
    const picked = _cnvReportDiseaseItems(id);
    const visibleLimit = 5;
    const phenLine = diseases.length ? `<div class="cnv-sv-overlap-phen cnv-disease-collapsible">${diseases.map((label, diseaseIndex) => {
      const selectionKey = `overlap:${key}:${label}`;
      const checked = picked[selectionKey] ? "checked" : "";
      const extraClass = diseaseIndex >= visibleLimit ? " cnv-disease-extra" : "";
      return `<label class="cnv-overlap-disease-option${extraClass}"><input type="checkbox" class="cnv-report-disease-pick"
        data-id="${escapeAttr(id)}" data-idx="${escapeAttr(selectionKey)}" data-label="${escapeAttr(label)}"
        data-source="overlap" data-overlap-type="${escapeAttr(key)}" ${checked} title="報告要發這個疾病" />
        <span>${escapeHtml(label)}</span></label>`;
    }).join("")}${diseases.length > visibleLimit
      ? `<button type="button" class="cnv-disease-list-toggle" aria-expanded="false"
           data-collapsed-label="▾ 展開其餘 ${diseases.length - visibleLimit} 個疾病" data-expanded-label="▴ 收合">▾ 展開其餘 ${diseases.length - visibleLimit} 個疾病</button>`
      : ""}</div>` : "";
    const sources = p.sources || [];
    const sourcesHtml = sources.length
      ? `<div class="muted cnv-sv-overlap-sources">${sources.map(escapeHtml).join("； ")}</div>`
      : "";
    groups.push(`<div class="cnv-sv-overlap-row">
      <div class="cnv-sv-overlap-head"><strong>${label}:</strong></div>
      <div class="cnv-sv-overlap-content cnv-sv-overlap-content-counted">${phenLine}${sourcesHtml}</div>
    </div>`);
  }
  if (!groups.length) {
    return `<div class="cnv-sv-section">
      <div class="cnv-sv-section-title">已知致病區域重疊</div>
      <div class="cnv-sv-overlap-empty muted">無已知致病區域重疊</div>
    </div>`;
  }
  return `<div class="cnv-sv-section">
    <div class="cnv-sv-section-title">已知致病區域重疊</div>
    ${groups.join("")}
  </div>`;
}

function _renderCnvSvBenign(v) {
  // Type-specific filter mirrors the pathogenic-overlap one:
  // DEL → B_loss, DUP → B_gain, INV / INS / TRA → all four blocks.
  const allowed = new Set();
  if (v.sv_type === "DEL") allowed.add("b_loss");
  else if (v.sv_type === "DUP") allowed.add("b_gain");
  else { allowed.add("b_loss"); allowed.add("b_gain"); allowed.add("b_ins"); allowed.add("b_inv"); }

  const groups = [];
  for (const [key, label] of [["b_loss","B_loss"], ["b_gain","B_gain"], ["b_ins","B_ins"], ["b_inv","B_inv"]]) {
    if (!allowed.has(key)) continue;
    const b = v[key];
    if (!b || (!b.sources?.length && !b.coords?.length)) continue;
    const afHead = (b.af_max != null)
      ? ` <span class="muted" style="font-size:11px">max AF ${Number(b.af_max).toFixed(4)}</span>`
      : "";
    // Pair source+coord+AF when we can; fall back to source-only line
    // if the lengths don't agree (defensive — AnnotSV usually emits
    // them in lock-step).
    const lines = [];
    const n = Math.max(b.sources.length, b.coords.length, (b.afs || []).length);
    for (let i = 0; i < n; i++) {
      const src   = b.sources[i] || "";
      const coord = b.coords[i] || "";
      const af    = (b.afs && b.afs[i]) || "";
      const segs = [];
      if (src)   segs.push(escapeHtml(src));
      if (coord) segs.push(`<span class="muted">${escapeHtml(coord)}</span>`);
      if (af)    segs.push(`<span class="muted">AF ${escapeHtml(af)}</span>`);
      if (segs.length) lines.push(segs.join(" · "));
    }
    const sourcesHtml = lines.length
      ? `<div class="muted cnv-sv-overlap-sources">${lines.join("； ")}</div>`
      : "";
    groups.push(`<div class="cnv-sv-overlap-row cnv-sv-benign-row">
      <div class="cnv-sv-overlap-head"><strong>${label}:</strong>${afHead}</div>
      <div class="cnv-sv-overlap-content">${sourcesHtml}</div>
      <button type="button" class="cnv-sv-overlap-toggle">▸ 展開全部</button>
    </div>`);
  }
  if (!groups.length) {
    return `<div class="cnv-sv-section">
      <div class="cnv-sv-section-title">已知良性區域重疊</div>
      <div class="cnv-sv-overlap-empty muted">無已知良性區域重疊</div>
    </div>`;
  }
  return `<div class="cnv-sv-section">
    <div class="cnv-sv-section-title">已知良性區域重疊</div>
    ${groups.join("")}
  </div>`;
}

function _renderCnvSvComment(v, id) {
  const comment = (getEdit(id, "comment") || "");
  return `<div class="cnv-sv-section cnv-sv-comment">
    <div class="cnv-sv-section-title">Comment</div>
    <textarea class="cnv-sv-comment-text" data-id="${escapeAttr(id)}" rows="2" placeholder="備註">${escapeHtml(comment)}</textarea>
  </div>`;
}

function _renderCnvSvDisease(v, id) {
  const disease = (getEdit(id, "disease") || "");
  return `<div class="cnv-sv-section cnv-sv-disease">
    <div class="cnv-sv-section-title">Disease</div>
    <textarea class="cnv-sv-disease-text" data-id="${escapeAttr(id)}" rows="2" placeholder="疾病名稱">${escapeHtml(disease)}</textarea>
  </div>`;
}

function renderCnvSvCard(v, id, opts = {}) {
  const card = document.createElement("div");
  card.className = "variant-card cnv-sv-card";
  card.dataset.id = id;
  card.innerHTML = `
    ${_renderCnvSvHeader(v, id, opts)}
    ${_renderCnvSvImpactReason(v, opts.tier)}
    ${_renderCnvSvDetailBox(v, id)}
    ${_renderCnvSvGeneTable(v, id)}
    ${_renderCnvSvOverlap(v, id)}
    ${_renderCnvSvBenign(v)}
    ${_renderCnvSvDisease(v, id)}
    ${_renderCnvSvComment(v, id)}
  `;
  return card;
}

// CNV/SV, Ploidy, and Mito edit hooks. These use the existing
// state.reports.{status, edits} dicts the SNV cards use; AnnotSV_IDs
// and chr-pos-ref-alt SNV ids never collide so one flat namespace is
// fine. Selectors are scoped to these card types so the SNV handlers in
// renderVariantCard's setup don't double-fire. The status dropdown
// itself shares the .status-select class with SNV — its existing
// document-level handler updates state.reports.status keyed by id,
// which works for either kind of variant.
document.addEventListener("change", ev => {
  const t = ev.target;
  const card = t.closest?.(".cnv-sv-card, .ploidy-finding-card, .mito-card");
  if (!card) return;
  const id = card.dataset.id;
  if (!id) return;
  if (t.matches(".gene-pick")) {
    const picked = { ...(getEdit(id, "report_genes") || {}) };
    const gene = t.dataset.gene;
    if (t.checked) picked[gene] = true; else delete picked[gene];
    setEdit(id, "report_genes", picked);
    updateSaveHint();
  } else if (t.matches(".cnv-report-disease-pick")) {
    const picked = { ..._cnvReportDiseaseItems(id) };
    const key = t.dataset.idx;
    if (t.checked) {
      picked[key] = {
        label: t.dataset.label || "",
        source: t.dataset.source || "",
        gene: t.dataset.gene || "",
        phenotype_mim: t.dataset.phenotypeMim || "",
        inheritance: t.dataset.inheritance || "",
        overlap_type: t.dataset.overlapType || "",
      };
    } else {
      delete picked[key];
    }
    setEdit(id, "report_disease_items", picked);
    _syncVariantCheckboxes(".cnv-report-disease-pick", id, key, t.checked, t);
    updateSaveHint();
  } else if (t.matches(".cnv-sv-acmg-select")) {
    setEdit(id, "ACMG_class_sv", t.value);
    _syncEditControls(id, "ACMG_class_sv", t.value);
    renderCnvSvTabBar();
    renderReportSections();
    updateSaveHint();
  } else if (t.matches(".mito-acmg-select")) {
    setEdit(id, "ACMG_classification_mito", t.value);
    t.classList.remove("sig-p","sig-lp","sig-vus","sig-lb","sig-b");
    const sig = classifySignificance(t.value);
    if (sig) t.classList.add(sig);
    try { renderReportSections(); } catch (_e) {}
    updateSaveHint();
  }
});

document.addEventListener("input", ev => {
  const t = ev.target;
  if (!t.matches?.(".cnv-sv-comment-text, .cnv-sv-disease-text")) return;
  const id = t.dataset.id;
  if (!id) return;
  const field = t.matches(".cnv-sv-disease-text") ? "disease" : "comment";
  setEdit(id, field, t.value);
  _syncEditControls(id, field, t.value, t);
  updateSaveHint();
});

// Click on a truncated cell (Inheritance / Phenotype) → expand it
// to show the full text. Click again to collapse. Each cell tracks
// its own state via .gene-clip-expanded so phen and inh expand
// independently.
document.addEventListener("click", ev => {
  const cell = ev.target.closest?.(".cnv-sv-gene-table .gene-clip-cell");
  if (!cell) return;
  if (cell.classList.contains("gene-clip-expanded")) {
    cell.classList.remove("gene-clip-expanded");
    cell.textContent = (cell.dataset.full || "").split("\n")[0] || "—";
  } else {
    cell.classList.add("gene-clip-expanded");
    cell.textContent = cell.dataset.full || "";
  }
});

// Lazy-render the gene-overflow chip body on first <details> open.
// SVs that span thousands of genes shipped ~600 KB of chip DOM up
// front; deferring it keeps card render fast and only pays the cost
// when the reviewer actually expands the section. Toggle events
// don't bubble, so the listener attaches in capture phase.
document.addEventListener("toggle", ev => {
  const det = ev.target;
  if (!det || !det.classList?.contains("cnv-sv-gene-overflow")) return;
  if (!det.open) return;
  if (det.dataset.rendered === "1") return;
  const id = det.dataset.id;
  const v = _cnvSvVariantById(id);
  if (!v) return;
  const { hiddenFull: overflowFull } = _cnvSvVisibleGenes(v);
  const compact      = v.genes_compact  || [];
  const body = det.querySelector(".gene-overflow-body");
  if (!body) return;
  // Unrelated rows within the backend's full-record cap keep the
  // detailed table. The remaining compact records only have chip fields.
  const fullTable = overflowFull.length
    ? `<table class="cnv-sv-gene-table">${_cnvSvGeneTableHead()}<tbody>${overflowFull.map(g => _renderCnvSvGeneRow(g, id)).join("")}</tbody></table>`
    : "";
  const chipBlock = compact.length
    ? `<div class="gene-overflow-chips">${compact.map(g =>
        `<span class="gene-overflow-chip${g.in_panel ? " gene-row-in-panel" : ""}">${escapeHtml(g.gene || "?")}${
          g.omim_id ? ` <a href="https://www.omim.org/entry/${escapeAttr(g.omim_id)}" target="_blank" rel="noopener" class="muted">${escapeHtml(g.omim_id)}</a>` : ""
        }</span>`
      ).join("")}</div>`
    : "";
  body.innerHTML = fullTable + chipBlock;
  det.dataset.rendered = "1";
}, true);

// 致病區域重疊 expand/collapse: each row has its content wrapped in
// a CSS-line-clamped div; this toggle flips the expanded class and
// updates the button label.
document.addEventListener("click", ev => {
  const diseaseBtn = ev.target.closest?.(".cnv-disease-list-toggle");
  if (diseaseBtn) {
    ev.preventDefault();
    ev.stopPropagation();
    const list = diseaseBtn.closest(".cnv-disease-collapsible");
    if (!list) return;
    const expanded = list.classList.toggle("expanded");
    diseaseBtn.setAttribute("aria-expanded", String(expanded));
    diseaseBtn.textContent = expanded
      ? diseaseBtn.dataset.expandedLabel
      : diseaseBtn.dataset.collapsedLabel;
    return;
  }
  const btn = ev.target.closest?.(".cnv-sv-overlap-toggle");
  if (!btn) return;
  const row = btn.closest(".cnv-sv-overlap-row");
  if (!row) return;
  const expanded = row.classList.toggle("expanded");
  btn.textContent = expanded ? "▾ 收合" : "▸ 展開全部";
});

// Sidebar nav: clicking a button with data-target jumps directly to the
// matching card. Cards declare an id (scroll-margin-top keeps the
// landing position below the topbar). On narrow viewports we also
// auto-collapse the sidebar after the click so it doesn't sit on top
// of the freshly-revealed content.
document.addEventListener("click", ev => {
  const link = ev.target.closest(".sidebar-link[data-target]");
  if (!link) return;
  const target = document.getElementById(link.dataset.target);
  if (!target) return;
  target.scrollIntoView({ block: "start" });
  if (window.matchMedia("(max-width: 768px)").matches) {
    document.body.classList.add("sidebar-collapsed");
    _setSidebarToggleAria(false);
  }
});

// Sidebar open/close. Default: expanded on desktop, collapsed on
// mobile. localStorage remembers an explicit toggle so the choice
// persists across reloads.
function _setSidebarToggleAria(open) {
  const btn = document.getElementById("btn-sidebar-toggle");
  if (btn) btn.setAttribute("aria-expanded", open ? "true" : "false");
}
(function initSidebar() {
  const stored = localStorage.getItem("ngs-sidebar");
  const isMobile = window.matchMedia("(max-width: 768px)").matches;
  const open = stored === null ? !isMobile : stored === "open";
  document.body.classList.toggle("sidebar-collapsed", !open);
  // aria-expanded is set on DOMContentLoaded since the button isn't
  // guaranteed to be in the DOM when this IIFE runs (module script).
  document.addEventListener("DOMContentLoaded", () => _setSidebarToggleAria(open), { once: true });
})();
// Secondary findings header toggle. Plain triangle-button toggling
// .open on the sibling body div — no animation, matches the
// lightweight visual style the reviewer asked for.
document.querySelector(".secondary-findings-toggle")?.addEventListener("click", (ev) => {
  const btn = ev.currentTarget;
  const body = btn.nextElementSibling;
  const expand = btn.getAttribute("aria-expanded") !== "true";
  btn.setAttribute("aria-expanded", expand ? "true" : "false");
  body?.classList.toggle("open", expand);
});

document.getElementById("btn-sidebar-toggle")?.addEventListener("click", () => {
  const collapsed = document.body.classList.toggle("sidebar-collapsed");
  localStorage.setItem("ngs-sidebar", collapsed ? "collapsed" : "open");
  _setSidebarToggleAria(!collapsed);
});

// Tally each high-level gene scope after applying every other active SNV
// display filter. Each denominator intentionally ignores only its own scope
// toggle so the numbers track the cards that can currently be shown.
function updateInPanelCount() {
  const variants = state.data?.variants || {};
  const ids = Object.keys(variants).filter(id => getStatus(id) !== "X");
  const inPanelCandidates = ids.filter(id =>
    _passesMainSnvDisplayFilters(variants[id], { id, ignoreInPanelOnly: true })
  );
  const diseaseCandidates = ids.filter(id =>
    _passesMainSnvDisplayFilters(variants[id], { id, ignoreDiseaseAssociated: true })
  );
  const inPanel = inPanelCandidates.filter(id => variants[id]?.in_panel).length;
  const diseaseAssociated = diseaseCandidates.filter(
    id => variants[id]?.disease_associated
  ).length;
  const el = document.getElementById("in-panel-count");
  if (el) {
    el.textContent = inPanelCandidates.length
      ? `(${inPanel} / ${inPanelCandidates.length})`
      : "";
  }
  const daEl = document.getElementById("disease-associated-count");
  if (daEl) {
    daEl.textContent = diseaseCandidates.length
      ? `(${diseaseAssociated} / ${diseaseCandidates.length})`
      : "";
  }
}

function renderPharmcatBlock(hostId) {
  const host = document.getElementById(hostId);
  host.innerHTML = "";
  host.style.display = "";

  const pc = state.data?.pgx || state.data?.pharmcat || {};
  const reportView = pc.report_view || {};
  const reportGenes = Array.isArray(reportView.report_genes) ? reportView.report_genes : [];
  const loading = !!state.pgxPending;
  const isReportPreview = hostId === "sec-pharmcat";

  // Mark the block as data-bearing so the CSS only paints the gray header
  // background when PharmCAT actually returned something.
  host.classList.toggle("has-data", reportGenes.length > 0);

  const wasOpen = toggledBlocks.has(hostId)
    ? host.dataset.wasOpen === "1"
    : currentSampleTestType() === "TITAN-WGS" || hostId === "cat-pharmcat-c";
  host.dataset.wasOpen = wasOpen ? "1" : "0";

  const header = document.createElement("div");
  header.className = "block-header" + (wasOpen ? " open" : "");
  header.innerHTML = `
    <span><span class="arrow"></span><span class="title">PGx / PharmCAT</span></span>
    <span class="count">${loading ? "…" : `${reportGenes.length} genes`}</span>`;
  host.appendChild(header);

  const body = document.createElement("div");
  body.className = "block-body" + (wasOpen ? " open" : "");
  if (loading) {
    body.innerHTML = `<div class="muted">PGx 載入中…</div>`;
  } else if (!reportGenes.length) {
    body.innerHTML = `<div class="muted">尚無 PGx / PharmCAT 結果。</div>`;
  } else {
    body.innerHTML = isReportPreview
      ? renderPharmcatReportBody(pc)
      : renderPharmcatAnalysisBody(pc);
  }
  host.appendChild(body);

  header.addEventListener("click", () => {
    const open = body.classList.toggle("open");
    header.classList.toggle("open", open);
    host.dataset.wasOpen = open ? "1" : "0";
    toggledBlocks.add(hostId);
  });
}

function _pgxMetaHtml(pc) {
  const meta = [
    pc.timestamp ? `Generated ${escapeHtml(pc.timestamp)}` : "",
    pc.pharmcat_version ? `PharmCAT ${escapeHtml(pc.pharmcat_version)}` : "",
    pc.data_version ? `Data ${escapeHtml(pc.data_version)}` : "",
  ].filter(Boolean).join(" · ");
  return meta ? `<div class="muted pharmcat-ts">${meta}</div>` : "";
}

function _pgxSourceWarning(pc) {
  _pgxWatch(pc);
  const message = pc.concordance?.message || "";
  const reviewNotes = pc.report_view?.review_notes || [];
  const update = pc.reannotation || {};
  const waiting = ![undefined, "original", "complete"].includes(update.status);
  const updateHtml = waiting ? `<div class="pgx-source-warning">${update.busy ? "PGx 更新中，暫時顯示上一份完整結果；完成後可匯出。" : `PGx 尚未更新：${escapeHtml(update.error || "請完成更新或恢復原結果後匯出。")}`}
    ${!update.busy ? '<button type="button" class="js-pgx-annotation-action" data-action="retry">重試更新</button>' : ""}
    <button type="button" class="js-pgx-annotation-action" data-action="restore">恢復原結果</button></div>` : "";
  const extra = `${message ? `<div class="pgx-source-warning">${escapeHtml(message)}</div>` : ""}
    ${pc.review_blocked && !waiting ? '<div class="pgx-source-warning">PGx 人工選擇需重新確認後才能匯出。</div>' : ""}
    ${reviewNotes.length ? `<div class="pgx-review-note">${reviewNotes.map(escapeHtml).join("<br>")}</div>` : ""}
    ${updateHtml}`;
  return extra + (pc.pharmcat_available
    ? ""
    : `<div class="pgx-source-warning">缺少 PharmCAT JSON；除 MT-RNR1 可由 TSV 補值外，其餘基因不會使用 TSV 代替。</div>`);
}

let _pgxChoiceSaving = false;
let _pgxPollTimer = null;

function _pgxWatch(pc) {
  if (_pgxPollTimer || !pc.reannotation?.busy) return;
  const lis = state.currentLIS, token = state._auxLoadToken;
  const sample = (state.index || []).find(row => row.LIS_ID === lis)?.sample_id || lis;
  _pgxPollTimer = setTimeout(async () => {
    _pgxPollTimer = null;
    if (lis !== state.currentLIS || token !== state._auxLoadToken || !state.data) {
      if (state.data?.pgx) _pgxWatch(state.data.pgx);
      return;
    }
    try {
      const response = await apiFetch(`/samples/${encodeURIComponent(sample)}/pgx`);
      if (lis !== state.currentLIS || token !== state._auxLoadToken || _pgxChoiceSaving || !state.data) return;
      Object.assign(state.data, response);
      renderPharmcatBlock("sec-pharmcat");
      renderPharmcatBlock("cat-pharmcat-c");
    } catch (_) { /* Keep the complete result and retry after a temporary outage. */ }
    if (state.data?.pgx) _pgxWatch(state.data.pgx);
  }, 2000);
}

function _pgxComparisonHtml(pc, gene, controls = false) {
  const row = pc.concordance?.genes?.[gene] || {};
  const badge = value => `<span class="pgx-comparison-badge${value === "結果不一致" ? " pgx-comparison-badge-danger" : ""}">${escapeHtml(value)}</span>`;
  const mismatch = (row.badges || []).filter(value => value === "結果不一致").map(badge).join("");
  const warnings = (row.badges || []).filter(value => value !== "結果不一致").map(badge).join("");
  if (!controls) return mismatch + warnings;
  const selectedSource = row.requested_source || row.selected_source;
  const selectedGenotype = row.requested_genotype || row.selected_genotype;
  const choice = row.status === "different" || row.stale || row.selected_source === "dragen"
    ? `<label class="pgx-result-choice">人工確認後採用
        <select class="js-pgx-result-choice" data-gene="${escapeAttr(gene)}" ${_pgxChoiceSaving || pc.reannotation?.busy ? "disabled" : ""}>
          ${row.stale ? '<option value="unconfirmed" disabled selected>請重新確認</option>' : ""}
          <option value="platform" ${!row.stale && selectedSource !== "dragen" ? "selected" : ""}>平台：${escapeHtml((row.platform_genotypes || []).join("；"))}</option>
          ${(row.status === "different" ? row.candidates || [] : []).map(gt => `<option value="${escapeAttr("dragen:" + gt)}" ${!row.stale && selectedSource === "dragen" && selectedGenotype === gt ? "selected" : ""}>DRAGEN：${escapeHtml(gt)}</option>`).join("")}
        </select>
      </label>` : "";
  return `${mismatch}${choice}${_pgxReadEvidenceBadge(row)}${warnings}`;
}

// CYP2D6 only: which call the DRAGEN BAM reads fit better. A hint, never a choice.
function _pgxReadEvidenceBadge(row) {
  const ev = row.status === "different" ? row.read_evidence : null;
  if (!ev) return "";
  const text = ev.state === "ready" ? `BAM 證據：${ev.label || ""}` : "尚無 BAM 證據";
  return `<span class="pgx-comparison-badge pgx-comparison-badge-evidence" title="僅供參考，由判讀者決定；依據見「詳細」">${escapeHtml(text)}</span>`;
}

function _pgxReadEvidenceDetails(row) {
  const ev = row.status === "different" ? row.read_evidence : null;
  if (!ev) return "";
  if (ev.state !== "ready") {
    const why = {missing: "這個個案還沒有讀取 BAM", stale: "證據不是目前這份來源的，需要重新讀取", error: "證據讀取失敗"}[ev.state] || "";
    return `<div class="pgx-read-evidence muted">尚無 BAM 證據${why ? `：${why}` : ""}</div>`;
  }
  const lines = [ev.caution, ev.error, ...(ev.reasons || [])].filter(Boolean);
  return `<div class="pgx-read-evidence"><div>BAM 證據：${escapeHtml(ev.label || "")}<span class="muted">（僅供參考，由判讀者決定）</span></div>
    ${lines.length ? `<ul>${lines.map(line => `<li>${escapeHtml(line)}</li>`).join("")}</ul>` : ""}</div>`;
}

function _pgxComparisonDetailsHtml(pc, gene) {
  const row = pc.concordance?.genes?.[gene] || {};
  const evidence = row.status === "different"
    ? `<div class="pgx-comparison-values">平台：${escapeHtml((row.platform_genotypes || []).join("；"))}　DRAGEN：${escapeHtml(row.dragen_genotype || "")}</div>` : "";
  const audit = row.selected_source === "dragen"
    ? `<div class="pgx-comparison-audit muted">已人工確認採用 DRAGEN${row.reviewer ? ` · ${escapeHtml(row.reviewer)}` : ""}</div>` : "";
  return `${evidence}${_pgxReadEvidenceDetails(row)}${audit}`;
}

document.addEventListener("click", async event => {
  const button = event.target.closest?.(".js-pgx-annotation-action");
  if (!button || _pgxChoiceSaving) return;
  const lis = state.currentLIS, token = state._auxLoadToken;
  const sample = (state.index || []).find(row => row.LIS_ID === lis)?.sample_id || lis;
  _pgxChoiceSaving = true;
  button.disabled = true;
  try {
    const response = await apiPost(`/samples/${encodeURIComponent(sample)}/pgx/reannotation`, {action: button.dataset.action});
    if (lis === state.currentLIS && token === state._auxLoadToken && state.data) Object.assign(state.data, response);
  } catch (error) {
    if (lis === state.currentLIS && token === state._auxLoadToken) alert("PGx 更新操作失敗，請重新載入後重試。");
  } finally {
    _pgxChoiceSaving = false;
    renderPharmcatBlock("sec-pharmcat");
    renderPharmcatBlock("cat-pharmcat-c");
  }
});

document.addEventListener("change", async event => {
  const select = event.target;
  if (!select.matches?.(".js-pgx-result-choice") || _pgxChoiceSaving) return;
  const lis = state.currentLIS;
  const token = state._auxLoadToken;
  const sample = (state.index || []).find(row => row.LIS_ID === lis)?.sample_id || lis;
  const gene = select.dataset.gene;
  const comparison = state.data?.pgx?.concordance?.genes?.[gene];
  if (!comparison) return;
  const value = select.value;
  _pgxChoiceSaving = true;
  document.querySelectorAll(".js-pgx-result-choice").forEach(el => { el.disabled = true; });
  try {
    const response = await apiPut(`/samples/${encodeURIComponent(sample)}/pgx/choice`, {
      gene, source: value === "platform" ? "platform" : "dragen",
      genotype: value === "platform" ? "" : value.slice(7),
      fingerprint: comparison.fingerprint, confirmed: true,
    });
    if (state.currentLIS === lis && state._auxLoadToken === token && state.data) Object.assign(state.data, response);
  } catch (error) {
    if (state.currentLIS === lis && state._auxLoadToken === token) alert("PGx 選擇未儲存，請重新載入後重試。");
  } finally {
    _pgxChoiceSaving = false;
    if (state.data) {
      renderPharmcatBlock("sec-pharmcat");
      renderPharmcatBlock("cat-pharmcat-c");
    }
  }
});

async function _refreshPgxForExport() {
  if (_pgxChoiceSaving) throw new Error("PGx 選擇正在儲存，請稍後再匯出。");
  const lis = state.currentLIS;
  const token = state._auxLoadToken;
  const sample = (state.index || []).find(row => row.LIS_ID === lis)?.sample_id || lis;
  const response = await apiFetch(`/samples/${encodeURIComponent(sample)}/pgx`);
  if (lis !== state.currentLIS || token !== state._auxLoadToken || _pgxChoiceSaving) throw new Error("個案或 PGx 選擇已變更，請重新匯出。");
  if (response?.pgx) {
    Object.assign(state.data, response);
    renderPharmcatBlock("sec-pharmcat");
    renderPharmcatBlock("cat-pharmcat-c");
  }
  if (!response?.pgx || response.pgx.review_blocked) throw new Error(response?.pgx?.reannotation && !["original", "complete"].includes(response.pgx.reannotation.status)
    ? "PGx 更新尚未完成，請完成更新或恢復原結果後匯出。" : "PGx 人工選擇需要重新確認，請重新載入個案。");
}

function _pgxTable(headers, rows, className = "") {
  const head = headers.map(value => `<th>${escapeHtml(value)}</th>`).join("");
  const body = rows.map(row => `<tr>${row.map(value => `<td>${escapeHtml(value ?? "")}</td>`).join("")}</tr>`).join("");
  return `<div class="pgx-table-wrap"><table class="pgx-report-table ${escapeAttr(className)}"><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table></div>`;
}

function renderPharmcatReportBody(pc) {
  const view = pc.report_view || {};
  const summary = view.summary || {};
  const actionableGenes = Array.isArray(summary.actionable_genes) ? summary.actionable_genes : [];
  const actionCategories = Array.isArray(view.action_categories) ? view.action_categories : [];
  const summaryRows = Array.isArray(view.summary_rows) ? view.summary_rows : [];
  const genotypeRows = Array.isArray(view.genotype_rows) ? view.genotype_rows : [];
  const overview = actionCategories.length
    ? actionCategories.map(category => `
        <div class="pgx-overview-row">
          <strong>${escapeHtml(category.action || "")}</strong>
          <span>${escapeHtml((category.drugs || []).join("、"))}</span>
        </div>`).join("")
    : `<div class="muted">${view.recommendations_pending?.length ? "部分用藥建議待重新註解。" : "本次檢測未發現符合目前回報規則之明確臨床可應用藥物基因體結果。"}</div>`;
  const summaryTable = summaryRows.length
    ? _pgxTable(
        ["藥物", "基因", "建議處置", "建議依據及等級"],
        summaryRows.map(row => [row.drug, row.gene, row.action, row.source_level]),
        "pgx-summary-table",
      )
    : `<div class="muted">（無符合摘要回報規則的藥物）</div>`;
  const genotypeTable = `<div class="pgx-table-wrap"><table class="pgx-report-table pgx-genotype-table">
    <thead><tr><th>基因</th><th>基因型</th><th>表型</th></tr></thead><tbody>
    ${genotypeRows.map(row => `<tr><td><span class="pgx-report-gene">${escapeHtml(row.gene)}<span class="pgx-report-gene-alerts">${_pgxComparisonHtml(pc, row.gene)}</span></span></td><td>${escapeHtml(row.genotype)}</td><td>${escapeHtml(row.phenotype)}</td></tr>`).join("")}
    </tbody></table></div>`;
  const drugCount = Number(summary.actionable_drugs || 0);
  const summaryDrugCount = Number(summary.summary_drugs || 0);
  const appendixOnly = Number(summary.appendix_only_drugs || 0);
  const intro = drugCount
    ? `本次檢測發現 ${drugCount} 項具臨床用藥參考價值的藥物結果${actionableGenes.length ? `，涉及 ${actionableGenes.join("、")} 基因` : ""}；摘要表列出 ${summaryDrugCount} 項${appendixOnly ? `，另 ${appendixOnly} 項僅列於分析區完整用藥建議` : ""}。`
    : "此處依健檢報告回報規則顯示 PGx 結果。";
  return `${_pgxSourceWarning(pc)}${_pgxMetaHtml(pc)}
    <div class="pgx-report-intro">${escapeHtml(intro)}</div>
    <div class="pgx-section">
      <h4 class="pgx-heading">用藥建議概覽</h4>
      <div class="pgx-overview">${overview}</div>
      <div class="pgx-residual-note">${view.recommendations_pending?.length ? "待重新註解項目不代表無須調整用藥。" : "其餘未列之藥物，未發現符合本報告回報規則之明確處方調整建議。"}</div>
    </div>
    <div class="pgx-section">
      <h4 class="pgx-heading">藥物建議摘要</h4>
      ${summaryTable}
    </div>
    <div class="pgx-section">
      <h4 class="pgx-heading">基因型與表現型</h4>
      ${genotypeTable}
    </div>
  `;
}

function _hasPharmcatGeneDetails(g) {
  const details = g?.details || {};
  const meaningful = value => {
    const text = typeof value === "string" ? value.trim().toLowerCase() : "";
    return !!text && !["unknown", "no result", "n/a", "na", ".", "-", "—"].includes(text);
  };
  return !!(
    meaningful(details.allele1_name) || meaningful(details.allele1_function)
    || meaningful(details.allele2_name) || meaningful(details.allele2_function)
    || (details.variants || []).length
    || (details.uncalled || []).length
    || (details.messages || []).some(message => typeof message === "string" && message.trim())
  );
}

function renderPharmcatAnalysisGene(pc, row) {
  const gene = row.gene || "";
  const payload = pc.genes?.[gene] || { gene, details: {} };
  const detail = renderPharmcatGeneDetails(payload, row, _pgxComparisonDetailsHtml(pc, gene));
  const attentionClass = row.requires_attention ? " pgx-gene-head-attention" : "";
  return `<div class="pgx-analysis-gene">
    <div class="pgx-gene-head${attentionClass}">
      <strong>${escapeHtml(gene)}</strong>
      <span class="pgx-gene-genotype" title="${escapeAttr(row.genotype || "—")}">${escapeHtml(row.genotype || "—")}</span>
      <span class="pgx-gene-phenotype">${escapeHtml(row.phenotype || "No phenotype assigned")}</span>
      <div class="pgx-comparison">${_pgxComparisonHtml(pc, gene, true)}</div>
    </div>
    ${detail}
  </div>`;
}

function renderPharmcatAnalysisBody(pc) {
  const view = pc.report_view || {};
  const fullRows = Array.isArray(view.full_recommendations) ? view.full_recommendations : [];
  const genotypeRows = Array.isArray(view.analysis_genes)
    ? view.analysis_genes
    : (Array.isArray(view.genotype_rows) ? view.genotype_rows : []);
  const actionCategories = Array.isArray(view.analysis_action_categories)
    ? view.analysis_action_categories
    : (Array.isArray(view.action_categories) ? view.action_categories : []);
  const overview = actionCategories.map(category => {
    const drugs = Array.isArray(category.drugs) ? category.drugs.filter(Boolean) : [];
    return `<div class="pgx-overview-row">
      <strong>${escapeHtml(category.action || "")}</strong>
      <span>${escapeHtml(drugs.length ? drugs.join("、") : "無")}</span>
    </div>`;
  }).join("") || `<div class="muted">（無 PGx 用藥分類資料）</div>`;
  const recommendationTable = fullRows.length
    ? _pgxTable(
        ["藥物", "基因與表型", "CPIC/FDA 建議"],
        fullRows.map(row => [row.drug, row.gene_phenotype, row.recommendation]),
        "pgx-full-recommendation-table",
      )
    : `<div class="muted">（無符合完整回報規則的用藥建議）</div>`;
  const genes = genotypeRows.map(row => renderPharmcatAnalysisGene(pc, row)).join("");
  const globalMessages = (pc.messages || []).filter(message => typeof message === "string" && message.trim());
  const messages = globalMessages.length
    ? `<div class="pgx-global-messages"><strong>PharmCAT messages</strong><ul>${globalMessages.map(message => `<li>${escapeHtml(message)}</li>`).join("")}</ul></div>`
    : "";
  return `${_pgxSourceWarning(pc)}${_pgxMetaHtml(pc)}
    <div class="pgx-section">
      <h4 class="pgx-heading">用藥建議概覽</h4>
      <div class="pgx-overview">${overview}</div>
    </div>
    <div class="pgx-section">
      <h4 class="pgx-heading">完整用藥建議</h4>
      ${recommendationTable}
    </div>
    <div class="pgx-section">
      <h4 class="pgx-heading">CPIC Level A 基因詳細結果</h4>
      <div class="pgx-analysis-genes">${genes}</div>
    </div>
    ${messages}`;
}

function _pharmcatMeaningfulDetail(value) {
  if (typeof value !== "string") return "";
  const text = value.trim();
  return ["", "unknown", "no result", "n/a", "na", ".", "-", "—"].includes(text.toLowerCase())
    ? ""
    : text;
}

function _pharmcatStarAllelesCell(value) {
  const alleles = String(value || "").split(",").map(item => item.trim()).filter(Boolean);
  if (!alleles.length) return "—";
  if (alleles.length <= 4) return escapeHtml(alleles.join(", "));
  return `<details class="pgx-star-alleles"><summary>${alleles.length} 個可能的 star allele 定義</summary><div>${escapeHtml(alleles.join(", "))}</div></details>`;
}

function renderPharmcatGeneDetails(g, analysisRow = {}, comparisonDetails = "") {
  const fnLine = (name, fn) => {
    name = _pharmcatMeaningfulDetail(name);
    fn = _pharmcatMeaningfulDetail(fn);
    if (!name && !fn) return "";
    const left  = name ? escapeHtml(name) : "—";
    const right = fn   ? ` <span class="muted">(${escapeHtml(fn)})</span>` : "";
    return `<div>${left}${right}</div>`;
  };
  const details = g.details || {};
  const vrows = (details.variants || []).map(v => `
    <tr>
      <td>${escapeHtml(v.rsid || "—")}</td>
      <td>${escapeHtml(v.chr || "")}:${escapeHtml(String(v.pos ?? ""))}</td>
      <td>${escapeHtml(v.call || "")}</td>
      <td>${_pharmcatStarAllelesCell(v.alleles)}</td>
    </tr>`).join("");
  const uncalledValues = (details.uncalled || []).filter(value => typeof value === "string" && value.trim());
  const uncalled = uncalledValues.length
    ? `<div class="muted">Uncalled: ${uncalledValues.map(escapeHtml).join(", ")}</div>`
    : "";
  const messageValues = (details.messages || []).filter(value => typeof value === "string" && value.trim());
  const messages = messageValues.length
    ? `<div class="muted">Messages: ${messageValues.map(escapeHtml).join(", ")}</div>`
    : "";
  const variants = vrows
    ? `<table class="pharmcat-variants"><thead><tr><th>rsID</th><th>Position</th><th>Call</th><th class="pgx-star-alleles-header" data-tip="${escapeAttr("此處列出此位點可參與定義的 PharmCAT star alleles，不代表病人同時具有全部 alleles。")}">可對應之 star alleles <span aria-hidden="true">ⓘ</span></th></tr></thead><tbody>${vrows}</tbody></table>`
    : "";
  const recommendationRows = Array.isArray(analysisRow.recommendation_rows)
    ? analysisRow.recommendation_rows
    : [];
  const relatedDrugs = Array.isArray(analysisRow.related_drugs)
    ? analysisRow.related_drugs.filter(Boolean)
    : [];
  const recommendations = recommendationRows.length
    ? _pgxTable(
        ["藥物", "CPIC/FDA 建議"],
        recommendationRows.map(row => [row.drug, row.recommendation]),
        "pgx-full-recommendation-table pgx-gene-recommendation-table",
      )
    : `<div class="muted pgx-related-drugs">相關藥物：${escapeHtml(relatedDrugs.length ? relatedDrugs.join("、") : "無")}</div>`;
  const alleleEvidence = _hasPharmcatGeneDetails(g)
    ? `<div class="pharmcat-alleles">
         ${fnLine(details.allele1_name, details.allele1_function)}
         ${fnLine(details.allele2_name, details.allele2_function)}
       </div>${uncalled}${messages}${variants}`
    : `<div class="muted pgx-allele-placeholder">（無其他 PharmCAT allele 證據）</div>`;
  return `<details class="pgx-detail"><summary>詳細</summary>
            ${comparisonDetails}
            <div class="pgx-gene-recommendations">${recommendations}</div>
            ${alleleEvidence}
          </details>`;
}

const ROH_GRCH38_CHROM_LENGTHS = {
  chr1: 248956422, chr2: 242193529, chr3: 198295559, chr4: 190214555,
  chr5: 181538259, chr6: 170805979, chr7: 159345973, chr8: 145138636,
  chr9: 138394717, chr10: 133797422, chr11: 135086622, chr12: 133275309,
  chr13: 114364328, chr14: 107043718, chr15: 101991189, chr16: 90338345,
  chr17: 83257441, chr18: 80373285, chr19: 58617616, chr20: 64444167,
  chr21: 46709983, chr22: 50818468, chrX: 156040895, chrY: 57227415,
};

function _rohFilteredRegions(regions) {
  if (activeRohFilter === "all") return regions;
  if (activeRohFilter === "1mb") return regions.filter(r => Number(r.length_bp || 0) >= 1e6);
  if (activeRohFilter === "3mb") return regions.filter(r => Number(r.length_bp || 0) >= 3e6);
  if (activeRohFilter === "10mb") return regions.filter(r => Number(r.length_bp || 0) >= 10e6);
  return regions.filter(r => !!r.passes_default_filter);
}

function _rohEvidence(row, source) {
  const value = (v, suffix = "") => v == null || v === "" ? "" : `${v}${suffix}`;
  if (source === "automap") {
    return [value(row.n_markers, " variants"), value(row.homozygosity_pct, "% hom")].filter(Boolean).join(" · ") || "—";
  }
  if (source === "bcftools") {
    return [value(row.n_markers, " markers"), value(row.quality, " Q")].filter(Boolean).join(" · ") || "—";
  }
  return [value(row.n_hom, " hom"), value(row.n_het, " het"), value(row.score, " score")].filter(Boolean).join(" · ") || "—";
}

function renderRohCard() {
  const host = document.getElementById("roh-content");
  const badge = document.getElementById("roh-source-badge");
  if (!host || !badge || !state.data) return;
  if (state.rohPending || state.data.roh_pending) {
    badge.textContent = "載入中";
    host.innerHTML = '<div class="analysis-card-empty">ROH 資料載入中…</div>';
    return;
  }
  const summary = state.data.roh_summary || {};
  const regions = Array.isArray(state.data.roh_regions) ? state.data.roh_regions : [];
  badge.textContent = summary.source_label || "";
  if (!summary.source || summary.source === "missing" || summary.status === "source_missing") {
    const warning = (summary.warnings || []).join("；") || summary.selection_reason || "找不到可用的 ROH 輸出";
    host.innerHTML = `<div class="roh-warning">${escapeHtml(warning)}</div>`;
    return;
  }

  const shown = _rohFilteredRegions(regions);
  const source = summary.source || "";
  const defaultDesc = summary.default_filter?.description || "來源預設門檻";
  const toolVersion = summary.source_details?.tool_version || summary.source_label || "";
  const warnings = (summary.warnings || []).map(w => `<div class="roh-warning">${escapeHtml(w)}</div>`).join("");
  const metrics = summary.source_details?.metrics || {};
  const snvPercentEntry = Object.entries(metrics).find(([key]) => /percent.*snv.*large.*roh/i.test(key));
  const pdfLink = summary.source_artifacts?.automap_pdf
    ? `<a class="roh-pdf-link" href="${API_BASE}/samples/${encodeURIComponent(state.data.sample_id || state.currentLIS)}/roh/source-pdf" target="_blank" rel="noopener">開啟 AutoMap PDF ↗</a>`
    : "";
  const filterButtons = [
    ["default", "建議門檻"], ["1mb", "≥1 Mb"], ["3mb", "≥3 Mb"], ["10mb", "≥10 Mb"], ["all", "全部"],
  ].map(([key, label]) => `<button type="button" class="roh-filter-btn${activeRohFilter === key ? " active" : ""}" data-roh-filter="${key}">${label}</button>`).join("");

  const byChrom = new Map();
  shown.forEach(row => {
    const chrom = String(row.chrom || "");
    if (!byChrom.has(chrom)) byChrom.set(chrom, []);
    byChrom.get(chrom).push(row);
  });
  const ideogram = Object.entries(ROH_GRCH38_CHROM_LENGTHS).map(([chrom, chromLength]) => {
    const segments = (byChrom.get(chrom) || []).map(row => {
      const left = Math.max(0, Math.min(100, Number(row.start0 || 0) / chromLength * 100));
      const width = Math.max(.08, Math.min(100 - left, Number(row.length_bp || 0) / chromLength * 100));
      const title = `${chrom}:${Number(row.display_start || 0).toLocaleString()}-${Number(row.display_end || 0).toLocaleString()} (${Number(row.length_mb || 0).toFixed(2)} Mb)`;
      return `<span class="roh-segment" style="left:${left}%;width:${width}%" title="${escapeHtml(title)}"></span>`;
    }).join("");
    return `<div class="roh-chrom-row"><span class="roh-chrom-label">${chrom.replace("chr", "")}</span><span class="roh-chrom-track">${segments}</span></div>`;
  }).join("");
  const tableRows = shown.slice(0, 200).map(row => `<tr>
    <td>${escapeHtml(row.chrom || "")}</td>
    <td>${Number(row.display_start || 0).toLocaleString()}–${Number(row.display_end || 0).toLocaleString()}</td>
    <td>${Number(row.length_mb || 0).toFixed(3)}</td>
    <td>${escapeHtml(_rohEvidence(row, source))}</td>
  </tr>`).join("");
  const tableNote = shown.length > 200
    ? `<div class="roh-table-note">表格僅顯示前 200 / ${shown.length} 段；染色體圖仍顯示全部。</div>` : "";

  host.innerHTML = `
    <div class="roh-summary-grid">
      <div class="roh-stat"><span class="roh-stat-label">建議門檻區段</span><span class="roh-stat-value">${summary.region_count_default ?? 0}</span></div>
      <div class="roh-stat"><span class="roh-stat-label">常染色體總長</span><span class="roh-stat-value">${Number(summary.autosomal_total_mb_default || 0).toFixed(3)} Mb</span></div>
      <div class="roh-stat"><span class="roh-stat-label">目前顯示</span><span class="roh-stat-value">${shown.length} / ${regions.length}</span></div>
      ${snvPercentEntry ? `<div class="roh-stat"><span class="roh-stat-label">DRAGEN large ROH SNVs</span><span class="roh-stat-value">${Number(snvPercentEntry[1]).toFixed(3)}%</span></div>` : ""}
    </div>
    <div class="roh-provenance">${escapeHtml(summary.selection_reason || "")} · ${escapeHtml(toolVersion)} · GRCh38；內部座標為 0-based half-open，畫面為 1-based inclusive。建議門檻：${escapeHtml(defaultDesc)}。</div>
    ${warnings}
    <div class="roh-toolbar">${filterButtons}${pdfLink}</div>
    <div class="roh-ideogram" aria-label="ROH chromosome overview">${ideogram}</div>
    ${tableNote}
    <div class="roh-table-wrap"><table class="roh-table">
      <thead><tr><th>Chr</th><th>位置（1-based）</th><th>Mb</th><th>來源證據</th></tr></thead>
      <tbody>${tableRows || '<tr><td colspan="4" class="muted">此篩選條件下無 ROH</td></tr>'}</tbody>
    </table></div>`;
}

document.addEventListener("click", ev => {
  const button = ev.target.closest?.(".roh-filter-btn");
  if (!button) return;
  activeRohFilter = button.dataset.rohFilter || "default";
  renderRohCard();
});

function renderAll() {
  if (!state.data) return;
  renderSomaticControls();
  updateWelcomeVisibility();
  renderSampleMeta();
  renderGeneticCounseling();
  renderClinicalDescription();
  renderPhenotype();
  renderVersionPicker();
  renderDeadZoneCard();
  renderRohCard();
  renderComment();
  renderReportSections();
  renderCandidateSections();
  renderDiseaseAssociatedReportWarning();
  updateSaveHint();
}

// ---------- Targeted somatic jobs -----------------------------------
const somaticUi = { sid: null, timer: null, jobs: [], detail: null,
  panelRun: null, logOpen: false, rawLog: false, candidateRun: null,
  pollSequence: 0, detailSequence: 0 };
const SOMATIC_STEPS = { queued: "排隊中", preflight: "檢查輸入", mutect2: "Mutect2",
  filtering: "品質過濾", "filtering:orientation": "校正方向性偏差",
  "filtering:pileup": "估計樣本污染", "filtering:contamination": "計算污染比例",
  "filtering:mutect-calls": "套用 Mutect2 品質過濾",
  "subtract-germline": "排除 germline 既有點位", annotation: "註解",
  "annotation:vep": "VEP 與 in-silico predictors", "annotation:clinvar": "ClinVar 註解",
  "annotation:clinvar-latest": "最新版 ClinVar", "annotation:genebe": "GeneBe ACMG",
  "annotation:giab": "GIAB 困難區域", "annotation:inhouse-af": "本院族群頻率",
  "annotation:mane": "MANE RefSeq", "annotation:litvar2": "LitVar2 文獻",
  "annotation:gpn-msa": "GPN-MSA",
  coverage: "檢查覆蓋", publishing: "發布結果", completed: "完成", failed: "失敗", cancelled: "已取消" };
const SOMATIC_PROGRESS = { queued: 1, preflight: 4, mutect2: 15,
  "filtering:orientation": 30, "filtering:pileup": 38, "filtering:contamination": 50,
  "filtering:mutect-calls": 56, filtering: 30, "subtract-germline": 64,
  annotation: 72, "annotation:vep": 72, "annotation:clinvar": 83,
  "annotation:clinvar-latest": 85, "annotation:genebe": 87, "annotation:giab": 88,
  "annotation:inhouse-af": 89, "annotation:mane": 90, "annotation:litvar2": 91,
  "annotation:gpn-msa": 92, coverage: 94,
  publishing: 98, completed: 100 };

function somaticProgressPercent(job) {
  if (!job) return 0;
  if (job.status === "completed") return 100;
  return Math.max(0, Math.min(100, SOMATIC_PROGRESS[job.step] ?? 0));
}

function renderSomaticJobPanel(data) {
  const panel = document.getElementById("somatic-job-panel");
  if (!panel || !data?.job) { if (panel) panel.hidden = true; return; }
  const job = data.job;
  const pct = somaticProgressPercent(job);
  somaticUi.panelRun = job.run_id;
  panel.hidden = false;
  document.getElementById("somatic-job-step").textContent = SOMATIC_STEPS[job.step] || job.step;
  document.getElementById("somatic-job-state").textContent = job.error ? `失敗 — ${job.error}` :
    ({ queued: "等待中", running: "執行中", completed: "已完成", cancelled: "已取消", failed: "失敗" }[job.status] || job.status);
  const bar = document.getElementById("somatic-job-progress-bar");
  bar.style.width = `${pct}%`;
  bar.classList.toggle("failed", job.status === "failed");
  document.getElementById("somatic-job-progress-text").textContent = `${pct}%`;
  const cancel = document.getElementById("somatic-job-cancel-btn");
  const active = ["queued", "running", "cancelling"].includes(job.status);
  const mayCancel = active && canManageJob(job.requested_by);
  cancel.hidden = !mayCancel;
  cancel.classList.toggle("hidden", !mayCancel);
  cancel.disabled = !active;
  const log = document.getElementById("somatic-job-log");
  log.hidden = !somaticUi.logOpen;
  log.textContent = (somaticUi.rawLog ? data.raw_log : data.log) || "";
  if (somaticUi.logOpen) log.scrollTop = log.scrollHeight;
  const toggle = document.getElementById("somatic-job-log-toggle");
  toggle.textContent = somaticUi.logOpen ? "▼ Log" : "▶ Log";
  toggle.setAttribute("aria-expanded", String(somaticUi.logOpen));
  const viewToggle = document.getElementById("somatic-job-log-view-toggle");
  viewToggle.hidden = !somaticUi.logOpen;
  viewToggle.textContent = somaticUi.rawLog ? "顯示摘要" : "顯示原始 Log";
}

function somaticSampleId() { return state.data?.sample_id || state.currentLIS; }

async function somaticApi(sid, suffix = "", payload, method = null) {
  const response = await fetch(`${API_BASE}/samples/${encodeURIComponent(sid)}/somatic${suffix}`, {
    credentials: "same-origin", cache: "no-store", method: method || (payload === undefined ? "GET" : "POST"),
    headers: { "Content-Type": "application/json" }, body: payload === undefined ? undefined : JSON.stringify(payload),
  });
  const value = await response.json();
  if (!response.ok) throw new Error(value.detail || `HTTP ${response.status}`);
  return value;
}

function renderSomaticControls() {
  const done = !!state.data?.somatic?.completed;
  document.getElementById("filter-somatic-label")?.classList.toggle("hidden", !done);
  if (somaticUi.sid !== somaticSampleId()) {
    clearTimeout(somaticUi.timer);
    somaticUi.sid = somaticSampleId();
    somaticUi.jobs = [];
    somaticUi.detail = null;
    somaticUi.panelRun = null;
    somaticUi.logOpen = false;
    somaticUi.rawLog = false;
    somaticUi.candidateRun = null;
    document.getElementById("somatic-job-panel").hidden = true;
    document.getElementById("somatic-progress").textContent = "";
    document.getElementById("somatic-genes").value = "";
    document.getElementById("somatic-positions").value = "";
    document.getElementById("somatic-detail").innerHTML = "";
    document.getElementById("somatic-preview").innerHTML = "";
    document.getElementById("somatic-error").textContent = "";
    somaticPoll(somaticSampleId()).catch(somaticError);
  }
}

function somaticError(error) {
  document.getElementById("somatic-error").textContent = error.message || String(error);
}

function somaticPayload() {
  return { genes: document.getElementById("somatic-genes").value,
    positions: document.getElementById("somatic-positions").value,
    region_mode: document.getElementById("somatic-region").value,
    bam_path: document.getElementById("somatic-bam").value };
}

async function somaticRefresh(sid) {
  if (somaticSampleId() !== sid) return;
  if (!await flushPendingSave()) throw new Error("尚有未儲存的判讀，請儲存後按「更新卡片」");
  if (somaticSampleId() !== sid) return;
  // Preserve all staged auxiliary payloads and reviewer state; replace only SNV data.
  const version = state.data?.active_analysis;
  const params = version ? `?version=${encodeURIComponent(version)}` : "";
  const fresh = await apiFetch(`/samples/${encodeURIComponent(sid)}${params}`);
  if (!fresh || somaticSampleId() !== sid || state.data?.active_analysis !== version) return;
  const secondaryIds = new Set(Object.entries(state.data.categories || {})
    .filter(([tier]) => !["1A", "1B", "1C", "2"].includes(tier)).flatMap(([, ids]) => ids));
  const retained = Object.fromEntries(Object.entries(state.data.variants || {}).filter(([id]) => secondaryIds.has(id)));
  _applyToolScoresToVariants(fresh.variants);
  state.data.variants = { ...retained, ...fresh.variants };
  for (const tier of ["1A", "1B", "1C", "2"]) state.data.categories[tier] = fresh.categories[tier] || [];
  state.data.somatic = fresh.somatic;
  renderAll();
}

async function somaticPoll(sid) {
  if (!sid || somaticSampleId() !== sid) return;
  const sequence = ++somaticUi.pollSequence;
  const data = await somaticApi(sid);
  if (somaticSampleId() !== sid || sequence !== somaticUi.pollSequence) return;
  const completedNow = data.jobs.some(job => job.status === "completed" &&
    somaticUi.jobs.some(old => old.run_id === job.run_id && old.status !== "completed"));
  somaticUi.jobs = data.jobs;
  state.data.somatic = { ...state.data.somatic, ...data.summary };
  document.getElementById("filter-somatic-label").classList.toggle("hidden", !data.summary.completed);
  const bamSelect = document.getElementById("somatic-bam");
  const previous = bamSelect.value;
  bamSelect.innerHTML = data.bams.map(b => `<option value="${escapeAttr(b.path)}">${escapeHtml(b.path)}</option>`).join("");
  if (data.bams.some(b => b.path === previous)) bamSelect.value = previous;
  document.getElementById("somatic-sample").textContent = `${sid} · GRCh38`;
  const active = data.jobs.find(j => ["queued", "running", "cancelling"].includes(j.status));
  document.getElementById("somatic-progress").textContent = active ? (SOMATIC_STEPS[active.step] || active.step) :
    data.summary.stale ? "germline 已更新，請重跑 Somatic" :
    data.summary.broken_run_ids?.length ? `有 ${data.summary.broken_run_ids.length} 筆 Somatic 結果檔遺失，請刪除該紀錄後重跑` :
    state.data.somatic.review_missing_ids?.length ? "已標記的 Somatic 點位需要重新核對" : "";
  document.getElementById("somatic-start-btn").disabled = !!active || !!data.configuration_error || !data.bams.length;
  if (data.configuration_error) document.getElementById("somatic-error").textContent = data.configuration_error;
  else if (!data.bams.length) document.getElementById("somatic-error").textContent = "找不到目前個案的 BAM／index";
  const brokenRunIds = new Set(data.summary.broken_run_ids || []);
  document.getElementById("somatic-jobs").innerHTML = data.jobs.map(job => `<div class="somatic-job-row">
    <span>${escapeHtml(new Date(job.created * 1000).toLocaleString())}</span>
    <strong>${escapeHtml(SOMATIC_STEPS[job.step] || job.step)}</strong>
    <span>${escapeHtml((job.targets.genes || []).join(", "))} · ${job.targets.total_bases.toLocaleString()} bp</span>
    ${job.counts ? `<span>新增 ${job.counts.pass} PASS / ${job.counts.new_candidates} 候選；排除 ${job.counts.germline_excluded} germline</span>` : ""}
    ${brokenRunIds.has(job.run_id) ? `<strong class="text-danger">結果檔遺失</strong>` : ""}
    <button type="button" class="btn btn-ghost somatic-run-detail" data-run="${escapeAttr(job.run_id)}">詳細／Log</button>
    ${job.status === "completed" && Number(job.counts?.new_candidates) > 0 ? `<button type="button" class="btn somatic-candidates-open" data-run="${escapeAttr(job.run_id)}">候選變異 ${Number(job.counts.new_candidates)}</button>` : ""}
    ${["queued", "running", "cancelling"].includes(job.status) && canManageJob(job.requested_by) ? `<button type="button" class="btn btn-ghost somatic-cancel" data-run="${escapeAttr(job.run_id)}">取消</button>` : ""}
    ${!["queued", "running", "cancelling"].includes(job.status) ? `<button type="button" class="btn btn-danger somatic-delete" data-run="${escapeAttr(job.run_id)}">刪除</button>` : ""}
    ${job.error ? `<span>${escapeHtml(job.error)}</span>` : ""}</div>`).join("");
  const panelJob = active || data.jobs[0];
  if (panelJob) {
    const panelData = await somaticApi(sid, `/jobs/${encodeURIComponent(panelJob.run_id)}`);
    if (somaticSampleId() === sid && sequence === somaticUi.pollSequence) renderSomaticJobPanel(panelData);
  } else {
    renderSomaticJobPanel(null);
  }
  clearTimeout(somaticUi.timer);
  if (active) somaticUi.timer = setTimeout(() => somaticPoll(sid).catch(somaticError), 4000);
  if (completedNow) {
    await somaticRefresh(sid);
    if (somaticUi.detail) await somaticDetail(somaticUi.detail);
  }
}

async function somaticDetail(runId) {
  const sid = somaticSampleId();
  const sequence = ++somaticUi.detailSequence;
  const data = await somaticApi(sid, `/jobs/${encodeURIComponent(runId)}`);
  if (somaticSampleId() !== sid || sequence !== somaticUi.detailSequence) return;
  somaticUi.detail = runId;
  document.getElementById("somatic-modal").classList.remove("hidden");
  const coverage = data.job.coverage;
  const predictors = data.job.predictor_summary;
  const predictorCounts = predictors?.populated_rows || {};
  const populated = Object.entries(predictorCounts).filter(([, count]) => Number(count) > 0)
    .map(([name, count]) => `${name} ${count}`).join(" · ");
  const applicable = predictors?.applicability || {};
  const dbnsfpNote = predictors && !Number(applicable.dbnsfp_annotated_sites) && !Number(applicable.missense_snv)
    ? `本次 ${Number(applicable.candidate_sites || 0)} 個候選中沒有 dbNSFP 適用的 missense SNV（${Number(applicable.noncoding || 0)} 個 non-coding、${Number(applicable.coding_nonmissense || 0)} 個其他 coding、${Number(applicable.indel || 0)} 個 indel）。`
    : "";
  document.getElementById("somatic-detail").innerHTML = `
    <h3>分析紀錄</h3><p>${escapeHtml((data.job.warnings || []).join("；"))}</p>
    ${predictors ? `<div class="somatic-predictor-summary"><strong>In-silico annotation</strong><br>
      dbNSFP ${escapeHtml(predictors.dbnsfp_version || "")} · ${escapeHtml(populated || "此批候選沒有可套用的 predictor 分數")}
      ${dbnsfpNote ? `<br><span class="muted">${escapeHtml(dbnsfpNote)}</span>` : ""}</div>` :
      `<div class="somatic-predictor-summary muted">這是舊版 Somatic run，未記錄 predictor 覆蓋；請重新執行以取得核心 dbNSFP 分數。</div>`}
    ${coverage ? `<p>指定範圍平均有效深度 ${coverage.mean_depth.toFixed(1)}×；有覆蓋 ${coverage.covered_bases.toLocaleString()} / ${coverage.target_bases.toLocaleString()} bp。未產生候選不代表排除低比例變異。</p>
      ${(coverage.positions || []).map(p => `<p>${escapeHtml(`${p.chrom}:${p.start}-${p.end}`)}：平均 ${p.mean_depth.toFixed(1)}×，最低 ${p.min_depth}×</p>`).join("")}` : ""}
    ${data.candidate_variants.length ? `<button type="button" class="btn btn-primary somatic-candidates-open" data-run="${escapeAttr(runId)}">查看候選變異（${data.candidate_variants.length}）</button>` : ""}`;
  renderSomaticJobPanel(data);
}

// Review prompts only. Match the exact GRCh38 allele across transcript choices.
// GeneReviews: GNAS NBK274564, PIK3CA NBK153722, AKT1 NBK99495.
const SOMATIC_IGV_HOTSPOTS = new Map([
  ["20-58909365-C-T", "GNAS p.Arg201Cys"],
  ["20-58909365-C-G", "GNAS p.Arg201Gly"],
  ["20-58909365-C-A", "GNAS p.Arg201Ser"],
  ["20-58909366-G-A", "GNAS p.Arg201His"],
  ["20-58909366-G-T", "GNAS p.Arg201Leu"],
  ["20-58909540-C-A", "GNAS p.Gln227Lys"],
  ["20-58909541-A-T", "GNAS p.Gln227Leu"],
  ["20-58909541-A-G", "GNAS p.Gln227Arg"],
  ["20-58909542-G-T", "GNAS p.Gln227His"],
  ["3-179218294-G-A", "PIK3CA p.Glu542Lys"],
  ["3-179218303-G-A", "PIK3CA p.Glu545Lys"],
  ["3-179234297-A-G", "PIK3CA p.His1047Arg"],
  ["3-179234297-A-T", "PIK3CA p.His1047Leu"],
  ["14-104780214-C-T", "AKT1 p.Glu17Lys"],
]);

function somaticAltCount(pair) {
  // The worker splits multiallelic records before exporting REF,ALT pairs.
  const match = /^\d+,\s*(\d+)$/.exec(String(pair ?? "").trim());
  const count = match ? Number(match[1]) : null;
  return Number.isSafeInteger(count) ? count : null;
}

function somaticIgvReason(entry) {
  const v = entry.variant;
  if (v?.somatic_filter?.trim() !== "orientation") return "";
  const qc = v.somatic_qc || {};
  const alt = somaticAltCount(v.AD);
  const f1 = somaticAltCount(qc.F1R2);
  const f2 = somaticAltCount(qc.F2R1);
  const tlod = Number(String(qc.TLOD ?? "").trim());
  if (!(alt >= 5 && Number.isFinite(tlod) && tlod >= 10 && f1 >= 1 && f2 >= 1)) return "";
  const hotspot = SOMATIC_IGV_HOTSPOTS.get(entry.id.replace(/^chr/i, "").toUpperCase());
  const evidence = [_isClinvarPlp(v) && "ClinVar P/LP", hotspot && `已知熱點 ${hotspot}`].filter(Boolean);
  if (!evidence.length) return "";
  return `${evidence.join("、")} · 僅 orientation · ALT ${alt} · TLOD ${tlod} · ALT F1R2/F2R1 ${f1}/${f2}`;
}

function renderSomaticCandidates(data, runId) {
  const list = document.getElementById("somatic-candidates-list");
  const priority = [], others = [];
  for (const entry of data.candidate_variants || []) {
    const reason = somaticIgvReason(entry);
    (reason ? priority : others).push({ entry, reason });
  }
  const rows = priority.concat(others);
  const notice = priority.length ? `，其中 ${priority.length} 個建議 IGV 確認` : "";
  document.getElementById("somatic-candidates-summary").textContent =
    `${rows.length} 個候選${notice}。PASS 直接納入主畫面，其他 FILTER 可在卡片上人工加入判讀。`;
  list.innerHTML = "";
  rows.forEach(({ entry, reason }, index) => {
    const wrapper = document.createElement("section");
    wrapper.className = "somatic-candidate-item";
    wrapper.innerHTML = `<div class="somatic-candidate-action">
      ${reason ? `<span class="somatic-igv-hint" title="${escapeAttr(reason)}"><span aria-hidden="true">🟠</span> 建議 IGV 確認</span>` : ""}
      <strong>${entry.included ? "已納入主畫面" : "尚未納入"}</strong>
      ${entry.included ? "" : `<button type="button" class="btn btn-primary somatic-include" data-run="${escapeAttr(runId)}" data-vid="${escapeAttr(entry.id)}">加入判讀</button>`}
    </div>`;
    const card = renderVariantCard(entry.variant, entry.id, "candidate", { index: index + 1 });
    card.querySelector(".somatic-run-detail")?.remove();
    card.querySelector(".somatic-validation-field")?.remove();
    if (!entry.included) {
      card.classList.add("somatic-candidate-preview");
      card.querySelectorAll('.status-radio input, .variant-comment, .js-acmg-open').forEach(control => { control.disabled = true; });
    }
    wrapper.appendChild(card);
    list.appendChild(wrapper);
  });
}

async function somaticCandidatesOpen(runId) {
  const sid = somaticSampleId();
  const data = await somaticApi(sid, `/jobs/${encodeURIComponent(runId)}`);
  if (sid !== somaticSampleId()) return;
  somaticUi.candidateRun = runId;
  renderSomaticCandidates(data, runId);
  const modal = document.getElementById("somatic-candidates-modal");
  if (modal.classList.contains("hidden")) modal.querySelector(".somatic-candidates-card").scrollTop = 0;
  modal.classList.remove("hidden");
}

document.addEventListener("change", event => {
  const input = event.target.closest(".specialized-health-category");
  if (!input) return;
  setEdit(input.dataset.id, "specialized_health_category", input.value);
  setEdit(input.dataset.id, "specialized_health_token", input.value ? input.dataset.token : "");
  document.querySelectorAll(`.specialized-health-category[data-id="${CSS.escape(input.dataset.id)}"]`).forEach(el => { el.value = input.value; });
  scheduleAutoSave();
});

document.addEventListener("change", event => {
  const input = event.target.closest(".specialized-review");
  if (!input) return;
  setEdit(input.dataset.id, "specialized_review", input.checked ? input.dataset.token : "");
  document.querySelectorAll(`.specialized-review[data-id="${CSS.escape(input.dataset.id)}"]`).forEach(el => { el.checked = input.checked; });
  scheduleAutoSave();
});

document.addEventListener("change", event => {
  const input = event.target.closest(".somatic-validation");
  if (!input) return;
  setEdit(input.dataset.id, "somatic_validation", input.value);
  document.querySelectorAll(`.somatic-validation[data-id="${CSS.escape(input.dataset.id)}"]`).forEach(el => {
    el.value = input.value;
    updateSomaticValidationStyle(el);
  });
  scheduleAutoSave();
});

document.addEventListener("click", async event => {
  const button = event.target.closest("#btn-somatic, #somatic-preview-btn, #somatic-start-btn, #somatic-job-log-toggle, #somatic-job-log-view-toggle, #somatic-job-cancel-btn, .somatic-run-detail, .somatic-candidates-open, .somatic-delete, .somatic-cancel, .somatic-include");
  if (!button || !somaticSampleId()) return;
  const sid = somaticSampleId();
  button.disabled = true;
  document.getElementById("somatic-error").textContent = "";
  try {
    if (button.id === "btn-somatic") {
      document.getElementById("somatic-modal").classList.remove("hidden");
      await somaticPoll(sid);
    } else if (button.id === "somatic-preview-btn") {
      const data = await somaticApi(sid, "/preview", somaticPayload());
      if (sid !== somaticSampleId()) return;
      document.getElementById("somatic-preview").innerHTML = `<p>${data.intervals.length} 個區域 · ${data.total_bases.toLocaleString()} bp · ${escapeHtml(data.gene_regions_release)}</p><details><summary>座標</summary><pre>${escapeHtml(data.intervals.map(([c, s, e]) => `${c}:${s}-${e}`).join("\n"))}</pre></details>`;
    } else if (button.id === "somatic-start-btn") {
      await somaticApi(sid, "/jobs", somaticPayload());
      await somaticPoll(sid);
    } else if (button.id === "somatic-job-log-toggle") {
      somaticUi.logOpen = !somaticUi.logOpen;
      if (somaticUi.panelRun) {
        const data = await somaticApi(sid, `/jobs/${encodeURIComponent(somaticUi.panelRun)}`);
        renderSomaticJobPanel(data);
      }
    } else if (button.id === "somatic-job-log-view-toggle") {
      somaticUi.rawLog = !somaticUi.rawLog;
      if (somaticUi.panelRun) {
        const data = await somaticApi(sid, `/jobs/${encodeURIComponent(somaticUi.panelRun)}`);
        renderSomaticJobPanel(data);
      }
    } else if (button.id === "somatic-job-cancel-btn") {
      if (somaticUi.panelRun) await somaticApi(sid, `/jobs/${encodeURIComponent(somaticUi.panelRun)}/cancel`, {});
      await somaticPoll(sid);
    } else if (button.matches(".somatic-run-detail")) {
      await somaticDetail(button.dataset.run);
    } else if (button.matches(".somatic-candidates-open")) {
      await somaticCandidatesOpen(button.dataset.run);
    } else if (button.matches(".somatic-delete")) {
      if (!window.confirm("確定刪除這次 Somatic 分析、結果與 Log？此操作無法復原。")) return;
      const runId = button.dataset.run;
      await somaticApi(sid, `/jobs/${encodeURIComponent(runId)}`, {}, "DELETE");
      if (somaticUi.detail === runId) {
        somaticUi.detail = null;
        document.getElementById("somatic-detail").innerHTML = "";
      }
      if (somaticUi.panelRun === runId) somaticUi.panelRun = null;
      if (somaticUi.candidateRun === runId) {
        somaticUi.candidateRun = null;
        document.getElementById("somatic-candidates-modal").classList.add("hidden");
      }
      await somaticPoll(sid);
      await somaticRefresh(sid);
    } else if (button.matches(".somatic-cancel")) {
      await somaticApi(sid, `/jobs/${button.dataset.run}/cancel`, {});
      await somaticPoll(sid);
    } else if (button.matches(".somatic-include")) {
      await somaticApi(sid, `/jobs/${button.dataset.run}/include`, { variant_id: button.dataset.vid });
      await somaticRefresh(sid);
      if (somaticUi.candidateRun === button.dataset.run) await somaticCandidatesOpen(button.dataset.run);
    }
  } catch (error) { if (somaticSampleId() === sid) somaticError(error); }
  finally {
    if (button.id === "somatic-start-btn") {
      button.disabled = somaticUi.jobs.some(j => ["queued", "running", "cancelling"].includes(j.status));
    } else button.disabled = false;
  }
});

// ---------- Welcome / version notes --------------------------------

function updateWelcomeVisibility() {
  document.getElementById("welcome-card")?.classList.toggle("hidden", !!state.data);
}

async function loadWelcomeVersion() {
  const introHost = document.getElementById("welcome-intro-content");
  const versionHost = document.getElementById("welcome-version-content");
  if (!introHost || !versionHost) return;
  try {
    const resp = await fetch("./VERSION.md", { cache: "no-store" });
    if (!resp.ok) throw new Error(`${resp.status} ${resp.statusText}`);
    const text = await resp.text();
    const sections = splitWelcomeVersionMarkdown(text);
    introHost.innerHTML = renderSimpleMarkdown(sections.intro);
    versionHost.innerHTML = renderSimpleMarkdown(sections.version);
  } catch (e) {
    introHost.innerHTML = `<div class="muted">首頁資訊載入失敗：${escapeHtml(e.message || String(e))}</div>`;
    versionHost.innerHTML = "";
  }
}

// ---------- Reference database versions + HPO update -------------------

async function loadReferenceVersions() {
  const host = document.getElementById("reference-versions-content");
  if (!host) return;
  try {
    const resp = await fetch(`${API_BASE}/references`, { cache: "no-store", credentials: "same-origin" });
    if (!resp.ok) throw new Error(`${resp.status} ${resp.statusText}`);
    const data = await resp.json();
    const updateCell = (r) => r.action === "hpo_update"
      ? `<button type="button" id="btn-hpo-update" class="btn btn-ghost references-action admin-only" title="下載最新 HPO、重建表型查表與知識庫並啟用（限管理者）">更新 HPO</button>`
      : r.action === "litvar2_update"
        ? `${escapeHtml(r.update || "")} <button type="button" id="btn-litvar2-update" class="btn btn-ghost references-action admin-only" title="下載官方 LitVar2 bulk JSON（約 1.8 GB）並重建本地 SQLite（限管理者）">更新 LitVar2</button>`
        : escapeHtml(r.update || "");
    const items = data.items || [];
    const half = Math.ceil(items.length / 2);
    const table = (rows) => `<table class="references-table"><thead><tr><th>資料庫</th><th>版本</th><th>更新方式</th></tr></thead><tbody>${
      rows.map((r) => `<tr class="${r.installed ? "" : "references-missing"}"><td>${escapeHtml(r.name)}</td><td>${escapeHtml(r.version)}</td><td>${updateCell(r)}</td></tr>`).join("")
    }</tbody></table>`;
    host.innerHTML = `<div class="references-grid">${table(items.slice(0, half))}${table(items.slice(half))}</div>`;
    if (_hpoUpdateState) renderHpoUpdateState(_hpoUpdateState);
    if (_litvar2State) renderLitvar2State(_litvar2State);
  } catch (e) {
    host.innerHTML = `<div class="muted">資料庫版本載入失敗：${escapeHtml(e.message || String(e))}</div>`;
  }
}

let _hpoUpdateTimer = null;
let _hpoUpdateState = null;

function renderHpoUpdateState(st) {
  _hpoUpdateState = st;
  const label = document.getElementById("hpo-update-status");
  const out = document.getElementById("hpo-update-result");
  const btn = document.getElementById("btn-hpo-update");
  if (btn) {
    btn.disabled = !!st.running || !!st.offline;
    btn.textContent = st.running ? "更新中…" : "更新 HPO";
    btn.title = st.offline && !st.running ? "這台主機沒有對外網路，請到 DGM 的網頁更新" : "";
  }
  if (!label || !out) return;
  if (st.running) {
    label.textContent = `HPO 更新中：${st.step || "準備中"}`;
  } else if (st.state === "done") {
    const when = (st.finished_at || "").replace("T", " ").slice(0, 16);
    label.textContent = `HPO 上次更新完成（${when} UTC）`;
  } else if (st.state === "failed") {
    label.textContent = `HPO 上次更新失敗：${st.error || ""}`;
  } else {
    label.textContent = "";
  }
  const summary = st.state === "done" ? (st.result && st.result.summary) : (st.running ? (st.log || []).slice(-6).join("\n") : "");
  out.textContent = summary || "";
  out.classList.toggle("hidden", !summary);
}

async function pollHpoUpdate() {
  clearTimeout(_hpoUpdateTimer);
  try {
    const resp = await fetch(`${API_BASE}/references/hpo/update`, { cache: "no-store", credentials: "same-origin" });
    if (!resp.ok) return;              // not logged in: keep quiet on the home page
    const st = await resp.json();
    const wasRunning = !!(_hpoUpdateState && _hpoUpdateState.running);
    renderHpoUpdateState(st);
    if (st.running) {
      _hpoUpdateTimer = setTimeout(pollHpoUpdate, 3000);
    } else if (wasRunning) {
      loadReferenceVersions();
    }
  } catch { /* offline */ }
}

async function startHpoUpdate() {
  if (!confirm("下載最新版 HPO，重建表型查表與知識庫後直接啟用？\n約需數分鐘；完成後各個案下次開啟時會用新版重算表型分數。")) return;
  const resp = await fetch(`${API_BASE}/references/hpo/update`, { method: "POST", credentials: "same-origin" });
  if (resp.status === 401) { showLoginModal(); return; }
  if (!resp.ok) {
    const body = await resp.json().catch(() => ({}));
    alert(typeof body.detail === "string" ? body.detail : `HPO 更新無法啟動（${resp.status}）`);
    return;
  }
  renderHpoUpdateState(await resp.json());
  _hpoUpdateTimer = setTimeout(pollHpoUpdate, 1500);
}

// LitVar2 update (moved from the 三級 modal to the 資料庫版本 panel).
let _litvar2Timer = null;
let _litvar2State = null;

function renderLitvar2State(st) {
  _litvar2State = st;
  const btn = document.getElementById("btn-litvar2-update");
  const label = document.getElementById("litvar2-update-status");
  const running = !!st?.running;
  if (btn) {
    btn.disabled = running || !!st?.offline;
    btn.textContent = running ? "更新中…" : "更新 LitVar2";
    btn.title = st?.offline && !running ? "這台主機沒有對外網路，請到 DGM 的網頁更新"
      : "下載官方 LitVar2 bulk JSON（約 1.8 GB）並重建本地 SQLite（限管理者）";
  }
  if (!label) return;
  const version = st?.dataset_date || st?.database?.dataset_date || "";
  if (running) {
    const percent = Number.isFinite(Number(st.percent)) ? ` ${Math.round(Number(st.percent))}%` : "";
    const records = Number(st.indexed || st.processed || 0);
    label.textContent = `LitVar2 更新中：${st.step || "準備中"}${percent}${records ? ` · ${records.toLocaleString()} records` : ""}`;
  } else if (st?.state === "failed") {
    label.textContent = `LitVar2 上次更新失敗：${st.error || "請查看 update.log"}${version ? `；目前仍使用 ${version}` : ""}`;
  } else {
    label.textContent = "";
  }
}

async function pollLitvar2Update() {
  clearTimeout(_litvar2Timer);
  try {
    const resp = await fetch(`${API_BASE}/dragen/litvar2`, { cache: "no-store", credentials: "same-origin" });
    if (!resp.ok) return;              // not logged in: keep quiet on the home page
    const st = await resp.json();
    const wasRunning = !!(_litvar2State && _litvar2State.running);
    renderLitvar2State(st);
    if (st.running) {
      _litvar2Timer = setTimeout(pollLitvar2Update, 5000);
    } else if (wasRunning) {
      loadReferenceVersions();
    }
  } catch { /* offline */ }
}

async function startLitvar2Update() {
  if (!confirm("LitVar2 官方 bulk 壓縮檔約 1.8 GB，將在背景下載並重建本地 SQLite。確定開始？")) return;
  const resp = await fetch(`${API_BASE}/dragen/litvar2/update`, { method: "POST", credentials: "same-origin" });
  if (resp.status === 401) { showLoginModal(); return; }
  if (!resp.ok) {
    const body = await resp.json().catch(() => ({}));
    alert(typeof body.detail === "string" ? body.detail : `LitVar2 更新無法啟動（${resp.status}）`);
    return;
  }
  renderLitvar2State(await resp.json());
  _litvar2Timer = setTimeout(pollLitvar2Update, 1500);
}

function splitWelcomeVersionMarkdown(text) {
  const normalized = String(text || "").replace(/\r\n/g, "\n");
  const marker = normalized.match(/^##\s+版本紀錄\s*$/m);
  if (!marker || marker.index == null) {
    return { intro: normalized, version: "" };
  }
  return {
    intro: normalized.slice(0, marker.index).trim(),
    version: normalized.slice(marker.index).trim(),
  };
}

async function loadAnalysisFlow() {
  const shell = document.getElementById("welcome-analysis-flow");
  const host = document.getElementById("analysis-flow-content");
  if (!shell || !host) return;
  try {
    const resp = await fetch("./ANALYSIS_FLOW.md", { cache: "no-store" });
    if (!resp.ok) throw new Error(`${resp.status} ${resp.statusText}`);
    const flow = parseAnalysisFlowMarkdown(await resp.text());
    host.innerHTML = renderAnalysisFlow(flow);
    shell.classList.remove("hidden");
  } catch (e) {
    shell.classList.add("hidden");
    console.warn("Analysis flow unavailable:", e);
  }
}

function parseAnalysisFlowMarkdown(text) {
  const flow = { title: "", intro: [], sections: new Map() };
  let currentSection = null;
  let inComment = false;

  for (const raw of String(text || "").replace(/\r\n/g, "\n").split("\n")) {
    const line = raw.trim();
    if (inComment) {
      if (line.includes("-->")) inComment = false;
      continue;
    }
    if (line.startsWith("<!--")) {
      if (!line.includes("-->")) inComment = true;
      continue;
    }
    if (!line) continue;

    const h1 = line.match(/^#\s+(.+)$/);
    if (h1) {
      flow.title = h1[1].trim();
      currentSection = null;
      continue;
    }
    const h2 = line.match(/^##\s+(.+)$/);
    if (h2) {
      currentSection = h2[1].trim();
      flow.sections.set(currentSection, []);
      continue;
    }
    const item = line.match(/^-\s+(.+)$/);
    if (item && currentSection) {
      const value = item[1];
      const separator = value.indexOf("|");
      const key = (separator >= 0 ? value.slice(0, separator) : value).trim();
      const detail = (separator >= 0 ? value.slice(separator + 1) : "").trim();
      flow.sections.get(currentSection).push({ key, detail });
      continue;
    }
    if (!currentSection) flow.intro.push(line);
  }

  const required = [
    "Input & QC",
    "Phenotype & clinical context",
    "SNV / Indel",
    "CNV / SV",
    "mtDNA",
    "STR",
    "PGx",
    "Review",
    "Reports",
  ];
  const missing = required.filter(name => !flow.sections.has(name));
  if (!flow.title || missing.length) {
    throw new Error(`ANALYSIS_FLOW.md 格式不完整：${missing.join(", ") || "缺少標題"}`);
  }
  return flow;
}

function analysisFlowEntries(flow, sectionName) {
  return flow.sections.get(sectionName) || [];
}

function analysisFlowValue(flow, sectionName, key) {
  const item = analysisFlowEntries(flow, sectionName).find(row => row.key === key);
  return item ? item.detail : "";
}

function renderAnalysisFlow(flow) {
  const esc = value => escapeHtml(value || "");
  const laneDefs = [
    ["SNV / Indel", "snv"],
    ["CNV / SV", "cnv"],
    ["mtDNA", "mito"],
    ["STR", "str"],
    ["PGx", "pgx"],
  ];
  const snvTierTitles = {
    "1A": "1A — Reported",
    "1B": "1B — Loss-of-function",
    "1C": "1C — Predicted suspect",
    "Other": "2 - Other",
  };

  const lanes = laneDefs.map(([name, rowClass]) => {
    const secondary = analysisFlowValue(flow, name, "secondary");
    const secondaryTools = analysisFlowValue(flow, name, "secondary_tools");
    const tertiary = analysisFlowValue(flow, name, "tertiary");
    const tertiaryTools = analysisFlowValue(flow, name, "tertiary_tools");
    const context = analysisFlowValue(flow, name, "context");
    const priorityItems = analysisFlowEntries(flow, name)
      .filter(row => row.key === "prioritization")
      .map(row => row.detail)
      .filter(Boolean);
    const priority = name === "SNV / Indel"
      ? `<div class="analysis-flow-snv-priority-flow">
           <div class="analysis-flow-review-filter">
             <div class="analysis-flow-review-filter-title">Filter</div>
             <div class="analysis-flow-review-filter-detail">${esc(analysisFlowValue(flow, name, "review_filter"))}</div>
           </div>
           <div class="analysis-flow-snv-priority-arrow" aria-hidden="true">→</div>
           <div class="analysis-flow-tier-strip">
             <div class="analysis-flow-tier-strip-title">Category</div>
             ${["1A", "1B", "1C", "Other"].map(tier => `
               <div class="analysis-flow-tier">
                 <div class="analysis-flow-tier-title">${esc(snvTierTitles[tier])}</div>
                 ${analysisFlowValue(flow, name, tier) ? `<div class="analysis-flow-tier-detail">${esc(analysisFlowValue(flow, name, tier))}</div>` : ""}
               </div>`).join("")}
           </div>
         </div>`
      : priorityItems.length > 1
        ? `<div class="analysis-flow-priority-strip analysis-flow-priority-count-${priorityItems.length}">
             ${priorityItems.map(item => `<div class="analysis-flow-priority-item">${esc(item)}</div>`).join("")}
           </div>`
        : `<div class="analysis-flow-stage-title">${esc(priorityItems[0] || "")}</div>`;

    return `
      <div class="analysis-flow-lane-band analysis-flow-row-${rowClass}">
        <div class="analysis-flow-lane-title">${esc(name)}</div>
      </div>
      <section class="analysis-flow-stage analysis-flow-secondary analysis-flow-row-${rowClass} analysis-flow-from-left">
        <div class="analysis-flow-stage-title">${esc(secondary)}</div>
        <div class="analysis-flow-stage-detail">${esc(secondaryTools)}</div>
      </section>
      <section class="analysis-flow-stage analysis-flow-tertiary analysis-flow-row-${rowClass} analysis-flow-from-left">
        <div class="analysis-flow-stage-title">${esc(tertiary)}</div>
        <div class="analysis-flow-stage-detail">${esc(tertiaryTools)}</div>
      </section>
      <section class="analysis-flow-stage analysis-flow-priority analysis-flow-row-${rowClass} analysis-flow-from-left">
        ${priority}
        ${context ? `<div class="analysis-flow-context-use">${esc(context)}</div>` : ""}
      </section>`;
  }).join("");

  const input = analysisFlowEntries(flow, "Input & QC");
  const inputValue = key => esc(input.find(row => row.key === key)?.detail || "");
  const phenotype = esc(analysisFlowValue(flow, "Phenotype & clinical context", "items"));
  const reviewItems = analysisFlowEntries(flow, "Review")
    .filter(row => row.key === "item")
    .map(row => `<div class="analysis-flow-review-item">${esc(row.detail)}</div>`)
    .join("");
  const reports = analysisFlowEntries(flow, "Reports")
    .map(row => `
      <div class="analysis-flow-report-item">
        <div class="analysis-flow-report-title">${esc(row.key)}</div>
        ${row.detail ? `<div class="analysis-flow-report-detail">${esc(row.detail)}</div>` : ""}
      </div>`)
    .join("");

  return `
    <div class="analysis-flow-copy">
      <h2>${esc(flow.title)}</h2>
      ${flow.intro.length ? `<p>${esc(flow.intro.join(" "))}</p>` : ""}
    </div>
    <div class="analysis-flow-scroll">
      <div class="analysis-flow-diagram">
        <div class="analysis-flow-columns" aria-hidden="true">
          <div>輸入與 QC</div>
          <div>二級分析</div>
          <div>三級分析</div>
          <div>Prioritization</div>
          <div>判讀</div>
          <div>報告輸出</div>
        </div>
        <div class="analysis-flow-context-grid">
          <div class="analysis-flow-phenotype">
            <div class="analysis-flow-phenotype-title">Phenotype &amp; clinical context</div>
            <div class="analysis-flow-phenotype-detail">${phenotype}</div>
          </div>
        </div>
        <div class="analysis-flow-grid">
          <section class="analysis-flow-stage analysis-flow-common">
            <div class="analysis-flow-stage-title">${inputValue("input")}</div>
            <div class="analysis-flow-stage-detail">→ ${inputValue("qc")}</div>
            <div class="analysis-flow-stage-detail">${inputValue("tools")}</div>
            ${inputValue("split") ? `<div class="analysis-flow-split-note">${inputValue("split")}</div>` : ""}
          </section>
          ${lanes}
          <section class="analysis-flow-stage analysis-flow-review analysis-flow-from-left">
            <div class="analysis-flow-stage-title">${esc(analysisFlowValue(flow, "Review", "summary"))}</div>
            <div class="analysis-flow-stage-detail">${esc(analysisFlowValue(flow, "Review", "detail"))}</div>
            <div class="analysis-flow-review-list">${reviewItems}</div>
          </section>
          <section class="analysis-flow-reports analysis-flow-from-left" aria-label="報告輸出">
            ${reports}
          </section>
        </div>
      </div>
    </div>`;
}

function renderSimpleMarkdown(text) {
  const lines = String(text || "").replace(/\r\n/g, "\n").split("\n");
  const out = [];
  let listOpen = false;
  const closeList = () => {
    if (listOpen) {
      out.push("</ul>");
      listOpen = false;
    }
  };
  for (const raw of lines) {
    const line = raw.trim();
    if (!line) {
      closeList();
      continue;
    }
    const h = line.match(/^(#{1,3})\s+(.+)$/);
    if (h) {
      closeList();
      const level = h[1].length;
      out.push(`<h${level}>${renderMarkdownInline(h[2])}</h${level}>`);
      continue;
    }
    const item = line.match(/^-\s+(.+)$/);
    if (item) {
      if (!listOpen) {
        out.push("<ul>");
        listOpen = true;
      }
      out.push(`<li>${renderMarkdownInline(item[1])}</li>`);
      continue;
    }
    closeList();
    out.push(`<p>${renderMarkdownInline(line)}</p>`);
  }
  closeList();
  return out.join("");
}

function renderMarkdownInline(text) {
  return escapeHtml(text).replace(/`([^`]+)`/g, "<code>$1</code>");
}

// Auto-save state. Every dirty edit schedules a debounced background
// save through saveChanges({silent:true}); the hint line under the
// 💾 buttons reflects the current phase (dirty / saving / saved /
// error). beforeunload below catches the rare case where the user
// closes the tab during the debounce window.
let _autoSaveTimer = null;
let _saveInflight = false;
let _saveError = "";
let _lastSavedAt = null;   // Date of the most recent successful save, for the hint label
let _mergeNotice = "";           // shown in the save hint after an automatic merge (same-case edits)
let _reportConflictOpen = false; // autosave pauses while the same-case conflict dialog is open

function scheduleAutoSave(delayMs = 1500) {
  if (!state.currentLIS) return;
  clearTimeout(_autoSaveTimer);
  _autoSaveTimer = setTimeout(_doAutoSave, delayMs);
}

async function _doAutoSave() {
  if (!state.dirty || !state.currentLIS || _saveInflight) return;
  await saveChanges({ silent: true });
}

async function flushPendingSave(timeoutMs = 10000) {
  clearTimeout(_autoSaveTimer);
  const deadline = Date.now() + timeoutMs;
  while (_saveInflight && Date.now() < deadline) {
    await new Promise(resolve => setTimeout(resolve, 50));
  }
  if (state.dirty && !_saveInflight) {
    await saveChanges({ silent: true });
  }
  while (_saveInflight && Date.now() < deadline) {
    await new Promise(resolve => setTimeout(resolve, 50));
  }
  return !state.dirty && !_saveInflight;
}

function updateSaveHint() {
  let msg;
  if (_saveError) {
    msg = "⚠ 儲存失敗：" + _saveError;
  } else if (_reportConflictOpen) {
    msg = "另一位使用者也修改了這個個案，請在對話框選擇要保留的版本";
  } else if (_saveInflight) {
    msg = "儲存中…";
  } else if (state.dirty) {
    msg = "有變更（自動儲存中…）";
    scheduleAutoSave();
  } else {
    // Append the timestamp of the last successful save so the
    // reviewer knows whether the auto-save fired recently. Locale
    // toLocaleTimeString output is e.g. "下午2:30:15" / "14:30:15".
    msg = _lastSavedAt
      ? `已儲存（${_lastSavedAt.toLocaleTimeString()}${_mergeNotice ? `；${_mergeNotice}` : ""}）`
      : "已儲存";
  }
  // Update every save-hint span on the page (top / mid / bottom).
  const txt = msg;
  document.querySelectorAll(".js-save-hint").forEach(el => { el.textContent = txt; });
}

// Native browser confirmation when the user tries to leave with
// unsaved edits or a save still in flight. Auto-save normally fires
// after 1.5 s of inactivity, but a closed tab between keystrokes can
// still drop the most-recent change.
window.addEventListener("beforeunload", (ev) => {
  if (state.dirty || _saveInflight) {
    ev.preventDefault();
    ev.returnValue = "";
  }
});

// ---------- Event wiring -------------------------------------------

document.addEventListener("click", ev => {
  const t = ev.target;
  const acmgOpen = t.closest?.(".js-acmg-open");
  const observedOpen = t.closest?.(".js-observed-open");
  const applySource = t.closest?.(".acmg-apply-source");
  const transcriptRow = t.closest?.(".transcript-option-row[data-transcript-key]");
  if (acmgOpen) {
    ev.preventDefault();
    openAcmgModal(acmgOpen.dataset.id, acmgOpen);
  } else if (observedOpen) {
    ev.preventDefault();
    openObservedModal(observedOpen.dataset.id);
  } else if (applySource) {
    applyAcmgSource(applySource.dataset.acmgSource);
  } else if (transcriptRow) {
    ev.preventDefault();
    if (transcriptRow.getAttribute("aria-pressed") !== "true") {
      setEdit(transcriptRow.dataset.id, "selected_transcript_key", transcriptRow.dataset.transcriptKey);
      renderAll();
      updateSaveHint();
    }
  } else if (t.matches(".js-acmg-save")) {
    saveAcmgEditor();
  } else if (t.matches(".js-btn-save")) {
    saveChanges();
  } else if (t.matches(".btn-export-clinical")) {
    exportDiagnosticDocx();
  } else if (t.matches(".btn-export-health")) {
    exportHealthDocx();
  } else if (t.matches(".btn-print-report")) {
    printReportCards();
  } else if (t.matches(".btn-export-html, .btn-export-screening")) {
    // Other export targets (analysis HTML / screening PDF) are not yet
    // ported from the legacy GitHub-Pages tool.
    alert("此匯出格式尚未實作。");
  } else if (t.closest(".clinical-header")) {
    toggleCollapsibleCard(t.closest(".clinical-header"));
  } else if (t.closest(".btn-copy")) {
    ev.stopPropagation();
    copyToClipboard(t.closest(".btn-copy"));
  } else if (t.matches(".consequence-toggle")) {
    ev.stopPropagation();
    const wrap = t.closest(".consequence-multi");
    const rest = wrap?.querySelector(".consequence-rest");
    if (rest) {
      const willHide = !rest.classList.contains("hidden");
      rest.classList.toggle("hidden", willHide);
      t.textContent = willHide ? "▾" : "▴";
    }
  } else if (t.matches(".btn-more")) {
    ev.stopPropagation();
    toggleVariantExtras(t);
  } else if (t.matches(".tag-remove")) {
    ev.stopPropagation();
    removeTag(t.dataset.tag);
  } else if (t.matches(".btn-add-manual")) {
    ev.stopPropagation();
    addManualVariant(t.dataset.status);
  } else if (t.matches(".btn-remove-manual")) {
    ev.stopPropagation();
    removeManualVariant(t.dataset.mid);
  } else if (t.matches(".disease-pick, .mito-disease-pick, .cnv-report-disease-pick")) {
    // Don't let clicking the checkbox also toggle its <details> container.
    ev.stopPropagation();
  } else if (t.matches(".disease-collapse")) {
    // "▴ 收合" at the bottom of the expanded yellow detail box —
    // closes the parent <details>.
    ev.stopPropagation();
    const det = t.closest("details.disease-row");
    if (det) det.open = false;
  }
});

document.addEventListener("keydown", ev => {
  const row = ev.target.closest?.(".transcript-option-row[data-transcript-key]");
  if (!row || !["Enter", " "].includes(ev.key)) return;
  ev.preventDefault();
  row.click();
});

function copyToClipboard(btn) {
  const text = btn.dataset.copy || "";
  if (!text) return;
  // Save the SVG icon as innerHTML so we can restore it after the
  // brief ✓ / ✗ flash; textContent would strip the child <svg>.
  const orig = btn.innerHTML;
  const flash = (mark, ms) => {
    btn.textContent = mark;
    setTimeout(() => { btn.innerHTML = orig; }, ms);
  };
  // navigator.clipboard requires a secure context (HTTPS or localhost).
  // The hospital intranet serves this app over plain HTTP, so we fall
  // back to the legacy textarea + execCommand approach when the modern
  // API is unavailable or rejects.
  const legacyCopy = () => {
    try {
      const ta = document.createElement("textarea");
      ta.value = text;
      ta.setAttribute("readonly", "");
      ta.style.position = "fixed";
      ta.style.top = "0";
      ta.style.left = "0";
      ta.style.opacity = "0";
      document.body.appendChild(ta);
      ta.focus();
      ta.select();
      const ok = document.execCommand("copy");
      document.body.removeChild(ta);
      flash(ok ? "✓" : "✗", ok ? 900 : 1200);
    } catch {
      flash("✗", 1200);
    }
  };
  if (navigator.clipboard && window.isSecureContext) {
    navigator.clipboard.writeText(text)
      .then(() => flash("✓", 900))
      .catch(legacyCopy);
  } else {
    legacyCopy();
  }
}

function toggleVariantExtras(btn) {
  const card = btn.closest(".variant-card");
  if (!card) return;
  // A card may have multiple .more-extras blocks (e.g. one under the
  // Total/Variant/Pheno column for Exomiser+LIRICAL, another under the
  // AlphaMissense column for LoGoFunc / MaxEntScan / PDIVAS). The single
  // More button toggles them in lockstep.
  const blocks = card.querySelectorAll(".more-extras");
  if (!blocks.length) return;
  const willHide = !blocks[0].classList.contains("hidden");
  blocks.forEach(b => b.classList.toggle("hidden", willHide));
  btn.textContent = willHide ? "▾ More" : "▴ Less";
  if (willHide) _scheduleInSilicoPredictorFit(card);
}

// Legacy panel-status radio inputs cannot normally be unchecked. Modern
// secondary ✓ chips are checkboxes; this remains only for old stragglers.
document.addEventListener("pointerdown", ev => {
  const chip = ev.target.closest?.(".status-radio-chip");
  const input = chip?.querySelector('input[type="radio"]');
  if (input) input.dataset.wasChecked = input.checked ? "1" : "0";
});

document.addEventListener("click", ev => {
  const chip = ev.target.closest?.(".status-radio-chip");
  const input = chip?.querySelector('input[type="radio"]');
  if (!input || input.dataset.wasChecked !== "1") return;
  ev.preventDefault();
  const wrap = input.closest(".status-radio");
  if (!wrap) return;
  const panel = wrap.dataset.panel;
  if (panel) setPanelStatus(wrap.dataset.id, panel, "");
  else       setStatus(wrap.dataset.id, "");
});

document.addEventListener("change", ev => {
  const t = ev.target;
  // Status chips replace the old <select.status-select>. Main chips
  // use checkboxes (C + 0 may coexist); secondary ✓ chips are checkboxes too.
  if (t.matches(".acmg-criterion-enabled")) {
    const code = t.dataset.code;
    const item = (_acmgCatalog?.criteria || []).find(row => row.code === code);
    if (_acmgEditor && item) {
      if (t.checked) {
        const select = t.closest(".acmg-criterion")?.querySelector(".acmg-criterion-strength");
        _acmgEditor.criteria[code] = {
          enabled: true,
          strength: select?.value || item.default_strength,
        };
      } else {
        delete _acmgEditor.criteria[code];
      }
      t.closest(".acmg-criterion")?.classList.toggle("enabled", t.checked);
      const select = t.closest(".acmg-criterion")?.querySelector(".acmg-criterion-strength");
      if (select) select.disabled = !t.checked;
      updateAcmgPreview();
    }
  } else if (t.matches(".acmg-criterion-strength")) {
    const code = t.dataset.code;
    if (_acmgEditor?.criteria?.[code]) {
      _acmgEditor.criteria[code].strength = t.value;
      updateAcmgPreview();
    }
  } else if (t.matches('.status-radio input[type="radio"], .status-radio input[type="checkbox"]')) {
    const wrap = t.closest(".status-radio");
    if (!wrap) return;
    const panel = wrap.dataset.panel;
    if (panel) setPanelStatus(wrap.dataset.id, panel, t.checked ? t.value : "");
    else       toggleStatus(wrap.dataset.id, t.value, t.checked);
  } else if (t.matches(".status-select")) {
    // Legacy fallback for any straggling <select> instance.
    const panel = t.dataset.panel;
    if (panel) setPanelStatus(t.dataset.id, panel, t.value);
    else       setStatus(t.dataset.id, t.value);
  } else if (t.matches("#m-sry-confirmed")) {
    state.reports.sry_confirmed = t.checked;
    state.dirty = true;
    updateSaveHint();
  } else if (t.matches("#m-category")) {
    state.reports.category = t.value || null;
    state.reports.category_revision = state.options?.category_revision;
    state.dirty = true;
    updateSaveHint();
  } else if (t.matches(".variant-comment")) {
    setEdit(t.dataset.id, "comment", t.value);
    updateSaveHint();
  } else if (t.matches(".transcript-select")) {
    setEdit(t.dataset.id, "selected_transcript_key", t.value);
    renderAll();
    updateSaveHint();
  } else if (t.matches(".disease-pick")) {
    // Rebuild the content-keyed picks from every checkbox in this card's
    // disease list; this also converts legacy slot ticks on first touch.
    const container = t.closest(".disease-list");
    const boxes = container ? container.querySelectorAll(".disease-pick") : [t];
    const picks = {};
    boxes.forEach(cb => {
      if (!cb.checked || !cb.dataset.pickKey) return;
      picks[cb.dataset.pickKey] = {
        label: cb.dataset.pickLabel || "",
        slot: Number(cb.dataset.idx) || null,
      };
    });
    setEdit(t.dataset.id, "report_disease_picks", picks);
    _syncDiseasePickCheckboxes(t.dataset.id, t.dataset.pickKey, t.checked, t);
    updateSaveHint();
  } else if (t.matches(".mito-disease-pick")) {
    const picked = { ...(getEdit(t.dataset.id, "report_diseases_clinvar") || {}) };
    const idx = t.dataset.idx;
    if (t.checked) picked[idx] = true;
    else           delete picked[idx];
    setEdit(t.dataset.id, "report_diseases_clinvar", picked);
    _syncVariantCheckboxes(".mito-disease-pick", t.dataset.id, idx, t.checked, t);
    updateSaveHint();
  }
});

function autoGrow(ta) {
  if (!ta) return;
  ta.style.height = "auto";
  const style = window.getComputedStyle(ta);
  const borderHeight = (parseFloat(style.borderTopWidth) || 0)
    + (parseFloat(style.borderBottomWidth) || 0);
  const targetHeight = ta.scrollHeight
    + (style.boxSizing === "border-box" ? borderHeight : 0);
  ta.style.height = Math.ceil(targetHeight) + "px";
}

document.addEventListener("input", ev => {
  const t = ev.target;
  if (t.matches("#clinical-text")) {
    state.reports.clinical_description = t.value;
    state.dirty = true;
    updateSaveHint();
    autoGrow(t);
  } else if (t.matches("#counseling-text")) {
    state.reports.genetic_counseling = t.value;
    state.dirty = true;
    updateSaveHint();
    autoGrow(t);
  } else if (t.matches("#comment-text")) {
    state.reports.comment = t.value;
    state.dirty = true;
    updateSaveHint();
    autoGrow(t);
  } else if (t.matches(".variant-comment")) {
    setEdit(t.dataset.id, "comment", t.value);
    _syncEditControls(t.dataset.id, "comment", t.value, t);
    updateSaveHint();
  } else if (t.matches(".manual-position")) {
    updateManualVariant(t.dataset.mid, "position", t.value);
    // Keep the adjacent 📋 button copying the latest position string.
    const btn = t.parentElement?.querySelector(".btn-copy");
    if (btn) btn.dataset.copy = t.value;
    updateSaveHint();
  } else if (t.matches(".manual-comment")) {
    updateManualVariant(t.dataset.mid, "comment", t.value);
    updateSaveHint();
  } else if (t.matches(".manual-disease")) {
    updateManualVariant(t.dataset.mid, "disease", t.value);
    updateSaveHint();
  }
});

// Tag input: Enter or comma commits the typed value and clears the field;
// picking a datalist suggestion fires 'change' which we commit too.
document.addEventListener("keydown", ev => {
  if (!ev.target.matches(".tag-input")) return;
  if (ev.key === "Enter" || ev.key === ",") {
    ev.preventDefault();
    const v = ev.target.value;
    ev.target.value = "";
    addTag(v);
    setTimeout(() => {
      const fresh = document.querySelector(".tag-input");
      if (fresh) fresh.focus();
    }, 0);
  } else if (ev.key === "Escape") {
    ev.target.value = "";
  }
});
document.addEventListener("change", ev => {
  if (ev.target.matches(".tag-input")) {
    const v = ev.target.value;
    ev.target.value = "";
    addTag(v);
  }
});

// Toggle any collapsible header (Clinical presentation, Comment, …).
// Body element is always the next sibling of the header by convention,
// and the .card section wraps both — that's where wasOpen lives.
function toggleCollapsibleCard(header) {
  const card = header.closest(".card");
  const body = header.nextElementSibling;
  if (!card || !body) return;
  const open = !(card.dataset.wasOpen === "1");
  card.dataset.wasOpen = open ? "1" : "0";
  header.classList.toggle("open", open);
  body.classList.toggle("open", open);
  toggledBlocks.add(card.id);
  // The long-text textarea auto-grows; resize it to fit existing
  // content the moment the body becomes visible (scrollHeight is 0
  // while display:none).
  if (open) {
    const ta = body.querySelector("#clinical-text, #counseling-text, #comment-text");
    if (ta) requestAnimationFrame(() => autoGrow(ta));
  }
}

// ---------- Save: write reports JSON to GitHub via Contents API ----

async function ghGetSha(path) {
  const token = getToken();
  if (!token) throw new Error("No GitHub token");
  const url = `${API_BASE}/contents/${encodePath(path)}?ref=${encodeURIComponent(BRANCH)}`;
  const resp = await fetch(url, {
    headers: { Authorization: `token ${token}`, Accept: "application/vnd.github+json" },
    cache: "no-store",
  });
  if (resp.status === 404) return null;
  if (!resp.ok) throw new Error(`${resp.status} ${resp.statusText} on GET ${path}`);
  const j = await resp.json();
  return j.sha || null;
}

function toBase64Utf8(s) {
  // Chunked to avoid blowing the call-stack on large HTML payloads.
  const bytes = new TextEncoder().encode(s);
  let binary = "";
  const CHUNK = 0x8000;
  for (let i = 0; i < bytes.length; i += CHUNK) {
    binary += String.fromCharCode.apply(null, bytes.subarray(i, i + CHUNK));
  }
  return btoa(binary);
}

async function ghPutContent(path, text, message) {
  const token = getToken();
  if (!token) throw new Error("No GitHub token");
  const b64 = toBase64Utf8(text);

  const put = async (sha) => {
    const body = { message, content: b64, branch: BRANCH };
    if (sha) body.sha = sha;
    return fetch(`${API_BASE}/contents/${encodePath(path)}`, {
      method: "PUT",
      headers: {
        Authorization: `token ${token}`,
        Accept: "application/vnd.github+json",
        "Content-Type": "application/json",
      },
      body: JSON.stringify(body),
    });
  };

  let sha = await ghGetSha(path);
  let resp = await put(sha);
  // Conflict: refresh sha once and retry
  if (resp.status === 409 || resp.status === 422) {
    sha  = await ghGetSha(path);
    resp = await put(sha);
  }
  if (!resp.ok) {
    const txt = await resp.text();
    throw new Error(`${resp.status} ${resp.statusText}: ${txt}`);
  }
  return resp.json();
}

// Same Contents API push but accepts already-base64'd content (so binary
// payloads like a PDF can go up without going through toBase64Utf8).
async function ghPutBinary(path, base64Content, message) {
  const token = getToken();
  if (!token) throw new Error("No GitHub token");
  const put = async (sha) => {
    const body = { message, content: base64Content, branch: BRANCH };
    if (sha) body.sha = sha;
    return fetch(`${API_BASE}/contents/${encodePath(path)}`, {
      method: "PUT",
      headers: {
        Authorization: `token ${token}`,
        Accept: "application/vnd.github+json",
        "Content-Type": "application/json",
      },
      body: JSON.stringify(body),
    });
  };
  let sha = await ghGetSha(path);
  let resp = await put(sha);
  if (resp.status === 409 || resp.status === 422) {
    sha  = await ghGetSha(path);
    resp = await put(sha);
  }
  if (!resp.ok) {
    const txt = await resp.text();
    throw new Error(`${resp.status} ${resp.statusText}: ${txt}`);
  }
  return resp.json();
}

async function ghPutJSON(path, obj, message) {
  return ghPutContent(path, JSON.stringify(obj, null, 2), message);
}

function encodePath(p) {
  return p.split("/").map(encodeURIComponent).join("/");
}

// ---------- Concurrent edits of the same case ---------------------
// Both hosts (and any number of browsers) can open the same case. Each
// save carries the revision this page last saw; when someone else saved
// in between, the server answers 409 instead of overwriting. The page then
// fetches the latest report and merges three ways: base (what this page
// last loaded or saved), mine (this page now), theirs (the server now).
// Changes to different variants or fields merge without asking; when both
// sides changed the same item, a dialog asks which version to keep.

// Reviewer fields and how deep to merge them: 0 = whole value,
// 1 = per key (e.g. per variant), 2 = per key, then per field.
const REPORT_MERGE_FIELDS = {
  status: 1, edits: 2, panels: 2, secondary_findings: 2,
  manual_variants: 0, cnv_sv_merges: 0, tags: 0, comment: 0,
  clinical_description: 0, genetic_counseling: 0, category: 0, sry_confirmed: 0,
};
const REPORT_FIELD_LABEL = {
  status: "狀態", edits: "變異編輯", panels: "Secondary panel 勾選",
  secondary_findings: "Secondary findings 勾選", manual_variants: "手動新增變異",
  cnv_sv_merges: "CNV/SV 合併", tags: "Tags", comment: "Comment",
  clinical_description: "Clinical presentation", genetic_counseling: "Genetic counseling",
  category: "分類", sry_confirmed: "SRY 確認",
};
let _reportBase = null;          // reviewer fields as the server last had them
let _reportConflictResolve = null;

function _reportSnapshot(reports) {
  const out = {};
  for (const key of Object.keys(REPORT_MERGE_FIELDS)) {
    if (reports && reports[key] !== undefined) out[key] = JSON.parse(JSON.stringify(reports[key]));
  }
  return out;
}

function _reportSame(a, b) {
  return JSON.stringify(a === undefined ? null : a) === JSON.stringify(b === undefined ? null : b);
}

function _reportPlain(v) {
  return v !== null && typeof v === "object" && !Array.isArray(v);
}

// Three-way merge of one value. Returns the merged value (`undefined` =
// key absent) and pushes {path, mine, theirs} for items both sides changed
// differently; those take `theirs` here and are settled by the caller.
function _reportMergeValue(base, mine, theirs, depth, path, conflicts) {
  if (_reportSame(mine, base)) return theirs;
  if (_reportSame(theirs, base) || _reportSame(mine, theirs)) return mine;
  if (depth > 0 && (_reportPlain(mine) || mine === undefined)
      && (_reportPlain(theirs) || theirs === undefined)) {
    const b = _reportPlain(base) ? base : {};
    const m = _reportPlain(mine) ? mine : {};
    const t = _reportPlain(theirs) ? theirs : {};
    const out = {};
    for (const key of new Set([...Object.keys(b), ...Object.keys(m), ...Object.keys(t)])) {
      const value = _reportMergeValue(b[key], m[key], t[key], depth - 1, [...path, key], conflicts);
      if (value !== undefined) out[key] = value;
    }
    return out;
  }
  conflicts.push({ path, mine, theirs });
  return theirs;
}

function _reportMerge(base, mine, theirs) {
  const conflicts = [];
  const merged = {};
  for (const [key, depth] of Object.entries(REPORT_MERGE_FIELDS)) {
    const value = _reportMergeValue(
      base?.[key], mine?.[key], theirs?.[key], depth, [key], conflicts,
    );
    if (value !== undefined) merged[key] = value;
  }
  return { merged, conflicts };
}

// Put `value` at `path` inside `target` (removing it when undefined).
function _reportSetPath(target, path, value) {
  let node = target;
  for (const key of path.slice(0, -1)) {
    if (!_reportPlain(node[key])) node[key] = {};
    node = node[key];
  }
  const last = path[path.length - 1];
  if (value === undefined) delete node[last];
  else node[last] = JSON.parse(JSON.stringify(value));
}

function _reportValueText(value) {
  if (value === undefined || value === null || value === "") return "（空白）";
  if (value === true) return "是";
  if (value === false) return "否";
  const text = typeof value === "string" ? value : JSON.stringify(value);
  return text.length > 80 ? `${text.slice(0, 80)}…` : text;
}

function _reportConflictItem(path) {
  const [field, key, sub] = path;
  const label = REPORT_FIELD_LABEL[field] || field;
  if (key === undefined) return label;
  const v = state.data?.variants?.[key] || state.data?.cnv_sv?.[key] || state.data?.mito?.[key];
  const gene = v?.gene_symbol || v?.gene || "";
  const name = gene ? `${gene} ${key}` : key;
  return sub === undefined ? `${name} 的${label}` : `${name} 的 ${sub}`;
}

function _reportWhoText(info) {
  const who = info?.updated_by || "另一位使用者";
  const host = info?.updated_from ? `（在 ${String(info.updated_from).toUpperCase()}）` : "";
  const when = info?.updated_at ? new Date(info.updated_at).toLocaleTimeString() : "";
  return `${who}${host}${when ? ` 於 ${when}` : ""}`;
}

function _showReportConflict(info, conflicts) {
  const intro = document.getElementById("report-conflict-intro");
  const list = document.getElementById("report-conflict-list");
  if (intro) {
    intro.textContent = `${_reportWhoText(info)} 儲存了這個個案。兩邊不同的修改已合併；`
      + `以下 ${conflicts.length} 項兩邊都改了，請選擇要保留哪一邊。`;
  }
  if (list) {
    list.innerHTML = `<table class="report-conflict-table"><thead><tr>
      <th>項目</th><th>我的修改</th><th>對方的修改</th></tr></thead><tbody>${
      conflicts.map(c => `<tr><td>${escapeHtml(_reportConflictItem(c.path))}</td>
        <td>${escapeHtml(_reportValueText(c.mine))}</td>
        <td>${escapeHtml(_reportValueText(c.theirs))}</td></tr>`).join("")
    }</tbody></table>`;
  }
  _reportConflictOpen = true;
  updateSaveHint();
  showModal("report-conflict-modal");
  return new Promise(resolve => { _reportConflictResolve = resolve; });
}

function _closeReportConflict(choice) {
  hideModal("report-conflict-modal");
  _reportConflictOpen = false;
  const resolve = _reportConflictResolve;
  _reportConflictResolve = null;
  if (resolve) resolve(choice);
}
document.addEventListener("click", ev => {
  const button = ev.target.closest?.("[data-report-conflict]");
  if (button) _closeReportConflict(button.dataset.reportConflict);
});

// The same defaults the page applies when it loads a case, so a merged
// report compares equal to the server copy when nothing of ours is left.
function _reportFillDefaults(reports) {
  if (!reports.secondary_findings || typeof reports.secondary_findings !== "object") reports.secondary_findings = {};
  if (!Array.isArray(reports.tags)) reports.tags = [];
  if (!Array.isArray(reports.manual_variants)) reports.manual_variants = [];
  if (!Array.isArray(reports.cnv_sv_merges)) reports.cnv_sv_merges = [];
  return reports;
}

// After a 409: fetch the latest report, merge, and leave state.reports
// holding the merged result on top of the latest revision. Returns false
// when the case changed under us (switched away) and nothing was merged.
async function _mergeLatestReport(sid, lis, info) {
  const latest = await apiFetch(`/samples/${encodeURIComponent(sid)}/report`);
  if (!latest || state.currentLIS !== lis) return false;
  _reportFillDefaults(latest);
  const theirs = _reportSnapshot(latest);
  const { merged, conflicts } = _reportMerge(_reportBase, _reportSnapshot(state.reports), theirs);
  if (conflicts.length) {
    const choice = await _showReportConflict(latest, conflicts);
    if (state.currentLIS !== lis) return false;
    if (choice === "mine") conflicts.forEach(c => _reportSetPath(merged, c.path, c.mine));
  }
  for (const key of Object.keys(REPORT_MERGE_FIELDS)) {
    if (merged[key] === undefined) delete state.reports[key];
    else state.reports[key] = merged[key];
  }
  _reportFillDefaults(state.reports);
  for (const key of ["revision", "updated_at", "updated_by", "updated_from", "category_revision"]) {
    if (latest[key] !== undefined) state.reports[key] = latest[key];
  }
  _reportBase = theirs;
  _mergeNotice = `已合併 ${_reportWhoText(info || latest)} 的修改`;
  renderAll();
  return true;
}

async function saveChanges(opts = {}) {
  // opts.silent: don't pop an alert on failure (auto-save calls this
  // with silent=true; manual 💾 clicks pass nothing → loud failure).
  if (!state.currentLIS || _saveInflight || _categoryEditor.busy || _reportConflictOpen) return;
  if (!state.dirty) return;
  _saveInflight = true;
  _saveError = "";
  _mergeNotice = "";
  // Cancel any pending debounced save; this call is the save.
  clearTimeout(_autoSaveTimer);

  const saveBtns = document.querySelectorAll(".js-btn-save");
  const setBusy = b => saveBtns.forEach(btn => { btn.disabled = b; });

  setBusy(true);
  updateSaveHint();
  try {
    const statuses = state.reports.status || {};
    const hasAutoCausative = Object.values(statuses).some(v => v === "1");
    const hasManualCausative = (state.reports.manual_variants || []).some(
      m => m.status === "1" && (m.position || "").trim() !== ""
    );
    state.reports.yield = (hasAutoCausative || hasManualCausative) ? 1 : 0;
    const lis = state.currentLIS;
    const row = (state.index || []).find(r => r.LIS_ID === lis);
    const sid = row?.sample_id || lis;
    let saved = null;
    let sent = null;
    // A conflict merges and tries again; a second conflict right away is
    // unusual (three people saving at once), so stop after a few rounds.
    for (let attempt = 0; attempt < 3 && !saved; attempt += 1) {
      sent = _reportSnapshot(state.reports);
      try {
        saved = await apiPut(`/samples/${encodeURIComponent(sid)}/report`,
          { ...state.reports, base_revision: state.reports.revision ?? 0 });
      } catch (e) {
        if (e.status !== 409 || e.detail?.code !== "report_conflict") throw e;
        if (!(await _mergeLatestReport(sid, lis, e.detail))) return;
        if (_reportSame(_reportSnapshot(state.reports), _reportBase)) {
          // Nothing of ours left after the merge: the server already has it.
          sent = _reportSnapshot(state.reports);
          saved = {};
        }
      }
    }
    if (!saved) throw new Error("其他人同時在儲存這個個案，請稍後再按儲存");
    if (state.currentLIS !== lis) return;
    for (const key of ["revision", "updated_at", "updated_by", "updated_from"]) {
      if (saved[key] !== undefined) state.reports[key] = saved[key];
    }
    _reportBase = sent;
    if (row) row.Category = state.reports.category || "";
    // Edits made while the request was in flight stay dirty and are saved next.
    state.dirty = !_reportSame(_reportSnapshot(state.reports), sent);
    _lastSavedAt = new Date();
    refreshCategoryOptions().catch(() => {});
  } catch (e) {
    _saveError = e.message || "未知錯誤";
    if (!opts.silent) alert("儲存失敗：" + e.message);
  } finally {
    _saveInflight = false;
    setBusy(false);
    updateSaveHint();
  }
}

// ---------- Export: static analysis HTML → GitHub ------------------

async function exportAnalysisHTML() {
  if (!state.currentLIS) return;
  const btns = document.querySelectorAll(".btn-export-html");
  const setBusy = b => btns.forEach(x => { x.disabled = b; });
  const hint = msg => {
    document.querySelectorAll(".js-save-hint").forEach(el => { el.textContent = msg; });
  };

  setBusy(true);
  hint("產生匯出檔…");
  try {
    // 1) Inline CSS (fetch current stylesheet)
    let css = "";
    try {
      const cssResp = await fetch("./style.css", { cache: "no-store" });
      if (cssResp.ok) css = await cssResp.text();
    } catch {/* ignore — export still works, just unstyled */}

    // 2) Clone the main app area and freeze interactive widgets
    const orig  = document.getElementById("app");
    const clone = orig.cloneNode(true);
    freezeForExport(orig, clone);

    // 3) Wrap in a self-contained HTML document
    const meta = state.data?.meta || {};
    const title = `VCF Analysis — ${meta.LIS_ID || state.currentLIS}`;
    const html = buildExportHTML({ css, bodyInner: clone.outerHTML, title, meta });

    // 4) Trigger a local download (always-on per the user's preference)
    //    and push the same content to GitHub. Local download is fired
    //    first so the user sees immediate feedback even if the network
    //    push later fails.
    const fname = `${state.currentLIS}.html`;
    downloadBlob(new Blob([html], { type: "text/html;charset=utf-8" }), fname);
    const path = `output/analysis_html/${fname}`;
    await ghPutContent(path, html, `export: analysis HTML for ${state.currentLIS}`);
    hint(`已下載 + 匯出 → ${path}`);
  } catch (e) {
    hint("");
    alert("匯出失敗：" + e.message);
  } finally {
    setBusy(false);
  }
}

function freezeForExport(orig, clone) {
  // cloneNode() copies markup, not live input state — snapshot values from
  // the ORIGINAL DOM in document order, then apply by index to the clone.
  const origControls  = Array.from(orig.querySelectorAll("input, select, textarea"));
  const cloneControls = Array.from(clone.querySelectorAll("input, select, textarea"));
  const values = origControls.map(el => {
    if (el.tagName === "INPUT" && el.type === "checkbox") {
      return { kind: "checkbox", checked: el.checked };
    }
    if (el.tagName === "SELECT") {
      const opt = el.options[el.selectedIndex];
      return { kind: "select", text: opt ? (opt.textContent || opt.value || "") : "" };
    }
    return { kind: "text", value: el.value };
  });

  // Mirror the live page's default expansion: only Causative / Other are open.
  // The rest stay collapsed but remain clickable in the export thanks to the
  // small toggle script inlined by buildExportHTML().
  ["sec-causative", "sec-other"].forEach(id => {
    const host = clone.querySelector("#" + id);
    if (!host) return;
    host.querySelector(".block-header")?.classList.add("open");
    host.querySelector(".block-body")?.classList.add("open");
  });

  // Remove the search UI and all save-rows — no interactive controls in export.
  clone.querySelectorAll(".save-row").forEach(el => el.remove());
  clone.querySelectorAll("#q-lis, #q-lis-dropdown, #search-status").forEach(el => el.remove());
  // If the first card is the (id-less) search card, drop it.
  const firstCard = clone.querySelector(".card");
  if (firstCard && !firstCard.id) firstCard.remove();

  // Freeze form controls to static spans/divs, using the snapshotted values.
  cloneControls.forEach((el, i) => {
    const v   = values[i];
    const tag = el.tagName;
    let replacement;
    if (v.kind === "checkbox") {
      replacement = document.createElement("span");
      replacement.textContent = v.checked ? "☑" : "☐";
    } else if (v.kind === "select") {
      replacement = document.createElement("span");
      replacement.textContent = (v.text || "").trim() || "—";
    } else if (tag === "TEXTAREA") {
      replacement = document.createElement("div");
      replacement.textContent = v.value || "";
    } else {
      replacement = document.createElement("span");
      replacement.textContent = v.value || "—";
    }
    replacement.className = `export-static ${el.className || ""}`.trim();
    if (tag === "TEXTAREA") replacement.classList.add("export-multiline");
    el.replaceWith(replacement);
  });
}

function buildExportHTML({ css, bodyInner, title, meta }) {
  const exportCss = `
/* --- Export-only overrides --- */
body { background: #fff; }
.topbar { background: #1f2328; color: #fff; padding: 12px 20px; }
.topbar h1 { margin: 0; font-size: 18px; font-weight: 600; }
.export-static {
  display: inline-block;
  border: none !important;
  background: transparent !important;
  padding: 0 !important;
  font: inherit;
  color: inherit;
  min-width: 0;
  vertical-align: baseline;
}
.export-static.export-multiline {
  display: block;
  white-space: pre-wrap;
  overflow-wrap: anywhere;
}
.export-static.status-select { font-weight: 600; }
.export-static.acmg-crit { white-space: pre-wrap; display: block; }
.export-static.variant-comment,
.export-static.acmg-class,
.export-static.acmg-score { font-family: ui-monospace, monospace; }
.export-banner {
  text-align: center;
  color: #6a737d;
  font-size: 12px;
  padding: 12px 0;
  border-top: 1px solid #d0d7de;
  margin-top: 24px;
}
`;
  const exportedAt = new Date().toISOString();
  const headerLine = [meta.LIS_ID, meta.Name, meta.MRN].filter(Boolean).map(escapeHtml).join(" — ");
  return `<!DOCTYPE html>
<html lang="zh-Hant">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>${escapeHtml(title)}</title>
<style>${css}
${exportCss}
</style>
</head>
<body>
<header class="topbar"><h1>VCF Analysis${headerLine ? " — " + headerLine : ""}</h1></header>
${bodyInner}
<div class="export-banner">Exported ${escapeHtml(exportedAt)} · static snapshot</div>
<script>
// Click-to-toggle for collapsed sections (no other interactivity in the export).
document.addEventListener("click", function (e) {
  var h = e.target.closest(".block-header, .clinical-header");
  if (!h) return;
  var body = h.nextElementSibling;
  h.classList.toggle("open");
  if (body) body.classList.toggle("open");
});
</script>
</body>
</html>`;
}

// ---------- Export: clinical (TXT) + screening (PDF) reports -------
//
// Two more buttons in the save-row produce per-sample reports:
//   - Clinical TXT (the "診斷報告"), pushed to output/clinical_reports/
//   - Screening PDF (the "健檢報告"), pushed to output/screening_reports/
// Both follow the same "fetch state → render → ghPutContent" shape as
// exportAnalysisHTML above. Helpers are defined below; the main entry
// points are exportClinicalReport() and exportScreeningReport().

// VEP Consequence → 中文 + 報告解釋句. Fallback below for unknown terms.
const CONSEQUENCE_CH = {
  stop_gained:                     { label: "無義突變 (Nonsense)",
    explain: "此變異會形成過早的終止密碼子，使蛋白質轉譯提前終止，通常導致蛋白質功能喪失。" },
  missense_variant:                { label: "誤義突變 (Missense)",
    explain: "此變異使密碼子改變為不同的胺基酸，可能影響蛋白質的結構穩定性、功能或相互作用。" },
  frameshift_variant:              { label: "移碼突變 (Frameshift)",
    explain: "此變異改變了開放閱讀框，使下游胺基酸序列完全錯亂並通常產生過早的終止密碼子，常導致蛋白質功能喪失。" },
  stop_lost:                       { label: "終止密碼子失去 (Stop loss)",
    explain: "此變異使原本的終止密碼子消失，導致蛋白質轉譯延長，可能影響蛋白質功能。" },
  start_lost:                      { label: "起始密碼子失去 (Start loss)",
    explain: "此變異使蛋白質的起始密碼子消失，可能導致蛋白質無法正常轉譯。" },
  inframe_insertion:               { label: "框內插入 (Inframe insertion)",
    explain: "此變異在不改變閱讀框的前提下插入若干胺基酸，可能影響蛋白質結構或功能。" },
  inframe_deletion:                { label: "框內缺失 (Inframe deletion)",
    explain: "此變異在不改變閱讀框的前提下缺失若干胺基酸，可能影響蛋白質結構或功能。" },
  splice_donor_variant:            { label: "剪接供體位點變異 (Splice donor)",
    explain: "此變異位於 intron 的 5' 剪接位點，可能導致 intron 無法正確剪除，影響蛋白質序列。" },
  splice_acceptor_variant:         { label: "剪接受體位點變異 (Splice acceptor)",
    explain: "此變異位於 intron 的 3' 剪接位點，可能導致 intron 無法正確剪除，影響蛋白質序列。" },
  splice_region_variant:           { label: "剪接區變異 (Splice region)",
    explain: "此變異位於剪接位點附近，可能影響 intron 剪除的準確度。" },
  splice_donor_5th_base_variant:   { label: "剪接供體第 5 鹼基變異",
    explain: "此變異位於剪接供體下游第 5 個位置，可能干擾正常的剪接過程。" },
  splice_donor_region_variant:     { label: "剪接供體區變異",
    explain: "此變異位於剪接供體位點附近，可能影響剪接準確度。" },
  splice_polypyrimidine_tract_variant: { label: "聚嘧啶區變異 (Polypyrimidine tract)",
    explain: "此變異位於剪接受體上游的聚嘧啶區，可能影響剪接效率。" },
  protein_altering_variant:        { label: "蛋白質改變變異",
    explain: "此變異會造成蛋白質序列改變（非單純胺基酸取代），可能影響蛋白質功能。" },
  synonymous_variant:              { label: "同義變異 (Synonymous)",
    explain: "此變異不改變胺基酸序列，通常不影響蛋白質功能。" },
  intron_variant:                  { label: "內含子變異 (Intronic)",
    explain: "此變異位於內含子區，通常不影響蛋白質序列，但若靠近剪接位點仍可能干擾剪接。" },
  "5_prime_UTR_variant":           { label: "5' 非轉譯區變異",
    explain: "此變異位於基因 5' 非轉譯區，可能影響轉錄或轉譯效率。" },
  "3_prime_UTR_variant":           { label: "3' 非轉譯區變異",
    explain: "此變異位於基因 3' 非轉譯區，可能影響 mRNA 穩定性或轉譯調控。" },
  upstream_gene_variant:           { label: "上游基因區變異",
    explain: "此變異位於基因上游，可能影響轉錄調控。" },
  downstream_gene_variant:         { label: "下游基因區變異",
    explain: "此變異位於基因下游，臨床意義通常不明確。" },
  intergenic_variant:              { label: "基因間變異 (Intergenic)",
    explain: "此變異位於基因間區，臨床意義通常不明確。" },
  non_coding_transcript_exon_variant: { label: "非編碼轉錄本外顯子變異",
    explain: "此變異位於非編碼轉錄本的外顯子區，臨床意義通常不明確。" },
  mature_miRNA_variant:            { label: "成熟 miRNA 變異",
    explain: "此變異位於成熟 miRNA 序列，可能影響其調控功能。" },
  coding_sequence_variant:         { label: "編碼序列變異",
    explain: "此變異位於編碼序列，但具體影響需個別評估。" },
  TF_binding_site_variant:         { label: "轉錄因子結合位點變異",
    explain: "此變異位於轉錄因子結合位點，可能影響基因表達調控。" },
  regulatory_region_variant:       { label: "調控區域變異",
    explain: "此變異位於調控區域，可能影響基因表達。" },
};

// ACMG / ClinVar 5-tier classifier → 中文 (used in the "此為...之變異位點" sentence).
const ACMG_CH = {
  "Pathogenic":             "致病性",
  "Likely pathogenic":      "疑似致病性",
  "Uncertain significance": "不確定意義",
  "Likely benign":          "可能良性",
  "Benign":                 "良性",
  "Conflicting":            "意義分歧",
};

// OMIM inheritance code → 中文. Codes appear inside parens in Disease text.
const INHERITANCE_LABELS = {
  AD:  "體染色體顯性遺傳",
  AR:  "體染色體隱性遺傳",
  XLD: "性染色體顯性遺傳",
  XLR: "性染色體隱性遺傳",
  XL:  "性聯遺傳",
  YL:  "Y 染色體遺傳",
  MT:  "粒線體遺傳",
  DD:  "雙等位基因顯性遺傳",
  IC:  "細胞質遺傳",
  SMU: "體細胞變異",
};

const ZYG_CH = { het: "Heterozygous", hom: "Homozygous", hemi: "Hemizygous" };

// East-Asian-aware visual width — Chinese / Japanese / Korean glyphs occupy
// 2 monospace cells each, ASCII / Latin take 1.
function visualWidth(s) {
  let w = 0;
  for (const ch of String(s || "")) {
    const c = ch.codePointAt(0);
    if (c >= 0x1100 && (
      c <= 0x115F ||
      (c >= 0x2E80 && c <= 0x9FFF) ||
      (c >= 0xA000 && c <= 0xA4CF) ||
      (c >= 0xAC00 && c <= 0xD7A3) ||
      (c >= 0xF900 && c <= 0xFAFF) ||
      (c >= 0xFE30 && c <= 0xFE4F) ||
      (c >= 0xFF00 && c <= 0xFF60) ||
      (c >= 0xFFE0 && c <= 0xFFE6)
    )) w += 2;
    else w += 1;
  }
  return w;
}
function padToWidth(s, target) {
  return s + " ".repeat(Math.max(0, target - visualWidth(s)));
}
function chunkByWidth(s, target) {
  const out = [];
  let line = "", w = 0;
  for (const ch of String(s || "")) {
    const cw = visualWidth(ch);
    if (w + cw > target && line) { out.push(line); line = ""; w = 0; }
    line += ch; w += cw;
  }
  if (line) out.push(line);
  if (!out.length) out.push("");
  return out;
}

// Build a fixed-width ASCII table with === separators. Long cells wrap onto
// successive lines within the same column; rows are joined with a single
// " " between columns and one leading space.
function formatVariantTable(rows) {
  const header = ["基因", "結構", "核苷酸", "基因型", "ClinVar", "ACMG&AMP指引"];
  const widths = [8, 8, 30, 14, 14, 14];
  const totalW = widths.reduce((a, b) => a + b, 0) + widths.length; // +N joiner spaces
  const sep = "=".repeat(totalW);
  const renderLine = cells => " " + cells.map((c, i) => padToWidth(c, widths[i])).join(" ");
  const out = [sep, renderLine(header), sep];
  for (const row of rows) {
    const cellLines = row.map((c, i) => chunkByWidth(String(c == null ? "" : c), widths[i]));
    const maxL = Math.max(...cellLines.map(c => c.length || 1));
    for (let li = 0; li < maxL; li++) {
      out.push(renderLine(cellLines.map(c => c[li] || "")));
    }
  }
  out.push(sep);
  return out.join("\n");
}

// Disease helpers ---------------------------------------------------

// Which Disease{i} rows did the user tick on this variant card? Picks are
// stored by content key (report_disease_picks) so a reordered OMIM workbook
// cannot swap the reported disease; legacy slot ticks (report_diseases) are
// honoured until the reviewer touches that variant again. Falls back to the
// first disease when nothing is ticked.
function pickedDiseaseSlots(id, v) {
  const resolved = resolveDiseasePicks(id, v);
  const selected = resolved.matched.map(m => ({ idx: m.slot, text: m.text }));
  for (const u of resolved.unmatched) {
    if (u.label) selected.push({ idx: null, text: u.label });
  }
  if (selected.length) return selected;
  const cells = _diseaseCells(v);
  return cells.length ? [{ idx: cells[0].slot, text: cells[0].text }] : [];
}

function _diseaseCells(v) {
  const cells = [];
  for (let i = 1; i <= OMIM_DISEASE_SLOT_COUNT; i++) {
    const text = String((v && v[`Disease${i}`]) || "").trim();
    if (text && text !== "NA") cells.push({ slot: i, text });
  }
  return cells;
}

// Mirror of backend/app/services/disease_picks.py — keep in sync
// (tests/test_disease_picks.py compares both implementations).
// disease-pick-key:start
function _diseaseFirstLine(text) {
  const value = String(text || "").trim();
  return value ? value.split(/\r\n|\r|\n/)[0].trim() : "";
}
function _diseaseNameKey(text) {
  let line = _diseaseFirstLine(text);
  let previous = null;
  while (previous !== line) {
    previous = line;
    line = line.replace(/\s*\([^()]*\)\s*$/, "");
  }
  return line.toLowerCase().replace(/&/g, " and ").replace(/[^a-z0-9]+/g, " ").trim();
}
function _diseasePhenotypeMim(text) {
  const match = _diseaseFirstLine(text).match(/\((\d{6})\)/);
  return match ? match[1] : "";
}
function diseasePickKey(text) {
  return `${_diseasePhenotypeMim(text)}|${_diseaseNameKey(text)}`;
}
// disease-pick-key:end

function resolveDiseasePicks(id, v) {
  const edits = (state.reports?.edits?.[id]) || {};
  const cells = _diseaseCells(v);
  const picks = edits.report_disease_picks;
  if (!picks || typeof picks !== "object" || Array.isArray(picks)) {
    const legacy = edits.report_diseases || {};
    let wanted = new Set(Object.keys(legacy).filter(k => legacy[k]).map(Number));
    // Platform OMIM DB may render diseases in another order than the old
    // workbook; translate legacy slot numbers (see disease_picks.py).
    const legacyMap = v && v.OMIM_legacy_slots;
    if (legacyMap && typeof legacyMap === "object" && Object.keys(legacyMap).length) {
      wanted = new Set([...wanted].filter(n => legacyMap[String(n)] != null)
        .map(n => Number(legacyMap[String(n)])));
    }
    return {
      mode: "legacy",
      matched: cells.filter(c => wanted.has(c.slot))
        .map(c => ({ slot: c.slot, text: c.text, key: diseasePickKey(c.text) })),
      unmatched: [],
    };
  }
  const used = new Set();
  const matched = [];
  const unmatched = [];
  const unique = predicate => {
    const hits = cells.filter(c => !used.has(c.slot) && predicate(c));
    return hits.length === 1 ? hits[0] : null;
  };
  for (const [key, snapshot] of Object.entries(picks)) {
    if (!snapshot) continue;
    const label = String((snapshot && snapshot.label) || "").trim();
    const sep = key.indexOf("|");
    const mim = sep >= 0 ? key.slice(0, sep) : "";
    const nameKey = sep >= 0 ? key.slice(sep + 1) : key;
    let hit = unique(c => diseasePickKey(c.text) === key);
    if (!hit && mim) hit = unique(c => _diseasePhenotypeMim(c.text) === mim);
    if (!hit && nameKey) hit = unique(c => _diseaseNameKey(c.text) === nameKey);
    if (!hit) { unmatched.push({ key, label }); continue; }
    used.add(hit.slot);
    matched.push({ slot: hit.slot, text: hit.text, key });
  }
  matched.sort((a, b) => a.slot - b.slot);
  return { mode: "keys", matched, unmatched };
}

function pickedDiseaseSlot(id, v) {
  return pickedDiseaseSlots(id, v)[0] || { idx: 1, text: "" };
}

// Disease text format: "<Name> (INH) [: description]" or "<Name>, somatic"
// — extract a clean disease name + the inheritance code(s). Allows
// comma + whitespace inside the parens so "(AR, DD)" parses as
// inheritance="AR, DD" instead of falling through to a verbatim suffix.
function diseaseInfo(text) {
  if (!text) return { name: "", inheritance: "", phenotypeMim: "" };
  const firstLine = String(text).split("\n")[0].trim();
  const inhMatch = firstLine.match(
    /\((?:AD|AR|XLD|XLR|XL|YL|MT|MI|DR|DD|SMU|MU|ISOL|IC)(?:\s*[/,;]\s*(?:AD|AR|XLD|XLR|XL|YL|MT|MI|DR|DD|SMU|MU|ISOL|IC))*\)/i,
  );
  const mimMatch = firstLine.match(/\((\d{6})\)/);
  const inh = inhMatch ? inhMatch[0].slice(1, -1).trim() : "";
  let name = firstLine;
  const metadataStarts = [inhMatch, mimMatch]
    .filter(Boolean).map(match => firstLine.indexOf(match[0]));
  if (metadataStarts.length) name = name.slice(0, Math.min(...metadataStarts));
  name = name.replace(/[:,;]+\s*$/, "").trim();
  return { name, inheritance: inh, phenotypeMim: mimMatch ? mimMatch[1] : "" };
}
function inheritanceCH(code) {
  if (!code) return "遺傳模式未明確";
  // Compound codes like "AD/AR" or "AR, DD" — translate each, join with "或".
  const parts = code.split(/[\/,]/).map(s => s.trim()).filter(Boolean);
  const labels = parts.map(p => INHERITANCE_LABELS[p] || INHERITANCE_LABELS[p.toUpperCase()] || p);
  return labels.join("或");
}

function pickedDiseaseSummary(id, v) {
  const infos = pickedDiseaseSlots(id, v).map(slot => diseaseInfo(slot.text));
  const names = infos.map(info => info.name).filter(Boolean);
  const inheritance = [...new Set(
    infos.map(info => inheritanceCH(info.inheritance)).filter(Boolean)
  )];
  const phenotypeMims = infos.map(info => info.phenotypeMim).filter(Boolean);
  if (!phenotypeMims.length && v.OMIM_id) phenotypeMims.push(String(v.OMIM_id).trim());
  return {
    names: names.join("、"),
    inheritance: inheritance.join("、") || "遺傳模式未明確",
    phenotypeMims: phenotypeMims.join("、"),
  };
}

// HGVS = "<gene>:<transcript>:<cdna>[:<protein>]" — split into pieces.
function parseHGVS(hgvs) {
  const parts = String(hgvs || "").split(":");
  return {
    gene:       parts[0] || "",
    transcript: parts[1] || "",
    cdna:       parts[2] || "",
    protein:    parts[3] || "",
  };
}
function hgvsCellText(v) {
  if (v.specialized) return v.HGVS_C || v.specialized.name || "－";
  const h = parseHGVS(v.HGVS);
  return h.protein ? `${h.cdna}(${h.protein})` : h.cdna;
}

// ACMG / ClinVar text helpers ---------------------------------------

function acmgClassCH(cls) {
  if (!cls) return "";
  return ACMG_CH[cls] || cls;
}
function consequenceEntry(consequence) {
  // VEP can emit multiple terms joined with "&" or ","; pick the first known.
  const terms = String(consequence || "").split(/[&,]/).map(s => s.trim());
  for (const t of terms) {
    if (CONSEQUENCE_CH[t]) return { term: t, ...CONSEQUENCE_CH[t] };
  }
  const first = terms[0] || "";
  return {
    term: first,
    label: first ? `${first} 變異` : "未分類變異",
    explain: "此變異的功能影響需個別評估。",
  };
}

// gnomAD AF — pick the first numeric available across the field-name
// variants emitted by hg38 / hg19 pipelines.
function variantGnomadAF(v) {
  for (const k of ["gnomad41_genome_AF", "gnomad41_exome_AF", "AF"]) {
    const x = parseFloat(v[k]);
    if (!isNaN(x)) return x;
  }
  return null;
}
function gnomadAFText(v) {
  if (v.specialized) return "本次註解未提供此完整 allele／locus 的族群頻率。";
  if (v.gba?.kind === "haplotype") return "本次註解未提供此完整重組等位基因的 gnomAD 頻率。";
  const af = variantGnomadAF(v);
  if (af == null || af === 0) {
    return "該變異位點在族群資料庫 gnomAD 中未報導過發生率，顯示其為罕見變異位點。";
  }
  // Plain-decimal percent rendering. Pick precision from the magnitude of the
  // value (rather than fixed 2-sig-figs) so very small AFs don't fall into
  // scientific notation — e.g. 7e-7 → "0.00007%" not "7.0e-5%".
  const pct = af * 100;
  let pretty;
  if (pct >= 1) {
    pretty = pct.toFixed(2).replace(/\.?0+$/, "");
  } else {
    const expo = Math.floor(Math.log10(pct));   // pct=7e-5 → expo=-5
    const decimals = Math.max(2, -expo + 1);    // expo=-5 → 6 decimals
    pretty = pct.toFixed(decimals).replace(/0+$/, "").replace(/\.$/, "");
  }
  if (af < 0.001) {
    return `該變異位點在族群資料庫 gnomAD 中報導過發生率為 ${pretty}%，顯示其為罕見變異位點。`;
  }
  return `該變異位點在族群資料庫 gnomAD 中報導過發生率為 ${pretty}%。`;
}

function variantClinSig(v) {
  // ClinVar exports use underscores in CLNSIG values (e.g. "Likely_pathogenic",
  // "Pathogenic/Likely_pathogenic"). Render with spaces in the report.
  const raw = v.CLNSIG || v.CLINSIG || v.CLNSIGn || "";
  const sig = String(raw).trim();
  return sig === "." ? "" : sig.replace(/_/g, " ");
}
function clinvarText(v) {
  const sig = variantClinSig(v);
  if (!sig) return "在疾病資料庫 (ClinVar) 中未被報導過。";
  return `在疾病資料庫 (ClinVar) 中此變異位點被報導為「${sig}」。`;
}
function effectiveAcmgClass(v) {
  return (v?.effective_acmg_class || v?.ACMG_classification || v?.genebe_acmg_class || "");
}

function acmgShortClass(cls) {
  const key = String(cls || "").trim().toLowerCase().replace(/_/g, " ");
  return ({ "pathogenic": "P", "likely pathogenic": "LP", "uncertain significance": "VUS",
            "vus": "VUS", "likely benign": "LB", "benign": "B" })[key] || String(cls || "");
}

function acmgGuidelineText(v) {
  const cls = effectiveAcmgClass(v);
  if (!cls) return "目前無 ACMG 評測。";
  return `根據美國醫學遺傳學暨基因體學學會 (American College of Medical Genetics and Genomics) 與分子病理學學會 (Association for Molecular Pathology) 於 2015 年發表之準則，評測此變異位點為「${cls}」。`;
}

// ymd -> "2025年05月04日"
function ymdToCnDate(ymd) {
  const s = String(ymd || "");
  const m = s.match(/^(\d{4})(\d{2})(\d{2})$/);
  if (!m) return s;
  return `${m[1]}年${m[2]}月${m[3]}日`;
}
function todayYmd() {
  const d = new Date();
  const pad = n => String(n).padStart(2, "0");
  return `${d.getFullYear()}${pad(d.getMonth() + 1)}${pad(d.getDate())}`;
}

// Patient phenotype list (二、檢驗套組) — render HPO rows as
// "Name (HP:id)" and panel rows as just the panel name.
function phenotypeSummaryCH(list) {
  const out = [];
  for (const r of list || []) {
    const ph    = (r.phenotype || "").trim();
    const label = (r.label || r.hpo_name || "").trim() || ph;
    if (ph.startsWith("HP:")) {
      out.push(label !== ph ? `${label} (${ph})` : ph);
    } else if (label) {
      out.push(label);
    }
  }
  return out.join("、") || "—";
}

// Word-wrap a paragraph at a target visual width with a fixed indent.
// Visual-width based (not whitespace-tokenised) so Chinese sentences wrap
// at the right column even when they contain no spaces.
function wrapText(text, target, indent) {
  const pad = " ".repeat(indent);
  const lines = [];
  let cur = "", w = 0;
  for (const ch of String(text || "")) {
    const cw = visualWidth(ch);
    if (w + cw > target && cur) {
      lines.push(pad + cur);
      cur = ""; w = 0;
    }
    cur += ch; w += cw;
  }
  if (cur) lines.push(pad + cur);
  return lines;
}

// Render the per-variant block: title line, ASCII table, the two numbered
// remarks, then the descriptive paragraph. `kind` is "causative" or "other"
// (it only changes the second remark sentence).
function renderVariantBlock(vid, v, kind) {
  const out = [];
  const h = parseHGVS(v.HGVS);
  const gene = v.gene_symbol || h.gene || "";
  const transcript = h.transcript || "—";

  // Title
  out.push("    " + (transcript ? `${gene} (${transcript})` : gene));

  // Table
  const tableText = formatVariantTable([[
    gene,
    v.exon_or_intron || "—",
    hgvsCellText(v),
    ZYG_CH[v.zygosity] || v.zygosity || "—",
    variantClinSig(v) || "—",
    effectiveAcmgClass(v) || "—",
  ]]);
  for (const ln of tableText.split("\n")) out.push("    " + ln);

  // Numbered remarks (use every user-picked Disease and phenotype MIM)
  const diseaseSummary = pickedDiseaseSummary(vid, v);
  const acmgTxt = acmgClassCH(effectiveAcmgClass(v)) || "—";
  const tail = kind === "causative"
    ? "與臨床症狀相關"
    : "建議比對臨床表徵";
  const mimText = diseaseSummary.phenotypeMims
    ? ` (Phenotype MIM number: ${diseaseSummary.phenotypeMims})`
    : "";
  out.push(`    1. ${gene}為${diseaseSummary.names || "—"}的致病基因之一，其遺傳模式屬於${diseaseSummary.inheritance}${mimText}。`);
  if (v.specialized_composition || v.gba_composition) out.push(`    2. ${v.specialized_composition || v.gba_composition}`);
  out.push(`    ${(v.specialized_composition || v.gba_composition) ? 3 : 2}. 此為${acmgTxt}之${v.specialized ? "變異" : "變異位點"}，${tail}。`);

  // Descriptive paragraph
  const cons = consequenceEntry(v.Consequence);
  const cdna = h.cdna || "";
  const prot = h.protein ? ` (${h.protein})` : "";
  const paragraph = [
    `在個案之檢體中，檢測到 1 個位於基因 ${gene} 的變異位點。`,
    (v.specialized_composition || v.gba_composition) || `變異位點 ${cdna}${prot} 為${cons.label}，${cons.explain}`,
    gnomadAFText(v),
    clinvarText(v),
    acmgGuidelineText(v),
    "此報告僅供參考，臨床判斷仍應以病患的實際狀況為主。建議比對臨床表徵並進行父母親與家族成員之變異位點檢測，以釐清上述變異致病之可能性；根據家族成員變異位點檢測報告或相關資料庫更新，可能影響變異位點 ACMG 判讀結果。",
  ].join("");
  out.push("");
  out.push(...wrapText(paragraph, 76, 4));
  return out;
}

// Whole-document builder. Returns a TXT string. Pulls everything from
// state.data + state.reports (already loaded for the current sample).
function buildClinicalTXT() {
  const data = state.data || {};
  const meta = data.meta || {};
  const isWGS = isWgsTestType(meta.Test);
  const build = data.genome_build || "hg38";
  const clinvarDate = ymdToCnDate(data.clinvar_date) || "—";

  const statusMap = state.reports?.status || {};
  const causIds  = Object.keys(statusMap).filter(id => statusMap[id] === "1");
  const otherIds = Object.keys(statusMap).filter(id => statusMap[id] === "2");

  const lines = [];
  lines.push(`一、檢驗項目: 次世代定序${isWGS ? "全基因組" : "全外顯子"}定序檢測`);
  lines.push("");
  lines.push(`二、檢驗套組: ${phenotypeSummaryCH(data.patient_phenotype)}`);
  lines.push("");
  lines.push("三、檢測結果");
  lines.push("  檢體說明:");
  lines.push("    檢體類別：血液");
  lines.push("  綜合說明:");
  lines.push("");
  lines.push("    第一類：與臨床症狀相關基因之已知致病性變異位點");
  if (!causIds.length) {
    lines.push("    未找到與臨床症狀相關基因之已知致病性變異位點。");
  } else {
    for (const vid of causIds) {
      const v = data.variants?.[vid];
      if (!v) continue;
      lines.push("");
      lines.push(...renderVariantBlock(vid, v, "causative"));
    }
  }
  lines.push("");
  lines.push("    第二類：其他變異位點");
  if (!otherIds.length) {
    lines.push("    未找到其他變異位點。");
  } else {
    for (const vid of otherIds) {
      const v = data.variants?.[vid];
      if (!v) continue;
      lines.push("");
      lines.push(...renderVariantBlock(vid, v, "other"));
    }
  }

  lines.push("");
  lines.push("四、檢測方法說明");
  lines.push(`  1. 本次檢測使用次世代定序儀分析 (Illumina ${isWGS ? "NovaSeq X Plus" : "NextSeq 2000"})。`);
  lines.push("  2. 本次檢測變異位點的錯誤率 ≦ 0.1% (Phred-scaled Q score ≧ 30)。");
  lines.push(`  3. 本次檢測平均定序深度 ≧ ${isWGS ? "27.5X" : "50X"}。`);
  lines.push(...wrapText(
    "4. 本檢測僅能檢測出基因內單一核苷酸 (single nucleotide)、小片段的缺失或插入 (small indel)、大片段缺失 (deletion) 及擴增 (duplication)，無法檢測出轉位 (translocation)、倒轉 (inversion) 或其他複雜性結構變異 (complex structural variation)、組織特異性的鑲嵌 (tissue-specific mosaicism)、串聯重複 (tandem repeat) 以及未定序區域 (例如 promoter、intron)。",
    74, 2));
  lines.push(...wrapText("5. 本檢測報告僅供醫療專業人員參考，需配合其他相關臨床資料與家族成員之相關檢驗。", 74, 2));
  lines.push("  6. 目前次世代定序分子遺傳診斷皆屬研究性質。");

  lines.push("");
  lines.push("五、檢測結果注釋");
  lines.push(`  1. 本檢測結果比對參考序列為人類 ${build} 版本。`);
  lines.push(...wrapText(
    `2. ClinVar 及 ACMG&AMP 指引: 引用 ClinVar 資料庫截至 ${clinvarDate} 更新的註解，及美國醫學遺傳學暨基因體學學會 (ACMG) 與分子病理學學會 (AMP) 2015 年頒佈的指引，並且主要列入致病 (Pathogenic) 及疑似致病 (Likely pathogenic) 變異；其他類別變異經醫師判斷認為與疾病相關時亦可列入。`,
    74, 2));
  lines.push("  3. 參考資料:");
  lines.push("     a. 疾病資料庫: OMIM、ClinVar");
  lines.push(`     b. 族群資料庫: gnomAD (v4.1${isWGS ? " genome" : " exome"})`);
  lines.push("     c. 序列資料庫: RefSeqGene");
  lines.push("  4. 本次檢測基因包括:");
  const phenoGenes = (data.pheno_genes || []).slice().sort();
  if (phenoGenes.length) {
    lines.push(...wrapText(phenoGenes.join(", "), 74, 5));
  } else {
    lines.push("     —");
  }

  return lines.join("\n");
}

async function exportClinicalReport() {
  if (!state.currentLIS) return;
  const btns = document.querySelectorAll(".btn-export-clinical");
  const setBusy = b => btns.forEach(x => { x.disabled = b; });
  const hint = msg => {
    document.querySelectorAll(".js-save-hint").forEach(el => { el.textContent = msg; });
  };

  setBusy(true);
  hint("產生診斷報告…");
  try {
    const txt = buildClinicalTXT();
    const meta = state.data?.meta || {};
    const lis = state.currentLIS;
    const mrn = meta.MRN || "MRN";
    const fname = `${lis}_${mrn}_clinical_${todayYmd()}.txt`;
    downloadBlob(new Blob([txt], { type: "text/plain;charset=utf-8" }), fname);
    const path = `output/clinical_reports/${fname}`;
    await ghPutContent(path, txt, `export: clinical TXT for ${lis}`);
    hint(`已下載 + 匯出 → ${path}`);
  } catch (e) {
    hint("");
    alert("匯出失敗：" + e.message);
  } finally {
    setBusy(false);
  }
}

// Chinese-font loader for jsPDF. Fetches both Regular and Bold variants of
// Noto Sans TC, base64-encodes them in chunks (avoids the call-stack blowup
// when spreading a 5 MB byte array into String.fromCharCode), caches once
// per page lifetime. Bold is used for headings and KV labels; Regular for
// body / paragraphs. CDN paths get reorganised over time, so each chain
// has multiple fallbacks ordered by likelihood-of-success.
const PDF_FONT_NAME = "NotoSansTC";
const PDF_FONT_REGULAR_SOURCES = [
  "./fonts/NotoSansTC-Regular.ttf",
  "https://cdn.jsdelivr.net/gh/google/fonts@main/ofl/notosanstc/static/NotoSansTC-Regular.ttf",
  "https://cdn.jsdelivr.net/gh/google/fonts@main/ofl/notosanstc/NotoSansTC%5Bwght%5D.ttf",
  "https://raw.githubusercontent.com/google/fonts/main/ofl/notosanstc/static/NotoSansTC-Regular.ttf",
  "https://cdn.jsdelivr.net/npm/@fontsource/noto-sans-tc@4.5.13/files/noto-sans-tc-traditional-400-normal.ttf",
  "https://cdn.jsdelivr.net/gh/notofonts/noto-cjk@main/Sans/SubsetOTF/TC/NotoSansCJKtc-Regular.otf",
];
const PDF_FONT_BOLD_SOURCES = [
  "./fonts/NotoSansTC-Bold.ttf",
  "https://cdn.jsdelivr.net/gh/google/fonts@main/ofl/notosanstc/static/NotoSansTC-Bold.ttf",
  "https://cdn.jsdelivr.net/gh/google/fonts@main/ofl/notosanstc/NotoSansTC%5Bwght%5D.ttf",
  "https://raw.githubusercontent.com/google/fonts/main/ofl/notosanstc/static/NotoSansTC-Bold.ttf",
  "https://cdn.jsdelivr.net/npm/@fontsource/noto-sans-tc@4.5.13/files/noto-sans-tc-traditional-700-normal.ttf",
  "https://cdn.jsdelivr.net/gh/notofonts/noto-cjk@main/Sans/SubsetOTF/TC/NotoSansCJKtc-Bold.otf",
];
let _pdfFontRegular = null, _pdfFontBold = null;
async function _fetchFontB64(sources) {
  const tried = [];
  for (const url of sources) {
    try {
      const r = await fetch(url, { cache: "force-cache" });
      if (!r.ok) {
        tried.push(`${url} → ${r.status}`);
        console.warn(`[font] ${url} → ${r.status} ${r.statusText}`);
        continue;
      }
      const buf = new Uint8Array(await r.arrayBuffer());
      let bin = "";
      const CHUNK = 0x8000;
      for (let i = 0; i < buf.length; i += CHUNK) {
        bin += String.fromCharCode.apply(null, buf.subarray(i, i + CHUNK));
      }
      console.info(`[font] loaded ${url} (${(buf.length / 1024 / 1024).toFixed(1)} MB)`);
      return btoa(bin);
    } catch (e) {
      tried.push(`${url} → ${e.message}`);
      console.warn(`[font] ${url} → ${e.message}`);
    }
  }
  throw new Error("無法下載中文字型，所有來源都失敗：\n" + tried.join("\n"));
}
async function loadPdfFonts() {
  if (!_pdfFontRegular) _pdfFontRegular = await _fetchFontB64(PDF_FONT_REGULAR_SOURCES);
  if (!_pdfFontBold)    _pdfFontBold    = await _fetchFontB64(PDF_FONT_BOLD_SOURCES);
  return { regular: _pdfFontRegular, bold: _pdfFontBold };
}

// Gene-panel files (uploaded to docs/ alongside this app). One gene per
// line; rendered as a comma-joined list at the end of the PDF in small
// type. Cached after the first fetch.
const PANEL_FILES = [
  { title: "重大疾病風險篩檢基因清單", url: "./ACMG_SF_v3.3.txt" },
  { title: "帶因者篩檢基因清單",       url: "./carrier_mackenzie_1300+.txt" },
];
let _panelCache = null;
async function loadGenePanels() {
  if (_panelCache) return _panelCache;
  const out = [];
  for (const p of PANEL_FILES) {
    try {
      const r = await fetch(p.url, { cache: "force-cache" });
      if (!r.ok) { out.push({ title: p.title, genes: [] }); continue; }
      const txt = await r.text();
      const genes = txt.split(/\r?\n/).map(s => s.trim()).filter(Boolean);
      out.push({ title: p.title, genes });
    } catch {
      out.push({ title: p.title, genes: [] });
    }
  }
  _panelCache = out;
  return out;
}

// Char-by-char text wrapper. jsPDF's built-in splitTextToSize does word-wrap,
// which on Chinese-with-embedded-English text breaks early at the CJK→Latin
// boundary (e.g. "剪接供體位點變異" then linefeed then "(Splice donor)"
// instead of breaking inside the line). Wrapping per glyph eliminates that
// awkwardness and also preserves whitespace (jsPDF was eating spaces around
// CJK boundaries).
function pdfWrapText(doc, text, maxWidth) {
  const lines = [];
  let cur = "";
  for (let i = 0; i < text.length; i++) {
    const ch = text[i];
    if (ch === "\n") { lines.push(cur); cur = ""; continue; }
    const tentative = cur + ch;
    if (doc.getTextWidth(tentative) > maxWidth) {
      if (cur) { lines.push(cur); cur = ch; }
      else     { lines.push(ch);  cur = "";  }
    } else {
      cur = tentative;
    }
  }
  if (cur) lines.push(cur);
  return lines;
}

// Minimal layout helper around a jsPDF doc. Tracks a y cursor, auto-
// page-breaks. Bold/Regular variants of NotoSansTC are pre-registered;
// helpers default to Bold so the body text reads "thicker" (the user
// specifically asked for less-thin output).
function makePdfWriter(doc) {
  const pageW = doc.internal.pageSize.getWidth();
  const pageH = doc.internal.pageSize.getHeight();
  const margin = 16;
  const w = { doc, y: margin, pageW, pageH, margin };
  const ensureSpace = need => {
    if (w.y + need > pageH - margin) { doc.addPage(); w.y = margin; }
  };

  w.heading = (text, level = 1) => {
    const sz = level === 1 ? 20 : level === 2 ? 14 : 12;
    if (level !== 1 && w.y > margin + 4) w.y += 4;
    ensureSpace(sz + 4);
    doc.setFont(PDF_FONT_NAME, "bold");
    doc.setFontSize(sz);
    doc.setTextColor(level === 1 ? 30 : 70, level === 1 ? 30 : 70, level === 1 ? 30 : 70);
    doc.text(text, margin, w.y + sz * 0.7);
    w.y += sz * 0.95 + 1;
    if (level === 2) {
      doc.setDrawColor(160, 160, 160);
      doc.setLineWidth(0.4);
      doc.line(margin, w.y, pageW - margin, w.y);
      w.y += 4;
    } else if (level === 1) {
      w.y += 1;
      doc.setDrawColor(60, 60, 60);
      doc.setLineWidth(0.7);
      doc.line(margin, w.y, pageW - margin, w.y);
      w.y += 6;
    }
    doc.setTextColor(20, 20, 20);
  };

  // Body paragraph. Defaults to Bold body — user asked for thicker text.
  // opts.weight = "regular" | "bold"
  w.para = (text, opts = {}) => {
    const sz = opts.size || 10.5;
    const indent = opts.indent || 0;
    const weight = opts.weight === "regular" ? "normal" : "bold";
    doc.setFont(PDF_FONT_NAME, weight);
    doc.setFontSize(sz);
    doc.setTextColor(opts.color || 20, opts.color || 20, opts.color || 20);
    const lineH = sz * 0.55 + 1.8;
    const maxW = pageW - 2 * margin - indent;
    const lines = pdfWrapText(doc, String(text || ""), maxW);
    for (const ln of lines) {
      ensureSpace(lineH + 1);
      doc.text(ln, margin + indent, w.y + lineH * 0.7);
      w.y += lineH;
    }
  };

  w.gap = (h = 4) => { w.y += h; };

  // Two-column key/value row. Label in subtle gray, value bold.
  w.kv = (key, val, opts = {}) => {
    const sz = opts.size || 10.5;
    doc.setFontSize(sz);
    const lineH = sz * 0.55 + 2.2;
    const labelW = opts.labelWidth || 26;
    const maxValW = pageW - 2 * margin - labelW;
    doc.setFont(PDF_FONT_NAME, "bold");
    const lines = pdfWrapText(doc, String(val || ""), maxValW);
    ensureSpace(lineH * lines.length);
    doc.setTextColor(110, 110, 110);
    doc.text(key, margin, w.y + lineH * 0.7);
    doc.setTextColor(20, 20, 20);
    doc.text(lines, margin + labelW, w.y + lineH * 0.7);
    w.y += lineH * lines.length;
  };

  // Subheading inside a section (e.g. variant gene + transcript title).
  w.subheading = (text, opts = {}) => {
    const sz = opts.size || 12;
    ensureSpace(sz + 4);
    doc.setFont(PDF_FONT_NAME, "bold");
    doc.setFontSize(sz);
    doc.setTextColor(30, 30, 30);
    doc.text(text, margin, w.y + sz * 0.7);
    w.y += sz * 0.85 + 2;
  };

  return w;
}

// Per-variant entry in the screening PDF — mirrors the clinical TXT
// report's structure: gene + transcript title, KV block with the table
// columns, two numbered remarks, then the descriptive paragraph.
function pdfWriteVariant(w, vid, v, kind) {
  const h = parseHGVS(v.HGVS);
  const gene = v.gene_symbol || h.gene || "";
  const transcript = h.transcript || "";
  const diseaseSummary = pickedDiseaseSummary(vid, v);
  const acmgTxt = acmgClassCH(effectiveAcmgClass(v)) || "—";

  // Variant title — gene + transcript + HGVS (cdna+protein) all on the
  // subheading row, so the table doesn't need a separate "HGVS" line.
  const titleParts = [gene];
  if (transcript) titleParts.push(transcript);
  const hgvsTxt = hgvsCellText(v);
  if (hgvsTxt) titleParts.push(hgvsTxt);
  w.subheading(titleParts.join(" "));

  // KV info block (the diagnostic-report table cells, just rendered as
  // labelled rows since proportional Chinese kills ASCII alignment). HGVS
  // already lives in the title above, so it's deliberately not repeated.
  w.kv("結構",   v.exon_or_intron || "—");
  w.kv("基因型", ZYG_CH[v.zygosity] || v.zygosity || "—");
  w.kv("ClinVar", variantClinSig(v) || "—");
  w.kv("ACMG",   effectiveAcmgClass(v) || "—");
  w.gap(2);

  // The two clinical-style remarks. Second sentence mirrors the
  // 致病性 / 不確定意義 / etc. mapping; recommendation tail is the
  // standard "建議比對臨床表徵" line.
  const tail = kind === "causative"
    ? "與臨床症狀相關"
    : "無法完全解釋受檢者全部之臨床症狀，其臨床意義須由醫師配合其他相關資料進行最佳綜合判斷";
  const mimText = diseaseSummary.phenotypeMims
    ? ` (Phenotype MIM number: ${diseaseSummary.phenotypeMims})`
    : "";
  w.para(`1. ${gene}為${diseaseSummary.names || "—"}的致病基因之一，其遺傳模式屬於${diseaseSummary.inheritance}${mimText}。`, { indent: 4 });
  if (v.specialized_composition || v.gba_composition) w.para(`2. ${v.specialized_composition || v.gba_composition}`, { indent: 4 });
  w.para(`${(v.specialized_composition || v.gba_composition) ? 3 : 2}. 此為${acmgTxt}之${v.specialized ? "變異" : "變異位點"}，${tail}。`, { indent: 4 });
  w.gap(2);

  // Descriptive paragraph — same composition as the clinical TXT block.
  const cons = consequenceEntry(v.Consequence);
  const cdna = h.cdna || "";
  const prot = h.protein ? ` (${h.protein})` : "";
  const para = [
    `在個案之檢體中，檢測到 1 個位於基因 ${gene} 的變異位點。`,
    (v.specialized_composition || v.gba_composition) || `變異位點 ${cdna}${prot} 為${cons.label}，${cons.explain}`,
    gnomadAFText(v),
    clinvarText(v),
    acmgGuidelineText(v),
    "此報告僅供參考，臨床判斷仍應以病患的實際狀況為主。建議比對臨床表徵並進行父母親與家族成員之變異位點檢測，以釐清上述變異致病之可能性；根據家族成員變異位點檢測報告或相關資料庫更新，可能影響變異位點 ACMG 判讀結果。",
  ].join("");
  w.para(para, { indent: 4 });
  w.gap(8);
}

// Only the variants the user has marked V on the candidate card (which
// promotes them into the Report area's panel section) end up in the PDF.
// pickedDiseaseSummary() inside pdfWriteVariant already falls back to Disease1
// when no Disease checkbox is ticked.
function pdfWriteSection(w, title, ids, dataVariants, panelKey) {
  w.heading(title, 2);
  const filtered = (ids || []).filter(id =>
    dataVariants?.[id] && _isSecondaryEligible(id) && isSecondarySelected(id, panelKey)
  );
  if (!filtered.length) {
    w.para("（未偵測到致病性之變異位點）", { indent: 4, weight: "regular" });
    w.gap(4);
    return;
  }
  for (const id of filtered) {
    pdfWriteVariant(w, id, dataVariants[id]);
  }
}

// Pharmacogenomics block — paste only the Actionable / Routine summaries,
// no per-gene details (mirrors the toggle the user keeps closed in the UI).
function pdfWritePharmacogenomics(w, pc) {
  w.heading("藥物基因體學", 2);
  const view = pc?.report_view || {};
  for (const note of view.review_notes || []) w.para(note, { size: 10 });
  if (view.recommendations_pending?.length) {
    w.para(`${view.recommendations_pending.join("、")}：用藥建議待重新註解。`, { size: 10 });
  }
  for (const row of view.genotype_rows || []) {
    w.para(`${row.gene}：${row.genotype}；${row.phenotype}`, { size: 10 });
  }
  for (const row of view.full_recommendations || []) {
    w.para(`${row.drug} — ${row.gene_phenotype}`, { size: 10 });
    w.para(row.recommendation, { size: 9, indent: 6 });
  }
  w.gap(4);
}

async function buildScreeningPDF() {
  await _refreshPgxForExport();
  const pgxExportLIS = state.currentLIS;
  const pgxFingerprint = state.data?.pgx?.review_fingerprint;
  const fonts  = await loadPdfFonts();
  const panels = await loadGenePanels();
  if (_pgxChoiceSaving || state.currentLIS !== pgxExportLIS || pgxFingerprint !== state.data?.pgx?.review_fingerprint) {
    throw new Error("個案或 PGx 選擇已變更，請重新匯出。");
  }

  if (!window.jspdf || !window.jspdf.jsPDF) {
    throw new Error("jsPDF library not loaded");
  }
  const { jsPDF } = window.jspdf;
  const doc = new jsPDF({ unit: "mm", format: "a4" });
  doc.addFileToVFS(`${PDF_FONT_NAME}-Regular.ttf`, fonts.regular);
  doc.addFont(`${PDF_FONT_NAME}-Regular.ttf`, PDF_FONT_NAME, "normal");
  doc.addFileToVFS(`${PDF_FONT_NAME}-Bold.ttf`, fonts.bold);
  doc.addFont(`${PDF_FONT_NAME}-Bold.ttf`, PDF_FONT_NAME, "bold");
  doc.setFont(PDF_FONT_NAME, "normal");

  const data = state.data || {};
  const meta = data.meta || {};
  const cats = data.categories || {};
  const w = makePdfWriter(doc);

  // Title band
  w.heading("全基因組基因篩檢報告", 1);
  w.kv("檢體編號", meta.LIS_ID || state.currentLIS || "");
  w.kv("姓名",     meta.Name || "");
  w.kv("病歷號",   meta.MRN || "");
  w.kv("檢驗項目", meta.Test ? `次世代定序${isWgsTestType(meta.Test) ? "全基因組" : "全外顯子"}定序檢測` : "");
  w.kv("產生日期", todayYmd().replace(/^(\d{4})(\d{2})(\d{2})$/, "$1-$2-$3"));
  w.gap(6);

  pdfWriteSection(w, "重大疾病風險篩檢（美國遺傳醫學會 ACMG 次要發現基因）", cats.acmg_sf,   data.variants, "acmg_sf");
  pdfWriteSection(w, "中風相關基因",                                        cats.stroke, data.variants, "stroke");
  pdfWriteSection(w, "帶因者篩檢",                                          cats.carrier,   data.variants, "carrier");
  pdfWritePharmacogenomics(w, data.pgx || data.pharmcat);

  // 檢測方法說明 — fixed wording for the screening report (assumes WGS,
  // since that's what's used for screening). Numbered list rendered with
  // a hanging indent so wrapped lines align under the text, not the
  // number.
  w.heading("檢測方法說明", 2);
  const methodLines = [
    "1. 本次檢測使用次世代定序儀分析 (Illumina NovaSeq X Plus)。",
    "2. 本次檢測變異位點的錯誤率 ≦ 0.1% (Phred-scaled Q score ≧ 30)。",
    "3. 本次檢測平均定序深度 ≧ 27.5X。",
    "4. 本檢測僅能檢測出基因內單一核苷酸 (single nucleotide)、小片段的缺失或插入 (small indel)，無法檢測出拷貝數變異 (copy number variants)、轉位 (translocation)、倒轉 (inversion) 或其他複雜性結構變異 (complex structural variation)、組織特異性的鑲嵌 (tissue-specific mosaicism)、串聯重複 (tandem repeat) 以及未定序區域 (例如 promoter、intron)。",
    "5. 本檢測報告僅供醫療專業人員參考，需配合其他相關臨床資料與家族成員之相關檢驗。",
    "6. 目前次世代定序分子遺傳診斷皆屬研究性質。",
  ];
  for (const ln of methodLines) w.para(ln, { indent: 4 });
  w.gap(4);

  // 檢測結果注釋 — state.data.clinvar_date is the fixed Nextflow baseline;
  // the weekly comparison date is reserved for the main-card arrow hover.
  const clinvarDate = ymdToCnDate(data.clinvar_date) || "—";
  w.heading("檢測結果注釋", 2);
  const noteLines = [
    "1. 本檢測結果比對參考序列為人類 hg38 版本。",
    `2. ClinVar 及 ACMG&AMP 指引: 引用 ClinVar 資料庫截至 ${clinvarDate} 更新的註解，及美國醫學遺傳學暨基因體學學會 (ACMG) 與分子病理學學會 (AMP) 2015 年頒佈的指引，並且主要列入致病 (Pathogenic) 及疑似致病 (Likely pathogenic) 變異；其他類別變異經醫師判斷認為與疾病相關時亦可列入。`,
    "3. 參考資料:",
    "     a. 疾病資料庫: OMIM、ClinVar",
    "     b. 族群資料庫: gnomAD (v4.1 genome)",
    "     c. 序列資料庫: RefSeqGene",
  ];
  for (const ln of noteLines) w.para(ln, { indent: 4 });
  w.gap(4);

  // Gene panel listings appended at the end, deliberately small font so
  // they don't dominate the report. Each panel = heading + comma-joined
  // gene list wrapped to page width.
  if (panels.length) {
    w.heading("檢測基因清單", 2);
    for (const p of panels) {
      doc.setFont(PDF_FONT_NAME, "bold");
      doc.setFontSize(10);
      doc.setTextColor(60, 60, 60);
      if (w.y + 12 > w.pageH - w.margin) { doc.addPage(); w.y = w.margin; }
      doc.text(`${p.title}（${p.genes.length} 個基因）`, w.margin, w.y + 7);
      w.y += 9;
      doc.setTextColor(20, 20, 20);
      w.para(p.genes.length ? p.genes.join(", ") : "—",
             { size: 7.5, indent: 2, weight: "regular" });
      w.gap(3);
    }
  }

  return doc;
}

async function exportScreeningReport() {
  if (!state.currentLIS) return;
  const btns = document.querySelectorAll(".btn-export-screening");
  const setBusy = b => btns.forEach(x => { x.disabled = b; });
  const hint = msg => {
    document.querySelectorAll(".js-save-hint").forEach(el => { el.textContent = msg; });
  };
  setBusy(true);
  hint("產生健檢報告 PDF…");
  try {
    const doc = await buildScreeningPDF();
    const meta = state.data?.meta || {};
    const lis = state.currentLIS;
    const mrn = meta.MRN || "MRN";
    const fname = `${lis}_${mrn}_screening_${todayYmd()}.pdf`;
    // Local download first (jsPDF gives us a Blob directly), then push the
    // same bytes to GitHub via the base64 content path.
    downloadBlob(doc.output("blob"), fname);
    const dataUri = doc.output("datauristring");
    const b64 = dataUri.split(",", 2)[1] || "";
    const path = `output/screening_reports/${fname}`;
    await ghPutBinary(path, b64, `export: screening PDF for ${lis}`);
    hint(`已下載 + 匯出 → ${path}`);
  } catch (e) {
    hint("");
    alert("匯出失敗：" + e.message);
  } finally {
    setBusy(false);
  }
}

// ---------- Boot ----------------------------------------------------

async function loadByRow(row) {
  const st = document.getElementById("search-status");
  try {
    st.textContent = `載入中: ${row.LIS_ID} / ${row.Name || "?"}`;
    await loadSample(row.LIS_ID);
    st.textContent = `已載入: ${row.LIS_ID}`;
    renderAll();
    // Samples with > 1 analysis versions get the picker; on confirm
    // the picker reloads + re-renders, so the initial render above
    // is the placeholder until the user picks.
    maybeShowVersionPicker(() => renderAll());
  } catch (e) {
    st.textContent = "錯誤: " + e.message;
  }
}

// Selecting a row from the typeahead drops here via setupCombobox.pick().
// Pressing Enter without a highlighted row tries to resolve whatever
// the user typed against the index; the old [Load] button was redundant
// once dropdown picks already auto-loaded.
async function loadByQuery(q) {
  const st = document.getElementById("search-status");
  st.textContent = "查詢中...";
  let row;
  try { row = resolveLIS(q); }
  catch (e) { st.textContent = e.message; return; }
  if (!row) { st.textContent = "找不到對應樣本（請從下拉選單選擇）"; return; }
  await loadByRow(row);
}

// ---------- LIS_ID combobox typeahead ------------------------------

function setupCombobox() {
  const input = document.getElementById("q-lis");
  const list  = document.getElementById("q-lis-dropdown");
  let activeIdx = -1;

  function renderOptions(rows) {
    list.innerHTML = "";
    activeIdx = -1;
    if (!rows.length) {
      list.classList.add("hidden");
      return;
    }
    rows.forEach((r, i) => {
      const li = document.createElement("li");
      li.className = "combobox-option";
      li.dataset.idx = i;
      li.innerHTML = `
        <span class="opt-lis">${escapeHtml(r.LIS_ID || "")}</span>
        <span class="opt-name">${escapeHtml(maskName(r.Name || ""))}</span>
        <span class="opt-mrn">${escapeHtml(maskMrn(r.MRN || ""))}</span>`;
      li.addEventListener("mousedown", ev => {
        ev.preventDefault();
        pick(r);
      });
      list.appendChild(li);
    });
    list.classList.remove("hidden");
  }

  function currentRows() {
    return matchSamples(input.value);
  }

  async function pick(row) {
    input.value = row.LIS_ID || "";
    list.classList.add("hidden");
    await loadByRow(row);
  }

  input.addEventListener("focus", () => renderOptions(currentRows()));
  input.addEventListener("input", () => renderOptions(currentRows()));
  input.addEventListener("blur", () => {
    // Slight delay to let click land first
    setTimeout(() => list.classList.add("hidden"), 120);
  });
  input.addEventListener("keydown", ev => {
    const opts = Array.from(list.querySelectorAll(".combobox-option"));
    if (ev.key === "ArrowDown") {
      ev.preventDefault();
      activeIdx = Math.min(opts.length - 1, activeIdx + 1);
      opts.forEach((el, i) => el.classList.toggle("active", i === activeIdx));
    } else if (ev.key === "ArrowUp") {
      ev.preventDefault();
      activeIdx = Math.max(0, activeIdx - 1);
      opts.forEach((el, i) => el.classList.toggle("active", i === activeIdx));
    } else if (ev.key === "Enter") {
      ev.preventDefault();
      const rows = currentRows();
      if (activeIdx >= 0 && rows[activeIdx]) {
        pick(rows[activeIdx]);
      } else {
        loadByQuery(input.value);
      }
    } else if (ev.key === "Escape") {
      list.classList.add("hidden");
    }
  });
  document.querySelectorAll(".search-combobox .sample-test-chip input").forEach(filter => {
    filter.addEventListener("change", () => {
      if (filter.checked) sampleTestFilters.add(filter.value);
      else sampleTestFilters.delete(filter.value);
      renderOptions(currentRows());
    });
  });
  document.querySelectorAll(".search-combobox .sample-test-only").forEach(button => {
    button.addEventListener("click", () => {
      const selected = button.dataset.testType || "";
      sampleTestFilters.clear();
      if (selected) sampleTestFilters.add(selected);
      document.querySelectorAll(".search-combobox .sample-test-chip input").forEach(filter => {
        filter.checked = filter.value === selected;
      });
      renderOptions(currentRows());
    });
  });
}

// EMR sync: re-fetch from EMR for the current sample and merge into
// sample_metadata.json server-side, then reload to surface the new
// sex / dob / genetic_counseling. Failures (network, no MRN) bubble
// up as alerts since the button is an explicit reviewer action.
document.getElementById("btn-emr-sync")?.addEventListener("click", async () => {
  if (!state.currentLIS) return;
  if (state.dirty) {
    if (!confirm("有未儲存的編輯，EMR 同步會覆蓋部分欄位（sex / 看診紀錄）。先儲存還是覆蓋？\n\n按取消先去儲存，按確定立即同步。")) {
      return;
    }
  }
  const btn = document.getElementById("btn-emr-sync");
  const orig = btn.textContent;
  btn.disabled = true;
  btn.textContent = "同步中…";
  try {
    const row = (state.index || []).find(r => r.LIS_ID === state.currentLIS);
    const sid = row?.sample_id || state.currentLIS;
    const result = await apiPost(`/samples/${encodeURIComponent(sid)}/sync_emr`, {});
    await loadSample(state.currentLIS);
    renderAll();
    const cnts = result.changes || {};
    const note = Object.keys(cnts).length
      ? `已同步：${Object.keys(cnts).join(" / ")}`
      : "EMR 無新資料";
    document.getElementById("search-status").textContent = note;
  } catch (e) {
    alert("EMR 同步失敗：" + (e.message || e));
  } finally {
    btn.disabled = false;
    btn.textContent = orig;
  }
});

async function bootAfterAuth() {
  showSampleLoading();
  try {
    await loadIndex();
    const n = state.index ? state.index.length : 0;
    document.getElementById("search-status").textContent =
      n ? `索引已載入：${n} 筆樣本` : "索引為空";
  } catch (e) {
    document.getElementById("search-status").textContent = "載入索引失敗: " + e.message;
  } finally {
    hideSampleLoading();
  }
  _fetchUnregisteredSamples().catch(() => {});
  pollLitvar2Update();
  // Probe whether the EMR client_id is configured server-side. The
  // 🔄 EMR sync button stays hidden when disabled so the UI doesn't
  // dangle a button that would only ever 503.
  try {
    const probe = await apiFetch("/emr/enabled");
    state.emrEnabled = !!(probe && probe.enabled);
  } catch {
    state.emrEnabled = false;
  }
}

(async function boot() {
  setupCombobox();
  setupDiagnosticAnalysisToggle();
  loadWelcomeVersion();
  loadAnalysisFlow();
  loadReferenceVersions();
  pollHpoUpdate();
  pollLitvar2Update();
  document.getElementById("reference-versions-content")?.addEventListener("click", (ev) => {
    if (ev.target.closest("#btn-hpo-update")) startHpoUpdate();
    if (ev.target.closest("#btn-litvar2-update")) startLitvar2Update();
  });
  updateWelcomeVisibility();
  setupSnvDisplayFilters();
  setupOmimFilter();
  setupHpoSearchInput();
  setupPanelSearchInput();
  setupPhenotypeEvents();

  // Wire login form + logout button.
  document.getElementById("login-form")?.addEventListener("submit", handleLogin);
  document.getElementById("register-form")?.addEventListener("submit", handleRegister);
  document.getElementById("btn-show-register")?.addEventListener("click", () => _showLoginForm("register"));
  document.getElementById("btn-back-login")?.addEventListener("click", () => {
    _showLoginForm("login");
    document.getElementById("login-username")?.focus();
  });
  document.getElementById("btn-logout")?.addEventListener("click", (ev) => {
    if (ev.currentTarget.dataset.loggedIn === "1") handleLogout();
    else showLoginModal();
  });
  setupPatientListUpload();
  setupCaseList();
  setupGeneSearch();
  setupLitvar2Lookup();
  window.PatientDocuments?.init({
    button: "#btn-patient-documents",
    getContext: () => ({
      mrn: state.data?.meta?.MRN || "",
      sourceSampleId: state.data?.sample_id || state.currentLIS || "",
    }),
    onLogin: me => setLoggedInUser(me?.username || "", me?.role || ""),
  });

  // Probe /auth/me; show login modal if no session, otherwise boot the
  // sample index. /auth/me bypasses the global 401 handler because we
  // explicitly catch the failure here.
  try {
    const me = await fetch(`${API_BASE}/auth/me`, { credentials: "same-origin" })
      .then(r => r.ok ? r.json() : null);
    if (!me) { setLoggedInUser(""); showLoginModal(); return; }
    setLoggedInUser(me.username, me.role);
    await bootAfterAuth();
  } catch (e) {
    showLoginModal(`啟動失敗：${e.message}`);
  }
})();

// Click + change events for the phenotype editor (delegated so chips
// added by re-render still respond).
function setupPhenotypeEvents() {
  const card = document.getElementById("phenotype-card");
  if (!card) return;

  card.addEventListener("click", ev => {
    const btn = ev.target;
    if (btn.matches(".chip-remove[data-idx]")) {
      ev.stopPropagation();
      removeHpo(Number(btn.dataset.idx));
    } else if (btn.matches(".chip-remove[data-panel-idx]")) {
      ev.stopPropagation();
      removePanel(Number(btn.dataset.panelIdx));
    } else if (btn.matches("#btn-start-analysis")) {
      requestAnalysis();
    }
  });

  card.addEventListener("change", ev => {
    if (ev.target.matches(".chip-weight[data-idx]")) {
      setHpoWeight(Number(ev.target.dataset.idx), ev.target.value);
    } else if (ev.target.matches(".chip-weight[data-panel-idx]")) {
      setPanelWeight(Number(ev.target.dataset.panelIdx), ev.target.value);
    }
  });
}

// SNV/Indel display filters are UI-only within the compact main-screen
// payload. The complete source TSV remains searchable through the modal.
// Re-render candidate tiers so card lists and tab counts stay in sync.
function setupSnvDisplayFilters() {
  for (const id of [
    "filter-disease-associated",
    "filter-in-panel-only",
    "filter-nckuh-common",
    "filter-vaf",
    "filter-somatic",
    "filter-impact-modifier",
  ]) {
    document.getElementById(id)?.addEventListener("change", () => {
      if (state.data) renderCandidateSections();
    });
  }
}

// OMIM-display toggle: unchecked → hide the .disease-list block under
// every SNV variant card via a class on #category-sections.
function setupOmimFilter() {
  const cb = document.getElementById("filter-omim");
  const modalCb = document.getElementById("gene-search-filter-omim");
  const applyMain = () => document.getElementById("category-sections")
    ?.classList.toggle("hide-omim", !cb?.checked);
  const applyModal = () => document.getElementById("gene-search-modal")
    ?.classList.toggle("hide-omim", !modalCb?.checked);
  applyMain();
  applyModal();
  cb?.addEventListener("change", applyMain);
  modalCb?.addEventListener("change", applyModal);
}

// ---------- tiny utils ---------------------------------------------

// PII masking for the sample-picker dropdown — display only, never
// persisted. Search (matchSamples) still runs against the raw values
// so users can type the real name / MRN to find a patient.
//   maskName("張中民") → "張O民"
//   maskName("李華")   → "李O"
//   maskMrn("12345678") → "12X45X78"
// Array.from() iterates by code point so any surrogate-pair characters
// don't end up half-masked.
function maskName(s) {
  if (!s) return "";
  const chars = Array.from(s);
  if (chars.length < 2) return s;
  chars[1] = "O";
  return chars.join("");
}
function maskMrn(s) {
  if (!s) return "";
  const chars = Array.from(s);
  if (chars.length > 2) chars[2] = "X";
  if (chars.length > 4) chars[4] = "X";
  return chars.join("");
}

function escapeHtml(s) {
  return String(s ?? "").replace(/[&<>"']/g, c => ({
    "&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"
  }[c]));
}
function escapeAttr(s) { return escapeHtml(s); }

// Trigger a browser download for a Blob via a programmatic <a download>.
// Always called from a user-gesture chain (button click → async export
// → here), so popup blockers leave it alone. The actual save path is
// whatever the browser is configured to use (typically ~/Downloads);
// we don't get to pick that.
function downloadBlob(blob, filename) {
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  a.style.display = "none";
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  // Defer revoke so the download has a chance to start.
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

// ============================================================
// Phase 3: load-new-case + version management UI
// ============================================================

// Generic modal show/hide. Modals carry an `.modal` class and toggle
// `.hidden` to enter/leave the page.
function showModal(id) {
  document.getElementById(id)?.classList.remove("hidden");
}
function hideModal(id) {
  if (id === "category-manager-modal" && !closeCategoryEditor()) return;
  document.getElementById(id)?.classList.add("hidden");
  // IGV needs an explicit browser teardown to stop background fetches.
  if (id === "igv-modal" && typeof closeIgvModal === "function") closeIgvModal();
}

// Wire every modal's close button + outside-click + ESC.
document.addEventListener("click", ev => {
  const t = ev.target;
  const closer = t.closest?.("[data-close]");
  if (closer) {
    hideModal(closer.dataset.close);
    return;
  }
  // Only a genuine press/release on the same backdrop is a dismiss.
  // Text selections dragged outside the card can also generate a click
  // targeting the modal. Keep its content and reviewer state intact.
  // One-shot modals without an id handle their own backdrop dismissal.
  if (t.id && t.matches?.(".modal") && window.NgsModalBackdrop?.isClick(ev, t)) {
    if (t.id === "sample-loading-modal" || t.id === "report-conflict-modal") return;
    hideModal(t.id);
  }
});
document.addEventListener("keydown", ev => {
  if (ev.key === "Escape") {
    if (!document.getElementById("category-manager-modal")?.classList.contains("hidden")) {
      ev.preventDefault();
      ev.stopImmediatePropagation();
      hideModal("category-manager-modal");
      return;
    }
    // Stacked list modals (待分析清單、刪除重複二級) close alone and keep
    // the 二級／三級／檔案清單 modal underneath open.
    const stacked = document.querySelector(".analysis-queue-modal:not(.hidden)");
    if (stacked) {
      ev.preventDefault();
      stacked.classList.add("hidden");
      return;
    }
    document.querySelectorAll(".modal:not(.hidden):not(#sample-loading-modal):not(#report-conflict-modal)").forEach(m => m.classList.add("hidden"));
  }
});

// ---- Shared category editor ---------------------------------------
let _categoryEditor = { rows: [], revision: null, ready: false, busy: false, opener: null, request: 0 };
let _categoryOptionsRequest = 0;

function populateCategorySelect(select, current = select?.value || "") {
  if (!select) return;
  const options = [...new Set(["", ...(state.options?.category_options || []), current])];
  select.innerHTML = options.map(name => `<option value="${escapeAttr(name)}">${escapeHtml(name || "—")}</option>`).join("");
  select.value = current;
}

async function refreshCategoryOptions() {
  const request = ++_categoryOptionsRequest;
  const options = await apiFetch("/options");
  if (!options || !Array.isArray(options.category_options)) throw new Error("分類清單讀取失敗");
  if (request === _categoryOptionsRequest) state.options = options;
  return options;
}

function renderCategoryEditor() {
  const editor = _categoryEditor;
  document.getElementById("category-manager-rows").innerHTML = editor.rows.map((row, i) => `
    <div class="category-manager-row">
      <input type="text" value="${escapeAttr(row.name)}" maxlength="100" required data-category-row="${i}" aria-label="分類名稱 ${i + 1}" />
      <span class="category-manager-count">${row.count}</span>
      <button type="button" class="btn btn-ghost" data-remove-category="${i}" aria-label="移除 ${escapeAttr(row.name || "新分類")}">移除</button>
    </div>`).join("");
  const removed = Object.keys(editor.counts || {}).filter(name => !editor.rows.some(row => row.original === name));
  const removedCount = removed.reduce((sum, name) => sum + (editor.counts[name] || 0), 0);
  document.getElementById("category-manager-status").textContent = removed.length
    ? `待移除 ${removed.length} 個分類，${removedCount} 個個案將改為未分類；按儲存後套用。`
    : "編輯後按儲存，統一套用到分類清單與既有個案。";
}

function closeCategoryEditor() {
  if (_categoryEditor.busy) return false;
  _categoryEditor.request++;
  document.querySelectorAll("[data-category-inert]").forEach(el => {
    el.inert = false;
    el.removeAttribute("data-category-inert");
  });
  _categoryEditor.opener?.focus();
  return true;
}

async function openCategoryEditor(opener) {
  if (_saveInflight) return;
  const editor = _categoryEditor = {
    rows: [], counts: {}, revision: null, ready: false, busy: false,
    opener, request: _categoryEditor.request + 1,
  };
  const request = editor.request;
  document.getElementById("category-manager-rows").innerHTML = "";
  document.getElementById("category-manager-error").classList.add("hidden");
  document.getElementById("category-manager-status").textContent = "正在讀取分類與使用個案數…";
  document.getElementById("category-manager-fields").disabled = true;
  document.getElementById("category-manager-save").disabled = true;
  document.querySelectorAll(".modal:not(.hidden):not(#category-manager-modal)").forEach(el => {
    if (!el.inert) { el.inert = true; el.setAttribute("data-category-inert", ""); }
  });
  showModal("category-manager-modal");
  document.querySelector('#category-manager-modal [data-close]')?.focus();
  try {
    const options = await refreshCategoryOptions();
    if (_categoryEditor.request !== request) return;
    editor.counts = options.category_counts || {};
    editor.rows = options.category_options.map(name => ({ original: name, name, count: editor.counts[name] || 0 }));
    editor.revision = options.category_revision;
    editor.ready = true;
    renderCategoryEditor();
    document.getElementById("category-manager-fields").disabled = false;
    document.getElementById("category-manager-save").disabled = false;
    document.querySelector("#category-manager-rows input")?.focus();
  } catch (e) {
    if (_categoryEditor.request !== request) return;
    document.getElementById("category-manager-status").textContent = "";
    const error = document.getElementById("category-manager-error");
    error.textContent = e.message;
    error.classList.remove("hidden");
  }
}

document.getElementById("m-category")?.addEventListener("focus", ev => populateCategorySelect(ev.currentTarget));

document.querySelectorAll("[data-manage-categories]").forEach(button => {
  button.addEventListener("click", () => openCategoryEditor(button));
});
document.getElementById("category-manager-rows")?.addEventListener("input", ev => {
  const row = ev.target.dataset.categoryRow;
  if (row !== undefined) _categoryEditor.rows[Number(row)].name = ev.target.value;
});
document.getElementById("category-manager-rows")?.addEventListener("click", ev => {
  const button = ev.target.closest("[data-remove-category]");
  if (!button || _categoryEditor.busy) return;
  const index = Number(button.dataset.removeCategory);
  _categoryEditor.rows.splice(index, 1);
  renderCategoryEditor();
  const inputs = document.querySelectorAll("#category-manager-rows input");
  (inputs[Math.min(index, inputs.length - 1)] || document.getElementById("category-manager-add"))?.focus();
});
document.getElementById("category-manager-add")?.addEventListener("click", () => {
  if (!_categoryEditor.ready || _categoryEditor.busy) return;
  _categoryEditor.rows.push({ original: null, name: "", count: 0 });
  renderCategoryEditor();
  document.querySelector("#category-manager-rows .category-manager-row:last-child input")?.focus();
});
document.getElementById("category-manager-form")?.addEventListener("submit", async ev => {
  ev.preventDefault();
  const editor = _categoryEditor;
  if (!editor.ready || editor.busy || _saveInflight) return;
  const error = document.getElementById("category-manager-error");
  error.classList.add("hidden");
  const names = editor.rows.map(row => row.name.trim());
  if (names.some(name => !name) || new Set(names.map(name => name.toLowerCase())).size !== names.length) {
    error.textContent = "請填寫分類名稱，名稱不可重複（不分大小寫）。";
    error.classList.remove("hidden");
    return;
  }
  editor.busy = true;
  document.getElementById("category-manager-fields").disabled = true;
  document.getElementById("category-manager-save").disabled = true;
  document.querySelector('#category-manager-modal [data-close]').disabled = true;
  document.getElementById("category-manager-status").textContent = "正在儲存並更新既有個案…";
  try {
    const result = await apiPut("/options/categories", {
      category_revision: editor.revision,
      categories: editor.rows.map(row => ({ original: row.original, name: row.name.trim() })),
    });
    const mapping = result.category_changes || {};
    const mapped = value => Object.prototype.hasOwnProperty.call(mapping, value || "") ? mapping[value || ""] : (value || "");
    _categoryOptionsRequest++;
    state.options = { ...state.options, ...result };
    // Preserve report edits and new-case fields; only translate categories.
    if (state.reports) {
      state.reports.category = mapped(state.reports.category);
      state.reports.category_revision = result.category_revision;
    }
    if (state.data?.meta) state.data.meta.Category = mapped(state.data.meta.Category);
    (state.index || []).forEach(row => { row.Category = mapped(row.Category); });
    _caseListRows = [];
    populateCategorySelect(document.getElementById("m-category"), mapped(document.getElementById("m-category")?.value));
    populateCategorySelect(document.getElementById("new-case-category"), mapped(document.getElementById("new-case-category")?.value));
    editor.busy = false;
    hideModal("category-manager-modal");
  } catch (e) {
    error.textContent = e.message;
    error.classList.remove("hidden");
    document.getElementById("category-manager-status").textContent = "尚未完成儲存，請檢查後重試。";
  } finally {
    editor.busy = false;
    document.getElementById("category-manager-fields").disabled = false;
    document.getElementById("category-manager-save").disabled = false;
    document.querySelector('#category-manager-modal [data-close]').disabled = false;
    if (state.dirty) scheduleAutoSave();
  }
});
document.getElementById("category-manager-modal")?.addEventListener("keydown", ev => {
  if (ev.key !== "Tab") return;
  const elements = [...ev.currentTarget.querySelectorAll('input, button')].filter(el => !el.disabled && !el.closest('fieldset:disabled'));
  const first = elements[0], last = elements[elements.length - 1];
  if (ev.shiftKey && document.activeElement === first) { ev.preventDefault(); last?.focus(); }
  else if (!ev.shiftKey && document.activeElement === last) { ev.preventDefault(); first?.focus(); }
});

// ---- Load new case ------------------------------------------------

// The two file inputs each have an "upload | path" tab. Clicking a tab
// hides the other input + clears its value so we don't accidentally
// submit both.
document.addEventListener("click", ev => {
  const tab = ev.target.closest?.(".form-source-tabs .form-tab");
  if (!tab) return;
  const tabs = tab.parentElement;
  const target = tabs.dataset.target;       // "tsv" or "phenotype"
  const mode   = tab.dataset.mode;          // "upload" or "path"
  tabs.querySelectorAll(".form-tab").forEach(b => {
    b.classList.toggle("active", b === tab);
  });
  const form = tab.closest("form");
  const fileInp = form.querySelector(`input[name="${target}_file"]`);
  const pathInp = form.querySelector(`input[name="${target}_path"]`);
  if (mode === "upload") {
    fileInp.hidden = false;
    pathInp.hidden = true;  pathInp.value = "";
  } else {
    pathInp.hidden = false;
    fileInp.hidden = true;  fileInp.value = "";
  }
});

// Lightweight in-memory list; the server persists the shared index.
// Phenotype and VCF details are fetched only for the selected sample.
let _unregisteredById = {};
let _unregisteredList = [];
const _unregisteredCache = {
  loadedAt: 0,
  list: null,
};

// Editable HPO/panel state for the load-new-case modal. Mirrors
// phenoEdit on the analysis page but kept separate so the analysis
// page's running session isn't disturbed while the modal is open.
const newCaseEdit = {
  hpo: [],
  panels: [],
  emrPhenotype: null,   // raw EMR phenotype payload (read-only ref)
  source: "",           // 'reviewer-txt' / 'EMR' / 'edited' — for the source line
  edited: false,
  detailLoading: false,
  detailError: "",
  autoFilled: {},
};
let _newCaseDetailId = 0;

const NEW_CASE_WGS_VCF_SIZE_BYTES = 100 * 1024 * 1024;

function emrPatientUrl(mrn) {
  return `http://hisweb.hosp.ncku/Emrquery/autologin.aspx?chartno=${encodeURIComponent(String(mrn || "").trim())}`;
}

function _updateNewCaseEmrLink() {
  const input = document.getElementById("new-case-mrn");
  const link = document.getElementById("btn-new-case-emr-link");
  if (!link) return;
  const mrn = String(input?.value || "").trim();
  if (mrn) {
    link.href = emrPatientUrl(mrn);
    link.hidden = false;
  } else {
    link.removeAttribute("href");
    link.hidden = true;
  }
}

function inferNewCaseTestType(entry) {
  if (!entry) return "";
  const sampleIds = [entry.lis_id, entry.source_sample_id].filter(Boolean);
  if (sampleIds.some(sampleId => normalizeSampleTestType("", sampleId) === "TITAN-WGS")) {
    return "TITAN-WGS";
  }
  if (sampleIds.some(sampleId => normalizeSampleTestType("", sampleId) === "WGS")) {
    return "WGS";
  }
  const pipelineType = String(entry.pipeline_type || "").toLowerCase();
  const sourcePath = String(entry.source_vcf_path || "").toLowerCase();
  const sourceSample = String(entry.source_sample_id || entry.lis_id || "").toLowerCase();
  if (pipelineType === "dragen" || sourcePath.includes("dragen") || sourceSample.endsWith("-dragen")) {
    return "WGS";
  }
  const sourceSize = Number(entry.source_vcf_size || 0);
  if (sourceSize > NEW_CASE_WGS_VCF_SIZE_BYTES) return "WGS";
  return "";
}

function _formatNewCasePendingLabel(entry) {
  if (!entry) return "";
  const ts = entry.mtime ? new Date(entry.mtime * 1000).toLocaleString() : "";
  const size = entry.tsv_size ? `${(entry.tsv_size / 1024).toFixed(0)} KB` : "";
  return [entry.lis_id, ts, size].filter(Boolean).join("  ·  ");
}

function _newCasePendingSearchText(entry) {
  const roster = entry?.roster || {};
  return [
    entry?.lis_id,
    entry?.source_sample_id,
    entry?.source_vcf_path,
    roster.name,
    roster.mrn,
    roster.department,
    roster.test_type,
  ].filter(Boolean).join(" ").toLowerCase();
}

function _renderNewCaseLisDropdown(query = "", { showAll = false } = {}) {
  const drop = document.getElementById("new-case-lis-id-dropdown");
  if (!drop) return;
  const q = String(query || "").trim().toLowerCase();
  let rows = _unregisteredList || [];
  if (q) rows = rows.filter(r => _newCasePendingSearchText(r).includes(q));
  if (!showAll && !q) {
    drop.classList.add("hidden");
    drop.innerHTML = "";
    return;
  }
  rows = rows.slice(0, 80);
  if (!rows.length) {
    drop.innerHTML = `<li class="combobox-option combobox-empty"><span class="opt-name">（沒有符合的未登錄個案）</span></li>`;
    _comboClearActive(drop);
    drop.classList.remove("hidden");
    return;
  }
  drop.innerHTML = rows.map(r => {
    const roster = r.roster || {};
    const runMeta = [
      r.mtime ? new Date(r.mtime * 1000).toLocaleString() : "",
      r.tsv_size ? `${(r.tsv_size / 1024).toFixed(0)} KB` : "",
    ].filter(Boolean).join(" · ");
    const detail = [
      roster.name || "",
      roster.mrn || "",
      roster.department || "",
    ].filter(Boolean).join(" · ");
    return `<li class="combobox-option" data-new-case-lis-id="${escapeAttr(r.lis_id)}">`
      + `<span class="opt-lis">${escapeHtml(r.lis_id || r.source_sample_id || "")}</span>`
      + `<span class="opt-name">${escapeHtml(runMeta)}</span>`
      + `<span class="opt-mrn">${escapeHtml(detail)}</span>`
      + `</li>`;
  }).join("");
  _comboClearActive(drop);
  drop.classList.remove("hidden");
}

function _clearNewCaseLisSelection() {
  _newCaseDetailId += 1;
  newCaseEdit.detailLoading = false;
  newCaseEdit.detailError = "";
  resetNewCaseSync();
  const hidden = document.getElementById("new-case-lis-id");
  if (hidden) hidden.value = "";
  newCaseEdit.hpo = [];
  newCaseEdit.panels = [];
  newCaseEdit.source = "";
  newCaseEdit.edited = false;
  renderNewCasePhenoEditor();
}

function _selectNewCaseLisId(lis_id) {
  const entry = _unregisteredById[lis_id];
  const input = document.getElementById("new-case-lis-id-search");
  const hidden = document.getElementById("new-case-lis-id");
  const drop = document.getElementById("new-case-lis-id-dropdown");
  if (!entry || !input || !hidden) return false;
  input.value = _formatNewCasePendingLabel(entry);
  input.title = [
    entry.lis_id,
    entry.source_sample_id,
    entry.source_vcf_path,
  ].filter(Boolean).join("\n");
  hidden.value = entry.lis_id || "";
  drop?.classList.add("hidden");
  if (drop) _comboClearActive(drop);
  _applyNewCaseLisSelection(entry.lis_id);
  return true;
}

function _pickNewCaseLisOption(opt) {
  const lis_id = opt?.dataset?.newCaseLisId || "";
  if (!lis_id) return false;
  return _selectNewCaseLisId(lis_id);
}

function _setUnregisteredList(list) {
  _unregisteredList = Array.isArray(list) ? list : [];
  _unregisteredById = {};
  _unregisteredList.forEach(r => { if (r?.lis_id) _unregisteredById[r.lis_id] = r; });
}

function _hasUnregisteredCache() {
  return Array.isArray(_unregisteredCache.list);
}

let _unregisteredRequest = null;
let _unregisteredFetchId = 0;
let _unregisteredPollTimer = null;

function _setUnregisteredStatus(message) {
  const status = document.getElementById("new-case-list-status");
  if (status) status.textContent = message;
}

function _fetchUnregisteredSamples({ force = false } = {}) {
  if (_unregisteredRequest && !force) return _unregisteredRequest;
  const requestId = ++_unregisteredFetchId;
  clearTimeout(_unregisteredPollTimer);
  const request = (async () => {
    try {
      const response = await apiFetch(force ? "/samples/unregistered?refresh=true" : "/samples/unregistered");
      if (!response) throw new Error("未登錄清單無回應");
      if (requestId !== _unregisteredFetchId) return _unregisteredList;
      const items = Array.isArray(response) ? response : response.items || [];
      // On a cold server, keep an existing browser list until the scan finishes.
      if (Array.isArray(response) || response.updated_at || !Array.isArray(_unregisteredCache.list)) {
        _unregisteredCache.loadedAt = Date.now();
        _unregisteredCache.list = items;
        _setUnregisteredList(items);
      }
      _updateNewCaseLisPlaceholder();
      if (response.refreshing && !response.updated_at && !_unregisteredList.length) {
        const input = document.getElementById("new-case-lis-id-search");
        if (input) input.placeholder = "未登錄個案清單載入中…";
      }
      const drop = document.getElementById("new-case-lis-id-dropdown");
      if (drop && !drop.classList.contains("hidden")) {
        const selected = document.getElementById("new-case-lis-id")?.value;
        const query = selected ? "" : document.getElementById("new-case-lis-id-search")?.value || "";
        _renderNewCaseLisDropdown(query, { showAll: !query });
      }
      _setUnregisteredStatus(response.error || (response.refreshing ? "清單背景更新中…" : ""));
      if (response.refreshing) {
        _unregisteredPollTimer = setTimeout(() => { _fetchUnregisteredSamples().catch(() => {}); }, 1500);
      }
      return _unregisteredList;
    } catch (e) {
      if (requestId === _unregisteredFetchId) {
        _setUnregisteredStatus("清單更新失敗，可按「更新清單」重試。" + (Array.isArray(_unregisteredCache.list) ? "目前顯示上次清單。" : ""));
      }
      throw e;
    } finally {
      if (requestId === _unregisteredFetchId) _unregisteredRequest = null;
    }
  })();
  _unregisteredRequest = request;
  return request;
}

async function _loadUnregisteredSamples({ force = false } = {}) {
  if (!force && Array.isArray(_unregisteredCache.list)) {
    _setUnregisteredList(_unregisteredCache.list);
    _updateNewCaseLisPlaceholder();
    _fetchUnregisteredSamples().catch(() => {});
    return _unregisteredList;
  }
  return _fetchUnregisteredSamples({ force });
}

function _removeUnregisteredFromCache(lis_id) {
  if (!lis_id || !Array.isArray(_unregisteredCache.list)) return;
  // A list response started before registration must not re-add the removed row.
  _unregisteredFetchId += 1;
  _unregisteredRequest = null;
  clearTimeout(_unregisteredPollTimer);
  _unregisteredCache.list = _unregisteredCache.list.filter(r => r?.lis_id !== lis_id);
  _setUnregisteredList(_unregisteredCache.list);
}

function _updateNewCaseLisPlaceholder() {
  const input = document.getElementById("new-case-lis-id-search");
  if (!input) return;
  input.placeholder = _unregisteredList.length
    ? "輸入 LIS ID / sample / 姓名 / MRN 搜尋"
    : "（沒有未登錄的個案）";
}

document.getElementById("btn-new-case")?.addEventListener("click", async () => {
  _newCaseDetailId += 1;
  newCaseEdit.detailLoading = false;
  newCaseEdit.detailError = "";
  newCaseEdit.autoFilled = {};
  resetNewCaseSync();
  const form = document.getElementById("new-case-form");
  form?.reset();
  document.getElementById("new-case-error")?.classList.add("hidden");
  newCaseEdit.hpo = [];
  newCaseEdit.panels = [];
  newCaseEdit.emrPhenotype = null;
  newCaseEdit.source = "";
  newCaseEdit.edited = false;
  renderNewCasePhenoEditor();
  renderNewCaseEmrRef();

  // EMR sync button only shows when the server has client_id; mirrors
  // the sample-card behaviour. The probe value is cached on
  // bootAfterAuth so this is just a state read.
  const emrBtn = document.getElementById("btn-new-case-emr");
  if (emrBtn) emrBtn.hidden = !state.emrEnabled;
  _updateNewCaseEmrLink();

  populateCategorySelect(document.getElementById("new-case-category"), "");
  refreshCategoryOptions().then(() => {
    if (!document.getElementById("new-case-modal")?.classList.contains("hidden")) {
      populateCategorySelect(document.getElementById("new-case-category"));
    }
  }).catch(() => {});

  // Show the last lightweight list immediately, then revalidate in the background.
  const lisInput = document.getElementById("new-case-lis-id-search");
  const lisHidden = document.getElementById("new-case-lis-id");
  if (lisInput) {
    lisInput.value = "";
    lisInput.title = "";
    lisInput.placeholder = _hasUnregisteredCache()
      ? "輸入 LIS ID / sample / 姓名 / MRN 搜尋"
      : "未登錄個案清單載入中…";
  }
  if (lisHidden) lisHidden.value = "";
  _initNewCasePanelTabs();
  _resetNewCasePanelTabs();
  renderNewCaseFixedPanelHosts();
  showModal("new-case-modal");
  try {
    await _loadUnregisteredSamples();
    _updateNewCaseLisPlaceholder();
  } catch (e) {
    if (lisInput) lisInput.placeholder = `讀取失敗：${String(e.message || e)}`;
  }
});

document.getElementById("btn-refresh-unregistered")?.addEventListener("click", async () => {
  const btn = document.getElementById("btn-refresh-unregistered");
  const input = document.getElementById("new-case-lis-id-search");
  const hidden = document.getElementById("new-case-lis-id");
  const oldText = btn?.textContent || "";
  if (btn) {
    btn.disabled = true;
    btn.textContent = "更新中…";
  }
  if (input) input.placeholder = "未登錄個案清單更新中…";
  try {
    await _loadUnregisteredSamples({ force: true });
    _clearNewCaseLisSelection();
    if (hidden) hidden.value = "";
    if (input) {
      input.value = "";
      input.title = "";
    }
    _updateNewCaseLisPlaceholder();
    _renderNewCaseLisDropdown("", { showAll: true });
  } catch (e) {
    if (input) input.placeholder = `讀取失敗：${String(e.message || e)}`;
  } finally {
    if (btn) {
      btn.disabled = false;
      btn.textContent = oldText || "更新清單";
    }
  }
});

function _fillNewCaseAutoField(input, key, value) {
  if (input && (!input.value || input.value === newCaseEdit.autoFilled[key])) {
    input.value = value || "";
    newCaseEdit.autoFilled[key] = input.value;
  }
}

function _fillNewCaseSummary(entry, { fillTestType = true, fillMrn = true, fillName = true } = {}) {
  // Auto-fill MRN / 姓名 / Test type from the uploaded clinic-list
  // roster when this LIS_ID is on it. Fall back to the MRN parsed out
  // of the phenotype.txt filename for samples not yet on any list.
  const roster = entry.roster || null;
  const mrnInput  = document.getElementById("new-case-mrn");
  const nameInput = document.getElementById("new-case-name");
  const testSel   = document.querySelector('#new-case-form select[name="test_type"]');
  const rosterMrn = (roster && roster.mrn) || (entry.phenotype && entry.phenotype.mrn) || "";
  if (fillMrn) _fillNewCaseAutoField(mrnInput, "mrn", rosterMrn);
  _updateNewCaseEmrLink();
  if (fillName) _fillNewCaseAutoField(nameInput, "name", roster?.name || "");
  if (testSel && fillTestType) {
    const inferredType = inferNewCaseTestType(entry);
    if (inferredType) testSel.value = inferredType;
    else if (roster && roster.test_type) testSel.value = roster.test_type;
  }
  // Show the ordering department as a hint next to Category — the
  // canonical Category list is in English so we can't auto-pick it
  // from the Chinese 科別, but surfacing it helps the reviewer choose.
  const deptHint = document.getElementById("new-case-dept-hint");
  if (deptHint) deptHint.textContent = (roster && roster.department) ? `科別：${roster.department}` : "";

}

// One fresh detail request per selection; no phenotype work in the list API.
async function _applyNewCaseLisSelection(lis_id) {
  resetNewCaseSync();
  const entry = _unregisteredById[lis_id];
  if (!entry) { _clearNewCaseLisSelection(); return; }
  const requestId = ++_newCaseDetailId;
  newCaseEdit.detailLoading = true;
  newCaseEdit.detailError = "";
  document.getElementById("new-case-error")?.classList.add("hidden");
  newCaseEdit.hpo = [];
  newCaseEdit.panels = [];
  newCaseEdit.source = "個案表徵載入中…";
  newCaseEdit.edited = false;
  _fillNewCaseSummary(entry);
  renderNewCasePhenoEditor();
  const mrnInput = document.getElementById("new-case-mrn");
  const nameInput = document.getElementById("new-case-name");
  const initialName = nameInput?.value;
  const initialMrn = mrnInput?.value || "";
  const manualMrn = initialMrn && initialMrn !== newCaseEdit.autoFilled.mrn ? initialMrn : "";
  const testSel = document.querySelector('#new-case-form select[name="test_type"]');
  const initialTest = testSel?.value;
  try {
    const query = manualMrn ? `?mrn=${encodeURIComponent(manualMrn)}` : "";
    const detail = await apiFetch(`/samples/unregistered/${encodeURIComponent(lis_id)}${query}`);
    if (requestId !== _newCaseDetailId || document.getElementById("new-case-lis-id")?.value !== lis_id
        || document.getElementById("new-case-modal")?.classList.contains("hidden")) return;
    if (!detail) { _removeUnregisteredFromCache(lis_id); throw new Error("此個案已登錄、尚未完成或已移除，請更新清單。"); }
    const sameMrn = (mrnInput?.value || "") === initialMrn;
    _fillNewCaseSummary(detail, {
      fillMrn: sameMrn, fillName: nameInput?.value === initialName,
      fillTestType: testSel?.value === initialTest,
    });
    if (!newCaseEdit.edited && sameMrn) {
      newCaseEdit.hpo = (detail.phenotype?.hpo || []).map(h => ({...h}));
      newCaseEdit.panels = (detail.phenotype?.panels || []).map(p => ({...p}));
      newCaseEdit.source = detail.phenotype ? "Web phenotype input tool" : "未找到 Web phenotype input tool 紀錄";
    } else if (!sameMrn && !newCaseEdit.edited) {
      newCaseEdit.source = "病歷號已變更，可按 EMR 同步載入表徵";
    }
    renderNewCasePhenoEditor();
  } catch (e) {
    if (requestId !== _newCaseDetailId) return;
    newCaseEdit.detailError = String(e.message || e);
    newCaseEdit.source = "個案資料讀取失敗，請重新選取個案。";
    renderNewCasePhenoEditor();
    const error = document.getElementById("new-case-error");
    if (error) { error.textContent = newCaseEdit.detailError; error.classList.remove("hidden"); }
  } finally {
    if (requestId === _newCaseDetailId) newCaseEdit.detailLoading = false;
  }
}

// EMR sync button on the modal: refresh saved patient phenotype by MRN
// independently of EMR. Saved HPO/panels (including an empty snapshot) win.
let _newCaseEmrRequestId = 0;

function resetNewCaseSync() {
  _newCaseEmrRequestId += 1;
  newCaseEdit.emrPhenotype = null;
  renderNewCaseEmrRef();
  const section = document.getElementById("new-case-clinical-preview-section");
  const preview = document.getElementById("new-case-clinical-preview");
  if (section) section.hidden = true;
  if (preview) preview.value = "";
  const btn = document.getElementById("btn-new-case-emr");
  if (btn) {
    btn.disabled = false;
    btn.textContent = "EMR 同步";
  }
}

async function syncNewCaseEmr() {
  const mrnInput = document.getElementById("new-case-mrn");
  const sexInput = document.querySelector('#new-case-form select[name="sex"]');
  const errEl = document.getElementById("new-case-error");
  if (newCaseEdit.detailLoading) {
    errEl.textContent = "個案資料載入中，請稍候再同步。";
    errEl.classList.remove("hidden");
    return;
  }
  const mrn = (mrnInput?.value || "").trim();
  if (!mrn) {
    errEl.textContent = "請先填 MRN 才能 EMR 同步";
    errEl.classList.remove("hidden");
    return;
  }
  resetNewCaseSync();
  const requestId = _newCaseEmrRequestId;
  const lisId = document.getElementById("new-case-lis-id")?.value || "";
  errEl.classList.add("hidden");
  const btn = document.getElementById("btn-new-case-emr");
  btn.disabled = true;
  btn.textContent = "同步中…";
  try {
    const encodedMrn = encodeURIComponent(mrn);
    const [savedResult, clinicalResult, emrResult] = await Promise.allSettled([
      apiFetch(`/phenotype-tool/load?mrn=${encodedMrn}`),
      apiFetch(`/phenotype-tool/clinical-presentation/load?mrn=${encodedMrn}`),
      apiFetch(`/emr/${encodedMrn}`),
    ]);
    // A late response must never populate a different patient or reopened form.
    if (requestId !== _newCaseEmrRequestId
        || mrn !== (mrnInput?.value || "").trim()
        || lisId !== (document.getElementById("new-case-lis-id")?.value || "")
        || document.getElementById("new-case-modal")?.classList.contains("hidden")) return;

    const warnings = [];
    const emr = emrResult.status === "fulfilled" ? emrResult.value : null;
    const pheno = emr?.phenotype || {};
    if (emr?.consultation?.sex && sexInput) sexInput.value = emr.consultation.sex;
    newCaseEdit.emrPhenotype = emr ? pheno : null;
    if (!emr) warnings.push("EMR 同步失敗；已儲存的臨床表徵仍可載入。");

    if (savedResult.status === "fulfilled") {
      const saved = savedResult.value;
      if (saved) {
        newCaseEdit.hpo = (saved.hpo || []).map(h => ({...h}));
        newCaseEdit.panels = (saved.panels || []).map(p => ({...p}));
        newCaseEdit.source = `Web phenotype input tool（病歷號 ${mrn}）`;
        newCaseEdit.edited = true;
      } else if (emr) {
        newCaseEdit.hpo = (pheno.hpo || []).map(h => ({...h}));
        newCaseEdit.panels = [];
        newCaseEdit.source = pheno.hpo?.length ? "EMR phenotype API" : "未找到此病歷號的臨床表徵紀錄";
        newCaseEdit.edited = true;
      }
    } else {
      warnings.push("已儲存的 HPO／panel 讀取失敗，保留目前內容，請重試同步。");
    }

    if (clinicalResult.status === "fulfilled") {
      const clinical = clinicalResult.value;
      const section = document.getElementById("new-case-clinical-preview-section");
      const preview = document.getElementById("new-case-clinical-preview");
      if (preview) preview.value = clinical?.content || "";
      if (section) section.hidden = !clinical;
    } else {
      warnings.push("Clinical presentation 讀取失敗，請重試同步。");
    }
    renderNewCasePhenoEditor();
    renderNewCaseEmrRef();
    if (warnings.length) {
      errEl.textContent = warnings.join("\n");
      errEl.classList.remove("hidden");
    }
  } finally {
    if (requestId === _newCaseEmrRequestId) {
      btn.disabled = false;
      btn.textContent = "EMR 同步";
    }
  }
}

document.getElementById("btn-new-case-emr")?.addEventListener("click", syncNewCaseEmr);

function renderNewCasePhenoEditor() {
  const hpoUl   = document.getElementById("new-case-hpo-chips");
  const panelUl = document.getElementById("new-case-panel-chips");
  const srcEl   = document.getElementById("new-case-pheno-source");
  if (srcEl) srcEl.textContent = newCaseEdit.source ? `來源：${newCaseEdit.source}` : "";
  if (hpoUl) {
    hpoUl.innerHTML = (newCaseEdit.hpo || []).map((h, i) => {
      const w = Number(h.weight ?? 1);
      const opts = [1,2,3,4,5].map(n => `<option value="${n}" ${n===w?"selected":""}>w=${n}</option>`).join("");
      return `<li class="chip chip-hpo">`
        + `<span class="hpo-id">${escapeHtml(h.phenotype || "")}</span>`
        + `<span class="chip-label">${escapeHtml(h.label || "")}</span>`
        + `<select class="chip-weight" data-nc-hpo-idx="${i}" title="Weight">${opts}</select>`
        + `<button type="button" class="chip-remove" data-nc-hpo-idx="${i}" title="移除">×</button>`
        + `</li>`;
    }).join("");
  }
  if (panelUl) {
    panelUl.innerHTML = (newCaseEdit.panels || []).map((p, i) => {
      const w = Number(p.weight ?? 1);
      const opts = [1,2,3,4,5].map(n => `<option value="${n}" ${n===w?"selected":""}>w=${n}</option>`).join("");
      const name = p.name || "";
      const label = _fixedPanelMeta.has(name) ? _fixedPanelDisplayName(name) : name;
      return `<li class="chip chip-panel">`
        + `<span class="chip-label" title="${escapeAttr(name)}">${escapeHtml(label)}</span>`
        + `<select class="chip-weight" data-nc-panel-idx="${i}" title="Weight">${opts}</select>`
        + `<button type="button" class="chip-remove" data-nc-panel-idx="${i}" title="移除">×</button>`
        + `</li>`;
    }).join("");
  }
  syncNewCaseFixedPanelChipState();
}

function renderNewCaseEmrRef() {
  const host = document.getElementById("new-case-emr-pheno");
  if (!host) return;
  const p = newCaseEdit.emrPhenotype;
  if (!p || !p.found) {
    host.innerHTML = `<span class="muted" style="font-size:12px">尚未從 EMR 抓取（或 EMR 無資料）。</span>`;
    return;
  }
  // Show the EMR text exactly as it lives in the EMR — no chip
  // parsing — so the reviewer can read EMR's own wording and decide
  // what to copy into the editable phenotype chips above.
  const raw = p.raw_content || "";
  host.innerHTML = `
    <textarea class="emr-ref-text" readonly rows="6" placeholder="（EMR 無內容）">${escapeHtml(raw)}</textarea>
    <div class="muted" style="font-size:11px;margin-top:4px">EMR date: ${escapeHtml(p.date || "")}</div>
  `;
}

// Chip remove + weight editing for the modal. Document-level so the
// Stamp "（已編輯）" onto the phenotype source label exactly once,
// so the prefix doesn't accumulate "（已編輯）（已編輯）..." every
// time the reviewer adds/removes a chip.
function _markNewCaseEdited() {
  newCaseEdit.edited = true;
  const tag = "（已編輯）";
  const src = newCaseEdit.source || "";
  if (src.includes(tag)) return;
  newCaseEdit.source = src ? src + tag : "已編輯";
}

// chips can be re-rendered without rebinding listeners.
document.addEventListener("click", ev => {
  const btn = ev.target.closest("[data-nc-hpo-idx], [data-nc-panel-idx]");
  if (!btn || !btn.matches(".chip-remove")) return;
  const hpoIdx = btn.getAttribute("data-nc-hpo-idx");
  const pnlIdx = btn.getAttribute("data-nc-panel-idx");
  if (hpoIdx !== null) newCaseEdit.hpo.splice(Number(hpoIdx), 1);
  if (pnlIdx !== null) newCaseEdit.panels.splice(Number(pnlIdx), 1);
  _markNewCaseEdited();
  renderNewCasePhenoEditor();
});
document.addEventListener("change", ev => {
  const sel = ev.target;
  if (!sel.matches(".chip-weight")) return;
  const hpoIdx = sel.getAttribute("data-nc-hpo-idx");
  const pnlIdx = sel.getAttribute("data-nc-panel-idx");
  if (hpoIdx === null && pnlIdx === null) return;
  const w = Number(sel.value);
  if (!Number.isFinite(w)) return;
  if (hpoIdx !== null && newCaseEdit.hpo[Number(hpoIdx)]) newCaseEdit.hpo[Number(hpoIdx)].weight = w;
  if (pnlIdx !== null && newCaseEdit.panels[Number(pnlIdx)]) newCaseEdit.panels[Number(pnlIdx)].weight = w;
});

// Search dropdowns for the modal. Wire to /api/hpo/search and
// /api/panels with the same shapes the analysis page uses, but
// scoped to #new-case-* element ids so the analysis-page handlers
// don't pick these up.
let _ncHpoSearchTimer = null;
let _ncPanelSearchTimer = null;
let _ncHpoSearchSequence = 0;
document.addEventListener("input", ev => {
  if (ev.target.id === "new-case-mrn") {
    resetNewCaseSync();
    _updateNewCaseEmrLink();
  } else if (ev.target.id === "new-case-hpo-search") {
    clearTimeout(_ncHpoSearchTimer);
    _ncHpoSearchTimer = setTimeout(() => _ncRunHpoSearch(ev.target.value), 200);
  } else if (ev.target.id === "new-case-panel-search") {
    clearTimeout(_ncPanelSearchTimer);
    _ncPanelSearchTimer = setTimeout(() => _ncRunPanelSearch(ev.target.value), 200);
  } else if (ev.target.id === "new-case-lis-id-search") {
    _clearNewCaseLisSelection();
    const hidden = document.getElementById("new-case-lis-id");
    if (hidden) hidden.value = "";
    _renderNewCaseLisDropdown(ev.target.value, { showAll: false });
  }
});
async function _ncRunHpoSearch(q) {
  const drop = document.getElementById("new-case-hpo-search-dropdown");
  if (!drop) return;
  const sequence = ++_ncHpoSearchSequence;
  q = (q || "").trim();
  if (!q) { drop.classList.add("hidden"); drop.innerHTML = ""; return; }
  let rows = [];
  try { rows = await apiFetch(`/hpo/search?q=${encodeURIComponent(q)}&limit=20`) || []; }
  catch { rows = []; }
  if (sequence !== _ncHpoSearchSequence) return;
  _renderHpoSearchResults(drop, rows, { newCase: true });
}
async function _ncRunPanelSearch(q) {
  const drop = document.getElementById("new-case-panel-search-dropdown");
  if (!drop) return;
  q = (q || "").trim();
  let rows = [];
  try {
    rows = await apiFetch("/panels") || [];
    await loadFixedPanelIndex();
  }
  catch { rows = []; }
  const picked = new Set((newCaseEdit.panels || []).map(p => p.name));
  rows = rows.filter(r => !picked.has(r.name) && !_fixedPanelKeys.has(r.name));
  if (q) {
    const ql = q.toLowerCase();
    rows = rows.filter(r => (r.name || "").toLowerCase().includes(ql));
  }
  rows = rows.slice(0, 15);
  if (!rows.length) { drop.classList.add("hidden"); drop.innerHTML = ""; return; }
  drop.innerHTML = rows.map(r =>
    `<li class="combobox-option" data-nc-panel-pick='${escapeAttr(JSON.stringify(r))}'>`
    + `<span class="opt-name">${escapeHtml(r.name || "")}</span>`
    + `<span class="opt-mrn">${Number(r.gene_count ?? r.n_genes ?? 0)} genes</span>`
    + `</li>`
  ).join("");
  _comboClearActive(drop);
  drop.classList.remove("hidden");
}
document.addEventListener("mousedown", ev => {
  const opt = ev.target.closest("[data-new-case-lis-id], [data-nc-hpo-pick], [data-nc-panel-pick]");
  if (!opt) return;
  ev.preventDefault();
  if (opt.dataset.newCaseLisId) {
    _pickNewCaseLisOption(opt);
  } else if (opt.dataset.ncHpoPick) {
    _pickNewCaseHpoOption(opt);
  } else if (opt.dataset.ncPanelPick) {
    _pickNewCasePanelOption(opt);
  }
});
document.addEventListener("focusin", ev => {
  if (ev.target.id === "new-case-lis-id-search") {
    _renderNewCaseLisDropdown(ev.target.value, { showAll: true });
  } else if (ev.target.id === "new-case-hpo-search" && ev.target.value.trim()) {
    _ncRunHpoSearch(ev.target.value);
  }
});
document.addEventListener("focusout", ev => {
  // Slight delay so click on a dropdown row lands first.
  if (ev.target.id === "new-case-lis-id-search") {
    setTimeout(() => document.getElementById("new-case-lis-id-dropdown")?.classList.add("hidden"), 150);
  }
  if (ev.target.id === "new-case-hpo-search") {
    setTimeout(() => document.getElementById("new-case-hpo-search-dropdown")?.classList.add("hidden"), 150);
  }
  if (ev.target.id === "new-case-panel-search") {
    setTimeout(() => document.getElementById("new-case-panel-search-dropdown")?.classList.add("hidden"), 150);
  }
});

document.getElementById("new-case-form")?.addEventListener("submit", async (ev) => {
  ev.preventDefault();
  const form = ev.currentTarget;
  const errEl = document.getElementById("new-case-error");
  errEl.classList.add("hidden");
  errEl.textContent = "";
  if (document.getElementById("btn-new-case-emr")?.disabled) {
    errEl.textContent = "臨床表徵同步中，請稍候再載入個案。";
    errEl.classList.remove("hidden");
    return;
  }
  const lisHidden = document.getElementById("new-case-lis-id");
  if (!lisHidden?.value) {
    const typed = (document.getElementById("new-case-lis-id-search")?.value || "").trim().toLowerCase();
    const exact = (_unregisteredList || []).find(r => String(r.lis_id || "").toLowerCase() === typed);
    if (exact) _selectNewCaseLisId(exact.lis_id);
  }
  if (!lisHidden?.value) {
    errEl.textContent = "請先從未登錄個案清單選擇一個 LIS ID";
    errEl.classList.remove("hidden");
    document.getElementById("new-case-lis-id-search")?.focus();
    _renderNewCaseLisDropdown(document.getElementById("new-case-lis-id-search")?.value || "", { showAll: true });
    return;
  }
  if (newCaseEdit.detailLoading || newCaseEdit.detailError) {
    errEl.textContent = newCaseEdit.detailLoading ? "個案資料載入中，請稍候再載入個案。" : "個案資料讀取失敗，請重新選取個案。";
    errEl.classList.remove("hidden");
    return;
  }
  const fd = new FormData(form);
  fd.set("category_revision", state.options?.category_revision || "");
  // Send the visible chips plus whether the reviewer actually changed them.
  // Untouched empty chips let the backend recover a just-entered MRN's
  // patient snapshot; explicitly cleared chips remain authoritative.
  fd.set("hpo_json",    JSON.stringify(newCaseEdit.hpo || []));
  fd.set("panels_json", JSON.stringify(newCaseEdit.panels || []));
  fd.set("phenotype_explicit", newCaseEdit.edited ? "true" : "false");
  showSampleLoading();
  try {
    const resp = await fetch(`${API_BASE}/samples`, {
      method: "POST",
      credentials: "same-origin",
      body: fd,
    });
    if (resp.status === 401) { showLoginModal(); throw new Error("not authenticated"); }
    if (resp.status === 409) {
      const body = await resp.json().catch(() => ({}));
      throw new Error(body.detail || "個案已登錄");
    }
    if (!resp.ok) {
      const body = await resp.json().catch(() => ({}));
      throw new Error(body.detail || `${resp.status} ${resp.statusText}`);
    }
    const out = await resp.json();
    _removeUnregisteredFromCache(lisHidden.value);
    _removeUnregisteredFromCache(out.sample_id);
    hideModal("new-case-modal");
    await loadIndex();
    await loadSample(out.sample_id);
    renderAll();
    const stEl = document.getElementById("search-status");
    if (stEl) stEl.textContent = `已登錄 ${out.sample_id}`;
    if (out.job_id) _startJobPolling(out.sample_id, out.job_id, "default");
  } catch (e) {
    errEl.textContent = e.message;
    errEl.classList.remove("hidden");
  } finally {
    hideSampleLoading();
  }
});

// ---- Re-analyze target picker ------------------------------------

// Replaces the immediate startAnalysis() call. Pops the modal, pre-
// fills the overwrite dropdown with existing versions, and routes the
// confirmed selection back to startAnalysis().
function requestAnalysis() {
  if (!state.currentLIS) return;
  const versions = state.data?.analyses || [];
  const select   = document.getElementById("reanalyze-target");
  const active   = state.data?.active_analysis || "default";

  if (!versions.length) {
    // Brand-new sample with no analysis yet → just go.
    startAnalysis({ version: "default", mode: "overwrite" });
    return;
  }

  select.innerHTML = versions.map(v =>
    `<option value="${escapeAttr(v.name)}" ${v.name === active ? "selected" : ""}>${escapeHtml(v.name)}</option>`
  ).join("");
  document.querySelector('input[name="reanalyze-mode"][value="overwrite"]').checked = true;
  document.getElementById("reanalyze-name").value = "";
  document.getElementById("reanalyze-error")?.classList.add("hidden");
  showModal("reanalyze-modal");
}

document.getElementById("reanalyze-form")?.addEventListener("submit", (ev) => {
  ev.preventDefault();
  const errEl = document.getElementById("reanalyze-error");
  errEl.classList.add("hidden");
  const mode = document.querySelector('input[name="reanalyze-mode"]:checked')?.value;
  let version, runMode;
  if (mode === "new") {
    version = document.getElementById("reanalyze-name").value.trim();
    if (!/^[A-Za-z0-9_\-]{1,32}$/.test(version)) {
      errEl.textContent = "版本名稱必須符合 [A-Za-z0-9_-]{1,32}";
      errEl.classList.remove("hidden");
      return;
    }
    if (version === "default" && (state.data?.analyses || []).some(v => v.name === "default")) {
      errEl.textContent = "default 已存在；改用「覆蓋」或取另一個名稱";
      errEl.classList.remove("hidden");
      return;
    }
    if ((state.data?.analyses || []).some(v => v.name === version)) {
      errEl.textContent = `版本 ${version} 已存在；改用「覆蓋」`;
      errEl.classList.remove("hidden");
      return;
    }
    runMode = "new";
  } else {
    version = document.getElementById("reanalyze-target").value;
    runMode = "overwrite";
  }
  hideModal("reanalyze-modal");
  startAnalysis({ version, mode: runMode });
});

// ---- Version dropdown on the phenotype card ----------------------

function renderVersionPicker() {
  const select = document.getElementById("version-select");
  const delBtn = document.getElementById("btn-delete-version");
  if (!select) return;
  const versions = state.data?.analyses || [];
  const active   = state.data?.active_analysis || "";
  if (!versions.length) {
    select.innerHTML = `<option value="">—</option>`;
    select.disabled = true;
    if (delBtn) delBtn.hidden = true;
    return;
  }
  select.disabled = false;
  select.innerHTML = versions.map(v =>
    `<option value="${escapeAttr(v.name)}" ${v.name === active ? "selected" : ""}>${escapeHtml(v.name)}</option>`
  ).join("");
  if (delBtn) delBtn.hidden = (active === "default");
}

document.getElementById("version-select")?.addEventListener("change", async (ev) => {
  if (!state.currentLIS) return;
  const target = ev.target.value;
  if (!target || target === state.data?.active_analysis) return;

  if (state.dirty) {
    const ok = confirm("有未儲存的編輯。切換版本會丟失它們，繼續？");
    if (!ok) {
      ev.target.value = state.data?.active_analysis || "";
      return;
    }
  }
  const row = (state.index || []).find(r => r.LIS_ID === state.currentLIS);
  const sid = row?.sample_id || state.currentLIS;
  await apiPut(`/samples/${encodeURIComponent(sid)}/active_analysis`, { name: target });
  await loadSample(state.currentLIS);
  renderAll();
});

document.getElementById("btn-delete-version")?.addEventListener("click", async () => {
  if (!state.currentLIS) return;
  const active = state.data?.active_analysis;
  if (!active || active === "default") return;
  if (!confirm(`刪除版本「${active}」？此操作無法復原。`)) return;
  const row = (state.index || []).find(r => r.LIS_ID === state.currentLIS);
  const sid = row?.sample_id || state.currentLIS;
  const resp = await fetch(`${API_BASE}/samples/${encodeURIComponent(sid)}/analyses/${encodeURIComponent(active)}`, {
    method: "DELETE",
    credentials: "same-origin",
  });
  if (!resp.ok) {
    alert("刪除失敗：" + resp.statusText);
    return;
  }
  await loadSample(state.currentLIS);
  renderAll();
});

// ---- Multi-version picker on load --------------------------------

// When the loaded sample has more than one analysis version, pop a
// picker so the reviewer chooses which one to land on. Defaults to
// the active version. Single-version samples skip the picker.
function maybeShowVersionPicker(onPick) {
  const versions = state.data?.analyses || [];
  if (versions.length <= 1) return false;
  const active = state.data?.active_analysis || versions[0].name;
  const list = document.getElementById("version-pick-list");
  list.innerHTML = versions.map(v => {
    const meta = [
      v.updated_at ? `updated ${new Date(v.updated_at).toLocaleString()}` : "",
      `${v.n_hpo} HPO + ${v.n_panels} panels`,
      v.note ? `note: ${escapeHtml(v.note)}` : "",
    ].filter(Boolean).join(" · ");
    return `<li data-version="${escapeAttr(v.name)}" class="${v.name === active ? "active" : ""}">
              <span class="v-name">${escapeHtml(v.name)}${v.name === "default" ? " (預設)" : ""}</span>
              <span class="v-meta">${meta}</span>
            </li>`;
  }).join("");
  list.onclick = async (ev) => {
    const li = ev.target.closest("li[data-version]");
    if (!li) return;
    const target = li.dataset.version;
    hideModal("version-pick-modal");
    if (target !== active) {
      const row = (state.index || []).find(r => r.LIS_ID === state.currentLIS);
      const sid = row?.sample_id || state.currentLIS;
      await apiPut(`/samples/${encodeURIComponent(sid)}/active_analysis`, { name: target });
      await loadSample(state.currentLIS);
    }
    if (onPick) onPick();
  };
  showModal("version-pick-modal");
  return true;
}

// ---------- Lightweight hover tooltip (replaces native `title`) ------
// Native `title` has a long (~1 s) delay and tiny multi-line text; for
// the `ⓘ` hints (mito FILTER / TLOD, …) we use a 0.5 s custom popup.
// Opt in with escaped text on `data-tip` ("\n" → <br>) or trusted,
// application-generated markup on `data-tip-html`.  HTML tooltips stay open
// while hovered so evidence-reference links can be clicked.
(() => {
  let tipEl = null, showTimer = null, hideTimer = null, curTarget = null;
  function ensureEl() {
    if (!tipEl) {
      tipEl = document.createElement("div");
      tipEl.className = "app-tooltip";
      tipEl.setAttribute("role", "tooltip");
      tipEl.style.display = "none";
      tipEl.addEventListener("mouseenter", cancelHide);
      tipEl.addEventListener("mouseleave", scheduleHide);
      document.body.appendChild(tipEl);
    }
    return tipEl;
  }
  function show(el) {
    const txt = el.getAttribute("data-tip");
    const html = el.getAttribute("data-tip-html");
    if (!txt && !html) return;
    const t = ensureEl();
    t.innerHTML = html || String(txt).split("\n").map(escapeHtml).join("<br>");
    t.style.display = "block";
    t.style.left = "0px"; t.style.top = "0px";
    const r = el.getBoundingClientRect();
    const tw = t.offsetWidth, th = t.offsetHeight;
    const vw = document.documentElement.clientWidth;
    const vh = document.documentElement.clientHeight;
    let left = r.left + window.scrollX;
    const maxLeft = window.scrollX + vw - tw - 8;
    if (left > maxLeft) left = Math.max(window.scrollX + 8, maxLeft);
    let top = r.bottom + window.scrollY + 6;
    if (r.bottom + 6 + th > vh) top = r.top + window.scrollY - th - 6;
    t.style.left = left + "px";
    t.style.top = top + "px";
    curTarget = el;
  }
  function cancelHide() {
    if (hideTimer) { clearTimeout(hideTimer); hideTimer = null; }
  }
  function scheduleHide() {
    cancelHide();
    hideTimer = setTimeout(hide, 140);
  }
  function hide() {
    if (showTimer) { clearTimeout(showTimer); showTimer = null; }
    cancelHide();
    curTarget = null;
    if (tipEl) tipEl.style.display = "none";
  }
  document.addEventListener("mouseover", ev => {
    const el = ev.target.closest("[data-tip], [data-tip-html]");
    if (!el || el === curTarget) return;
    cancelHide();
    if (showTimer) clearTimeout(showTimer);
    showTimer = setTimeout(() => { showTimer = null; show(el); }, 350);
  });
  document.addEventListener("mouseout", ev => {
    const el = ev.target.closest("[data-tip], [data-tip-html]");
    if (!el) return;
    if (ev.relatedTarget && el.contains(ev.relatedTarget)) return;
    scheduleHide();
  });
  document.addEventListener("focusin", ev => {
    const el = ev.target.closest("[data-tip], [data-tip-html]");
    if (el) { cancelHide(); show(el); }
  });
  document.addEventListener("focusout", ev => {
    if (ev.target.closest("[data-tip], [data-tip-html]")) scheduleHide();
  });
  document.addEventListener("mousedown", ev => {
    if (tipEl?.contains(ev.target) || ev.target.closest("[data-tip], [data-tip-html]")) return;
    hide();
  }, true);
  window.addEventListener("scroll", hide, true);
})();

// ─────────────────────────────────────────────────────────────────
// 二級分析 — FASTQ samplesheet helper (UI for /api/secondary/*)
// ─────────────────────────────────────────────────────────────────

const _SECONDARY_STATE = {
  index: null,                // {meta, wes: [...], wgs: [...]}
  selected: { wes: "", wgs: "" },
  mode: "",                  // "" | wes | wgs
  batch: [],                 // FASTQ rows to write into samplesheet.csv
  topbarBatch: null,         // batch shown on the topbar 二級 row
  topbarBusy: false,
};

function _secondaryCurrentList(mode = _SECONDARY_STATE.mode) {
  const idx = _SECONDARY_STATE.index;
  if (!idx) return [];
  return (mode === "wgs" ? idx.wgs : idx.wes) || [];
}

function _secondaryActiveMode() {
  if (_SECONDARY_STATE.selected.wes) return "wes";
  if (_SECONDARY_STATE.selected.wgs) return "wgs";
  return "";
}

function _secondaryRenderMeta() {
  const el = document.getElementById("secondary-index-meta");
  if (!el) return;
  const m = _SECONDARY_STATE.index?.meta;
  if (!m || !m.updated_at) { el.textContent = ""; return; }
  const when = new Date(m.updated_at).toLocaleString();
  const stale = m.stale ? "（已過期，自動背景刷新中）" : "";
  const wgsLanes = Number(m.wgs_lane_count || 0);
  const wgsMeta = wgsLanes ? `WGS ${m.wgs_count} samples / ${wgsLanes} lanes` : `WGS ${m.wgs_count}`;
  el.textContent = `上次更新 ${when} · WES ${m.wes_count} · ${wgsMeta} ${stale}`;
}

function _secondaryFastqLabel(row) {
  const laneCount = Number(row.lane_count || 0);
  const lane = laneCount
    ? ` · ${laneCount} lanes (${Number(row.fastq_file_count || laneCount * 2)} FASTQ)`
    : (row.lane ? ` · ${row.lane}` : "");
  const re = row.reanalysis ? " · reanalysis" : "";
  return `${row.sample_id || ""}${lane}${re} · ${row.run || ""} · ${_dragenFmtSize(row.size)} · ${_dragenFmtMtime(row.mtime)}`;
}

function _secondaryMatchFastqs(mode, query, { showAll = false } = {}) {
  const q = showAll ? "" : (query || "").trim().toLowerCase();
  if (!q && !showAll) return [];
  return _secondaryCurrentList(mode).filter(row => {
    if (!q) return true;
    const laneValues = (row.lanes || []).flatMap(lane => [lane.lane, lane.fastq_1, lane.fastq_2]);
    return [row.sample_id, row.source_sample_id, row.run, row.input_dir, row.fastq_1, row.fastq_2, row.lane, ...laneValues]
      .some(value => String(value || "").toLowerCase().includes(q));
  });
}

function _secondaryFastqTitle(row) {
  if (!Array.isArray(row.lanes) || !row.lanes.length) {
    return `${row.fastq_1 || ""}\n${row.fastq_2 || ""}`;
  }
  return row.lanes.map(lane => `${lane.lane || ""}: ${lane.fastq_1 || ""}\n${lane.lane || ""}: ${lane.fastq_2 || ""}`).join("\n");
}

function _secondaryRenderDropdown(mode, { showAll = false } = {}) {
  const input = document.getElementById(`secondary-fastq-${mode}`);
  const list = document.getElementById(`secondary-fastq-${mode}-dropdown`);
  if (!input || !list) return;
  const rows = _secondaryMatchFastqs(mode, input.value, { showAll });
  list.innerHTML = "";
  if (!rows.length) {
    if (input.value.trim() || showAll) {
      list.innerHTML = `<li class="combobox-option dragen-vcf-option muted">（沒有符合條件的 FASTQ）</li>`;
      list.classList.remove("hidden");
    } else {
      list.classList.add("hidden");
    }
    return;
  }
  rows.forEach(row => {
    const li = document.createElement("li");
    li.className = "combobox-option dragen-vcf-option";
    li.dataset.path = row.fastq_1 || "";
    li.innerHTML = `<span>${escapeHtml(row.sample_id || "")}</span>` +
      `<span class="opt-vcf-meta">${escapeHtml(_secondaryFastqLabel(row))}</span>`;
    li.title = _secondaryFastqTitle(row);
    li.addEventListener("mousedown", ev => {
      ev.preventDefault();
      _secondaryPickFastq(mode, row);
    });
    list.appendChild(li);
  });
  list.classList.remove("hidden");
}

function _secondaryHideDropdown(mode) {
  document.getElementById(`secondary-fastq-${mode}-dropdown`)?.classList.add("hidden");
}

function _secondaryBatchSeqType() {
  return _SECONDARY_STATE.batch[0]?.seq_type || "";
}

function _secondaryCurrentRowFromForm() {
  const mode = _secondaryActiveMode();
  if (!mode) return null;
  const path = _SECONDARY_STATE.selected[mode] || "";
  const row = _secondaryCurrentList(mode).find(v => v.fastq_1 === path);
  if (!row) return null;
  const sid = (document.getElementById("secondary-sample-id")?.value || row.sample_id || "").trim();
  if (!sid) return null;
  return { ...row, sample_id: sid, seq_type: mode.toUpperCase() };
}

function _secondaryRenderBatch() {
  const box = document.getElementById("secondary-batch-list");
  if (!box) return;
  const rows = _SECONDARY_STATE.batch;
  if (!rows.length) {
    box.hidden = true;
    box.innerHTML = "";
    return;
  }
  const uniqueSamples = new Set(rows.map(r => r.sample_id)).size;
  const body = rows.map((row, idx) => {
    const laneCount = Number(row.lane_count || 0);
    const path = laneCount
      ? `${row.input_dir || ""} (${laneCount} lanes / ${Number(row.fastq_file_count || laneCount * 2)} FASTQ)`
      : (row.lane ? `${row.fastq_1 || ""} (${row.lane})` : (row.fastq_1 || ""));
    return `
      <div class="dragen-batch-row">
        <code>${escapeHtml(row.sample_id || "")}</code>
        <code>${escapeHtml(row.seq_type || "")}</code>
        <code>${escapeHtml(row.run || "")}</code>
        <span class="dragen-batch-path" title="${escapeAttr(path)}">${escapeHtml(path)}</span>
        <button type="button" class="dragen-batch-remove" data-idx="${idx}" title="移除">×</button>
      </div>
    `;
  }).join("");
  box.innerHTML = `
    <div class="dragen-batch-head">
      <span>批次清單：${uniqueSamples} 個 sample / ${escapeHtml(rows[0].seq_type || "")}</span>
      <button type="button" class="btn btn-ghost btn-link" id="secondary-batch-clear">清空</button>
    </div>
    ${body}
  `;
  box.hidden = false;
  box.querySelector("#secondary-batch-clear")?.addEventListener("click", () => {
    _SECONDARY_STATE.batch = [];
    _secondaryRenderBatch();
  });
  box.querySelectorAll(".dragen-batch-remove").forEach(btn => {
    btn.addEventListener("click", () => {
      const idx = Number(btn.dataset.idx);
      if (Number.isInteger(idx)) {
        _SECONDARY_STATE.batch.splice(idx, 1);
        _secondaryRenderBatch();
      }
    });
  });
}

function _secondaryAddRow(row) {
  const seqType = row.seq_type || "";
  const batchSeq = _secondaryBatchSeqType();
  if (batchSeq && batchSeq !== seqType) {
    alert("同一批 samplesheet 只能包含 WES 或 WGS 其中一種。");
    return false;
  }
  const dup = _SECONDARY_STATE.batch.find(x => x.fastq_1 === row.fastq_1);
  if (dup) return false;
  _SECONDARY_STATE.batch.push(row);
  return true;
}

function _secondaryAddCurrentToBatch() {
  const row = _secondaryCurrentRowFromForm();
  if (!row) { alert("請先選一個 FASTQ 並確認 Sample ID"); return; }
  if (!_secondaryAddRow(row)) {
    alert("這列 FASTQ 已在批次清單中，或批次類型不一致。");
  }
  _secondaryRenderBatch();
}

function _secondaryAddFolderToBatch() {
  const current = _secondaryCurrentRowFromForm();
  if (!current) { alert("請先選一個 FASTQ"); return; }
  const mode = current.seq_type.toLowerCase();
  const rows = _secondaryCurrentList(mode).filter(row => row.input_dir === current.input_dir);
  let added = 0;
  rows.forEach(row => {
    if (_secondaryAddRow({ ...row, seq_type: current.seq_type })) added += 1;
  });
  if (!added) alert("同資料夾沒有可新增的其他 FASTQ。");
  _secondaryRenderBatch();
}

function _secondaryPickFastq(mode, row) {
  const batchSeq = _secondaryBatchSeqType();
  const seqType = mode.toUpperCase();
  if (batchSeq && batchSeq !== seqType) {
    alert("目前批次已選擇另一種 seq type；請先清空批次再切換。");
    return;
  }
  const otherMode = mode === "wes" ? "wgs" : "wes";
  const input = document.getElementById(`secondary-fastq-${mode}`);
  const other = document.getElementById(`secondary-fastq-${otherMode}`);
  _SECONDARY_STATE.selected[mode] = row.fastq_1 || "";
  _SECONDARY_STATE.selected[otherMode] = "";
  _SECONDARY_STATE.mode = mode;
  if (input) {
    input.value = row.sample_id || "";
    input.title = _secondaryFastqLabel(row);
  }
  if (other) {
    other.value = "";
    other.title = "";
  }
  const sid = document.getElementById("secondary-sample-id");
  if (sid) sid.value = row.sample_id || "";
  _secondaryHideDropdown(mode);
  _secondaryHideDropdown(otherMode);
}

async function loadSecondaryFastqList({ force = false } = {}) {
  const wes = document.getElementById("secondary-fastq-wes");
  const wgs = document.getElementById("secondary-fastq-wgs");
  if (!wes || !wgs) return;
  if (!force && _SECONDARY_STATE.index) {
    _secondaryRenderMeta();
    return;
  }
  wes.placeholder = "FASTQ 清單載入中…";
  wgs.placeholder = "FASTQ 清單載入中…";
  try {
    const idx = await apiFetch(force ? "/secondary/index/refresh" : "/secondary/fastqs", {
      method: force ? "POST" : "GET",
    });
    _SECONDARY_STATE.index = idx;
    _secondaryRenderMeta();
  } catch (e) {
    wes.placeholder = `載入失敗：${String(e)}`;
    wgs.placeholder = `載入失敗：${String(e)}`;
    return;
  }
  wes.placeholder = "輸入 sample / run / path 搜尋";
  wgs.placeholder = "輸入 sample / run / path 搜尋";
}

async function _secondaryCreateSamplesheet() {
  let samples = _SECONDARY_STATE.batch.slice();
  if (!samples.length) {
    const row = _secondaryCurrentRowFromForm();
    if (!row) { alert("請先挑選 FASTQ，或先加入批次"); return; }
    samples = [row];
  }
  const seqType = samples[0]?.seq_type || "";
  const batchName = (document.getElementById("secondary-batch-name")?.value || "").trim();
  const btn = document.getElementById("secondary-create-btn");
  if (btn) { btn.disabled = true; btn.textContent = "建立中…"; }
  try {
    const result = await apiFetch("/secondary/samplesheet", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ seq_type: seqType, batch_name: batchName, samples }),
    });
    _SECONDARY_STATE.batch = samples.slice();
    _secondaryRenderBatch();
    _secondaryRenderResult(result);
  } catch (e) {
    alert("建立 samplesheet 失敗：" + (e?.message || e));
  } finally {
    if (btn) { btn.disabled = false; btn.textContent = "建立 sample sheet"; }
  }
}

function _secondaryRenderResult(result) {
  const panel = document.getElementById("secondary-result-panel");
  const meta = document.getElementById("secondary-result-meta");
  const command = document.getElementById("secondary-command");
  const attach = document.getElementById("secondary-help-attach");
  const qc = document.getElementById("secondary-result-qc");
  if (!panel || !result) return;
  panel.hidden = false;
  if (meta) {
    const warn = (result.warnings || []).length ? `；${result.warnings.join("；")}` : "";
    meta.textContent = `${result.samplesheet_path || ""} → ${result.dgx_output_dir || ""}${warn}`;
  }
  if (command) command.textContent = result.command || "";
  _secondaryRenderLaunchButton(result);
  if (qc) {
    qc.hidden = !result.qc_report_path;
    qc.textContent = result.qc_report_path
      ? `WES 分析完成後，DGX2 會接著計算 QC，產生 ${result.qc_report_path}。請查看各樣本的 PASS／FAIL；ERROR 表示計算未完成。`
      : "";
  }
  if (attach) attach.textContent = `tmux attach -t ${result.tmux_session || ""}`;
}

// DGX: start the prepared batch in tmux on this host (DGM: on DGX over SSH)
// and show its output.
function _secondaryLaunchLabel(result) {
  return result?.via === "ssh" ? `在 ${String(result.target || "DGX").toUpperCase()} 啟動` : "在這台啟動";
}

function _secondaryRenderLaunchButton(result) {
  const btn = document.getElementById("secondary-launch-btn");
  const note = document.getElementById("secondary-launch-note");
  _SECONDARY_STATE.lastResult = result || null;
  if (btn) {
    btn.hidden = !result?.can_launch;
    btn.disabled = false;
    btn.textContent = _secondaryLaunchLabel(result);
    btn.title = result?.via === "ssh"
      ? `經 SSH 在 ${String(result.target || "DGX").toUpperCase()} 的 tmux 執行這一批（與複製指令到該台終端機貼上相同）`
      : "在這台主機的 tmux 直接執行這一批（與複製指令到終端機貼上相同）";
  }
  if (note) {
    note.hidden = !result || !!result.can_launch;
    note.textContent = result && !result.can_launch
      ? `這台不能直接啟動：${result.reason || ""}請複製下方指令到 DGX 終端機貼上。`
      : "";
  }
  _secondaryStopLaunchPoll();
  const panel = document.getElementById("secondary-launch-panel");
  if (panel) panel.hidden = true;
}

async function _secondaryLaunch() {
  const result = _SECONDARY_STATE.lastResult;
  if (!result?.batch_name) return;
  const where = result.via === "ssh" ? String(result.target || "DGX").toUpperCase() : "這台主機";
  if (!confirm(`在${where}啟動二級分析 ${result.batch_name}（${result.seq_type}）？`)) return;
  const btn = document.getElementById("secondary-launch-btn");
  if (btn) { btn.disabled = true; btn.textContent = "啟動中…"; }
  try {
    const resp = await fetch(`${API_BASE}/secondary/launch`, {
      method: "POST",
      cache: "no-store",
      credentials: "same-origin",
      headers: { "Accept": "application/json", "Content-Type": "application/json" },
      body: JSON.stringify({ batch_name: result.batch_name, seq_type: result.seq_type }),
    });
    if (resp.status === 401) { showLoginModal(); throw new Error("請先登入"); }
    if (!resp.ok) {
      const err = await _apiError(resp, "/secondary/launch");
      throw new Error(err.detail || err.message);
    }
    if (btn) btn.textContent = "已啟動";
    _SECONDARY_STATE.launchedBatch = result.batch_name;
    await _secondaryRefreshLaunchLog();
    _secondaryStartLaunchPoll();
  } catch (e) {
    alert("啟動失敗：" + (e?.message || e));
    if (btn) { btn.disabled = false; btn.textContent = _secondaryLaunchLabel(result); }
  }
}

async function _secondaryRefreshLaunchLog() {
  const batch = _SECONDARY_STATE.launchedBatch;
  const panel = document.getElementById("secondary-launch-panel");
  const meta = document.getElementById("secondary-launch-meta");
  const logEl = document.getElementById("secondary-launch-log");
  if (!batch || !panel) return;
  let info;
  try {
    info = await apiFetch(`/secondary/launches/${encodeURIComponent(batch)}/log`);
  } catch (e) {
    if (meta) meta.textContent = `讀取失敗：${e?.message || e}`;
    panel.hidden = false;
    return;
  }
  if (_SECONDARY_STATE.launchedBatch !== batch) return;   // switched batches meanwhile
  panel.hidden = false;
  const closed = !!info.closed_at || info.session_open === false;
  const state = (info.finished === "done" ? "已完成"
    : info.finished === "failed" ? "失敗"
    : closed ? "tmux 已關閉"
    : "執行中") + (info.finished && closed ? "（tmux 已關閉）" : "");
  _SECONDARY_STATE.launchRunning = !info.finished && !closed;
  const closeBtn = document.getElementById("secondary-launch-close");
  if (closeBtn) {
    closeBtn.hidden = !info.finished || closed;
    closeBtn.disabled = false;
  }
  const resumeBtn = document.getElementById("secondary-launch-resume");
  if (resumeBtn) {
    resumeBtn.hidden = info.finished !== "failed";
    resumeBtn.disabled = false;
    resumeBtn.textContent = "Resume (重跑)";
  }
  if (meta) {
    const host = String(info.host || "DGX").toUpperCase();
    const via = info.via === "ssh" ? `（由 ${String(info.launched_from || "").toUpperCase()} 經 SSH 啟動）` : "";
    const attempt = Number(info.attempt) > 1 ? `（resume 第 ${info.attempt} 次）` : "";
    const where = closed ? "" : ` · tmux session ${info.session}（${host} 終端機：tmux attach -t ${info.session}）`;
    meta.textContent = `${batch} · ${state}${attempt}${via}${where}`;
  }
  // After 「完成 (結束 tmux)」 the batch is over and nothing secondary is
  // running: drop the black screen box (Resume still shows for a failure).
  const hideScreen = !!info.finished && closed;
  _secondaryRenderProgress(info, hideScreen);
  if (_SECONDARY_STATE.topbarBatch === batch || (!_SECONDARY_STATE.topbarBatch && !closed)) {
    _secondaryTopbarRow(closed ? null : info);
  }
  if (logEl) logEl.hidden = hideScreen;
  if (logEl && !hideScreen) {
    const atBottom = logEl.scrollTop + logEl.clientHeight >= logEl.scrollHeight - 4;
    // The tmux screen (as in the terminal, with colours) when available;
    // otherwise the plain output log.
    const screen = info.screen || "";
    logEl.classList.toggle("secondary-launch-screen", !!screen);
    if (screen) logEl.innerHTML = _ansiToHtml(screen);
    else logEl.textContent = info.log || "（尚無輸出）";
    if (atBottom) logEl.scrollTop = logEl.scrollHeight;
  }
  if (!_SECONDARY_STATE.launchRunning) _secondaryStopLaunchPoll();
}

// The 二級 topbar row (above 三級): a running batch, or one finished whose
// tmux is still open (until 「完成 (結束 tmux)」, at most a day).
function _secondaryTopbarRow(info) {
  if (!info) { _SECONDARY_STATE.topbarBatch = null; _topbarJobRow("topbar-secondary-status", null); return; }
  const p = info.progress || {};
  // Nextflow is most of the run: only the other phases are named here.
  const phase = info.finished === "done" ? "完成"
    : info.finished === "failed" ? ""
    : p.phase && p.phase !== "nextflow" ? (p.phase === "starting" ? "準備中" : p.phase_label) : "";
  _SECONDARY_STATE.topbarBatch = info.batch_name;
  _topbarJobRow("topbar-secondary-status", {
    text: phase ? `${info.batch_name} · ${phase}` : info.batch_name,
    pct: info.finished === "done" ? 100 : p.pct,
    status: info.finished || "",
    eta: info.finished ? null : p.eta_seconds,
  });
}

async function _secondaryRefreshTopbar() {
  if (_SECONDARY_STATE.topbarBusy) return;
  _SECONDARY_STATE.topbarBusy = true;
  try {
    const data = await apiFetch("/secondary/launches/active");
    _secondaryTopbarRow((data?.items || [])[0] || null);
  } catch (_e) { /* not signed in, or no history */ }
  finally { _SECONDARY_STATE.topbarBusy = false; }
}

function _secondaryRenderProgress(info, hidden) {
  const box = document.getElementById("secondary-launch-progress");
  if (!box) return;
  const p = info?.progress;
  box.hidden = hidden || !p;
  if (box.hidden) return;
  const bar = document.getElementById("secondary-launch-progress-bar");
  const text = document.getElementById("secondary-launch-progress-text");
  const step = document.getElementById("secondary-launch-progress-step");
  const known = p.pct !== null && p.pct !== undefined;
  const pct = info.finished === "done" ? 100 : known ? Math.round(Number(p.pct)) : 0;
  if (bar) {
    bar.style.width = `${pct}%`;
    bar.classList.toggle("failed", info.finished === "failed");
  }
  if (text) text.textContent = known || info.finished === "done" ? `${pct}%` : "—";
  if (step) {
    const parts = [p.phase_label || ""];
    if (p.current?.length && !info.finished) parts.push(p.current.join("、"));
    if (p.total_tasks) parts.push(`已完成 ${p.done_tasks}/${p.total_tasks} 個 task（預估）`);
    const eta = info.finished ? "" : _fmtEtaSeconds(p.eta_seconds);
    if (eta) parts.push(`預估剩餘 ${eta}`);
    if (!known && !info.finished) parts.push("還沒有同類型（" + (info.seq_type || "?") + "）已完成的批次可參考，暫時無法估計百分比");
    step.textContent = parts.filter(Boolean).join(" · ");
  }
}

// 「完成 (結束 tmux)」: close the pane of a finished batch (here, or on DGX over SSH).
async function _secondaryCloseLaunch() {
  const batch = _SECONDARY_STATE.launchedBatch;
  if (!batch) return;
  if (!confirm(`結束 ${batch} 的 tmux 視窗？（批次已結束；關閉後執行畫面也會收起）`)) return;
  const btn = document.getElementById("secondary-launch-close");
  if (btn) btn.disabled = true;
  try {
    const resp = await fetch(`${API_BASE}/secondary/launches/${encodeURIComponent(batch)}/close`, {
      method: "POST",
      cache: "no-store",
      credentials: "same-origin",
      headers: { "Accept": "application/json" },
    });
    if (resp.status === 401) { showLoginModal(); throw new Error("請先登入"); }
    if (!resp.ok) {
      const err = await _apiError(resp, "/secondary/launches/close");
      throw new Error(err.detail || err.message);
    }
  } catch (e) {
    alert("結束 tmux 失敗：" + (e?.message || e));
  }
  await _secondaryRefreshLaunchLog();
}

// 「Resume (重跑)」: run a failed batch again with the same samples; the
// runner uses the batch's own work directory with nextflow -resume.
async function _secondaryResumeLaunch() {
  const batch = _SECONDARY_STATE.launchedBatch;
  if (!batch) return;
  if (!confirm(`用同樣的 sample 重新執行 ${batch}？\n` +
               "會先關閉上次的 tmux 視窗，再以 Nextflow -resume 執行（已完成的步驟沿用，不會重算）。")) return;
  const btn = document.getElementById("secondary-launch-resume");
  if (btn) { btn.disabled = true; btn.textContent = "啟動中…"; }
  try {
    const resp = await fetch(`${API_BASE}/secondary/launches/${encodeURIComponent(batch)}/resume`, {
      method: "POST",
      cache: "no-store",
      credentials: "same-origin",
      headers: { "Accept": "application/json" },
    });
    if (resp.status === 401) { showLoginModal(); throw new Error("請先登入"); }
    if (!resp.ok) {
      const err = await _apiError(resp, "/secondary/launches/resume");
      throw new Error(err.detail || err.message);
    }
  } catch (e) {
    alert("Resume 失敗：" + (e?.message || e));
  }
  await _secondaryRefreshLaunchLog();
  if (_SECONDARY_STATE.launchRunning) _secondaryStartLaunchPoll();
}

// Terminal colours (SGR codes from tmux capture-pane -e) → escaped HTML spans.
const _ANSI_COLORS = [
  "#6e7681", "#ff7b72", "#3fb950", "#d29922", "#58a6ff", "#bc8cff", "#39c5cf", "#b1bac4",
  "#8b949e", "#ffa198", "#56d364", "#e3b341", "#79c0ff", "#d2a8ff", "#56d4dd", "#ffffff",
];
function _ansi256(n) {
  if (n < 16) return _ANSI_COLORS[n];
  if (n >= 232) { const v = 8 + (n - 232) * 10; return `rgb(${v},${v},${v})`; }
  const i = n - 16, c = [Math.floor(i / 36), Math.floor(i / 6) % 6, i % 6].map(x => (x ? 55 + x * 40 : 0));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}
function _ansiToHtml(text) {
  const esc = (t) => t.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
  let st = {};
  let out = "";
  const open = () => {
    const css = [];
    if (st.fg) css.push(`color:${st.fg}`);
    if (st.bg) css.push(`background:${st.bg}`);
    if (st.bold) css.push("font-weight:600");
    if (st.dim) css.push("opacity:.65");
    if (st.italic) css.push("font-style:italic");
    if (st.underline) css.push("text-decoration:underline");
    return css.length ? `<span style="${css.join(";")}">` : "";
  };
  const parts = String(text).split(/(\x1b\[[0-9;]*m)/);
  for (const part of parts) {
    const m = /^\x1b\[([0-9;]*)m$/.exec(part);
    if (!m) {
      if (part) { const tag = open(); out += tag + esc(part.replace(/\x1b\[[0-9;?]*[ -\/]*[@-~]/g, "")) + (tag ? "</span>" : ""); }
      continue;
    }
    const codes = (m[1] || "0").split(";").map(Number);
    for (let i = 0; i < codes.length; i++) {
      const c = codes[i];
      if (c === 0) st = {};
      else if (c === 1) st.bold = true;
      else if (c === 2) st.dim = true;
      else if (c === 3) st.italic = true;
      else if (c === 4) st.underline = true;
      else if (c === 22) { st.bold = false; st.dim = false; }
      else if (c === 23) st.italic = false;
      else if (c === 24) st.underline = false;
      else if (c >= 30 && c <= 37) st.fg = _ANSI_COLORS[c - 30];
      else if (c >= 90 && c <= 97) st.fg = _ANSI_COLORS[c - 90 + 8];
      else if (c === 39) st.fg = null;
      else if (c >= 40 && c <= 47) st.bg = _ANSI_COLORS[c - 40];
      else if (c >= 100 && c <= 107) st.bg = _ANSI_COLORS[c - 100 + 8];
      else if (c === 49) st.bg = null;
      else if ((c === 38 || c === 48) && codes[i + 1] === 5) {
        st[c === 38 ? "fg" : "bg"] = _ansi256(codes[i + 2] || 0); i += 2;
      } else if ((c === 38 || c === 48) && codes[i + 1] === 2) {
        st[c === 38 ? "fg" : "bg"] = `rgb(${codes[i + 2] || 0},${codes[i + 3] || 0},${codes[i + 4] || 0})`; i += 4;
      }
    }
  }
  return out;
}

// Refresh once; keep polling while the batch is still running.
async function _secondaryResumeLaunchLog() {
  if (!_SECONDARY_STATE.launchedBatch) {
    // After a page reload: show the newest web-started batch of the last 3 days.
    try {
      const data = await apiFetch("/secondary/launches");
      const latest = (data?.items || [])[0];
      const when = latest ? Date.parse(String(latest.launched_at || "").replace(" ", "T")) : NaN;
      if (latest?.batch_name && !_SECONDARY_STATE.launchedBatch
          && (Number.isNaN(when) || Date.now() - when < 3 * 86400 * 1000)) {
        _SECONDARY_STATE.launchedBatch = latest.batch_name;
      }
    } catch (_e) { /* no history */ }
  }
  if (!_SECONDARY_STATE.launchedBatch) return;
  _secondaryStopLaunchPoll();
  await _secondaryRefreshLaunchLog();
  if (_SECONDARY_STATE.launchRunning) _secondaryStartLaunchPoll();
}

function _secondaryStartLaunchPoll() {
  _secondaryStopLaunchPoll();
  _SECONDARY_STATE.launchTimer = setInterval(() => {
    const modal = document.getElementById("secondary-modal");
    if (!modal || modal.classList.contains("hidden")) { _secondaryStopLaunchPoll(); return; }
    _secondaryRefreshLaunchLog();
  }, 5000);
}

function _secondaryStopLaunchPoll() {
  if (_SECONDARY_STATE.launchTimer) clearInterval(_SECONDARY_STATE.launchTimer);
  _SECONDARY_STATE.launchTimer = null;
}

async function _secondaryWriteClipboard(text) {
  if (navigator.clipboard?.writeText && window.isSecureContext) {
    try {
      await navigator.clipboard.writeText(text);
      return true;
    } catch (_e) {
      // Plain-HTTP intranet browsers may expose the API but still reject it.
    }
  }
  try {
    const ta = document.createElement("textarea");
    ta.value = text;
    ta.setAttribute("readonly", "");
    ta.style.position = "fixed";
    ta.style.left = "0";
    ta.style.top = "0";
    ta.style.width = "1px";
    ta.style.height = "1px";
    ta.style.opacity = "0";
    document.body.appendChild(ta);
    ta.focus();
    ta.select();
    ta.setSelectionRange(0, text.length);
    const ok = document.execCommand("copy");
    document.body.removeChild(ta);
    return !!ok;
  } catch (_e) {
    return false;
  }
}

async function _secondaryCopyCommand() {
  const text = document.getElementById("secondary-command")?.textContent || "";
  if (!text) return;
  const btn = document.getElementById("secondary-copy-command");
  const old = btn?.textContent || "複製";
  const copied = await _secondaryWriteClipboard(text);
  if (btn) {
    btn.textContent = copied ? "已複製" : "複製失敗";
    setTimeout(() => { btn.textContent = old; }, 1200);
  }
}

function _secondaryWireCombobox(mode) {
  const input = document.getElementById(`secondary-fastq-${mode}`);
  const list = document.getElementById(`secondary-fastq-${mode}-dropdown`);
  if (!input || !list) return;
  let activeIdx = -1;
  input.addEventListener("focus", () => {
    activeIdx = -1;
    _secondaryRenderDropdown(mode, { showAll: true });
  });
  input.addEventListener("input", () => {
    activeIdx = -1;
    _SECONDARY_STATE.selected[mode] = "";
    input.title = "";
    _SECONDARY_STATE.mode = _secondaryActiveMode();
    _secondaryRenderDropdown(mode);
  });
  input.addEventListener("blur", () => {
    setTimeout(() => _secondaryHideDropdown(mode), 120);
  });
  input.addEventListener("keydown", ev => {
    const opts = Array.from(list.querySelectorAll(".dragen-vcf-option[data-path]"));
    if (ev.key === "ArrowDown") {
      ev.preventDefault();
      activeIdx = Math.min(opts.length - 1, activeIdx + 1);
      opts.forEach((el, i) => el.classList.toggle("active", i === activeIdx));
    } else if (ev.key === "ArrowUp") {
      ev.preventDefault();
      activeIdx = Math.max(0, activeIdx - 1);
      opts.forEach((el, i) => el.classList.toggle("active", i === activeIdx));
    } else if (ev.key === "Enter" && activeIdx >= 0 && opts[activeIdx]) {
      ev.preventDefault();
      const row = _secondaryCurrentList(mode).find(v => v.fastq_1 === opts[activeIdx].dataset.path);
      if (row) _secondaryPickFastq(mode, row);
    } else if (ev.key === "Escape") {
      _secondaryHideDropdown(mode);
    }
  });
}

function setupSecondaryButton() {
  let btn = document.getElementById("btn-secondary-launch");
  if (!btn) {
    const dragenBtn = document.getElementById("btn-dragen-launch");
    if (!dragenBtn?.parentElement) return;
    btn = document.createElement("button");
    btn.id = "btn-secondary-launch";
    btn.className = "btn btn-ghost";
    btn.type = "button";
    btn.hidden = dragenBtn.hidden;
    btn.title = "搜尋 FASTQ、建立二級分析 samplesheet，並產生 DGX2 tmux 執行指令";
    btn.textContent = "二級分析";
    dragenBtn.parentElement.insertBefore(btn, dragenBtn);
  }
  if (!btn) return;
  btn.addEventListener("click", async () => {
    showModal("secondary-modal");
    _secondaryResumeLaunchLog();
    await loadSecondaryFastqList();
  });
  _secondaryWireCombobox("wes");
  _secondaryWireCombobox("wgs");
  document.getElementById("secondary-refresh-btn")?.addEventListener("click", async ev => {
    const b = ev.currentTarget;
    if (b) { b.disabled = true; b.textContent = "↻ 更新中…"; }
    try { await loadSecondaryFastqList({ force: true }); }
    finally { if (b) { b.disabled = false; b.textContent = "↻ 更新索引"; } }
  });
  document.getElementById("secondary-show-clean-command")?.addEventListener("click", _secondaryShowCleanupCommand);
  document.getElementById("secondary-add-batch-btn")?.addEventListener("click", _secondaryAddCurrentToBatch);
  document.getElementById("secondary-add-folder-btn")?.addEventListener("click", _secondaryAddFolderToBatch);
  document.getElementById("secondary-create-btn")?.addEventListener("click", _secondaryCreateSamplesheet);
  document.getElementById("secondary-copy-command")?.addEventListener("click", _secondaryCopyCommand);
  document.getElementById("secondary-launch-btn")?.addEventListener("click", _secondaryLaunch);
  document.getElementById("secondary-launch-refresh")?.addEventListener("click", _secondaryResumeLaunchLog);
  document.getElementById("secondary-launch-close")?.addEventListener("click", _secondaryCloseLaunch);
  document.getElementById("secondary-launch-resume")?.addEventListener("click", _secondaryResumeLaunch);
  document.getElementById("secondary-copy-clean-command")?.addEventListener("click", _secondaryCopyCleanupCommand);
}

async function _secondaryShowCleanupCommand() {
  const btn = document.getElementById("secondary-show-clean-command");
  const panel = document.getElementById("secondary-clean-result-panel");
  const commandEl = document.getElementById("secondary-clean-command");
  const meta = document.getElementById("secondary-clean-result-meta");
  if (btn) { btn.disabled = true; btn.textContent = "產生中…"; }
  try {
    const result = await apiFetch("/secondary/nf-work/cleanup-command");
    if (!result?.command) throw new Error("後端未回傳 DGX2 清理指令");
    if (commandEl) commandEl.textContent = result.command;
    if (meta) meta.textContent = `請在 DGX2 執行 · ${result?.path || "/raid/DGM/work"}`;
    if (panel) panel.hidden = false;
  } catch (e) {
    if (commandEl) commandEl.textContent = `產生清理指令失敗：${e.message || e}`;
    if (meta) meta.textContent = "";
    if (panel) panel.hidden = false;
  } finally {
    if (btn) { btn.disabled = false; btn.textContent = "顯示 DGX2 清理指令"; }
  }
}

async function _secondaryCopyCleanupCommand() {
  const command = document.getElementById("secondary-clean-command")?.textContent || "";
  if (!command || command.startsWith("產生清理指令失敗")) return;
  const btn = document.getElementById("secondary-copy-clean-command");
  const copied = await _secondaryWriteClipboard(command);
  if (btn) {
    btn.textContent = copied ? "已複製" : "複製失敗";
    setTimeout(() => { btn.textContent = "複製"; }, 1200);
  }
}

// 三級分析 — DRAGEN VCF kicker (UI for /api/dragen/*)
//
// Button on the topbar opens a modal listing every hard-filtered
// VCF found under the server's DRAGEN_VCF_ROOTS, reviewer picks
// one and clicks 開始分析. Backend spawns a worker process
// (samplesheet → nextflow → copy outputs → post-processing). We poll
// /api/dragen/jobs/{job_id} every 5 s and reflect the current
// step in (a) the modal log pane and (b) a small grey status
// label next to the "成大醫院基因醫學部 NGS 分析平台" title.
// ─────────────────────────────────────────────────────────────────

const _DRAGEN_STATE = {
  // mode is derived from the combobox that has a picked VCF path.
  // After picking, the input keeps only the source sample ID so reviewers
  // can edit VAL-36 → VAL-37 without deleting run/size/date metadata.
  // selected keeps the actual path used when starting the worker.
  mode: "",             // ""    | dragen | inhouse
  index: null,          // {meta, dragen: [...], inhouse: [...]}
  selected: { inhouse: "", dragen: "" },
  seqType: { inhouse: "" },
  batch: [],            // [{mode, vcf_path, sample_id, source_sample_id, ...}]
  job: null,            // current job state, polled
  lastProgressPct: 0,   // keep progress visually monotonic across polling races
  pollTimer: null,
  recoverTimer: null,
};

const DRAGEN_INHOUSE_WGS_SIZE_THRESHOLD = 100 * 1024 * 1024;

function _dragenFmtSize(b) {
  if (!b) return "—";
  const u = ["B","KB","MB","GB","TB"];
  let i = 0, x = b;
  while (x >= 1024 && i < u.length - 1) { x /= 1024; i++; }
  return `${x.toFixed(x < 10 && i > 0 ? 1 : 0)} ${u[i]}`;
}

function _dragenFmtMtime(t) {
  if (!t) return "";
  try {
    return new Intl.DateTimeFormat("zh-TW", {
      timeZone: "Asia/Taipei",
      year: "numeric", month: "2-digit", day: "2-digit",
      hour: "2-digit", minute: "2-digit", hourCycle: "h23",
    }).format(new Date(t * 1000));
  }
  catch { return ""; }
}

function _dragenInferSeqType(row) {
  const fromIndex = String(row?.seq_type || "").trim().toUpperCase();
  if (fromIndex === "WES" || fromIndex === "WGS") return fromIndex;
  return Number(row?.size || 0) >= DRAGEN_INHOUSE_WGS_SIZE_THRESHOLD ? "WGS" : "WES";
}

function _dragenCurrentList(mode = _DRAGEN_STATE.mode) {
  const idx = _DRAGEN_STATE.index;
  if (!idx) return [];
  return (mode === "inhouse" ? idx.inhouse : idx.dragen) || [];
}

// Which of the two comboboxes currently carries a picked VCF.
function _dragenActiveMode() {
  if (_DRAGEN_STATE.selected.inhouse) return "inhouse";
  if (_DRAGEN_STATE.selected.dragen)  return "dragen";
  return "";
}

function _dragenRenderMeta() {
  const el = document.getElementById("dragen-index-meta");
  if (!el) return;
  const m = _DRAGEN_STATE.index?.meta;
  if (!m || !m.updated_at) { el.textContent = ""; return; }
  const when = new Date(m.updated_at).toLocaleString();
  const counts = `dragen: ${m.dragen_count} · in-house: ${m.inhouse_count}`;
  const stale = m.stale ? "（已過期，自動背景刷新中）" : "";
  el.textContent = `上次更新 ${when}  ·  ${counts}  ${stale}`;
}

function _dragenRenderSiblings() {
  const box = document.getElementById("dragen-siblings");
  const body = document.getElementById("dragen-siblings-body");
  if (!box || !body) return;
  box.hidden = true;
  body.innerHTML = "";
}

function _dragenRenderSeqType() {
  const rowEl = document.getElementById("dragen-seq-type-row");
  const meta = document.getElementById("dragen-seq-type-meta");
  if (!rowEl) return;
  const mode = _dragenActiveMode();
  const path = _DRAGEN_STATE.selected.inhouse;
  if (mode !== "inhouse" || !path) {
    rowEl.hidden = true;
    if (meta) meta.textContent = "";
    return;
  }
  const row = _dragenCurrentList("inhouse").find(v => v.path === path);
  const seqType = _DRAGEN_STATE.seqType.inhouse || _dragenInferSeqType(row || {});
  _DRAGEN_STATE.seqType.inhouse = seqType;
  rowEl.hidden = false;
  rowEl.querySelectorAll(".dragen-seq-option").forEach(btn => {
    btn.classList.toggle("active", btn.dataset.seqType === seqType);
    btn.setAttribute("aria-pressed", btn.dataset.seqType === seqType ? "true" : "false");
  });
  if (meta) meta.textContent = "";
}

function _dragenVcfLabel(v) {
  return `${v.sample_id} · ${v.run || ""} · ${_dragenFmtSize(v.size)} · ${_dragenFmtMtime(v.mtime)}`;
}

function _dragenMatchVcfs(mode, query, { showAll = false } = {}) {
  const q = showAll ? "" : (query || "").trim().toLowerCase();
  if (!q && !showAll) return [];
  return _dragenCurrentList(mode).filter(v => {
    if (!q) return true;
    return [v.sample_id, v.run, v.path, v.mito_vcf]
      .some(value => String(value || "").toLowerCase().includes(q));
  });
}

function _dragenRenderDropdown(mode, { showAll = false } = {}) {
  const input = document.getElementById(`dragen-vcf-${mode}`);
  const list  = document.getElementById(`dragen-vcf-${mode}-dropdown`);
  if (!input || !list) return;
  const rows = _dragenMatchVcfs(mode, input.value, { showAll });
  list.innerHTML = "";
  if (!rows.length) {
    if (input.value.trim() || showAll) {
      list.innerHTML = `<li class="combobox-option dragen-vcf-option muted">（沒有符合條件的 VCF）</li>`;
      list.classList.remove("hidden");
    } else {
      list.classList.add("hidden");
    }
    return;
  }
  rows.forEach(row => {
    const li = document.createElement("li");
    li.className = "combobox-option dragen-vcf-option";
    li.dataset.path = row.path || "";
    li.innerHTML = `<span>${escapeHtml(row.sample_id || "")}</span>` +
      `<span class="opt-vcf-meta">${escapeHtml(row.run || "")} · ${escapeHtml(_dragenFmtSize(row.size))} · ${escapeHtml(_dragenFmtMtime(row.mtime))}</span>`;
    li.title = row.path || "";
    li.addEventListener("mousedown", ev => {
      ev.preventDefault();
      _dragenPickVcf(mode, row);
    });
    list.appendChild(li);
  });
  list.classList.remove("hidden");
}

function _dragenHideDropdown(mode) {
  document.getElementById(`dragen-vcf-${mode}-dropdown`)?.classList.add("hidden");
}

function _dragenBatchMode() {
  return _DRAGEN_STATE.batch[0]?.mode || "";
}

function _dragenBatchLocked() {
  const state = _DRAGEN_STATE.job?.state || "";
  return state === "queued" || state === "running" || !!_DRAGEN_STATE.job?.running;
}

function _dragenParentDirectory(path) {
  const clean = String(path || "").replace(/\/+$/, "");
  const splitAt = clean.lastIndexOf("/");
  return splitAt > 0 ? clean.slice(0, splitAt) : clean;
}

function _dragenDirectoryKey(mode, row) {
  if (row?.batch_dir) return String(row.batch_dir);
  if (mode === "inhouse") {
    return _dragenParentDirectory(row?.sample_dir || row?.input_dir || "");
  }
  return String(row?.input_dir || _dragenParentDirectory(row?.path || ""));
}

function _dragenBuildSample(mode, row, sampleId) {
  const sample = {
    mode,
    vcf_path: row.path || "",
    sample_id: sampleId,
    source_sample_id: row.sample_id || "",
    seq_type: mode === "inhouse" ? (_DRAGEN_STATE.seqType.inhouse || _dragenInferSeqType(row)) : "WGS",
  };
  if (mode === "inhouse") {
    sample.mito_vcf = row.mito_vcf || "";
  }
  return sample;
}

function _dragenCurrentSampleFromForm() {
  const mode = _dragenActiveMode();
  if (!mode) return null;
  const path = _DRAGEN_STATE.selected[mode] || "";
  if (!path) return null;
  const row = _dragenCurrentList(mode).find(v => v.path === path);
  if (!row) return null;
  const sidIn = document.getElementById("dragen-sample-id");
  const sampleId = (sidIn?.value || row.sample_id || "").trim();
  if (!sampleId) return null;
  return _dragenBuildSample(mode, row, sampleId);
}

function _dragenRenderBatch() {
  const box = document.getElementById("dragen-batch-list");
  if (!box) return;
  const rows = _DRAGEN_STATE.batch;
  if (!rows.length) {
    box.hidden = true;
    box.innerHTML = "";
    return;
  }
  const modeLabel = rows[0].mode === "inhouse" ? "in-house" : "DRAGEN";
  const locked = _dragenBatchLocked();
  const body = rows.map((row, idx) => `
    <div class="dragen-batch-row">
      <code>${escapeHtml(row.sample_id || "")}</code>
      <code>${escapeHtml(row.source_sample_id || "")}</code>
      <code>${escapeHtml(row.seq_type || "")}</code>
      <span class="dragen-batch-path" title="${escapeAttr(row.vcf_path || "")}">${escapeHtml(row.vcf_path || "")}</span>
      <button type="button" class="dragen-batch-remove" data-idx="${idx}" title="移除" ${locked ? "disabled" : ""}>×</button>
    </div>
  `).join("");
  box.innerHTML = `
    <div class="dragen-batch-head">
      <span>批次清單：${rows.length} 個 ${modeLabel} sample</span>
      <button type="button" class="btn btn-ghost btn-link" id="dragen-batch-clear" ${locked ? "disabled" : ""}>清空</button>
    </div>
    ${body}
  `;
  box.hidden = false;
  box.querySelector("#dragen-batch-clear")?.addEventListener("click", () => {
    if (_dragenBatchLocked()) return;
    _DRAGEN_STATE.batch = [];
    _dragenRenderBatch();
  });
  box.querySelectorAll(".dragen-batch-remove").forEach(btn => {
    btn.addEventListener("click", () => {
      const idx = Number(btn.dataset.idx);
      if (Number.isInteger(idx)) {
        if (_dragenBatchLocked()) return;
        _DRAGEN_STATE.batch.splice(idx, 1);
        _dragenRenderBatch();
      }
    });
  });
}

function _dragenAddSampleToBatch(sample) {
  const batchMode = _dragenBatchMode();
  if (batchMode && batchMode !== sample.mode) return "mode-mismatch";
  const duplicate = _DRAGEN_STATE.batch.some(row =>
    row.sample_id === sample.sample_id || row.source_sample_id === sample.source_sample_id || row.vcf_path === sample.vcf_path
  );
  if (duplicate) return "duplicate";
  _DRAGEN_STATE.batch.push(sample);
  return "added";
}

function _dragenAddCurrentToBatch() {
  if (_dragenBatchLocked()) {
    alert("三級分析執行中，請等這批完成後再修改批次清單。");
    return;
  }
  const sample = _dragenCurrentSampleFromForm();
  if (!sample) { alert("請先選一個 VCF 並確認 Sample ID"); return; }
  const result = _dragenAddSampleToBatch(sample);
  if (result === "mode-mismatch") {
    alert("同一批 sample sheet 只能包含同一種來源：請先清空批次或分開執行。");
    return;
  }
  if (result === "duplicate") { alert("這個 sample 已在批次清單中"); return; }
  _dragenRenderBatch();
}

function _dragenAddDirectoryToBatch() {
  if (_dragenBatchLocked()) {
    alert("三級分析執行中，請等這批完成後再修改批次清單。");
    return;
  }
  const mode = _dragenActiveMode();
  const selectedPath = _DRAGEN_STATE.selected[mode] || "";
  const current = _dragenCurrentList(mode).find(row => row.path === selectedPath);
  if (!mode || !current) { alert("請先選一個 VCF"); return; }
  const directory = _dragenDirectoryKey(mode, current);
  if (!directory) { alert("無法判斷所選 VCF 的來源目錄"); return; }

  const rows = _dragenCurrentList(mode).filter(row => _dragenDirectoryKey(mode, row) === directory);
  let added = 0;
  for (const row of rows) {
    const sampleId = _dragenSuggestSid(row.sample_id || "", mode);
    if (!sampleId) continue;
    const result = _dragenAddSampleToBatch(_dragenBuildSample(mode, row, sampleId));
    if (result === "mode-mismatch") {
      alert("同一批 sample sheet 只能包含同一種來源：請先清空批次或分開執行。");
      return;
    }
    if (result === "added") added += 1;
  }
  if (!added) alert("同目錄沒有可新增的其他檢體。");
  _dragenRenderBatch();
}

function _dragenPickVcf(mode, row) {
  if (_dragenBatchLocked()) {
    alert("三級分析執行中，請等這批完成後再修改批次清單。");
    return;
  }
  const batchMode = _dragenBatchMode();
  if (batchMode && batchMode !== mode) {
    alert("目前批次已選擇另一種來源；請先清空批次再切換來源。");
    return;
  }
  const otherMode = mode === "inhouse" ? "dragen" : "inhouse";
  const input = document.getElementById(`dragen-vcf-${mode}`);
  const other = document.getElementById(`dragen-vcf-${otherMode}`);
  _DRAGEN_STATE.selected[mode] = row.path || "";
  _DRAGEN_STATE.selected[otherMode] = "";
  _DRAGEN_STATE.mode = mode;
  if (mode === "inhouse") _DRAGEN_STATE.seqType.inhouse = _dragenInferSeqType(row);
  else _DRAGEN_STATE.seqType.inhouse = "";
  if (input) {
    input.value = row.sample_id || "";
    input.title = _dragenVcfLabel(row);
  }
  if (other) {
    other.value = "";
    other.title = "";
  }
  _dragenHideDropdown(mode);
  _dragenHideDropdown(otherMode);
  const sidIn = document.getElementById("dragen-sample-id");
  if (sidIn && row.sample_id) sidIn.value = _dragenSuggestSid(row.sample_id, mode);
  _dragenRenderSeqType();
  _dragenRenderSiblings();
}

async function loadDragenVcfList({ force = false } = {}) {
  const inhouseInput = document.getElementById("dragen-vcf-inhouse");
  const dragenInput  = document.getElementById("dragen-vcf-dragen");
  if (!inhouseInput || !dragenInput) return;
  if (!force && _DRAGEN_STATE.index) {
    _dragenRenderMeta(); return;
  }
  inhouseInput.placeholder = "VCF 清單載入中…";
  dragenInput.placeholder  = "VCF 清單載入中…";
  try {
    const idx = await apiFetch(force ? "/dragen/index/refresh" : "/dragen/vcfs", {
      method: force ? "POST" : "GET",
    });
    _DRAGEN_STATE.index = idx;
    _dragenRenderMeta();
  } catch (e) {
    inhouseInput.placeholder = `載入失敗：${String(e)}`;
    dragenInput.placeholder  = `載入失敗：${String(e)}`;
    return;
  }
  inhouseInput.placeholder = "輸入 sample / run / path 搜尋";
  dragenInput.placeholder  = "輸入 sample / run / path 搜尋";
}

function _dragenSetJob(state) {
  const isNewJob = state?.job_id && state.job_id !== _DRAGEN_STATE.job?.job_id;
  _DRAGEN_STATE.job = state;
  if (!state || isNewJob) _DRAGEN_STATE.lastProgressPct = 0;
  const rawPct = _dragenProgressPercent(state);
  const pct = state?.state === "done"
    ? 100
    : Math.max(rawPct, _DRAGEN_STATE.lastProgressPct || 0);
  _DRAGEN_STATE.lastProgressPct = pct;
  // Topbar status (the 三級 row, below 二級)
  if (!state || state.state === "done" || state.state === "failed" || state.state === "cancelled") {
    _topbarJobRow("topbar-job-status", null);
  } else {
    const mode = state.mode === "inhouse" ? "in-house" : "dragen";
    const label = state.sample_count && state.sample_count > 1
      ? `${state.sample_count} samples`
      : state.sample_id;
    const where = state.host ? `@${state.host}` : "";
    const running = state.state === "queued" || state.state === "running";
    _topbarJobRow("topbar-job-status", {
      text: `${mode}${where} · ${label}`,
      pct,
      eta: running ? state.progress_eta_seconds : null,
    });
  }
  // Modal panel
  const panel = document.getElementById("dragen-job-panel");
  const stepEl  = document.getElementById("dragen-job-step");
  const stateEl = document.getElementById("dragen-job-state");
  const logEl   = document.getElementById("dragen-job-log");
  const logToggle = document.getElementById("dragen-job-log-toggle");
  const progressBar = document.getElementById("dragen-job-progress-bar");
  const progressText = document.getElementById("dragen-job-progress-text");
  const cancelBtn = document.getElementById("dragen-job-cancel-btn");
  if (panel && state) {
    panel.hidden = false;
    if (stepEl)  stepEl.textContent  = _dragenJobStepLabel(state);
    if (stateEl) stateEl.textContent = state.error
      ? `failed — ${state.error}`
      : [state.state, ...(state.annotation_warnings || [])].join("；");
    if (stateEl && state.host && state.this_host && state.host !== state.this_host) {
      stateEl.textContent += `；在 ${state.host} 上執行`;
    }
    if (stateEl && state.cancel_requested && state.state !== "cancelled") {
      stateEl.textContent += "；已送出終止要求，等待執行的主機終止";
    }
    if (stateEl && state.prs_children?.length) {
      stateEl.textContent += '；PRS：' + state.prs_children.map(c => `${c.sample_id} ${c.status}`).join('、');
    }
    if (progressBar) progressBar.style.width = `${pct}%`;
    if (progressText) {
      const eta = _dragenFmtEta(state);
      progressText.textContent = eta ? `${pct}% · 預估剩餘 ${eta}` : `${pct}%`;
    }
    if (progressBar) progressBar.classList.toggle("failed", state.state === "failed");
    if (cancelBtn) {
      const running = state.state === "queued" || state.state === "running" || !!state.running;
      cancelBtn.hidden = !running || !canManageJob(state.requested_by);
      cancelBtn.disabled = !running || !!state.cancel_requested;
    }
    if (isNewJob && logEl) logEl.hidden = true;
    if (isNewJob && logToggle) {
      logToggle.textContent = "▶ Log";
      logToggle.setAttribute("aria-expanded", "false");
    }
    _dragenRenderNextflowStatus(state);
    if (logEl)   logEl.textContent   = state.log_tail || "";
    if (logEl)   logEl.scrollTop     = logEl.scrollHeight;
    _dragenRenderBatch();
  }
}

function _dragenNextflowStatusText(rows) {
  const width = Math.max(...rows.map(r => String(r.name || r.process || "").length), 10);
  return rows.map(row => {
    const name = String(row.name || row.process || "").padEnd(width);
    const done = Number(row.done) || 0;
    const total = Number(row.total) || 0;
    let mark = "-";
    if (row.status === "done") mark = "✔";
    else if (row.status === "failed") mark = "✘";
    else if (row.status === "running") mark = String(Number(row.running) || 0);
    const extras = [];
    if (Number(row.cached)) extras.push(`cached: ${row.cached}`);
    if (Number(row.failed)) extras.push(`failed: ${row.failed}`);
    const tail = `${done} of ${total}${extras.length ? ", " + extras.join(", ") : ""}${row.status === "done" ? " ✔" : ""}`;
    return { text: `[${mark.padStart(3)} ] ${name} | ${tail}`, status: row.status || "pending" };
  });
}

function _dragenRenderNextflowStatus(state) {
  const el = document.getElementById("dragen-nf-status");
  if (!el) return;
  const rows = Array.isArray(state?.nextflow_processes) ? state.nextflow_processes : [];
  const running = state?.state === "queued" || state?.state === "running";
  const inNextflow = String(state?.step || "").startsWith("nextflow") || state?.progress_phase === "nextflow";
  if (!rows.length || !running || !inNextflow) {
    el.hidden = true;
    el.replaceChildren();
    _dragenSyncOutputFrame();
    return;
  }
  el.hidden = false;
  el.replaceChildren(..._dragenNextflowStatusText(rows).map(line => {
    const span = document.createElement("span");
    span.className = `nf-${line.status}`;
    span.textContent = line.text + "\n";
    return span;
  }));
  _dragenSyncOutputFrame();
}

// One dark frame holds the Nextflow block and the Log; both are "the log",
// so the ▶ Log toggle (the job-log <pre>'s hidden flag) opens and closes the
// whole frame. Inside, the Nextflow section shows only while it has rows.
function _dragenSyncOutputFrame() {
  const log = document.getElementById("dragen-job-log");
  const open = !!log && !log.hidden;
  for (const [sectionId, preId] of [["dragen-nf-section", "dragen-nf-status"], ["dragen-log-section", "dragen-job-log"]]) {
    const section = document.getElementById(sectionId);
    const pre = document.getElementById(preId);
    if (section && pre) section.hidden = pre.hidden;
  }
  const frame = document.getElementById("dragen-job-output");
  if (frame) frame.hidden = !open;
}

// One topbar row: {text, pct (null = unknown), status: "failed"|"done"}; null hides it.
function _topbarJobRow(id, row) {
  const el = document.getElementById(id);
  if (!el) return;
  el.hidden = !row;
  if (row) {
    const known = Number.isFinite(Number(row.pct)) && row.pct !== null;
    const pct = known ? Math.max(0, Math.min(100, Math.round(Number(row.pct)))) : 0;
    el.classList.toggle("failed", row.status === "failed");
    el.classList.toggle("unknown", !known && !row.status);
    const kind = el.querySelector(".topbar-job-kind")?.textContent || "";
    const text = el.querySelector(".topbar-job-text");
    if (text) text.textContent = row.text || "";
    const fill = el.querySelector(".topbar-job-fill");
    if (fill) fill.style.width = `${known ? pct : 0}%`;
    const pctEl = el.querySelector(".topbar-job-pct");
    if (pctEl) pctEl.textContent = row.status === "failed" ? "失敗" : known ? `${pct}%` : "…";
    const etaEl = el.querySelector(".topbar-job-eta");
    if (etaEl) etaEl.textContent = _fmtEtaShort(row.eta);
    const etaLong = _fmtEtaSeconds(row.eta);
    el.title = `${kind}：${row.text || ""}${known ? `（${pct}%）` : ""}`
      + `${etaLong ? `，預估剩餘 ${etaLong}` : ""} — 點一下開啟`;
  }
  const box = document.getElementById("topbar-jobs");
  if (box) box.hidden = !box.querySelector(".topbar-job-row:not([hidden])");
}

// Compact remaining time for the topbar: 剩 25m / 剩 1h20m.
function _fmtEtaShort(value) {
  const seconds = Number(value);
  if (!Number.isFinite(seconds) || seconds <= 0) return "";
  const minutes = Math.max(1, Math.round(seconds / 60));
  if (minutes < 60) return `剩 ${minutes}m`;
  const rest = minutes % 60;
  return `剩 ${Math.floor(minutes / 60)}h${rest ? `${String(rest).padStart(2, "0")}m` : ""}`;
}

function _fmtEtaSeconds(value) {
  const seconds = Number(value);
  if (!Number.isFinite(seconds) || seconds <= 0) return "";
  const minutes = Math.max(1, Math.round(seconds / 60));
  if (minutes < 60) return `約 ${minutes} 分`;
  const hours = Math.floor(minutes / 60);
  const rest = minutes % 60;
  return rest ? `約 ${hours} 小時 ${rest} 分` : `約 ${hours} 小時`;
}

function _dragenFmtEta(state) {
  const running = state?.state === "queued" || state?.state === "running";
  const seconds = Number(state?.progress_eta_seconds);
  if (!running || !Number.isFinite(seconds) || seconds <= 0) return "";
  const minutes = Math.max(1, Math.round(seconds / 60));
  if (minutes < 60) return `約 ${minutes} 分`;
  const hours = Math.floor(minutes / 60);
  const rest = minutes % 60;
  return rest ? `約 ${hours} 小時 ${rest} 分` : `約 ${hours} 小時`;
}

function _dragenJobStepLabel(state) {
  const step = String(state?.step || "");
  if (step === "post-processing:prs") return `PRS 後處理 · ${state.prs_sample || ''} · ${state.prs_phase || '準備中'}`;
  if (step === "post-processing:cnv-rescue") return "DRAGEN CNV 整合註解";
  if (step === "flank-rescue") {
    const fr = state?.flank_rescue_progress || {};
    if (fr.annotating) return "flank rescue · 三級註解";
    const total = Number(fr.total);
    return Number.isFinite(total) && total > 0 ? `flank rescue · ${Number(fr.done) || 0}/${total}` : "flank rescue";
  }
  if (step !== "nextflow" && !step.startsWith("nextflow:")) return step;
  const current = state?.nextflow_current;
  if (!current?.step) return step;
  const processLabel = String(current.step).replaceAll("-", " ");
  const done = Number(current.done);
  const total = Number(current.total);
  const count = Number.isFinite(done) && Number.isFinite(total) && total > 0
    ? ` ${done}/${total}`
    : "";
  return `nextflow · ${processLabel}${count}`;
}

function _dragenProgressPercent(state) {
  if (!state) return 0;
  if (state.state === "done") return 100;
  // Workers since the time-weighted redesign publish the overall percentage
  // (learned per-process / per-phase durations). Older job states fall
  // through to the legacy step table below.
  if (state.progress_pct !== undefined && state.progress_pct !== null
      && Number.isFinite(Number(state.progress_pct))) {
    return _clampPct(state.progress_pct);
  }
  if (state.state === "cancelled") return _clampPct(_dragenProgressPercent({ ...state, state: "running" }));
  if (state.state === "failed") return _clampPct(_dragenProgressPercent({ ...state, state: "running" }));
  const step = String(state.step || "");
  if (step === "post-processing:prs" && state.prs_execution === "postprocessing") {
    return _clampPct(Math.min(99, Number(state.prs_progress_pct) || 95));
  }
  if (step.startsWith("post-processing") || step.startsWith("sample-step")) {
    return _dragenStopgapProgressPercent(state);
  }
  if ((step === "nextflow" || step.startsWith("nextflow:")) && Number.isFinite(Number(state.nextflow_progress_pct))) {
    return _clampPct(state.nextflow_progress_pct);
  }
  const byStep = {
    queued: 1,
    "detect-pipeline-output": 2,
    samplesheet: 2,
    stage: 2,
    "waiting-nextflow-cache": 2,
    nextflow: 3,
    "nextflow:prepare-vcf": 4,
    "nextflow:prepare-vcf-dragen": 4,
    "nextflow:add-callers-tag": 4,
    "nextflow:filter-for-annotation": 6,
    "nextflow:vep-annotate": 20,
    "nextflow:pangolin-score": 52,
    "nextflow:parse-csq": 60,
    "nextflow:acmg-classify": 76,
    "nextflow:vep-annotate-done": 52,
    "copy-pipeline-tsv": 82,
    "flank-rescue": 82,
    "prepare-postprocessing": 82,
    "post-processing": 82,
    "promote-output": state.with_prs ? 95 : 99,
    done: 100,
  };
  return byStep[state.step] ?? 0;
}

function _clampPct(value) {
  return Math.max(0, Math.min(100, Math.round(Number(value) || 0)));
}

function _dragenStopgapProgressPercent(state) {
  const total = Math.max(1, Number(state.post_processing_sample_count || state.stopgap_sample_count || state.sample_count || 1));
  const idx = Math.max(0, Math.min(total - 1, Number(state.post_processing_sample_index ?? state.stopgap_sample_index ?? 0)));
  const sub = {
    "post-processing": 0,
    "post-processing:clinvar-latest": 0.04,
    "post-processing:genebe": 0.20,
    "post-processing:spliceai": 0.52,
    "post-processing:giab-strata": 0.66,
    "post-processing:inhouse-af": 0.70,
    "post-processing:mane-refseq": 0.72,
    "post-processing:litvar2": 0.76,
    "sample-step:snv-overlay": 0.82,
    "sample-step:review-tsv": 0.86,
    "sample-step:gene-index": 0.92,
    "post-processing:cnv-rescue": 0.96,
  };
  const within = sub[state.step] ?? 0;
  return _clampPct(82 + ((idx + within) / total) * (state.with_prs ? 12 : 17));
}

function _toggleDragenLog() {
  const log = document.getElementById("dragen-job-log");
  const btn = document.getElementById("dragen-job-log-toggle");
  if (!log || !btn) return;
  log.hidden = !log.hidden;
  _dragenSyncOutputFrame();
  btn.textContent = log.hidden ? "▶ Log" : "▼ Log";
  btn.setAttribute("aria-expanded", log.hidden ? "false" : "true");
  if (!log.hidden) log.scrollTop = log.scrollHeight;
}

function _dragenStartPolling(jobId) {
  if (_DRAGEN_STATE.pollTimer) clearInterval(_DRAGEN_STATE.pollTimer);
  let refreshed = false;
  const tick = async () => {
    try {
      const s = await apiFetch(`/dragen/jobs/${encodeURIComponent(jobId)}`);
      if (!s) return;
      _dragenSetJob(s);
      if (s.state === "done" || s.state === "failed" || s.state === "cancelled") {
        if (!refreshed) {
          refreshed = true;
          // Tertiary publication is usable while the independent PRS job runs.
          try { await loadIndex?.(); } catch (_e) {}
        }
        if (!s.prs_active) {
          clearInterval(_DRAGEN_STATE.pollTimer);
          _DRAGEN_STATE.pollTimer = null;
        }
      }
    } catch (_e) {}
  };
  tick();
  _DRAGEN_STATE.pollTimer = setInterval(tick, 5000);
}

async function _dragenRecoverActiveJob() {
  // On page load — if a job is still running in the backend, surface
  // it in the topbar (so the user sees their previous run continuing).
  _secondaryRefreshTopbar();
  try {
    const jobs = await apiFetch("/dragen/jobs") || [];
    const active = jobs.find(j => j.running || j.state === "queued" || j.state === "running" || j.prs_active);
    if (
      active?.job_id
      && (active.job_id !== _DRAGEN_STATE.job?.job_id || !_DRAGEN_STATE.pollTimer)
    ) {
      _dragenStartPolling(active.job_id);
    }
  } catch (_e) {}
}

function _dragenStartRecoveryPolling() {
  if (_DRAGEN_STATE.recoverTimer) clearInterval(_DRAGEN_STATE.recoverTimer);
  _dragenRecoverActiveJob();
  _DRAGEN_STATE.recoverTimer = setInterval(_dragenRecoverActiveJob, 15000);
}

async function _dragenCancelCurrentJob() {
  const jobId = _DRAGEN_STATE.job?.job_id;
  if (!jobId) return;
  const job = _DRAGEN_STATE.job || {};
  const where = job.host && job.this_host && job.host !== job.this_host
    ? `\n這個工作在 ${job.host} 上執行，會通知 ${job.host} 終止（約數秒內生效）。`
    : "";
  if (!confirm("確定要終止這次三級分析？正在執行的 Nextflow / post-processing 會收到終止訊號。" + where)) return;
  const btn = document.getElementById("dragen-job-cancel-btn");
  if (btn) { btn.disabled = true; btn.textContent = "終止中…"; }
  try {
    const state = await apiFetch(`/dragen/jobs/${encodeURIComponent(jobId)}/cancel`, {
      method: "POST",
    });
    if (state) _dragenSetJob(state);
  } catch (e) {
    alert("終止失敗：" + (e?.message || e));
  } finally {
    if (btn) { btn.textContent = "終止"; }
  }
}

async function _dragenStart() {
  const extra = document.getElementById("dragen-extra-vep");
  const pgx = document.getElementById("dragen-pgx");
  let samples = _DRAGEN_STATE.batch.slice();
  if (!samples.length) {
    const sample = _dragenCurrentSampleFromForm();
    if (!sample) { alert("請先從 In-house 或 DRAGEN 清單挑選 VCF，或先加入批次"); return; }
    samples = [sample];
  }
  const mode = samples[0]?.mode || "";
  if (!mode) { alert("請先選擇 sample"); return; }
  const body = {
    mode,
    with_research_only: !!extra?.checked,
    with_pgx: pgx ? !!pgx.checked : true,
    with_prs: !!document.getElementById("dragen-prs")?.checked,
    samples,
  };
  const btn = document.getElementById("dragen-start-btn");
  if (btn) { btn.disabled = true; btn.textContent = "啟動中…"; }
  try {
    const r = await fetch(`${API_BASE}/dragen/jobs`, {
      method: "POST",
      credentials: "same-origin",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(body),
    });
    if (!r.ok) throw new Error(await r.text());
    const { job_id } = await r.json();
    _DRAGEN_STATE.batch = samples.slice();
    _dragenSetJob({
      job_id,
      state: "queued",
      step: "queued",
      running: true,
      mode,
      sample_id: samples[0]?.sample_id || samples[0]?.source_sample_id || "",
      sample_count: samples.length,
      log_tail: "",
    });
    _dragenRenderBatch();
    _dragenStartPolling(job_id);
  } catch (e) {
    alert("啟動失敗：" + (e?.message || e));
  } finally {
    if (btn) { btn.disabled = false; btn.textContent = "開始分析"; }
  }
}

function _dragenSuggestSid(vcfSid, mode) {
  if (!vcfSid) return "";
  const suffix = mode === "dragen" ? "-dragen" : mode === "inhouse" ? "-nckuh" : "";
  if (!suffix) return vcfSid;
  return vcfSid.toLowerCase().endsWith(suffix) ? vcfSid : `${vcfSid}${suffix}`;
}

function _dragenWireCombobox(mode) {
  const input = document.getElementById(`dragen-vcf-${mode}`);
  const list = document.getElementById(`dragen-vcf-${mode}-dropdown`);
  if (!input || !list) return;
  let activeIdx = -1;
  input.addEventListener("focus", () => {
    activeIdx = -1;
    _dragenRenderDropdown(mode, { showAll: true });
  });
  input.addEventListener("input", () => {
    activeIdx = -1;
    _DRAGEN_STATE.selected[mode] = "";
    input.title = "";
    _DRAGEN_STATE.mode = _dragenActiveMode();
    if (mode === "inhouse") _DRAGEN_STATE.seqType.inhouse = "";
    _dragenRenderSeqType();
    _dragenRenderSiblings();
    _dragenRenderDropdown(mode);
  });
  input.addEventListener("blur", () => {
    setTimeout(() => _dragenHideDropdown(mode), 120);
  });
  input.addEventListener("keydown", ev => {
    const opts = Array.from(list.querySelectorAll(".dragen-vcf-option[data-path]"));
    if (ev.key === "ArrowDown") {
      ev.preventDefault();
      activeIdx = Math.min(opts.length - 1, activeIdx + 1);
      opts.forEach((el, i) => el.classList.toggle("active", i === activeIdx));
    } else if (ev.key === "ArrowUp") {
      ev.preventDefault();
      activeIdx = Math.max(0, activeIdx - 1);
      opts.forEach((el, i) => el.classList.toggle("active", i === activeIdx));
    } else if (ev.key === "Enter" && activeIdx >= 0 && opts[activeIdx]) {
      ev.preventDefault();
      const row = _dragenCurrentList(mode).find(v => v.path === opts[activeIdx].dataset.path);
      if (row) _dragenPickVcf(mode, row);
    } else if (ev.key === "Escape") {
      _dragenHideDropdown(mode);
    }
  });
}

function setupDragenButton() {
  const btn = document.getElementById("btn-dragen-launch");
  if (!btn) return;
  btn.addEventListener("click", async () => {
    showModal("dragen-modal");
    await loadDragenVcfList();
  });
  _dragenWireCombobox("inhouse");
  _dragenWireCombobox("dragen");
  document.querySelectorAll(".dragen-seq-option").forEach(btn => {
    btn.addEventListener("click", () => {
      const seqType = String(btn.dataset.seqType || "").toUpperCase();
      if (seqType !== "WES" && seqType !== "WGS") return;
      _DRAGEN_STATE.seqType.inhouse = seqType;
      _dragenRenderSeqType();
    });
  });
  document.getElementById("dragen-refresh-btn")?.addEventListener("click", async (ev) => {
    const b = ev.currentTarget;
    if (b) { b.disabled = true; b.textContent = "↻ 更新中…"; }
    try { await loadDragenVcfList({ force: true }); }
    finally { if (b) { b.disabled = false; b.textContent = "↻ 更新索引"; } }
  });
  document.getElementById("dragen-start-btn")?.addEventListener("click", _dragenStart);
  document.getElementById("dragen-add-folder-btn")?.addEventListener("click", _dragenAddDirectoryToBatch);
  document.getElementById("dragen-add-batch-btn")?.addEventListener("click", _dragenAddCurrentToBatch);
  document.getElementById("dragen-job-log-toggle")?.addEventListener("click", _toggleDragenLog);
  document.getElementById("dragen-job-cancel-btn")?.addEventListener("click", _dragenCancelCurrentJob);
  const openTertiary = () => showModal("dragen-modal");
  const openSecondary = () => {
    const batch = _SECONDARY_STATE.topbarBatch;
    if (batch) _SECONDARY_STATE.launchedBatch = batch;
    document.getElementById("btn-secondary-launch")?.click();
  };
  for (const [id, open] of [["topbar-job-status", openTertiary], ["topbar-secondary-status", openSecondary]]) {
    const el = document.getElementById(id);
    el?.addEventListener("click", open);
    el?.addEventListener("keydown", ev => {
      if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); open(); }
    });
  }
  _dragenStartRecoveryPolling();
}

let _pipelineListRows = [];

function _drawPipelineListRows() {
  const host = document.getElementById("pipeline-list-table");
  const status = document.getElementById("pipeline-list-status");
  if (!host) return;
  const query = String(document.getElementById("pipeline-list-search")?.value || "").trim().toLowerCase();
  const rows = query
    ? _pipelineListRows.filter(row => [
        row.sample_id,
        row.source_sample_id,
        row.pipeline_sample_id,
      ].some(v => String(v || "").toLowerCase().includes(query)))
    : _pipelineListRows;
  if (!_pipelineListRows.length) {
    host.innerHTML = `<div class="muted" style="padding:10px">（尚無三級分析資料夾）</div>`;
    return;
  }
  if (!rows.length) {
    host.innerHTML = `<div class="muted" style="padding:10px">（沒有符合搜尋的 sample）</div>`;
    if (status) status.textContent = "";
    return;
  }
  const head = `
    <tr>
      <th>Sample</th>
      <th>狀態</th>
      <th>最近更新</th>
      <th>Log</th>
      <th class="admin-only"></th>
    </tr>`;
  const body = rows.map(row => {
    const ready = row.has_acmg ? "完成" : (row.has_output ? "未完成" : "無輸出");
    const state = row.job_state ? ` · ${row.job_state}` : "";
    const source = row.source_sample_id && row.source_sample_id !== row.sample_id
      ? `<div class="muted">source: ${escapeHtml(row.source_sample_id)}</div>`
      : "";
    return `
      <tr>
        <td>${escapeHtml(row.sample_id || "")}${source}</td>
        <td>${escapeHtml(ready + state)}</td>
        <td>${escapeHtml(_dragenFmtMtime(row.mtime) || "—")}</td>
        <td><div class="pipeline-log-actions">
          <button type="button" class="btn btn-ghost pipeline-log-view"
            data-sample-id="${escapeAttr(row.sample_id || "")}">查看 Log</button>
          <button type="button" class="btn btn-ghost pipeline-nextflow-log-download"
            data-sample-id="${escapeAttr(row.sample_id || "")}"
            title="下載這次三級分析保存的完整 .nextflow.log">下載 .nextflow.log</button>
        </div></td>
        <td class="admin-only"><button type="button" class="btn btn-danger pipeline-output-delete"
          data-sample-id="${escapeAttr(row.sample_id || "")}"
          data-pipeline-sample-id="${escapeAttr(row.pipeline_sample_id || row.source_sample_id || row.sample_id || "")}">刪除</button></td>
      </tr>`;
  }).join("");
  host.innerHTML = `<table>${head}${body}</table>`;
  if (status) status.textContent = query ? `符合 ${rows.length} / ${_pipelineListRows.length} 筆` : "";
}

async function _renderPipelineList() {
  const host = document.getElementById("pipeline-list-table");
  if (!host) return;
  host.innerHTML = `<div class="muted" style="padding:10px">載入中…</div>`;
  try {
    _pipelineListRows = await apiFetch("/dragen/outputs") || [];
    _drawPipelineListRows();
  } catch (e) {
    host.innerHTML = `<div class="muted" style="padding:10px">載入失敗：${escapeHtml(String(e))}</div>`;
  }
}

function _fmtBytes(bytes) {
  const n = Number(bytes) || 0;
  if (n < 1024) return `${n} B`;
  const units = ["KB", "MB", "GB", "TB"];
  let v = n / 1024;
  let idx = 0;
  while (v >= 1024 && idx < units.length - 1) {
    v /= 1024;
    idx += 1;
  }
  return `${v.toFixed(v >= 10 ? 1 : 2)} ${units[idx]}`;
}

async function _downloadPipelineNextflowLog(sampleId, button, status) {
  const originalText = button?.textContent || "下載 .nextflow.log";
  if (button) {
    button.disabled = true;
    button.textContent = "下載中…";
  }
  if (status) status.textContent = `準備 ${sampleId} 的 Nextflow log…`;
  try {
    const response = await fetch(
      `${API_BASE}/dragen/outputs/${encodeURIComponent(sampleId)}/nextflow-log`,
      { credentials: "same-origin" },
    );
    if (response.status === 401) {
      showLoginModal();
      throw new Error("尚未登入");
    }
    if (!response.ok) {
      const body = await response.json().catch(() => ({}));
      throw new Error(body.detail || `${response.status} ${response.statusText}`);
    }
    const disposition = response.headers.get("content-disposition") || "";
    const filenameMatch = disposition.match(/filename="?([^";]+)"?/i);
    const filename = filenameMatch?.[1] || `${sampleId}.nextflow.log`;
    const blobUrl = URL.createObjectURL(await response.blob());
    const link = document.createElement("a");
    link.href = blobUrl;
    link.download = filename;
    document.body.appendChild(link);
    link.click();
    link.remove();
    setTimeout(() => URL.revokeObjectURL(blobUrl), 1000);
    if (status) status.textContent = `已下載 ${filename}`;
  } catch (error) {
    if (status) status.textContent = `下載失敗：${error.message || error}`;
  } finally {
    if (button) {
      button.disabled = false;
      button.textContent = originalText;
    }
  }
}

async function _cleanupNextflowWork() {
  const btn = document.getElementById("pipeline-clean-nf-work");
  const status = document.getElementById("pipeline-list-status");
  if (!confirm("確定清理閒置的 Nextflow 暫存？\n\n執行中、等待中，以及仍被輸出引用的暫存會保留。\n已清理部分將無法再沿用原本的暫存續跑。")) return;
  if (btn) { btn.disabled = true; btn.textContent = "清理中…"; }
  if (status) status.textContent = "清理 Nextflow 暫存中…";
  try {
    const result = await apiFetch("/dragen/nf-work/cleanup", { method: "POST" });
    const count = Number(result?.deleted_count || 0);
    const size = _fmtBytes(result?.freed_bytes || 0);
    const skipped = Number(result?.skipped_count || 0);
    const failed = Number(result?.failed_count || 0);
    const details = [...(result?.skipped || []), ...(result?.failed || [])]
      .map(item => `${item.path}：${item.reason}`).join("\n");
    if (status) {
      status.textContent = `已清理 ${count} 個項目，約釋放 ${size}；保留 ${skipped}；失敗 ${failed}。${details ? "\n" + details : ""}`;
      status.style.whiteSpace = "pre-line";
    }
  } catch (e) {
    if (status) status.textContent = `清理失敗：${e.message || e}`;
  } finally {
    if (btn) { btn.disabled = false; btn.textContent = "清理 Nextflow 暫存"; }
  }
}

function setupPipelineList() {
  const btn = document.getElementById("btn-pipeline-list");
  const host = document.getElementById("pipeline-list-table");
  const status = document.getElementById("pipeline-list-status");
  const logPanel = document.getElementById("pipeline-list-log-panel");
  if (!btn || !host) return;
  btn.addEventListener("click", async () => {
    showModal("pipeline-list-modal");
    if (status) status.textContent = "";
    if (logPanel) logPanel.hidden = true;
    const search = document.getElementById("pipeline-list-search");
    if (search) search.value = "";
    await _renderPipelineList();
  });
  document.getElementById("pipeline-list-search")?.addEventListener("input", _drawPipelineListRows);
  document.getElementById("pipeline-clean-nf-work")?.addEventListener("click", _cleanupNextflowWork);
  host.addEventListener("click", async ev => {
    const logBtn = ev.target.closest?.(".pipeline-log-view");
    const nextflowLogBtn = ev.target.closest?.(".pipeline-nextflow-log-download");
    const delBtn = ev.target.closest?.(".pipeline-output-delete");
    const sid = (logBtn || nextflowLogBtn || delBtn)?.dataset.sampleId || "";
    if (!sid) return;
    if (nextflowLogBtn) {
      await _downloadPipelineNextflowLog(sid, nextflowLogBtn, status);
      return;
    }
    if (logBtn) {
      const title = document.getElementById("pipeline-list-log-title");
      const log = document.getElementById("pipeline-list-log");
      if (title) title.textContent = `${sid} Log`;
      if (log) log.textContent = "載入中…";
      if (logPanel) logPanel.hidden = false;
      try {
        const data = await apiFetch(`/dragen/outputs/${encodeURIComponent(sid)}/log`);
        if (log) log.textContent = data?.log || "（沒有可用的 NGS-UI 三級分析 Log）";
        if (log) log.scrollTop = 0;
      } catch (e) {
        if (log) log.textContent = `讀取失敗：${e.message || e}`;
      }
      return;
    }
    const pipelineSid = delBtn.dataset.pipelineSampleId || sid;
    if (!confirm(await _pipelineDeleteConfirmText(sid, pipelineSid))) return;
    delBtn.disabled = true;
    if (status) status.textContent = `刪除 ${sid} 中…`;
    try {
      const resp = await fetch(`${API_BASE}/dragen/outputs/${encodeURIComponent(sid)}`, {
        method: "DELETE",
        credentials: "same-origin",
      });
      if (resp.status === 401) { showLoginModal(); throw new Error("尚未登入"); }
      const body = await resp.json().catch(() => ({}));
      if (!resp.ok) throw new Error(body.detail || `${resp.status} ${resp.statusText}`);
      if (status) status.textContent = `已刪除 ${sid}。`;
      if (logPanel) logPanel.hidden = true;
      await _renderPipelineList();
    } catch (e) {
      if (status) status.textContent = `刪除失敗：${e.message || e}`;
      delBtn.disabled = false;
    }
  });
  document.getElementById("pipeline-list-log-close")?.addEventListener("click", () => {
    if (logPanel) logPanel.hidden = true;
  });
}

// Wire it up at boot — sits alongside setupCombobox / setupGeneSearch.
document.addEventListener("DOMContentLoaded", () => {
  setupFileInventory({apiFetch, showModal, icons: {copy: COPY_ICON_SVG}});
  setupAnalysisQueue({
    apiFetch, showModal, hideModal, copyToClipboard,
    secondary: { addRow: _secondaryAddRow, render: _secondaryRenderBatch },
    tertiary: {
      build: _dragenBuildSample, add: _dragenAddSampleToBatch,
      locked: _dragenBatchLocked, render: _dragenRenderBatch,
    },
    notify: (kind, message) => {
      const list = document.getElementById(kind === "secondary" ? "secondary-batch-list" : "dragen-batch-list");
      if (!list) return;
      let note = list.previousElementSibling;
      if (!note?.classList.contains("aq-import-note")) {
        note = document.createElement("p");
        note.className = "aq-import-note muted";
        note.setAttribute("role", "status");
        list.before(note);
      }
      note.textContent = message;
      clearTimeout(note._timer);
      note._timer = setTimeout(() => { note.textContent = ""; }, 8000);
    },
  });
  setupHostSettings();
  try { setupSecondaryButton(); } catch (_e) {}
  try { setupDragenButton(); } catch (_e) {}
  try { setupPipelineList(); } catch (_e) {}
});

document.addEventListener("click", ev => {
  if (!ev.target.closest("#clear-stale-ploidy")) return;
  const staleIds = _stalePloidyFindingIds();
  if (!staleIds.length) return;
  staleIds.forEach(id => delete state.reports.status[id]);
  state.dirty = true;
  renderReportSections();
  renderCnvSvTabBar();
  updateSaveHint();
});
