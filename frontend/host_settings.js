// 設定：各主機的平台 reference 與 Nextflow 工作目錄（data/host_settings.json）。
// GET/PUT /api/host/settings, POST /api/host/settings/check.  Saving applies
// at once on every host (no service restart); a running job keeps the paths it
// started with.  Plain DOM; every server value goes through textContent.

import { renderAccounts } from "./account_admin.js";
import { renderInhouseLists } from "./inhouse_common_admin.js";

const API = "/api/host/settings";
let view = null;      // last GET/PUT result
let rows = [];        // editable copy of view.hosts
let modal = null;
let busy = false;

function el(tag, attrs = {}, ...children) {
  const node = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (k === "class") node.className = v;
    else if (k === "text") node.textContent = v;
    else if (k.startsWith("on")) node.addEventListener(k.slice(2), v);
    else if (v !== false && v != null) node.setAttribute(k, v === true ? "" : v);
  }
  for (const child of children) {
    if (child == null || child === false) continue;
    node.append(child instanceof Node ? child : document.createTextNode(String(child)));
  }
  return node;
}

function buildModal() {
  modal = el("div", { id: "host-settings-modal", class: "modal hidden", role: "dialog",
                      "aria-modal": "true", "aria-labelledby": "host-settings-title" });
  modal.append(el("div", { class: "modal-card host-settings-card" },
    el("div", { class: "host-settings-head" },
      el("h2", { id: "host-settings-title", text: "設定" }),
      el("button", { type: "button", class: "btn btn-ghost", text: "關閉", onclick: close })),
    el("div", { class: "host-settings-tabs", role: "tablist" },
      el("button", { type: "button", class: "host-settings-tab active", role: "tab", "data-tab": "hosts",
                     text: "各主機路徑", onclick: () => showTab("hosts") }),
      el("button", { type: "button", class: "host-settings-tab", role: "tab", "data-tab": "accounts",
                     text: "帳號管理", onclick: () => showTab("accounts") }),
      el("button", { type: "button", class: "host-settings-tab", role: "tab", "data-tab": "inhouse-lists",
                     text: "院內常見清單", onclick: () => showTab("inhouse-lists") })),
    el("div", { id: "host-settings-body", "data-panel": "hosts" }),
    el("div", { id: "account-admin-body", "data-panel": "accounts", hidden: true }),
    el("div", { id: "inhouse-lists-body", "data-panel": "inhouse-lists", hidden: true })));
  modal.addEventListener("click", (ev) => { if (window.NgsModalBackdrop?.isClick(ev, modal)) close(); });
  document.addEventListener("keydown", (ev) => {
    if (ev.key === "Escape" && modal && !modal.classList.contains("hidden")) close();
  });
  document.body.append(modal);
}

function showTab(name) {
  modal.querySelectorAll(".host-settings-tab").forEach((b) => {
    const on = b.dataset.tab === name;
    b.classList.toggle("active", on);
    b.setAttribute("aria-selected", on ? "true" : "false");
  });
  modal.querySelectorAll("[data-panel]").forEach((p) => { p.hidden = p.dataset.panel !== name; });
  if (name === "accounts") renderAccounts(document.getElementById("account-admin-body"));
  if (name === "inhouse-lists") renderInhouseLists(document.getElementById("inhouse-lists-body"));
}

function close() {
  if (modal) modal.classList.add("hidden");
}

async function request(method, url, body) {
  const res = await fetch(url, {
    method, credentials: "same-origin",
    headers: body ? { "Content-Type": "application/json" } : undefined,
    body: body ? JSON.stringify(body) : undefined,
  });
  let data = null;
  try { data = await res.json(); } catch (_) { /* empty */ }
  if (!res.ok) {
    const err = new Error((data && data.detail) || `HTTP ${res.status}`);
    err.status = res.status;
    throw err;
  }
  return data;
}

export async function openHostSettings() {
  if (!modal) buildModal();
  modal.classList.remove("hidden");
  showTab("hosts");
  const body = document.getElementById("host-settings-body");
  body.replaceChildren(el("p", { class: "muted", text: "載入中…" }));
  try {
    setView(await request("GET", API));
  } catch (err) {
    body.replaceChildren(el("p", { class: "host-settings-error", text: `無法讀取設定：${err.message}` }));
  }
}

function setView(data, message = "") {
  view = data;
  rows = data.hosts.map((h) => ({ ...h }));
  render(message);
}

function render(message = "", error = "") {
  const body = document.getElementById("host-settings-body");
  const current = view.current;
  const parts = [];
  parts.push(el("p", { class: "host-settings-intro" },
    "這台主機是 ", el("b", { text: current }), `（機器名稱 ${view.machine}）。`,
    "每台主機只要設定兩個路徑：平台 reference（其下的 ngs_ui/ 放平台資料庫、容器與 PRS 資源）",
    "與 Nextflow 工作目錄（建議本機磁碟）。儲存後各主機立即使用新路徑，不需重啟服務；",
    "已在執行的工作沿用開始時的路徑。"));
  parts.push(...runningSection(view.running));
  const overrides = Object.entries(view.env_overrides || {});
  if (overrides.length) {
    parts.push(el("p", { class: "host-settings-warn" },
      "這台主機的服務設定（hosts/*.env）有 ",
      overrides.map(([k, v]) => `${k}=${v}`).join("、"),
      "，會蓋過下面的設定。要改由這裡設定，請從 env 檔刪除該行並重啟服務一次。"));
  }
  const table = el("table", { class: "host-settings-table" },
    el("thead", {}, el("tr", {},
      el("th", { text: "主機" }), el("th", { text: "機器名稱" }),
      el("th", { text: "平台 reference" }), el("th", { text: "Nextflow 工作目錄" }), el("th", {}))));
  const tbody = el("tbody");
  rows.forEach((row, index) => {
    const isCurrent = row.name === current && row.current;
    const input = (field, placeholder, readonly = false) => el("input", {
      type: "text", value: row[field] || "", placeholder, readonly: readonly || false,
      "aria-label": field,
      oninput: (ev) => { row[field] = ev.target.value; },
    });
    tbody.append(el("tr", { class: isCurrent ? "host-settings-current" : "" },
      el("td", {}, row.isNew ? input("name", "例：b200") : el("span", { text: row.name }),
        isCurrent ? el("span", { class: "host-settings-badge", text: "這台" }) : null),
      el("td", { "data-label": "機器名稱" }, input("machine", "hostname（選填）")),
      el("td", { "data-label": "平台 reference" }, input("ref_dir", "/home/pipeline/reference/hg38")),
      el("td", { "data-label": "Nextflow 工作目錄" }, input("nf_work_root", "/…/nf_work")),
      el("td", { class: "host-settings-actions" },
        isCurrent ? el("button", { type: "button", class: "btn btn-ghost", text: "檢查",
                                   onclick: () => runCheck(row) }) : null,
        isCurrent ? null : el("button", { type: "button", class: "btn btn-ghost", text: "移除",
                                          onclick: () => { rows.splice(index, 1); render(); } }))));
  });
  table.append(tbody);
  parts.push(table);
  parts.push(el("div", { class: "host-settings-row" },
    el("button", { type: "button", class: "btn btn-ghost", text: "＋ 新增主機",
                   onclick: () => { rows.push({ name: "", machine: "", ref_dir: "", nf_work_root: "", isNew: true }); render(); } }),
    el("span", { class: "muted", text: "機器名稱填該主機的 hostname，服務沒有指定 NGS_UI_HOST 時用它認出自己。" })));
  parts.push(el("div", { id: "host-settings-check" }));
  const eff = view.effective || {};
  parts.push(el("p", { class: "muted host-settings-effective" },
    `這台目前使用：reference ${eff.ref_dir}；資料庫 ${eff.biotools_dir}；Nextflow 工作目錄 ${eff.nf_work_root}`));
  if (error) parts.push(el("pre", { class: "host-settings-error", text: error }));
  if (message) parts.push(el("p", { class: "host-settings-ok", text: message }));
  parts.push(el("div", { class: "modal-actions" },
    el("button", { type: "button", class: "btn btn-ghost", text: "還原", onclick: () => setView(view) }),
    el("button", { type: "button", class: "btn", id: "host-settings-save", text: "儲存", onclick: save })));
  const history = view.history || [];
  if (history.length) {
    const list = el("table", { class: "host-settings-history" },
      el("thead", {}, el("tr", {}, ...["時間", "使用者", "主機", "項目", "原本", "改為"].map((t) => el("th", { text: t })))));
    const hb = el("tbody");
    for (const h of history) {
      hb.append(el("tr", {}, ...[h.time, h.user, h.host, fieldLabel(h.field), h.old, h.new]
        .map((t) => el("td", { text: t || "" }))));
    }
    list.append(hb);
    parts.push(el("details", { class: "host-settings-history-box" },
      el("summary", { text: `修改紀錄（${history.length}）` }), list));
  }
  parts.push(el("p", { class: "muted host-settings-path", text: `設定檔：${view.settings_path}` }));
  body.replaceChildren(...parts);
}

function ago(seconds) {
  if (!seconds) return "—";
  const diff = Math.max(0, Math.round(Date.now() / 1000 - Number(seconds)));
  if (diff < 90) return `${diff} 秒前`;
  if (diff < 5400) return `${Math.round(diff / 60)} 分鐘前`;
  return `${Math.round(diff / 3600)} 小時前`;
}

// Which hosts serve now (data/active_host.json), their code version and
// warnings such as different versions after a git pull.
function runningSection(running) {
  if (!running) return [];
  const out = [el("h3", { class: "host-settings-subtitle", text: "服務狀態" })];
  if (running.error) {
    out.push(el("p", { class: "host-settings-error", text: `無法讀取服務狀態：${running.error}` }));
    return out;
  }
  const table = el("table", { class: "host-settings-table host-settings-running" },
    el("thead", {}, el("tr", {}, ...["主機", "機器名稱", "狀態", "心跳", "程式版本"].map((t) => el("th", { text: t })))));
  const tbody = el("tbody");
  for (const h of running.hosts || []) {
    const state = h.serving ? "服務中" : (h.released ? "已停止" : "沒有心跳");
    tbody.append(el("tr", { class: h.this_host ? "host-settings-current" : "" },
      el("td", {}, el("span", { text: h.host }),
        h.this_host ? el("span", { class: "host-settings-badge", text: "這台" }) : null),
      el("td", { "data-label": "機器名稱", text: h.machine || "" }),
      el("td", { "data-label": "狀態", class: h.serving ? "host-state-on" : "host-state-off", text: state }),
      el("td", { "data-label": "心跳", text: ago(h.heartbeat) }),
      el("td", { "data-label": "程式版本" }, el("code", { text: (h.version || "?").slice(0, 8) }))));
  }
  table.append(tbody);
  out.push(table);
  for (const w of running.warnings || []) out.push(el("p", { class: "host-settings-warn", text: w }));
  if (running.offline) {
    out.push(el("p", { class: "muted", text: "這台沒有對外網路（NGS_UI_OFFLINE=1）：更新 LitVar2、更新 HPO 請到有網路的主機操作。" }));
  }
  out.push(el("h3", { class: "host-settings-subtitle", text: "各主機路徑" }));
  return out;
}

function fieldLabel(field) {
  return { ref_dir: "平台 reference", nf_work_root: "Nextflow 工作目錄", machine: "機器名稱",
           remove: "移除主機", register: "啟動時登錄" }[field] || field;
}

async function runCheck(row) {
  const box = document.getElementById("host-settings-check");
  box.replaceChildren(el("p", { class: "muted", text: "檢查中…" }));
  try {
    const result = await request("POST", `${API}/check`,
      { name: row.name, ref_dir: row.ref_dir, nf_work_root: row.nf_work_root });
    if (!result.verified) {
      box.replaceChildren(el("p", { class: "muted", text: result.note || "無法在這台檢查" }));
      return;
    }
    const icon = { ok: "✔", warn: "△", missing: "✘" };
    const list = el("ul", { class: "host-settings-check-list" });
    for (const item of result.items) {
      list.append(el("li", { class: `host-check-${item.status}` },
        el("span", { class: "host-check-icon", text: icon[item.status] || "?" }),
        el("span", { text: item.label }),
        el("code", { text: item.path }),
        item.note ? el("span", { class: "muted", text: item.note }) : null));
    }
    box.replaceChildren(
      el("p", { class: result.ok ? "host-settings-ok" : "host-settings-error",
                text: result.ok ? "必要項目都在（△ 為建議項目）。" : "有必要項目缺少（✘），先處理再儲存。" }),
      list);
  } catch (err) {
    box.replaceChildren(el("p", { class: "host-settings-error", text: `檢查失敗：${err.message}` }));
  }
}

async function save() {
  if (busy) return;
  busy = true;
  const button = document.getElementById("host-settings-save");
  if (button) button.disabled = true;
  try {
    const hosts = rows.map((r) => ({ name: (r.name || "").trim(), machine: (r.machine || "").trim(),
                                     ref_dir: (r.ref_dir || "").trim(), nf_work_root: (r.nf_work_root || "").trim() }));
    const data = await request("PUT", API, { revision: view.revision, hosts });
    setView(data, `已儲存（${new Date().toLocaleTimeString()}），立即生效。`);
  } catch (err) {
    if (err.status === 409) {
      // Someone else saved first: show their version; the edits here are dropped.
      try { setView(await request("GET", API)); } catch (_) { /* keep the old view */ }
      render("", `${err.message}。已載入最新設定，請重新修改後再儲存。`);
    } else {
      render("", err.message);
    }
  } finally {
    busy = false;
  }
}

export function setupHostSettings() {
  const button = document.getElementById("btn-host-settings");
  if (button) button.addEventListener("click", openHostSettings);
}
