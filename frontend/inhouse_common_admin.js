// 設定 → 院內常見清單（限管理者）：院內常見清單與不扣分清單（v10.145）。
// GET /api/inhouse-common-lists, POST /api/inhouse-common-lists/{common|keep},
// DELETE /api/inhouse-common-lists/{list}/{variant}.  Cards also have an
// admin-only "+" menu next to 1/2/C/0 that adds to the same lists.  Changes
// apply to the ranking the next time a case is loaded.  Plain DOM; every
// server value goes through textContent.

const API = "/api/inhouse-common-lists";
const HELP = {
  common: "caller 常漏叫、但多數檢體 BAM 都看得到的點位（例如重複序列中的 indel）。比照院內常見：顯示「院內常見」、主畫面隱藏（判讀者標 1/2/C 才顯示）、排序一律扣 8 點，不因 ClinVar P/LP 或 gnomAD 豁免。",
  keep: "確認為真實、在台灣常見的致病變異。即使院內頻率達院內常見門檻，排序也不扣分、主畫面不隱藏。",
};
const ACTION_LABEL = { add: "加入", update: "修改備註", remove: "移出" };

let host = null;
let data = null;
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

async function request(method, url, body) {
  const res = await fetch(url, {
    method, credentials: "same-origin",
    headers: body ? { "Content-Type": "application/json" } : undefined,
    body: body ? JSON.stringify(body) : undefined,
  });
  let out = null;
  try { out = await res.json(); } catch (_) { /* empty */ }
  if (!res.ok) {
    const err = new Error((out && out.detail) || `HTTP ${res.status}`);
    err.status = res.status;
    throw err;
  }
  return out;
}

function fmtDate(value) {
  if (!value) return "";
  const d = new Date(value);
  if (Number.isNaN(d.getTime())) return String(value);
  const pad = (n) => String(n).padStart(2, "0");
  return `${d.getFullYear()}-${pad(d.getMonth() + 1)}-${pad(d.getDate())} ${pad(d.getHours())}:${pad(d.getMinutes())}`;
}

export async function renderInhouseLists(container) {
  host = container;
  host.replaceChildren(el("p", { class: "muted", text: "載入中…" }));
  try {
    data = await request("GET", API);
    draw();
  } catch (err) {
    host.replaceChildren(el("p", { class: "host-settings-error", text: `無法讀取清單：${err.message}` }));
  }
}

async function act(fn, okMessage) {
  if (busy) return;
  busy = true;
  try {
    data = await fn();
    draw(okMessage);
  } catch (err) {
    draw("", err.message);
  } finally {
    busy = false;
  }
}

function listSection(name) {
  const rows = data.lists[name] || [];
  const label = data.labels[name];
  const table = el("table", { class: "host-settings-table ihc-admin-table" },
    el("thead", {}, el("tr", {},
      el("th", { text: "變異" }), el("th", { text: "基因／HGVS" }), el("th", { text: "備註" }),
      el("th", { text: "加入" }), el("th", { text: "" }))));
  const tbody = el("tbody");
  for (const row of rows) {
    tbody.append(el("tr", {},
      el("td", { "data-label": "變異" }, el("code", { text: row.key })),
      el("td", { "data-label": "基因／HGVS", text: [row.gene, String(row.hgvs || "").replace(/^[^:]+:/, "")].filter(Boolean).join(" ") }),
      el("td", { "data-label": "備註", text: row.note || "" }),
      el("td", { "data-label": "加入", class: "host-settings-path",
                 text: `${row.added_by || ""} ${fmtDate(row.added_at)}`.trim() }),
      el("td", { class: "host-settings-actions" },
        el("button", { type: "button", class: "btn btn-ghost", text: "移出",
          onclick: () => {
            if (!confirm(`把 ${row.key} 移出${label}？`)) return;
            act(() => request("DELETE", `${API}/${name}/${encodeURIComponent(row.key)}`), `已移出 ${row.key}`);
          } }))));
  }
  if (!rows.length) tbody.append(el("tr", {}, el("td", { colspan: "5", class: "muted", text: "清單是空的。" })));
  table.append(tbody);

  const idInput = el("input", { type: "text", placeholder: "chr1-12345-A-G", "aria-label": `${label}：變異` });
  const noteInput = el("input", { type: "text", placeholder: "備註（可留白）", "aria-label": `${label}：備註` });
  const add = el("div", { class: "ihc-admin-add" }, idInput, noteInput,
    el("button", { type: "button", class: "btn btn-primary", text: "加入",
      onclick: () => {
        const variant = idInput.value.trim();
        if (!variant) { idInput.focus(); return; }
        act(() => request("POST", `${API}/${name}`, { variant_id: variant, note: noteInput.value }),
            `已加入${label}`);
      } }));
  return el("section", { class: "ihc-admin-section" },
    el("h3", { text: `${label}（${rows.length}）` }),
    el("p", { class: "host-settings-intro", text: HELP[name] }),
    table, add);
}

function draw(message = "", error = "") {
  const history = data.history || [];
  const historyBox = el("ul", { class: "account-admin-audit-list" },
    ...history.map((e) => el("li", {},
      el("span", { class: "muted", text: fmtDate(e.at) }), " ",
      el("b", { text: e.by || "" }), " ",
      `${ACTION_LABEL[e.action] || e.action}${data.labels[e.list] || e.list}`,
      e.moved_from ? `（由${data.labels[e.moved_from] || e.moved_from}移入）` : "", " ",
      el("code", { text: e.key || "" }),
      e.note ? el("span", { class: "muted", text: ` ${e.note}` }) : null)));
  host.replaceChildren(...[
    el("p", { class: "host-settings-intro" },
      "兩份清單只影響 SNV/Indel 的排序與主畫面隱藏，不改變 ACMG 分類與 tier；修改後重新載入個案才會生效。",
      "變異以最短表示法比對（同一個 indel 不同寫法視為相同）。卡片 1／2／C／0 旁的「+」也可加入。"),
    message ? el("p", { class: "host-settings-ok", text: message }) : null,
    error ? el("p", { class: "host-settings-error", text: error }) : null,
    listSection("common"),
    listSection("keep"),
    el("details", { class: "account-admin-audit" },
      el("summary", { text: "修改紀錄" }),
      history.length ? historyBox : el("p", { class: "muted", text: "還沒有紀錄。" })),
  ].filter(Boolean));
}
