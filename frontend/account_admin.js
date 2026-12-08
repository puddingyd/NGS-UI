// 設定 → 帳號管理（限管理者）：權限（管理者／使用者）、停用／啟用、重設密碼、刪除帳號。
// GET/PUT/DELETE /api/admin/users, POST /api/admin/users/{id}/password, GET /api/admin/audit.
// The backend refuses changes to your own account and removing the last active
// administrator; those buttons are disabled here as well.  Plain DOM; every
// server value goes through textContent.

const API = "/api/admin";
const ROLE_LABEL = { admin: "管理者", user: "使用者" };
const AUDIT_LABEL = {
  user_update: "修改帳號",
  user_password_reset: "重設密碼",
  user_delete: "刪除帳號",
  case_delete: "刪除個案（個案清單）",
  tertiary_output_delete: "刪除三級分析輸出",
};

let host = null;       // container element
let data = null;       // last GET /users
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

export async function renderAccounts(container) {
  host = container;
  host.replaceChildren(el("p", { class: "muted", text: "載入中…" }));
  try {
    data = await request("GET", `${API}/users`);
    draw();
  } catch (err) {
    host.replaceChildren(el("p", { class: "host-settings-error", text: `無法讀取帳號：${err.message}` }));
  }
}

async function act(fn, okMessage) {
  if (busy) return;
  busy = true;
  try {
    await fn();
    data = await request("GET", `${API}/users`);
    draw(okMessage);
  } catch (err) {
    draw("", err.message);
  } finally {
    busy = false;
  }
}

function draw(message = "", error = "") {
  const me = data.me;
  const activeAdmins = data.users.filter((u) => u.role === "admin" && !u.disabled).length;
  const table = el("table", { class: "host-settings-table account-admin-table" },
    el("thead", {}, el("tr", {},
      el("th", { text: "帳號" }), el("th", { text: "姓名" }), el("th", { text: "建立時間" }),
      el("th", { text: "權限" }), el("th", { text: "狀態" }), el("th", { text: "" }))));
  const tbody = el("tbody");
  for (const user of data.users) {
    const self = user.id === me;
    // The last active admin cannot lose the role, be disabled or deleted.
    const lastAdmin = user.role === "admin" && !user.disabled && activeAdmins <= 1;
    const locked = self || lastAdmin;
    const lockNote = self ? "不能修改自己的帳號" : (lastAdmin ? "至少要保留一位管理者" : "");
    const role = el("select", { "aria-label": `${user.username} 的權限`, disabled: locked, title: lockNote || false,
      onchange: (ev) => {
        const next = ev.target.value;
        act(() => request("PUT", `${API}/users/${user.id}`, { role: next }),
            `已將 ${user.username} 設為${ROLE_LABEL[next]}`);
      } },
      ...data.roles.map((r) => el("option", { value: r, text: ROLE_LABEL[r] || r, selected: r === user.role })));
    const toggle = el("button", { type: "button", class: "btn btn-ghost", disabled: locked, title: lockNote || false,
      text: user.disabled ? "啟用" : "停用",
      onclick: () => act(() => request("PUT", `${API}/users/${user.id}`, { disabled: !user.disabled }),
        `已${user.disabled ? "啟用" : "停用"} ${user.username}`) });
    const pwBox = el("span", { class: "account-admin-password", hidden: true });
    const pwInput = el("input", { type: "password", placeholder: "新密碼", autocomplete: "new-password",
      "aria-label": `${user.username} 的新密碼` });
    pwBox.append(pwInput,
      el("button", { type: "button", class: "btn btn-primary", text: "確認",
        onclick: () => {
          const password = pwInput.value;
          if (!password) { pwInput.focus(); return; }
          act(() => request("POST", `${API}/users/${user.id}/password`, { password }),
              `已重設 ${user.username} 的密碼`);
        } }),
      el("button", { type: "button", class: "btn btn-ghost", text: "取消",
        onclick: () => { pwBox.hidden = true; pwInput.value = ""; } }));
    const resetBtn = el("button", { type: "button", class: "btn btn-ghost", text: "重設密碼",
      onclick: () => { pwBox.hidden = false; pwInput.focus(); } });
    const delBtn = el("button", { type: "button", class: "btn btn-danger", text: "刪除",
      disabled: locked, title: lockNote || false,
      onclick: () => {
        const label = user.display_name ? `${user.username}（${user.display_name}）` : user.username;
        if (!confirm(`確定要刪除帳號 ${label}？刪除後無法復原，這個帳號將無法登入。`)) return;
        act(() => request("DELETE", `${API}/users/${user.id}`), `已刪除 ${user.username}`);
      } });
    tbody.append(el("tr", { class: self ? "host-settings-current" : "" },
      el("td", {}, el("span", { text: user.username }),
        self ? el("span", { class: "host-settings-badge", text: "你" }) : null),
      el("td", { text: user.display_name || "" }),
      el("td", { class: "host-settings-path", text: fmtDate(user.created_at) }),
      el("td", {}, role),
      el("td", { class: user.disabled ? "account-admin-disabled" : "", text: user.disabled ? "已停用" : "啟用中" }),
      el("td", { class: "host-settings-actions" },
        el("div", { class: "account-admin-actions" }, toggle, resetBtn, delBtn, pwBox))));
  }
  table.append(tbody);
  const auditBox = el("div", { class: "account-admin-audit-body" });
  const audit = el("details", { class: "account-admin-audit",
    ontoggle: (ev) => { if (ev.target.open) loadAudit(auditBox); } },
    el("summary", { text: "管理紀錄（帳號與刪除個案）" }), auditBox);
  host.replaceChildren(...[
    el("p", { class: "host-settings-intro" },
      "管理者可以刪除個案（個案清單與三級分析清單）、清理 Nextflow 暫存、更新 HPO／LitVar2、",
      "管理分類、採用 OMIM 擷取、修改主機設定與管理帳號；使用者看不到這些按鈕。",
      "自行註冊的帳號預設為使用者。修改權限或停用後立即生效。"),
    message ? el("p", { class: "host-settings-ok", text: message }) : null,
    error ? el("p", { class: "host-settings-error", text: error }) : null,
    table,
    audit].filter(Boolean));
}

async function loadAudit(box) {
  box.replaceChildren(el("p", { class: "muted", text: "載入中…" }));
  try {
    const { entries } = await request("GET", `${API}/audit?limit=100`);
    if (!entries.length) { box.replaceChildren(el("p", { class: "muted", text: "還沒有紀錄。" })); return; }
    const list = el("ul", { class: "account-admin-audit-list" });
    for (const e of entries) {
      const detail = { ...e };
      for (const k of ["at", "action", "by"]) delete detail[k];
      const target = detail.user || detail.sample || "";
      delete detail.user; delete detail.sample;
      const extra = Object.keys(detail).length ? JSON.stringify(detail) : "";
      list.append(el("li", {},
        el("span", { class: "muted", text: fmtDate(e.at) }), " ",
        el("b", { text: e.by || "" }), " ",
        AUDIT_LABEL[e.action] || e.action, " ",
        el("code", { text: target }),
        extra ? el("span", { class: "muted", text: ` ${extra}` }) : null));
    }
    box.replaceChildren(list);
  } catch (err) {
    box.replaceChildren(el("p", { class: "host-settings-error", text: `無法讀取紀錄：${err.message}` }));
  }
}
