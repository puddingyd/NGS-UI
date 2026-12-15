// 待分析清單（二級／三級）與刪除重複二級。
// The lists come from GET /api/analysis-queue (services/analysis_queue.py);
// this module only filters, renders and hands checked rows to the batch
// helpers in app.js.
const esc = value => String(value ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));

const TIME_LABELS = {
  bam: 'BAM', vcf: '二級 VCF', gcnv: 'gCNV', tertiary_snv: '三級 SNV', tertiary_cnv: '三級 CNV', folder: '資料夾',
};

export function timeLines(times, keys) {
  return keys.filter(k => times && times[k]).map(k => `${TIME_LABELS[k] || k} ${times[k]}`);
}

// 二級清單的勾選篩選：檢體類別（研究 YYW／自費 YYWE）與原因。
export const SAMPLE_TYPES = [
  {key: 'research', label: '研究', title: 'YYW 開頭（研究檢體）'},
  {key: 'selfpay', label: '自費', title: 'YYWE 開頭（自費檢體）'},
];

export const SECONDARY_REASONS = [
  {key: 'no_secondary', label: '未跑二級', reason: '有 FASTQ，還沒有二級結果'},
  {key: 'incomplete', label: '未完成', reason: '二級沒有完成（沒有 SNV VCF）'},
  {key: 'before_fix', label: '修正前', reason: '二級早於 alt-aware 修正'},
  {key: 'no_gcnv', label: '無 gCNV', reason: '二級沒有 gCNV'},
  {key: 'gcnv_old', label: 'gCNV 舊', reason: 'gCNV 早於 BAM'},
];

export function sampleType(sampleId) {
  const m = /^\d{2}(WE?)\d/i.exec(String(sampleId || ''));
  if (!m) return '';
  return m[1].toUpperCase() === 'WE' ? 'selfpay' : 'research';
}

export function reasonKey(reason) {
  return SECONDARY_REASONS.find(r => r.reason === reason)?.key || '';
}

// types / reasons: Set of keys to keep; null = no filter. Rows whose type or
// reason is not in the known list are kept (so a new backend reason is never
// silently hidden).
export function filterRows(rows, {query = '', hideRunning = false, types = null, reasons = null} = {}) {
  const q = String(query).trim().toLowerCase();
  return (rows || []).filter(row => {
    if (hideRunning && row.running) return false;
    if (types) { const t = sampleType(row.sample_id); if (t && !types.has(t)) return false; }
    if (reasons) { const r = reasonKey(row.reason); if (r && !reasons.has(r)) return false; }
    if (!q) return true;
    return [row.sample_id, row.ui_sample_id, row.reason, row.batch, row.fastq_run, row.fastq?.run, row.reagent]
      .some(v => String(v || '').toLowerCase().includes(q));
  });
}

// 每個勾選項旁的數字：套用其他篩選（搜尋、隱藏分析中、另一組勾選）之後，
// 屬於該項的檢體數。同一組內的勾選不影響自己這組的數字，所以取消勾選的項目
// 仍看得到勾回來會多出幾個。
export function filterCounts(rows, {query = '', hideRunning = false, types = null, reasons = null} = {}) {
  const byType = filterRows(rows, {query, hideRunning, reasons});
  const byReason = filterRows(rows, {query, hideRunning, types});
  const tally = (list, keyOf) => list.reduce((acc, row) => {
    const k = keyOf(row); if (k) acc[k] = (acc[k] || 0) + 1; return acc;
  }, {});
  return {types: tally(byType, r => sampleType(r.sample_id)), reasons: tally(byReason, r => reasonKey(r.reason))};
}

export function canImport(kind, row) {
  if (!row || row.running) return false;
  return kind === 'secondary' ? !!(row.fastq && row.fastq.fastq_1) : !!(row.vcf && row.vcf.path);
}

export function renderQueueRows(kind, rows, checked) {
  if (!rows.length) return `<tr><td colspan="5" class="muted">沒有待分析的檢體</td></tr>`;
  return rows.map(row => {
    const ok = canImport(kind, row);
    const key = row.sample_id;
    const source = kind === 'secondary'
      ? (row.fastq ? `${esc(row.fastq.run || '')}` : '<span class="muted">沒有 FASTQ</span>')
      : `${esc(row.batch || '')}<div class="muted aq-sub">→ ${esc(row.ui_sample_id || '')}</div>`;
    const keys = kind === 'secondary' ? ['bam', 'vcf', 'gcnv'] : ['vcf', 'gcnv', 'tertiary_snv', 'tertiary_cnv'];
    const times = timeLines(row.times, keys).map(esc).join('<br>');
    const running = row.running ? ' <span class="aq-running">分析中</span>' : '';
    const reagent = row.reagent === 'new' ? '新試劑' : row.reagent === 'old' ? '舊試劑' : '';
    return `<tr class="${row.running ? 'aq-row-running' : ''}">`
      + `<td class="aq-check"><input type="checkbox" data-key="${esc(key)}" ${ok ? '' : 'disabled'} ${ok && checked.has(key) ? 'checked' : ''} aria-label="選取 ${esc(key)}"></td>`
      + `<th scope="row">${esc(key)}${running}${reagent ? `<div class="muted aq-sub">${reagent}</div>` : ''}</th>`
      + `<td>${esc(row.reason)}</td><td>${source}</td><td class="aq-times">${times}</td></tr>`;
  }).join('');
}

export function filterDuplicates(groups, query = '') {
  const q = String(query).trim().toLowerCase();
  if (!q) return groups || [];
  return (groups || []).filter(g => String(g.sample_id).toLowerCase().includes(q)
    || (g.folders || []).some(f => String(f.batch || '').toLowerCase().includes(q)));
}

export function renderDuplicateRows(groups, checked) {
  if (!groups.length) return `<tr><td colspan="5" class="muted">沒有重複的二級資料夾</td></tr>`;
  return groups.map(group => (group.folders || []).map((folder, i) => {
    const locked = (folder.used_by || []).length > 0;
    const tertiary = locked
      ? `<span class="aq-locked">三級使用中：${esc(folder.used_by.join('、'))}</span>`
      : '';
    const latest = folder.latest ? ' <span class="aq-latest">最新</span>' : '';
    const times = timeLines(folder.times, ['bam', 'vcf', 'gcnv', 'folder']).map(esc).join('<br>');
    const head = i === 0 ? `<th scope="rowgroup" rowspan="${group.folders.length}">${esc(group.sample_id)}</th>` : '';
    return `<tr class="${i === 0 ? 'aq-group-start' : ''}">`
      + `<td class="aq-check"><input type="checkbox" data-path="${esc(folder.path)}" data-sample="${esc(group.sample_id)}" ${locked ? 'disabled' : ''} ${!locked && checked.has(folder.path) ? 'checked' : ''} aria-label="刪除 ${esc(folder.path)}"></td>`
      + head
      + `<td><code class="aq-path">${esc(folder.path)}</code>${latest}</td><td class="aq-times">${times}</td><td>${tertiary}</td></tr>`;
  }).join('')).join('');
}

// Folders checked for one sample must leave at least one folder behind.
export function deleteProblem(groups, paths) {
  const chosen = new Set(paths);
  for (const group of groups || []) {
    const folders = group.folders || [];
    const n = folders.filter(f => chosen.has(f.path)).length;
    if (n && n >= folders.length) return `${group.sample_id} 的二級資料夾不能全部刪除`;
  }
  return '';
}

export function setupAnalysisQueue(deps) {
  const {apiFetch, showModal, hideModal, copyToClipboard, secondary, tertiary} = deps;
  const modal = document.getElementById('analysis-queue-modal');
  if (!modal) return;
  const $ = id => document.getElementById(id);
  const state = {
    kind: 'secondary', data: null, checked: new Set(), loading: 0, dupChecked: new Set(),
    types: new Set(SAMPLE_TYPES.map(t => t.key)), reasons: new Set(SECONDARY_REASONS.map(r => r.key)),
  };

  const post = (path, body) => apiFetch(path, {
    method: 'POST',
    headers: {'Accept': 'application/json', 'Content-Type': 'application/json'},
    body: JSON.stringify(body || {}),
  });

  const visible = () => filterRows(state.data?.[state.kind] || [], {
    query: $('analysis-queue-search')?.value, hideRunning: $('analysis-queue-hide-running')?.checked,
    ...(state.kind === 'secondary' ? {types: state.types, reasons: state.reasons} : {}),
  });

  // 勾選篩選（只有二級）：每項後面是套用其他篩選後該類別的檢體數。
  function renderFilters() {
    const box = $('analysis-queue-filters');
    if (!box) return;
    box.hidden = state.kind !== 'secondary';
    if (box.hidden) { box.innerHTML = ''; return; }
    const counts = filterCounts(state.data?.secondary || [], {
      query: $('analysis-queue-search')?.value, hideRunning: $('analysis-queue-hide-running')?.checked,
      types: state.types, reasons: state.reasons,
    });
    const chip = (group, item, n, on) => `<label class="filter-toggle aq-filter" title="${esc(item.title || item.reason)}">`
      + `<input type="checkbox" data-filter="${group}" value="${item.key}" ${on ? 'checked' : ''}>`
      + `<span>${esc(item.label)} <span class="muted">${n}</span></span></label>`;
    box.innerHTML = SAMPLE_TYPES.map(t => chip('types', t, counts.types[t.key] || 0, state.types.has(t.key))).join('')
      + '<span class="aq-filter-sep" aria-hidden="true"></span>'
      + SECONDARY_REASONS.map(r => chip('reasons', r, counts.reasons[r.key] || 0, state.reasons.has(r.key))).join('');
  }

  function meta() {
    const d = state.data;
    if (!d) return '';
    const bits = [`更新 ${d.updated_at || '—'}`];
    if (d.refreshing) bits.push('背景更新中…');
    return bits.join(' · ');
  }

  function syncButtons() {
    const rows = visible().filter(r => canImport(state.kind, r));
    const picked = rows.filter(r => state.checked.has(r.sample_id)).length;
    $('analysis-queue-import').disabled = picked === 0;
    const all = $('analysis-queue-all');
    all.checked = rows.length > 0 && picked === rows.length;
    all.indeterminate = picked > 0 && picked < rows.length;
    const total = (state.data?.[state.kind] || []).length;
    $('analysis-queue-status').textContent = `共 ${total} 個${picked ? `，已勾選 ${picked} 個` : ''}`;
  }

  function render() {
    const kind = state.kind;
    $('analysis-queue-title').textContent = kind === 'secondary' ? '待分析清單：二級' : '待分析清單：三級';
    $('analysis-queue-col-source').textContent = kind === 'secondary' ? 'FASTQ 批次' : '二級批次 → 三級 ID';
    $('analysis-queue-note').textContent = kind === 'secondary'
      ? `YYW／YYWE 檢體（不含 T）：有 FASTQ 還沒跑二級，或二級要重跑（${state.data?.since || '2026-11-30'} alt-aware 修正前、沒有 gCNV、gCNV 早於 BAM）。帶入的是最新一次 FASTQ。`
      : 'YYW／YYWE 檢體（不含 T）：二級已是新版、但還沒跑三級，或三級早於二級。二級還要重跑的檢體列在二級清單。';
    $('analysis-queue-meta').textContent = meta();
    renderFilters();
    $('analysis-queue-rows').innerHTML = renderQueueRows(kind, visible(), state.checked);
    syncButtons();
  }

  async function load({refresh = false} = {}) {
    const token = ++state.loading;
    $('analysis-queue-meta').textContent = refresh ? '更新中…（可能需要一兩分鐘）' : '載入中…';
    try {
      const data = refresh ? await post('/analysis-queue/refresh') : await apiFetch('/analysis-queue');
      if (token !== state.loading) return;
      state.data = data;
      render();
      if (data?.refreshing) setTimeout(() => { if (!modal.classList.contains('hidden') && token === state.loading) load(); }, 10000);
    } catch (err) {
      if (token === state.loading) $('analysis-queue-meta').textContent = `讀取失敗：${err.message || err}`;
    }
  }

  function open(kind) {
    state.kind = kind;
    state.checked = new Set();
    $('analysis-queue-search').value = '';
    showModal('analysis-queue-modal');
    if (state.data) render();
    load();
  }

  function importChecked() {
    const rows = visible().filter(r => canImport(state.kind, r) && state.checked.has(r.sample_id));
    if (!rows.length) return;
    let added = 0; let skipped = 0;
    if (state.kind === 'secondary') {
      for (const row of rows) {
        if (secondary.addRow({...row.fastq, seq_type: 'WES'})) added += 1; else skipped += 1;
      }
      secondary.render();
    } else {
      if (tertiary.locked()) { alert('三級分析執行中，請等這批完成後再修改批次清單。'); return; }
      for (const row of rows) {
        const sample = tertiary.build('inhouse', row.vcf, row.ui_sample_id);
        sample.seq_type = 'WES';
        const result = tertiary.add(sample);
        if (result === 'mode-mismatch') {
          alert('批次清單裡是 DRAGEN 檢體；請先清空批次再帶入 in-house 檢體。');
          break;
        }
        if (result === 'added') added += 1; else skipped += 1;
      }
      tertiary.render();
    }
    hideModal('analysis-queue-modal');
    const msg = `已帶入 ${added} 個檢體${skipped ? `（${skipped} 個已在批次清單或類型不符，略過）` : ''}`;
    deps.notify?.(state.kind, msg);
  }

  $('secondary-queue-btn')?.addEventListener('click', () => open('secondary'));
  $('dragen-queue-btn')?.addEventListener('click', () => open('tertiary'));
  $('analysis-queue-search')?.addEventListener('input', render);
  $('analysis-queue-hide-running')?.addEventListener('change', render);
  $('analysis-queue-filters')?.addEventListener('change', ev => {
    const box = ev.target.closest('input[data-filter]');
    if (!box) return;
    const set = state[box.dataset.filter];
    if (box.checked) set.add(box.value); else set.delete(box.value);
    render();
  });
  $('analysis-queue-refresh')?.addEventListener('click', () => load({refresh: true}));
  $('analysis-queue-import')?.addEventListener('click', importChecked);
  $('analysis-queue-all')?.addEventListener('change', ev => {
    for (const row of visible().filter(r => canImport(state.kind, r))) {
      if (ev.target.checked) state.checked.add(row.sample_id); else state.checked.delete(row.sample_id);
    }
    render();
  });
  $('analysis-queue-rows')?.addEventListener('change', ev => {
    const box = ev.target.closest('input[data-key]');
    if (!box) return;
    if (box.checked) state.checked.add(box.dataset.key); else state.checked.delete(box.dataset.key);
    syncButtons();
  });

  // ── 刪除重複二級 ──
  const dupVisible = () => filterDuplicates(state.data?.duplicates || [], $('secondary-dupes-search')?.value);

  function renderDupes() {
    const groups = dupVisible();
    $('secondary-dupes-rows').innerHTML = renderDuplicateRows(groups, state.dupChecked);
    $('secondary-dupes-meta').textContent = state.data ? `${(state.data.duplicates || []).length} 個檢體 · ${meta()}` : '';
    const paths = [...state.dupChecked];
    const problem = deleteProblem(state.data?.duplicates, paths);
    $('secondary-dupes-command').disabled = !paths.length || !!problem;
    $('secondary-dupes-status').textContent = problem || (paths.length ? `已勾選 ${paths.length} 個資料夾` : '');
  }

  async function loadDupes({refresh = false} = {}) {
    const token = ++state.loading;
    $('secondary-dupes-meta').textContent = refresh ? '更新中…（可能需要一兩分鐘）' : '載入中…';
    try {
      const data = refresh ? await post('/analysis-queue/refresh') : await apiFetch('/analysis-queue');
      if (token !== state.loading) return;
      state.data = data;
      const known = new Set((data.duplicates || []).flatMap(g => g.folders.filter(f => !(f.used_by || []).length).map(f => f.path)));
      state.dupChecked = new Set([...state.dupChecked].filter(p => known.has(p)));
      renderDupes();
    } catch (err) {
      if (token === state.loading) $('secondary-dupes-meta').textContent = `讀取失敗：${err.message || err}`;
    }
  }

  $('file-inventory-dupes')?.addEventListener('click', () => {
    state.dupChecked = new Set();
    $('secondary-dupes-search').value = '';
    $('secondary-dupes-output').hidden = true;
    showModal('secondary-dupes-modal');
    if (state.data) renderDupes();
    loadDupes();
  });
  $('secondary-dupes-search')?.addEventListener('input', renderDupes);
  $('secondary-dupes-refresh')?.addEventListener('click', () => loadDupes({refresh: true}));
  $('secondary-dupes-rows')?.addEventListener('change', ev => {
    const box = ev.target.closest('input[data-path]');
    if (!box) return;
    if (box.checked) state.dupChecked.add(box.dataset.path); else state.dupChecked.delete(box.dataset.path);
    $('secondary-dupes-output').hidden = true;
    renderDupes();
  });
  $('secondary-dupes-command')?.addEventListener('click', async ev => {
    const btn = ev.currentTarget;
    btn.disabled = true;
    try {
      const out = await post('/analysis-queue/duplicates/command', {paths: [...state.dupChecked]});
      $('secondary-dupes-script').value = out.command || '';
      $('secondary-dupes-copy').dataset.copy = out.command || '';
      $('secondary-dupes-output').hidden = false;
      $('secondary-dupes-status').textContent = `指令會刪除 ${(out.targets || []).length} 個資料夾；執行時會再檢查一次並要求輸入 DELETE`;
    } catch (err) {
      $('secondary-dupes-status').textContent = `無法產生指令：${err.detail || err.message || err}`;
    } finally {
      btn.disabled = false;
    }
  });
  $('secondary-dupes-copy')?.addEventListener('click', ev => copyToClipboard(ev.currentTarget));
}
