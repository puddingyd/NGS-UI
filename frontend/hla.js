// HLA card: stored typing, the partial HLA-A/B of a PGx run, and the
// background "補跑 HLA" job. Every value comes from /api/samples/{id}/hla.
const POLL_MS = 3000;
const ALSO_SHOWN = 5;
const ACTIVE = ['queued', 'running', 'cancelling'];
let sampleId = null, generation = 0, controller = null, timer = null, busy = false, view = null, note = '';

const byId = id => document.getElementById(id);

function el(tag, className, ...children) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  node.append(...children.filter(child => child !== null && child !== undefined && child !== ''));
  return node;
}

const short = allele => String(allele ?? '').replace(/^HLA-/, '');
export const geneLabel = gene => `HLA-${short(gene)}`;

export function alleleCells(row) {
  const names = (row.alleles || []).map(item => short(item.allele));
  if (row.status === 'no_call') return ['無法判定', '—'];
  if (row.status === 'single') return [names[0], '只偵測到這一種（可能是同型合子）'];
  return [names[0], names[1] ?? '—'];
}

export function rowNotes(row) {
  const notes = [];
  for (const item of row.alleles || []) {
    if (item.also?.length) {
      const more = item.also.length > ALSO_SHOWN ? ` 等 ${item.also.length} 個` : '';
      notes.push(`${short(item.allele)} 與 ${item.also.slice(0, ALSO_SHOWN).map(short).join('、')}${more || " "}無法區分`);
    }
  }
  if (row.check?.same === false) {
    notes.push(`T1K 的結果不同：${row.check.alleles.map(item => short(item.allele)).join('、')}`);
  }
  if (row.status === 'no_call') notes.push('讀數不足或沒有可靠的結果');
  return notes;
}

export function qualityText(row) {
  if (row.tool === 'OptiType') {
    if (row.check?.same === true) return 'T1K 結果相同';
    if (row.check?.same === false) return 'T1K 結果不同';
    return '—';
  }
  const scores = (row.alleles || []).map(item => item.quality).filter(value => value !== null && value !== undefined);
  return scores.length ? scores.join('／') : '—';
}

// Server times are epoch seconds; the page shows the reader's local time.
export function formatTime(value) {
  if (!Number.isFinite(value) || value <= 0) return '';
  const date = new Date(value * 1000), two = number => String(number).padStart(2, '0');
  return `${date.getFullYear()}/${two(date.getMonth() + 1)}/${two(date.getDate())} ${two(date.getHours())}:${two(date.getMinutes())}`;
}

function table(heads, rows) {
  const body = el('tbody');
  for (const {cells, warn} of rows) {
    const line = el('tr', warn ? 'hla-row-warn' : '');
    cells.forEach((value, index) => {
      const cell = el(index ? 'td' : 'th', '', value);
      if (!index) cell.scope = 'row';
      line.append(cell);
    });
    body.append(line);
  }
  const head = el('tr');
  for (const text of heads) { const cell = el('th', '', text); cell.scope = 'col'; head.append(cell); }
  return el('div', 'roh-table-wrap hla-table-wrap', el('table', 'roh-table hla-table', el('thead', '', head), body));
}

function resultView(data) {
  const {result} = data, box = el('div');
  if (data.stale) box.append(el('div', 'roh-warning', data.stale));
  for (const item of data.pgx_differences || []) {
    box.append(el('div', 'roh-warning',
      `${geneLabel(item.gene)} 與 PGx 的結果不同：這裡是 ${item.hla.map(short).join('、')}，PGx 是 ${item.pgx.map(short).join('、')}。PGx 與用藥建議沒有更動，請人工確認。`));
  }
  box.append(table(['基因', 'Allele 1', 'Allele 2', '工具', '品質', '說明'], result.genes.map(row => ({
    cells: [geneLabel(row.gene), ...alleleCells(row), row.tool || '—', qualityText(row), rowNotes(row).join('；')],
    warn: row.status === 'no_call' || row.check?.same === false,
  }))));
  const missing = ['DRB3', 'DRB4', 'DRB5'].filter(gene => !result.genes.some(row => short(row.gene) === gene));
  const notes = ['T1K 的品質分數 0–60，越高越可靠。'];
  if (missing.length) notes.push(`沒有偵測到 ${missing.join('、')}；這幾個基因不是每個人都有。`);
  notes.push('結果只供參考，不會改變 PGx，也不會寫進報告。');
  box.append(el('div', 'roh-table-note', notes.join('')));
  const tools = result.tools || {};
  const facts = [
    result.test_type, formatTime(result.completed_at) && `${formatTime(result.completed_at)} 完成`,
    result.requested_by && `${result.requested_by} 送出`,
    tools.OptiType && `OptiType ${tools.OptiType}`, tools.T1K && `T1K ${tools.T1K}`,
    tools.imgt && `IPD-IMGT/HLA ${tools.imgt}`,
    result.reads?.pairs && `使用 ${Number(result.reads.pairs).toLocaleString('en-US')} 對 reads`,
  ].filter(Boolean);
  box.append(el('div', 'roh-provenance', facts.join(' · ')));
  return box;
}

function partialView(rows) {
  return el('div', '',
    el('div', 'roh-provenance', '目前只有 PGx 分析留下的 HLA-A、HLA-B。補跑後會有 HLA-A、B、C、DRB1、DQA1、DQB1、DPA1、DPB1 等基因。'),
    table(['基因', 'Allele 1', 'Allele 2', '工具'], rows.map(row => ({
      cells: [geneLabel(row.gene), short(row.alleles[0]) || '—',
        row.alleles.length > 1 ? short(row.alleles[1]) : '只偵測到這一種（可能是同型合子）', 'OptiType（PGx）'],
    }))));
}

function jobView(job) {
  if (!job) return null;
  const running = ACTIVE.includes(job.status);
  if (!running) {
    if (job.status === 'cancelled') return el('div', 'roh-provenance', '上次的 HLA 分型已終止。');
    return job.status === 'failed'
      ? el('div', 'roh-warning', `上次的 HLA 分型失敗：${job.error || '原因不明，請看 Log。'}`) : null;
  }
  const stopping = job.cancel_requested || job.status === 'cancelling';
  const where = [job.host && `在 ${job.host} 上執行`, job.requested_by && `${job.requested_by} 送出`,
    formatTime(job.created)].filter(Boolean).join(' · ');
  const line = el('div', 'hla-job', el('span', 'hla-spinner'),
    el('strong', '', stopping ? '正在終止…' : `執行中：${job.step_label || job.step}`),
    el('span', 'hla-job-meta', where));
  line.setAttribute('role', 'status');
  if (!stopping && (window.NgsUser?.canManageJob(job.requested_by) ?? true)) {
    const stop = el('button', 'btn btn-ghost', '終止');
    stop.type = 'button'; stop.id = 'hla-cancel';
    stop.addEventListener('click', () => act(`/jobs/${encodeURIComponent(job.run_id)}/cancel`));
    line.append(stop);
  }
  return el('div', '', line, el('div', 'roh-provenance', '可以關閉頁面，分析會繼續執行，完成後結果會出現在這裡。'));
}

function logView(job) {
  if (!job || job.status === 'completed') return null;
  const text = el('pre', 'hla-log', '載入中…'), details = el('details', 'hla-log-details', el('summary', '', 'Log'), text);
  const token = generation;
  details.addEventListener('toggle', async () => {
    if (!details.open) return;
    try {
      const data = await request(`/jobs/${encodeURIComponent(job.run_id)}/log`);
      if (token === generation) text.textContent = data.log || '尚無紀錄';
    } catch (error) { if (error.name !== 'AbortError') text.textContent = error.message; }
  });
  return details;
}

function render() {
  const host = byId('hla-content'), badge = byId('hla-badge');
  if (!host || !badge) return;
  badge.classList.remove('hla-badge-partial');
  if (!view) {
    badge.textContent = sampleId && !note ? '載入中' : '';
    host.replaceChildren(el('div', 'analysis-card-empty', note || (sampleId ? 'HLA 資料載入中…' : '（無資料）')));
    return;
  }
  const {result, partial, job} = view, running = ACTIVE.includes(job?.status);
  const logOpen = host.querySelector('.hla-log-details')?.open;
  badge.textContent = running ? '執行中' : result ? '已完成' : partial.length ? '部分結果' : '尚未分型';
  badge.classList.toggle('hla-badge-partial', !running && !result && partial.length > 0);
  const parts = [note && el('div', 'roh-warning', note), jobView(job),
    result ? resultView(view) : partial.length ? partialView(partial)
      : running ? null : el('div', 'analysis-card-empty', '這個個案還沒有 HLA 分型結果。')];
  if (!running) {
    const run = el('button', `btn ${result ? 'btn-ghost' : 'btn-primary'}`,
      result ? '重新分型' : partial.length ? '補跑完整 HLA' : '補跑 HLA');
    run.type = 'button'; run.id = 'hla-run'; run.disabled = busy || !view.can_run;
    run.addEventListener('click', () => act('/jobs'));
    parts.push(el('div', 'hla-actions', run,
      el('span', 'hla-reason', view.can_run ? '直接使用既有的 BAM，不需要重跑二級或三級。' : view.reason)));
  }
  const log = logView(job);
  parts.push(log);
  host.replaceChildren(...parts.filter(Boolean));
  if (log && logOpen) log.open = true;
}

async function request(path = '', method = 'GET') {
  const response = await fetch(`/api/samples/${encodeURIComponent(sampleId)}/hla${path}`, {
    method, credentials: 'same-origin', cache: 'no-store', signal: controller?.signal, headers: {Accept: 'application/json'},
  });
  const data = await response.json().catch(() => ({}));
  if (!response.ok) {
    throw new Error(response.status === 401 ? '請先登入。' : typeof data.detail === 'string' ? data.detail : '無法取得 HLA 資料');
  }
  return data;
}

function schedule() {
  clearTimeout(timer);
  if (sampleId && ACTIVE.includes(view?.job?.status)) timer = setTimeout(load, POLL_MS);
}

async function load() {
  const token = generation;
  try {
    const data = await request();
    if (token !== generation) return;
    // Redraw only when something changed, so an open log keeps its place.
    if (note || JSON.stringify(data) !== JSON.stringify(view)) { note = ''; view = data; render(); }
  } catch (error) {
    if (token !== generation || error.name === 'AbortError') return;
    note = error.message; render();
  }
  schedule();
}

async function act(path) {
  if (busy || !sampleId) return;
  const token = generation;
  busy = true; clearTimeout(timer);
  for (const id of ['hla-run', 'hla-cancel']) if (byId(id)) byId(id).disabled = true;
  try {
    const data = await request(path, 'POST');
    if (token !== generation) return;
    note = ''; view = data;
  } catch (error) {
    if (token !== generation || error.name === 'AbortError') return;
    note = error.message;
  } finally {
    if (token === generation) { busy = false; render(); schedule(); }
  }
}

export function resetHlaSample(sid) {
  generation++; controller?.abort(); clearTimeout(timer);
  controller = new AbortController();
  sampleId = sid || null; view = null; note = ''; busy = false;
  render();
  if (sampleId) load();
}
