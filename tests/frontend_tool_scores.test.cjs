const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const test = require('node:test');
const source = fs.readFileSync(path.join(__dirname, '../frontend/app.js'), 'utf8');

function fn(name) {
  const start = source.indexOf('function ' + name + '(');
  assert.ok(start >= 0, name);
  const prefix = source.slice(start - 6, start) === 'async ' ? 'async ' : '';
  return prefix + source.slice(start, source.indexOf('\n}\n', start) + 3);
}

function fixture() {
  const a = { gene_symbol: 'GENE', rank_exomiser_variant: 8, prio_total: 12 };
  const b = { gene_symbol: 'OTHER', rank_lirical_variant: 4 };
  const reports = { status: { a: 'C' }, edits: { a: { comment: 'unsaved' } }, revision: 7 };
  const state = { currentLIS: 'S1', data: { sample_id: 'S1', active_analysis: 'default',
    variants: { a, b }, prioritization: { candidates: ['a'] } },
    snvSearchVariants: { a: { gene_symbol: 'GENE' }, x: { rank_exomiser_variant: 20 } },
    reports, dirty: true };
  const makeCard = id => {
    const exo = { textContent: '—' }, lir = { textContent: '—' };
    return { dataset: { variantId: id }, exo, lir, comment: { value: 'typing' },
      querySelector: sel => sel.includes('exomiser') ? exo : lir };
  };
  const cards = [makeCard('a'), makeCard('a'), makeCard('x'), makeCard('b')];
  const modal = { dataset: {}, classList: { contains: () => false }, scrollTop: 260 };
  const status = { textContent: '' }, button = { disabled: false };
  const timers = new Map(); let seq = 0;
  const requests = [], rankRenders = [];
  const c = vm.createContext({ state, phenoEdit: { hpo: [{}] },
    document: { querySelectorAll: () => cards, getElementById: id =>
      ({ 'gene-search-modal': modal, 'job-status': status, 'btn-rerun-tools': button }[id]) },
    setTimeout: cb => { const id = ++seq; timers.set(id, cb); return id; },
    clearTimeout: id => timers.delete(id),
    apiFetch: async url => { requests.push(url); return c.response(url); },
    _renderToolRankList: (...args) => rankRenders.push(args),
    loadSample: () => assert.fail('must not reload sample'),
    renderAll: () => assert.fail('must not rebuild page'),
  });
  const start = source.indexOf('let _jobPollTimer =');
  const end = source.indexOf('// Map a worker step', start);
  vm.runInContext(source.slice(start, end) + fn('_hasNum') + fn('fmtInt') +
    fn('_stepTool') + fn('_setJobStatus') + fn('_startJobPolling') +
    fn('_resumeJobPollingIfAny'), c);
  const job = { sample_id: 'S1', version: 'default', job_id: 'J1', kind: 'exomiser_lirical',
    status: 'succeeded', n_exomiser_variants: 1, n_lirical_variants: 1 };
  const snapshot = { sample_id: 'S1', version: 'default', variants: {
    a: { total_score_exomiser_variant: 87, rank_exomiser_variant: 3, lirical_variant_score: 92, rank_lirical_variant: 2 },
    x: { rank_exomiser_variant: 5 },
  } };
  c.response = url => url.includes('tool-scores') ? snapshot : job;
  async function tick() {
    const [id, cb] = timers.entries().next().value;
    timers.delete(id);
    await cb();
  }
  return { c, state, a, b, reports, cards, modal, status, button, requests, rankRenders, timers, tick, job, snapshot };
}

test('completion patches duplicate cards and search cache without touching review, DOM, or candidate order', async () => {
  const f = fixture();
  assert.equal(f.c._startJobPolling('S1', 'J1', 'default'), true);
  await f.tick();
  assert.deepEqual(f.requests, ['/jobs/J1', '/samples/S1/tool-scores?version=default']);
  assert.equal(f.a.rank_exomiser_variant, 3);
  assert.equal(f.a.prio_total, 12);
  assert.equal(f.b.rank_lirical_variant, undefined, 'obsolete score is cleared');
  assert.equal(f.state.snvSearchVariants.a.rank_exomiser_variant, 3);
  assert.equal(f.state.snvSearchVariants.x.rank_exomiser_variant, 5);
  assert.equal(f.cards[0].exo.textContent, '87 (rank 3)');
  assert.equal(f.cards[1].lir.textContent, '92 (rank 2)');
  assert.equal(f.cards[3].lir.textContent, '—');
  assert.equal(f.cards[0].comment.value, 'typing');
  assert.equal(f.modal.scrollTop, 260);
  assert.equal(f.state.reports, f.reports);
  assert.equal(f.state.reports.edits.a.comment, 'unsaved');
  assert.equal(f.state.dirty, true);
  assert.deepEqual(f.state.data.prioritization.candidates, ['a']);
  assert.equal(f.rankRenders.length, 0);
  assert.match(f.status.textContent, /完成/);
  assert.equal(f.timers.size, 0);
});

test('refresh only the open tool-rank list and patch late-loaded variants', async () => {
  const f = fixture();
  f.modal.dataset.rankTool = 'lirical';
  f.c._startJobPolling('S1', 'J1', 'default');
  await f.tick();
  assert.equal(f.rankRenders.length, 1);
  assert.equal(f.rankRenders[0][0], 'lirical');
  assert.equal(f.rankRenders[0][1].preserve, true);
  const late = { a: { rank_exomiser_variant: 99, gene_symbol: 'GENE' }, b: { rank_lirical_variant: 4 } };
  f.c._applyToolScoresToVariants(late);
  assert.equal(late.a.rank_exomiser_variant, 3);
  assert.equal(late.b.rank_lirical_variant, undefined);
});

test('switching version or sample while score request is in flight discards the response', async () => {
  for (const change of ['version', 'sample']) {
    const f = fixture();
    let resolve, entered;
    const began = new Promise(r => entered = r);
    f.c.response = url => url.includes('tool-scores') ? new Promise(r => { resolve = r; entered(); }) : f.job;
    f.c._startJobPolling('S1', 'J1', 'default');
    const pending = f.tick();
    await began;
    if (change === 'version') f.state.data.active_analysis = 'other';
    else { f.state.currentLIS = 'S2'; f.state.data = { sample_id: 'S2', active_analysis: 'default', variants: {} }; }
    resolve(f.snapshot);
    await pending;
    assert.equal(f.a.rank_exomiser_variant, 8);
    assert.equal(f.state.toolScores, undefined);
    assert.equal(f.timers.size, 0);
  }
});

test('poll recovery ignores jobs for other versions and retries score-fetch failure', async () => {
  const f = fixture();
  f.c.response = url => url.endsWith('/jobs') ? [
    { ...f.job, job_id: 'wrong', version: 'other' }, { ...f.job, status: 'running' },
  ] : url.includes('tool-scores') ? null : f.job;
  await f.c._resumeJobPollingIfAny();
  assert.equal(f.button.disabled, true);
  await f.tick();
  assert.match(f.status.textContent, /更新失敗/);
  assert.equal(f.timers.size, 1);
  f.c.response = url => url.includes('tool-scores') ? f.snapshot : f.job;
  await f.tick();
  assert.equal(f.a.rank_exomiser_variant, 3);
  assert.equal(f.timers.size, 0);
});

test('rank-list refresh reuses existing cards and preserves comment focus and scroll', () => {
  const host = { children: [], scrollTop: 240,
    contains: el => host.children.some(card => card.input === el),
    insertBefore(card, anchor) {
      if (host.children.includes(card)) host.children.splice(host.children.indexOf(card), 1);
      const i = anchor ? host.children.indexOf(anchor) : host.children.length;
      host.children.splice(i, 0, card);
    },
  };
  const title = {};
  const doc = { activeElement: null, getElementById: id => id === 'gene-search-results' ? host : title };
  const make = id => {
    const badge = {};
    const input = { value: 'unfinished comment', selectionStart: 3, selectionEnd: 6, selectionDirection: 'forward',
      focus: () => { doc.activeElement = input; }, setSelectionRange: () => {} };
    const card = { dataset: { variantId: id }, input, badge, querySelector: () => badge,
      remove() { host.children.splice(host.children.indexOf(card), 1); } };
    return card;
  };
  const oldA = make('a'), oldB = make('b'), removed = make('removed');
  host.children.push(oldA, oldB, removed);
  doc.activeElement = oldA.input;
  const state = { data: { variants: { a: { rank_exomiser_variant: 2 },
    b: { rank_exomiser_variant: 1 }, c: { rank_exomiser_variant: 3 },
    removed: { rank_exomiser_variant: 50 } } } };
  const ctx = vm.createContext({ document: doc, state, renderVariantCard: (_, id) => make(id) });
  vm.runInContext(fn('_renderToolRankList'), ctx);
  ctx._renderToolRankList('exomiser', { preserve: true });
  assert.deepEqual(host.children.map(card => card.dataset.variantId), ['b', 'a', 'c']);
  assert.equal(host.children[0], oldB);
  assert.equal(host.children[1], oldA);
  assert.equal(oldA.badge.textContent, '#2');
  assert.equal(oldA.input.value, 'unfinished comment');
  assert.equal(doc.activeElement, oldA.input);
  assert.equal(host.scrollTop, 240);
  assert.match(title.textContent, /3/);
});
