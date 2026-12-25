const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const test = require('node:test');
const source = fs.readFileSync(path.join(__dirname, '../frontend/app.js'), 'utf8');
function fn(name) {
  const start = source.indexOf(`function ${name}(`);
  return source.slice(start, source.indexOf('\n}\n', start) + 3);
}
function setup() {
  const elements = new Map();
  function element(id) {
    if (!elements.has(id)) elements.set(id, { checked: false, hidden: false,
      classList: { toggle(_name, value) { elements.get(id).hidden = value; } } });
    return elements.get(id);
  }
  const context = vm.createContext({ document: { getElementById: element },
    state: { currentLIS: 'S1', data: { somatic: { completed: false } } },
    somaticUi: { sid: 'S1' }, _passesNckuhCommonFilter: () => true,
    _numericValue: x => x, _isReferenceZygosity: () => false, _isClinvarPlp: () => false });
  vm.runInContext('function somaticSampleId() { return state.data?.sample_id || state.currentLIS; }\n' +
    fn('_passesMainSnvDisplayFilters') + fn('renderSomaticControls'), context);
  return { context, element };
}
test('Somatic checkbox is absent before a completed run, including zero-result completion', () => {
  const { context, element } = setup();
  context.renderSomaticControls();
  assert.equal(element('filter-somatic-label').hidden, true);
  context.state.data.somatic.completed = true;
  context.renderSomaticControls();
  assert.equal(element('filter-somatic-label').hidden, false);
});
test('Somatic toggle only changes additional calls, not germline low-VAF behavior', () => {
  const { context, element } = setup();
  const germline = { alt_af: 0.03 };
  const original = JSON.stringify(germline);
  element('filter-somatic').checked = true;
  assert.equal(context._passesMainSnvDisplayFilters({ ...germline, somatic: true }), true);
  assert.equal(context._passesMainSnvDisplayFilters(germline), false);
  element('filter-somatic').checked = false;
  element('filter-vaf').checked = true;
  assert.equal(context._passesMainSnvDisplayFilters({ ...germline, somatic: true }), false);
  assert.equal(context._passesMainSnvDisplayFilters(germline), true);
  assert.equal(JSON.stringify(germline), original);
});
test('explicitly targeted somatic variants survive germline gene-scope filters', () => {
  const { context, element } = setup();
  element('filter-somatic').checked = true;
  element('filter-disease-associated').checked = true;
  element('filter-in-panel-only').checked = true;
  assert.equal(context._passesMainSnvDisplayFilters({ somatic: true, in_panel: false }), true);
  assert.equal(context._passesMainSnvDisplayFilters({ in_panel: false }), false);
});

test('Somatic progress uses the same stable percentage model as the tertiary panel', () => {
  const context = vm.createContext({ SOMATIC_PROGRESS: { queued: 1, mutect2: 15,
    'annotation:vep': 72, publishing: 98, completed: 100 } });
  vm.runInContext(fn('somaticProgressPercent'), context);
  assert.equal(context.somaticProgressPercent({ status: 'running', step: 'mutect2' }), 15);
  assert.equal(context.somaticProgressPercent({ status: 'running', step: 'annotation:vep' }), 72);
  assert.equal(context.somaticProgressPercent({ status: 'completed', step: 'completed' }), 100);
  assert.equal(context.somaticProgressPercent({ status: 'failed', step: 'publishing' }), 98);
});

test('Somatic history uses deletion and card quality metrics are always expanded', () => {
  const html = fs.readFileSync(path.join(__dirname, '../frontend/index.html'), 'utf8');
  assert.match(source, /class="btn btn-danger somatic-delete"/);
  assert.doesNotMatch(source, /somatic-rerun/);
  assert.match(source, /class="somatic-qc-metrics">品質：/);
  assert.doesNotMatch(source, /<details><summary>品質資訊<\/summary>/);
  assert.match(html, /<span>VAF &lt; 0\.2<\/span>/);
  assert.doesNotMatch(html, /VAF &lt; 0\.2 \/ zygosity=ref/);
});

test('Somatic modal uses concise coordinate labels and no standard-only predictor notice', () => {
  const html = fs.readFileSync(path.join(__dirname, '../frontend/index.html'), 'utf8');
  assert.match(html, /Genomic position（GRCh38）/);
  assert.doesNotMatch(html, /Genomic position（GRCh38，1-based）/);
  assert.doesNotMatch(html, /基因和座標取聯集。僅新增 germline 未有的點位/);
  assert.match(source, /<summary>座標<\/summary>/);
  assert.doesNotMatch(source, /<summary>座標（1-based）<\/summary>/);
  assert.doesNotMatch(source, /標準 Somatic run 不會填入/);
});

test('Somatic candidates use a separate card modal and refresh is automatic', () => {
  const html = fs.readFileSync(path.join(__dirname, '../frontend/index.html'), 'utf8');
  const css = fs.readFileSync(path.join(__dirname, '../frontend/style.css'), 'utf8');
  assert.match(html, /id="somatic-candidates-modal"/);
  assert.match(source, /renderSomaticCandidates/);
  assert.match(source, /renderVariantCard\(entry\.variant, entry\.id/);
  assert.match(source, /card\.querySelector\("\.somatic-validation-field"\)\?\.remove\(\)/);
  assert.match(source, /IGV 驗證/);
  assert.match(source, /\["未確認", "通過", "不通過"\]/);
  assert.match(css, /\.somatic-validation-unconfirmed/);
  assert.match(css, /\.somatic-validation-pass/);
  assert.match(css, /\.somatic-validation-fail/);
  assert.doesNotMatch(source, /尚未納入 · FILTER/);
  assert.doesNotMatch(source, /加入判讀（保留 FILTER）/);
  assert.match(source, /顯示原始 Log/);
  assert.doesNotMatch(html, /id="somatic-refresh-btn"/);
  assert.doesNotMatch(source, /button\.id === "somatic-refresh-btn"/);
});

function reviewContext() {
  const summary = {}, list = { items: [], appendChild(item) { this.items.push(item); } };
  const context = vm.createContext({
    document: {
      getElementById: id => id === 'somatic-candidates-list' ? list : summary,
      createElement: () => ({ appendChild(card) { this.card = card; } }),
    },
    renderVariantCard: (v, id, kind, opts) => ({
      v, id, index: opts.index, classList: { add() {} }, querySelector() {}, querySelectorAll: () => [],
    }),
  });
  vm.runInContext(['classifySignificance', '_isPlpClass', '_isClinvarPlp', 'escapeHtml', 'escapeAttr'].map(fn).join('\n')
    + '\n' + source.slice(source.indexOf('const SOMATIC_IGV_HOTSPOTS'), source.indexOf('async function somaticCandidatesOpen')), context);
  return { ...context, list, summary };
}

function candidate(id, overrides = {}, qc = {}) {
  return { id, included: false, variant: { somatic_filter: 'orientation', AD: '30,5', CLNSIG: 'Likely_pathogenic',
    somatic_qc: { TLOD: '10', F1R2: '12,1', F2R1: '15,1', ...qc }, ...overrides } };
}

test('orientation review requires ALT ≥5, TLOD ≥10 and ALT fragments in both orientations', () => {
  const { somaticIgvReason: reason } = reviewContext();
  const id = 'chr1-123-A-C';
  for (const sig of ['P', 'LP', 'P/LP', 'Pathogenic', 'Likely_pathogenic', 'Pathogenic/Likely_pathogenic']) {
    assert.match(reason(candidate(id, { CLNSIG: sig })), /ClinVar P\/LP/);
  }
  for (const somatic_filter of ['PASS', 'strand_bias', 'orientation;weak_evidence', 'germline;orientation', '', null]) {
    assert.equal(reason(candidate(id, { somatic_filter })), '');
  }
  for (const AD of ['100,4', '7,.,5', '5', '10,5,7', '20,5x', '4,5.1', '', null]) {
    assert.equal(reason(candidate(id, { AD })), '');
  }
  for (const TLOD of ['9.99', '.', undefined, 'Infinity', '11,0', '15x']) {
    assert.equal(reason(candidate(id, {}, { TLOD })), '');
  }
  for (const key of ['F1R2', 'F2R1']) {
    for (const count of ['6,0', '0,.', '3', '1,0,3', null]) {
      assert.equal(reason(candidate(id, {}, { [key]: count })), '');
    }
  }
  assert.equal(reason(candidate(id, { somatic_qc: null })), '');
  assert.equal(reason(candidate(id, { CLNSIG: 'Conflicting_classifications_of_pathogenicity', ACMG_CLASS: 'Pathogenic' })), '');
});

test('hotspots rescue only exact GRCh38 alleles and still require all quality conditions', () => {
  const { somaticIgvReason: reason } = reviewContext();
  const unknown = { CLNSIG: '' };
  for (const id of ['chr20-58909366-G-A', '3-179234297-A-G', 'chr14-104780214-C-T']) {
    assert.match(reason(candidate(id, unknown)), /已知熱點/);
    assert.equal(reason(candidate(id, unknown, { F1R2: '14,0' })), '');
    assert.equal(reason(candidate(id, { ...unknown, somatic_filter: 'orientation;strand_bias' })), '');
  }
  for (const id of ['chr20-58909366-G-C', 'chr20-58909366-T-A', 'chr20-58909367-G-A']) {
    assert.equal(reason(candidate(id, { ...unknown, gene_symbol: 'GNAS', HGVS_P: 'p.Arg201His' })), '');
  }
});

test('candidate modal prioritizes review without changing FILTER, selection or order within groups', () => {
  const { renderSomaticCandidates: render, list, summary } = reviewContext();
  const pass = { ...candidate('chr1-1-A-T', { somatic_filter: 'PASS' }), included: true };
  const gnas = candidate('chr20-58909366-G-A', { CLNSIG: 'P/LP', AD: '127,11' },
    { TLOD: '19.41', F1R2: '45,1', F2R1: '34,6' });
  const other = candidate('chr1-2-A-C', { CLNSIG: 'VUS' });
  const selected = { ...candidate('chr1-3-C-T'), included: true };
  const data = { candidate_variants: [pass, gnas, other, selected] };
  const original = JSON.stringify(data);
  render(data, 'test');
  assert.equal(JSON.stringify(data), original);
  assert.deepEqual(list.items.map(x => x.card.id), [gnas.id, selected.id, pass.id, other.id]);
  assert.deepEqual(list.items.map(x => x.card.index), [1, 2, 3, 4]);
  assert.match(summary.textContent, /4 個候選，其中 2 個建議 IGV 確認/);
  assert.equal(list.items[0].card.v.somatic_filter, 'orientation');
  assert.match(list.items[0].innerHTML, /建議 IGV 確認[\s\S]*尚未納入[\s\S]*加入判讀/);
  assert.match(list.items[0].innerHTML, /ALT 11 · TLOD 19.41 · ALT F1R2\/F2R1 1\/6/);
  assert.match(list.items[1].innerHTML, /建議 IGV 確認[\s\S]*已納入主畫面/);
  assert.doesNotMatch(list.items[1].innerHTML, /加入判讀/);
  for (const item of list.items.slice(2)) assert.doesNotMatch(item.innerHTML, /建議 IGV 確認/);
});
