const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const source = fs.readFileSync(path.join(__dirname, '../frontend/analysis_queue.js'), 'utf8');
const mod = import('data:text/javascript;base64,' + Buffer.from(source).toString('base64'));

const secondary = [
  {sample_id: '26WE0200', reason: '有 FASTQ，還沒有二級結果', reagent: 'new', fastq: {fastq_1: '/r/a_R1.fastq.gz', run: '261201_RUN'}, times: {}},
  {sample_id: '25WE0100', reason: '二級早於 alt-aware 修正', reagent: 'old', fastq: null, batch: 'WES_25', times: {bam: '2026-10-01 10:00'}},
  {sample_id: '26WE0201', reason: '二級沒有 gCNV', reagent: 'new', fastq: {fastq_1: '/r/b_R1.fastq.gz', run: 'R'}, running: true, times: {}},
];

test('filter by text and hide running rows', async () => {
  const {filterRows} = await mod;
  assert.deepEqual(filterRows(secondary, {hideRunning: true}).map(r => r.sample_id), ['26WE0200', '25WE0100']);
  assert.deepEqual(filterRows(secondary, {query: 'alt-aware'}).map(r => r.sample_id), ['25WE0100']);
  assert.equal(filterRows(secondary, {query: '261201'}).length, 1);
});

test('rows without FASTQ / VCF or running cannot be imported', async () => {
  const {canImport, renderQueueRows} = await mod;
  assert.equal(canImport('secondary', secondary[0]), true);
  assert.equal(canImport('secondary', secondary[1]), false);
  assert.equal(canImport('secondary', secondary[2]), false);
  assert.equal(canImport('tertiary', {vcf: {path: '/x.vcf.gz'}}), true);
  const html = renderQueueRows('secondary', secondary, new Set(['26WE0200', '25WE0100']));
  assert.match(html, /data-key="26WE0200"\s+checked/);
  assert.match(html, /data-key="25WE0100"\s+disabled/);
  assert.match(html, /沒有 FASTQ/);
  assert.match(html, /分析中/);
  assert.match(html, /BAM 2026-10-01 10:00/);
});

test('duplicate folders: the one used by tertiary is locked, cannot delete every folder', async () => {
  const {renderDuplicateRows, deleteProblem} = await mod;
  const groups = [{sample_id: '24WE0001', folders: [
    {path: '/o/B2/24WE0001', batch: 'B2', used_by: ['24WE0001-nckuh'], latest: true, times: {}},
    {path: '/o/B1/24WE0001', batch: 'B1', used_by: [], latest: false, times: {folder: '2025-01-01 00:00'}},
  ]}, {sample_id: '24WE0002', folders: [
    {path: '/o/B2/24WE0002', batch: 'B2', used_by: [], latest: true, times: {}},
    {path: '/o/B1/24WE0002', batch: 'B1', used_by: [], latest: false, times: {}},
  ]}];
  const html = renderDuplicateRows(groups, new Set());
  assert.match(html, /data-path="\/o\/B2\/24WE0001"[^>]*disabled/);
  assert.match(html, /三級使用中：24WE0001-nckuh/);
  assert.match(html, /rowspan="2"/);
  assert.equal(deleteProblem(groups, ['/o/B1/24WE0001']), '');
  assert.match(deleteProblem(groups, ['/o/B1/24WE0002', '/o/B2/24WE0002']), /24WE0002/);
});

test('values are escaped', async () => {
  const {renderQueueRows} = await mod;
  const html = renderQueueRows('tertiary', [{sample_id: '<x>', reason: '"r"', ui_sample_id: '<y>', batch: 'b', vcf: {path: 'p'}, times: {}}], new Set());
  assert.doesNotMatch(html, /<x>|<y>/);
});

test('secondary filters: 研究 (YYW) / 自費 (YYWE) and each reason', async () => {
  const {filterRows, sampleType, reasonKey, SECONDARY_REASONS} = await mod;
  assert.equal(sampleType('26WE0200'), 'selfpay');
  assert.equal(sampleType('26W0003'), 'research');
  assert.equal(sampleType('26WA0001'), '');
  const rows = [...secondary, {sample_id: '26W0003', reason: 'gCNV 早於 BAM', times: {}}];
  const ids = opts => filterRows(rows, opts).map(r => r.sample_id);
  assert.deepEqual(ids({types: new Set(['research'])}), ['26W0003']);
  assert.deepEqual(ids({types: new Set(['selfpay'])}), ['26WE0200', '25WE0100', '26WE0201']);
  assert.deepEqual(ids({reasons: new Set(['before_fix', 'gcnv_old'])}), ['25WE0100', '26W0003']);
  assert.deepEqual(ids({types: new Set(), reasons: new Set(SECONDARY_REASONS.map(r => r.key))}), []);
  // every reason the backend writes has a filter
  for (const r of ['有 FASTQ，還沒有二級結果', '二級沒有完成（沒有 SNV VCF）', '二級早於 alt-aware 修正', '二級沒有 gCNV', 'gCNV 早於 BAM']) {
    assert.ok(reasonKey(r), r);
  }
  // unknown reasons are never hidden
  assert.equal(filterRows([{sample_id: '26WE1', reason: '新原因'}], {reasons: new Set()}).length, 1);
});

test('filter counts follow the other checkboxes', async () => {
  const {filterCounts, SECONDARY_REASONS} = await mod;
  const rows = [...secondary, {sample_id: '26W0003', reason: 'gCNV 早於 BAM', times: {}}];
  const all = new Set(SECONDARY_REASONS.map(r => r.key));
  let c = filterCounts(rows, {types: new Set(['research', 'selfpay']), reasons: all});
  assert.deepEqual(c.types, {selfpay: 3, research: 1});
  assert.equal(c.reasons.no_secondary, 1);
  // 取消「未跑二級」：自費少 1；原因的數字不受自己這組影響
  c = filterCounts(rows, {types: new Set(['research', 'selfpay']), reasons: new Set([...all].filter(k => k !== 'no_secondary'))});
  assert.equal(c.types.selfpay, 2);
  assert.equal(c.reasons.no_secondary, 1);
  // 只看研究：自費的原因都變 0
  c = filterCounts(rows, {types: new Set(['research']), reasons: all});
  assert.equal(c.reasons.no_secondary || 0, 0);
  assert.equal(c.reasons.gcnv_old, 1);
  // 隱藏分析中與搜尋也算
  c = filterCounts(rows, {hideRunning: true, types: new Set(['research', 'selfpay']), reasons: all});
  assert.equal(c.types.selfpay, 2);
  assert.equal(c.reasons.no_gcnv || 0, 0);
});
