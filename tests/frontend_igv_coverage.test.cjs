const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');
const path = require('node:path');

const source = fs.readFileSync(path.join(__dirname, '../frontend/app.js'), 'utf8');
function fn(name) {
  const start = source.indexOf(`function ${name}(`);
  assert.ok(start >= 0, name);
  const end = source.indexOf('\nfunction ', start + 1);
  return source.slice(start, end < 0 ? undefined : end);
}
function constLine(name) {
  const m = source.match(new RegExp(`const ${name} = [^;]+;`));
  assert.ok(m, name);
  return m[0];
}
function context() {
  const c = vm.createContext({
    API_BASE: '/api',
    _normalizeChrom: (x) => (String(x).startsWith('chr') ? String(x) : `chr${x}`),
  });
  const code = [
    'IGV_ALIGNMENT_VISIBILITY_WINDOW', 'IGV_CNV_WGS_ALIGNMENT_WINDOW', 'IGV_BREAKPOINT_FLANK',
    'IGV_CNV_FLANK_FRACTION', 'IGV_SRY_FLANK_FRACTION', 'IGV_DEPTH_AUTOSCALE_GROUP',
    'IGV_COVERAGE_GROUP_ORDER',
  ].map(constLine).join('\n') + '\n' + [
    '_bamUrl', '_igvCnvDefaults', '_igvLocusFor', '_igvIsCnvSvView', '_igvAlignmentWindow',
    '_igvBreakpointLoci', '_igvCoverageTrackConfigs', '_igvOrderCoverageTracks', '_igvNiceMax',
    '_igvMaxDepthIn', '_igvLocusRange', '_igvDefinedOnly',
  ].map(fn).join('\n') + '\nthis.W = { IGV_CNV_WGS_ALIGNMENT_WINDOW, IGV_ALIGNMENT_VISIBILITY_WINDOW };';
  vm.runInContext(code, c);
  return c;
}

const cnv = { source: 'cnv', CHROM: '1', POS: 1000001, END: 4000000, sv_type: 'DEL' };

test('CNV/SV gets 50% flanks on each side (WES and WGS); SRY keeps 20%', () => {
  const c = context();
  const big = { ...cnv, END: 5500000 };  // 4.5 Mb event
  assert.equal(c._igvLocusFor(big), 'chr1:1-7750000');
  assert.equal(c._igvLocusFor(big, { wgs: true }), 'chr1:1-7750000');
  assert.equal(c._igvLocusFor({ ...cnv, POS: 10000001, END: 10001000 }), 'chr1:9999501-10001500');
  const sry = { source: 'gene', igv_mode: 'sry', CHROM: 'chrY', POS: 2786855, END: 2787682 };
  assert.equal(c._igvLocusFor(sry), 'chrY:2786689-2787848');
  // SNV unchanged
  assert.equal(c._igvLocusFor({ CHROM: '1', POS: 500, REF: 'A', ALT: 'G' }, { wgs: true }), 'chr1:400-601');
});

test('only CNV/SV (not SRY or SNV) uses the coverage view; WGS shrinks the read window', () => {
  const c = context();
  assert.equal(c._igvIsCnvSvView(cnv), true);
  assert.equal(c._igvIsCnvSvView(cnv, true), false);
  assert.equal(c._igvIsCnvSvView({ CHROM: '1', POS: 1, END: 2, REF: 'A', ALT: 'G' }), false);
  assert.equal(c._igvIsCnvSvView({ ...cnv, gba: {} }), false);
  assert.equal(c._igvAlignmentWindow(true, true), c.W.IGV_CNV_WGS_ALIGNMENT_WINDOW);
  assert.equal(c._igvAlignmentWindow(true, false), c.W.IGV_ALIGNMENT_VISIBILITY_WINDOW);
  assert.equal(c._igvAlignmentWindow(false, true), c.W.IGV_ALIGNMENT_VISIBILITY_WINDOW);
  const bp = c._igvBreakpointLoci(cnv);
  assert.equal(bp.left, 'chr1:997501-1002501');
  assert.equal(bp.right, 'chr1:3997500-4002500');
});

test('DRAGEN bigWigs become one merged log2 track plus BAF', () => {
  const c = context();
  const tracks = c._igvCoverageTrackConfigs({
    sample_id: '26T01814',
    tracks: [
      { kind: 'dragen_tn', role: 'signal', label: 'tn', format: 'bigwig', path: '/r/x.tn.bw' },
      { kind: 'dragen_seg', role: 'segment', label: 'seg', format: 'data', path: '/r/x.seg.called' },
      { kind: 'dragen_baf', role: 'baf', label: 'baf', format: 'bigwig', path: '/r/x.baf.bw' },
    ],
  }, () => [{ chr: 'chr1', start: 0, end: 10, value: -1 }], false);
  assert.equal(tracks.length, 2);
  const merged = tracks[0];
  assert.equal(merged.type, 'merged');
  assert.equal(merged.min, -2);
  assert.equal(merged.max, 2);
  assert.equal(merged.tracks.map(t => t.graphType).join(','), 'points,line');
  assert.equal(merged.tracks[0].format, 'bigwig');
  assert.equal(merged.tracks[0].url, '/api/igv/file?path=%2Fr%2Fx.tn.bw');
  assert.equal(merged.tracks[1].url, undefined);
  assert.equal(merged.tracks[1].features.length, 1);
  assert.equal(tracks[1].min, 0);
  assert.equal(tracks[1].max, 1);
});

test('NCKUH text tracks use inline features; mosdepth only when asked', () => {
  const c = context();
  const sample = {
    sample_id: '26WE0048',
    tracks: [
      { kind: 'gatk_cr', role: 'signal', label: 'cr', format: 'data', path: '/n/a.denoisedCR.tsv' },
      { kind: 'mosdepth', role: 'depth', label: 'depth', format: 'data', path: '/n/a.regions.bed.gz' },
    ],
  };
  const feats = [{ chr: 'chr1', start: 1, end: 2, value: 0 }];
  const off = c._igvCoverageTrackConfigs(sample, () => feats, false);
  assert.equal(off.length, 1);
  assert.equal(off[0].tracks.length, 1);
  assert.equal(off[0].tracks[0].features, feats);
  assert.equal(off[0].tracks[0].url, undefined);
  const on = c._igvCoverageTrackConfigs(sample, () => feats, true);
  assert.equal(on.length, 2);
  assert.equal(on[1].graphType, 'bar');
  assert.equal(on[1].autoscaleGroup, 'ngs-ui-cnv-depth', 'all samples share one depth axis');
});

test('WES CNV defaults: copy ratio + mosdepth, no BAF, no reads; WGS keeps BAF and reads', () => {
  const c = context();
  assert.equal(JSON.stringify(c._igvCnvDefaults(false)), JSON.stringify({ showDepth: true, showReads: false, showBaf: false }));
  assert.equal(JSON.stringify(c._igvCnvDefaults(true)), JSON.stringify({ showDepth: false, showReads: true, showBaf: true }));
  const sample = {
    sample_id: '26W00001',
    tracks: [
      { kind: 'gatk_cr', role: 'signal', label: 'cr', format: 'data', path: '/n/a.denoisedCR.tsv' },
      { kind: 'vcf_baf', role: 'baf', label: 'BAF', format: 'baf', path: '/n/a.ensemble.fixed.vcf.gz' },
      { kind: 'mosdepth', role: 'depth', label: 'depth', format: 'data', path: '/n/a.regions.bed.gz' },
    ],
  };
  const tracks = c._igvCoverageTrackConfigs(sample, () => [], true, { showBaf: false });
  assert.equal(tracks.map(t => t.name).join('|'), '26W00001 copy ratio (log2)|26W00001 · depth');
});

test('VCF BAF becomes folded BAF points plus het-fraction bars', () => {
  const c = context();
  const data = {
    points: [{ chr: 'chr15', start: 99, end: 100, value: 0.55 }],
    het: [{ chr: 'chr15', start: 99, end: 5000, value: 0.6 }],
  };
  const tracks = c._igvCoverageTrackConfigs({
    sample_id: 'S1',
    tracks: [{ kind: 'vcf_baf', role: 'baf', label: 'BAF', format: 'baf', path: '/r/S1.hard-filtered.vcf.gz' }],
  }, () => data, false);
  assert.equal(tracks.length, 2);
  assert.equal(tracks[0].name, 'S1 · BAF（對折）');
  assert.equal(tracks[0].min, 0.5);
  assert.equal(tracks[0].max, 1);
  assert.equal(tracks[0].features, data.points);
  assert.equal(tracks[0].url, undefined);
  assert.equal(tracks[1].name, 'S1 · 異合子比例');
  assert.equal(tracks[1].graphType, 'bar');
  assert.equal(tracks[1].features, data.het);
});

test('coverage tracks run depth (all samples), then copy ratio, then BAF', () => {
  const c = context();
  const sample = (id) => ({
    sample_id: id,
    tracks: [
      { kind: 'gatk_cr', role: 'signal', label: 'cr', format: 'data', path: `/r/${id}.cr` },
      { kind: 'vcf_baf', role: 'baf', label: 'baf', format: 'baf', path: `/r/${id}.vcf.gz` },
      { kind: 'mosdepth', role: 'depth', label: 'depth', format: 'data', path: `/r/${id}.bed.gz` },
    ],
  });
  const data = () => [{ chr: 'chr1', start: 0, end: 10, value: 1 }];
  const baf = () => ({ points: [], het: [] });
  const per = ['A', 'B', 'C'].map(id => c._igvCoverageTrackConfigs(sample(id),
    (t) => (t.format === 'baf' ? baf() : data()), true));
  const names = c._igvOrderCoverageTracks(per).map(t => t.ngsGroup + ':' + t.name.split(' ')[0]);
  assert.deepEqual(names.slice(0, 6), [
    'depth:A', 'depth:B', 'depth:C', 'ratio:A', 'ratio:B', 'ratio:C',
  ]);
  assert.ok(names.slice(6).every(n => n.startsWith('baf:')));
});

test('shared read-coverage scale comes from mosdepth inside the view', () => {
  const c = context();
  assert.deepEqual({ ...c._igvLocusRange('chr1:1,001-5,000') }, { chr: 'chr1', start: 1000, end: 5000 });
  assert.equal(c._igvLocusRange('bad'), null);
  const lists = [
    [{ start: 0, end: 900, value: 500 }, { start: 1000, end: 2000, value: 80 }],
    [{ start: 2000, end: 3000, value: 160 }, { start: 6000, end: 7000, value: 999 }],
  ];
  assert.equal(c._igvMaxDepthIn(lists, 1000, 5000), 160);
  assert.equal(c._igvNiceMax(160 * 1.5), 250);
  assert.equal(c._igvNiceMax(150), 150);
  assert.equal(c._igvNiceMax(41), 50);
  assert.equal(c._igvNiceMax(1000), 1000);
  assert.equal(c._igvNiceMax(0), undefined);
});

test('alignment configs drop undefined keys (igv.js would take them over its defaults)', () => {
  const c = context();
  const cfg = c._igvDefinedOnly({ showAlignments: undefined, coverageTrackHeight: undefined, height: 300, autoscale: false });
  assert.deepEqual(Object.keys(cfg).sort(), ['autoscale', 'height']);
  assert.equal(cfg.autoscale, false);
});
