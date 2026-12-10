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
  ].map(constLine).join('\n') + '\n' + [
    '_bamUrl', '_igvLocusFor', '_igvIsCnvSvView', '_igvAlignmentWindow',
    '_igvBreakpointLoci', '_igvCoverageTrackConfigs',
  ].map(fn).join('\n') + '\nthis.W = { IGV_CNV_WGS_ALIGNMENT_WINDOW, IGV_ALIGNMENT_VISIBILITY_WINDOW };';
  vm.runInContext(code, c);
  return c;
}

const cnv = { source: 'cnv', CHROM: '1', POS: 1000001, END: 4000000, sv_type: 'DEL' };

test('WES keeps the 5 Mb clamp; WGS CNV keeps full 20% flanks', () => {
  const c = context();
  const big = { ...cnv, END: 5500000 };  // 4.5 Mb event
  assert.equal(c._igvLocusFor(big), 'chr1:750001-5750000');
  assert.equal(c._igvLocusFor(big, { wgs: true }), 'chr1:100001-6400000');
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
});
