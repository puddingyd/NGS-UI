const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const test = require('node:test');

const source = fs.readFileSync(path.join(__dirname, '../frontend/app.js'), 'utf8');
const slice = (from, to) => source.slice(source.indexOf(from), source.indexOf(to));
const picker = slice('function _selectedTranscriptOption(v, id)', 'function _variantWithSelectedTranscript(v, id)');
const badge = slice('function renderAltTranscriptBadge(v, id)', '// Top-of-card chip row');

function setup(edits = {}) {
  const context = vm.createContext({
    getEdit: (id, field) => (edits[id] || {})[field],
    _transcriptOptionLabel: opt => `${opt.gene_symbol} ${opt.Consequence}`,
    escapeAttr: s => String(s).replace(/"/g, '&quot;'),
  });
  vm.runInContext(picker + badge, context);
  return context;
}

const variant = {
  alt_transcript_more_severe: true,
  alt_transcript_more_severe_keys: ['alt'],
  default_transcript_key: 'mane',
  transcript_options: [
    { key: 'mane', gene_symbol: 'GENE1', Consequence: 'missense_variant' },
    { key: 'alt', gene_symbol: 'GENE1', Consequence: 'stop_gained' },
  ],
};

test('red badge on the default MANE transcript, naming the worse transcript', () => {
  const html = setup().renderAltTranscriptBadge(variant, 'v1');
  assert.match(html, /badge-alt-transcript/);
  assert.match(html, /替代轉錄本更嚴重/);
  assert.match(html, /GENE1 stop_gained/);
});

test('hidden after the reviewer switches transcript, and when nothing is worse', () => {
  assert.equal(setup({ v1: { selected_transcript_key: 'alt' } }).renderAltTranscriptBadge(variant, 'v1'), '');
  assert.equal(setup().renderAltTranscriptBadge({ ...variant, alt_transcript_more_severe: false }, 'v1'), '');
  assert.equal(setup().renderAltTranscriptBadge({ transcript_options: [] }, 'v1'), '');
});
