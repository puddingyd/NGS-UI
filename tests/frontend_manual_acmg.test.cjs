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

function saveFixture(mode) {
  const id = '1_4_A/T';
  const previous = { effective_acmg_class: 'Uncertain significance' };
  const saved = { classification: 'Likely pathogenic', score: 6, criteria_text: 'PS1_Strong' };
  const variant = { effective_acmg_class: saved.classification, tier: '1C' };
  const criteria = { PS1: { enabled: true, strength: 'Strong' } };
  const origin = { zone: 'gene-search', viewportTop: 180 };
  const state = {
    data: { variants: { [id]: previous }, categories: {} },
    reports: { edits: { [id]: { comment: 'review notes' } } },
  };
  const replacements = [];
  const searches = [];
  const hidden = [];
  const restored = [];
  const host = { scrollTop: 275,
    querySelectorAll(selector) {
      assert.equal(selector, '.variant-card[data-variant-id="1_4_A\\/T"]');
      return [4, 12].map(index => ({
        querySelector: () => ({ textContent: '#' + index }),
        replaceWith(card) {
          replacements.push(card);
          host.scrollTop = 0;
        },
      }));
    },
  };
  const modal = {
    classList: { contains: () => mode === 'closed' },
    dataset: mode === 'rank' ? { rankTool: 'exomiser' } : {},
    querySelector: selector => selector === '.gene-search-card.prio-wide' && mode === 'candidates',
  };
  const input = { value: 'PREVIOUS_QUERY', dataset: { kind: 'all' } };
  const status = { textContent: '' };
  const c = vm.createContext({
    state, _acmgEditor: { id, origin, sampleId: 'synthetic', criteria },
    _reportBase: null, _lastSavedAt: null,
    CSS: { escape: value => value.replace('/', '\\/') },
    document: {
      getElementById: id => ({
        'gene-search-modal': modal, 'gene-search-results': host,
        'gene-search-modal-input': input, 'acmg-modal-status': status,
      }[id]),
      querySelectorAll: () => [],
    },
    flushPendingSave: async () => true,
    apiPut: async (url, body) => {
      assert.equal(url, '/samples/synthetic/variants/1_4_A%2FT/acmg');
      assert.equal(body.criteria, criteria);
      return { saved, variant };
    },
    _withToolScores: value => value,
    hideModal: modalId => hidden.push(modalId),
    renderAll() {},
    updateSaveHint() {},
    restoreAcmgSavedCard: (...args) => restored.push(args),
    renderVariantCard: (value, variantId, kind, { index, diseaseCheckbox }) =>
      ({ value, variantId, kind, index, diseaseCheckbox }),
    renderGeneSearchResults: async (...args) => searches.push(args),
  });
  vm.runInContext(fn('currentSnvVariant') + fn('refreshAcmgSearchCard') + fn('saveAcmgEditor'), c);
  return { c, id, state, saved, variant, origin, host, replacements, searches, hidden, restored, status };
}

for (const mode of ['candidates', 'rank']) {
  test(`saving Manual ACMG refreshes the edited cards in the open ${mode} list`, async () => {
    const f = saveFixture(mode);
    await f.c.saveAcmgEditor();
    assert.equal(f.state.data.variants[f.id], f.variant);
    assert.equal(f.state.reports.edits[f.id].ACMG_classification, f.saved.classification);
    assert.equal(f.state.reports.edits[f.id].comment, 'review notes');
    assert.deepEqual(f.hidden, ['acmg-modal']);
    assert.deepEqual(f.replacements, [4, 12].map(index => ({
      value: f.variant, variantId: f.id, kind: 'candidate', index, diseaseCheckbox: true,
    })));
    assert.deepEqual(f.searches, []);
    assert.equal(f.host.scrollTop, 275);
    assert.deepEqual(f.restored, [[f.id, f.origin, f.variant.tier]]);
  });
}

test('saving Manual ACMG reruns an open gene query and leaves a closed list alone', async () => {
  for (const mode of ['search', 'closed']) {
    const f = saveFixture(mode);
    await f.c.saveAcmgEditor();
    assert.deepEqual(f.searches, mode === 'search' ? [['all', 'PREVIOUS_QUERY']] : []);
    assert.deepEqual(f.replacements, []);
    assert.deepEqual(f.restored, [[f.id, f.origin, f.variant.tier]]);
  }
});

test('GeneBe comparison colors only the classification with the ACMG palette', () => {
  const c = vm.createContext({ escapeAttr: String, escapeHtml: String });
  vm.runInContext(['classifySignificance', 'vusSubclassForScore', 'acmgDisplayClassification',
    'acmgShortClass', 'renderGeneBeAcmgComparison'].map(fn).join(''), c);
  for (const [classification, score, short, color] of [
    ['Pathogenic', 10, 'P', 'sig-p'],
    ['Likely pathogenic', 6, 'LP', 'sig-lp'],
    ['Uncertain significance', 0, 'VUS', 'sig-vus-low'],
    ['Uncertain significance', 2, 'VUS', 'sig-vus-mid'],
    ['Uncertain significance', 4, 'VUS', 'sig-vus-high'],
    ['Uncertain significance', '', 'VUS', 'sig-vus'],
    ['Likely benign', -2, 'LB', 'sig-lb'],
    ['Benign', -7, 'B', 'sig-b'],
  ]) {
    const html = c.renderGeneBeAcmgComparison({ genebe_acmg_class: classification, genebe_acmg_score: score });
    const title = 'GeneBe：' + classification + (score === '' ? '' : ` (${score})`);
    assert.equal(html, `<span class="acmg-genebe-alt" title="${title}">GeneBe: <span class="acmg-summary-value ${color}">${short}</span></span>`);
  }
  assert.equal(c.renderGeneBeAcmgComparison({}), '');
});
