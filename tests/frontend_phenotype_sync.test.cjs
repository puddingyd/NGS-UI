const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const test = require('node:test');
const source = fs.readFileSync(path.join(__dirname, '../frontend/phenotype/app.js'), 'utf8');
const main = fs.readFileSync(path.join(__dirname, '../frontend/app.js'), 'utf8');

function form() {
  const hpo = [], panels = [], statuses = [], calls = [];
  const fixed = new Map();
  const ids = {'patient-code': {value: 'S1'}, 'patient-mrn': {value: 'M1'}};
  let next = {content: 'old'};
  let preview;
  const row = (rows, prefix) => {
    const r = {id: `${prefix}${rows.length + 1}`, weight: {value: 1}, querySelector() { return this.weight; }};
    rows.push(r); return r;
  };
  const ctx = vm.createContext({
    document: {
      getElementById: id => ids[id],
      querySelector: () => null,
      querySelectorAll: selector => selector.includes('input') ? [] : selector.startsWith('.phenotype-row') ? hpo : panels,
    },
    URLSearchParams, hpoById: {}, fixedPanelKeys: new Set(['Fixed']), selectedFixedPanels: fixed,
    loadedPhenotypeView: null, refreshingPhenotype: false, loadedPhenotypeSidecar: false,
    clearAllRows: () => { hpo.length = 0; }, clearAllPanelRows: () => { panels.length = 0; },
    clearSelectedFixedPanels: () => fixed.clear(), syncFixedPanelUiFromState: () => {},
    createRow: () => row(hpo, 'row-'), createPanelRow: () => row(panels, 'panel-row-'),
    selectTerm: (i, id, label) => Object.assign(hpo[i - 1], {idValue: id, label}),
    selectPanel: (i, name) => Object.assign(panels[i - 1], {name}),
    updatePreview: () => { preview = [...hpo.map(r => r.idValue).filter(Boolean), ...fixed.keys(), ...panels.map(r => r.name).filter(Boolean)]; },
    _collectHpoAndPanelLines: () => [...hpo.filter(r => r.idValue).map(r => `${r.idValue}:${r.weight.value}`), ...[...fixed].map(([key, w]) => `${key}:${w}`), ...panels.filter(r => r.name).map(r => `${r.name}:${r.weight.value}`)],
    _collectCustomPanels: () => [], showStatus: message => statuses.push(message),
    fetch: async (url, options) => { calls.push({url, options}); return {ok: true, json: async () => next}; },
  });
  vm.runInContext(source.slice(source.indexOf('function applyLoadedPhenotype('), source.indexOf('async function loadPatient()')), ctx);
  ctx.applyLoadedPhenotype({hpo: [{phenotype: 'HP:OLD', label: 'Old', weight: 1}], panels: [{name: 'Previous', weight: 1}]});
  ctx.rememberPhenotypeView('old');
  return {ctx, hpo, panels, fixed, ids, statuses, calls, setNext: body => { next = body; }, preview: () => preview};
}

test('default notification replaces HPO, fixed/free panels, weights and preview; empty clears all', async () => {
  const f = form();
  f.setNext({content: 'new', hpo: [{phenotype: 'HP:NEW', label: 'New', weight: 3}], panels: [{name: 'Fixed', weight: 2}, {name: 'Custom', weight: 4}]});
  await f.ctx.refreshLoadedPhenotype();
  assert.equal(f.calls[0].options.cache, 'no-store');
  assert.deepEqual(f.preview(), ['HP:NEW', 'Fixed', 'Custom']);
  assert.equal(f.hpo[0].weight.value, 3);
  assert.equal(f.fixed.get('Fixed'), 2);
  assert.equal(f.panels[0].weight.value, 4);
  f.setNext({content: 'header', hpo: [], panels: []});
  await f.ctx.refreshLoadedPhenotype();
  assert.deepEqual(f.preview(), []);
  assert.equal(f.hpo.length, 5);
  assert.equal(f.panels.length, 1);
});

test('refresh does not overwrite unsaved HPO edits or use a different patient', async () => {
  const f = form();
  f.hpo[0].weight.value = 9;
  f.setNext({content: 'new', hpo: [], panels: []});
  await f.ctx.refreshLoadedPhenotype();
  assert.equal(f.hpo[0].weight.value, 9);
  assert.match(f.statuses.at(-1), /未儲存/);
  f.ids['patient-mrn'].value = 'OTHER';
  await f.ctx.refreshLoadedPhenotype();
  assert.equal(f.calls.length, 1);
});

test('main starts analysis with a single phenotype POST and notifies only on successful default sync', async () => {
  const calls = [], notices = [], els = new Map();
  const ctx = vm.createContext({
    state: {currentLIS: 'S1', index: [], data: {active_analysis: 'default'}},
    phenoEdit: {hpo: [{phenotype: 'HP:NEW'}], panels: []},
    document: {getElementById: id => { if (!els.has(id)) els.set(id, {classList: {toggle() {}}}); return els.get(id); }},
    _setJobStatus: () => {}, _startJobPolling: () => {}, loadSample: async () => {}, renderAll: () => {},
    escapeHtml: s => s,
    apiPost: async (url, payload) => { calls.push({url, payload}); return {patient_phenotype_synced: payload.version === 'default', top10: [], job_id: 'job'}; },
    BroadcastChannel: class { postMessage(value) { notices.push(value); } close() {} },
  });
  vm.runInContext(main.slice(main.indexOf('async function startAnalysis('), main.indexOf('function _startJobPolling(')), ctx);
  await ctx.startAnalysis({version: 'default', mode: 'overwrite'});
  assert.deepEqual(calls.map(c => c.url), ['/samples/S1/phenotype', '/samples/S1/jobs/exomiser_lirical']);
  assert.equal(calls[0].payload.clear_sidecars, true);
  assert.equal(notices.length, 1);
  await ctx.startAnalysis({version: 'trial', mode: 'new'});
  assert.equal(calls[2].payload.clear_sidecars, false);
  assert.equal(notices.length, 1);
});
