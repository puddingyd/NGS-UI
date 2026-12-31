const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {pathToFileURL} = require('node:url');

// hla.js is an ES module without a package.json type; load a .mjs copy.
const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'hla-'));
const copy = path.join(dir, 'hla.mjs');
fs.copyFileSync(path.join(__dirname, '../frontend/hla.js'), copy);
const load = () => import(pathToFileURL(copy));
test.after(() => fs.rmSync(dir, {recursive: true}));

test('allele cells: homozygous, single, no call and one DRB4', async () => {
  const {alleleCells} = await load();
  assert.deepEqual(alleleCells({status: 'called', alleles: [{allele: 'A*02:01'}, {allele: 'A*02:01'}]}), ['A*02:01', 'A*02:01']);
  assert.equal(alleleCells({status: 'single', alleles: [{allele: 'DPB1*05:01'}]})[0], 'DPB1*05:01');
  assert.match(alleleCells({status: 'single', alleles: [{allele: 'DPB1*05:01'}]})[1], /可能是同型合子/);
  assert.deepEqual(alleleCells({status: 'no_call', alleles: []}), ['無法判定', '—']);
  assert.deepEqual(alleleCells({status: 'called', alleles: [{allele: 'DRB4*01:03'}]}), ['DRB4*01:03', '—']);
});

test('notes list indistinguishable alleles and a differing T1K result', async () => {
  const {rowNotes, qualityText} = await load();
  const also = ['a', 'b', 'c', 'd', 'e', 'f', 'g'].map(x => `DQA1*${x}`);
  assert.match(rowNotes({status: 'called', alleles: [{allele: 'DQA1*03:03', also}]})[0], /DQA1\*e 等 7 個無法區分/);
  const row = {status: 'called', tool: 'OptiType', alleles: [{allele: 'A*02:01', also: []}],
    check: {same: false, alleles: [{allele: 'A*02:07'}]}};
  assert.match(rowNotes(row)[0], /T1K 的結果不同：A\*02:07/);
  assert.equal(qualityText(row), 'T1K 結果不同');
  assert.equal(qualityText({tool: 'T1K', alleles: [{quality: 12}, {quality: 14}]}), '12／14');
  assert.equal(qualityText({tool: 'T1K', alleles: []}), '—');
});

test('card sits between ROH and Secondary findings and stays visible for TITAN', async () => {
  const html = fs.readFileSync(path.join(__dirname, '../frontend/index.html'), 'utf8');
  const css = fs.readFileSync(path.join(__dirname, '../frontend/style.css'), 'utf8');
  assert.ok(html.indexOf('id="card-roh"') < html.indexOf('id="card-hla"'));
  assert.ok(html.indexOf('id="card-hla"') < html.indexOf('id="cat-acmg-sf-c"'));
  assert.match(html, /class="sidebar-link sub" data-target="card-hla"/);
  assert.doesNotMatch(css, /#card-hla/);
});
