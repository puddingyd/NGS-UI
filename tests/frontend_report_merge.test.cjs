const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const test = require('node:test');
const source = fs.readFileSync(path.join(__dirname, '../frontend/app.js'), 'utf8');
function fn(name) {
  const start = source.indexOf(`function ${name}(`);
  assert.ok(start >= 0, name);
  return source.slice(start, source.indexOf('\n}\n', start) + 3);
}
function block(startText) {
  const start = source.indexOf(startText);
  assert.ok(start >= 0, startText);
  return source.slice(start, source.indexOf('};', start) + 2);
}
const context = vm.createContext({});
vm.runInContext(
  block('const REPORT_MERGE_FIELDS =') + '\n' + fn('_reportSnapshot') + fn('_reportSame') +
  fn('_reportPlain') + fn('_reportMergeValue') + fn('_reportMerge') + fn('_reportSetPath'),
  context,
);
const merge = (b, m, t) => JSON.parse(JSON.stringify(context._reportMerge(b, m, t)));

test('different variants merge without conflict', () => {
  const base = { status: { a: '1' }, comment: 'x' };
  const mine = { status: { a: '1', b: '2' }, comment: 'x' };
  const theirs = { status: { a: '1', c: 'C' }, comment: 'x' };
  const { merged, conflicts } = merge(base, mine, theirs);
  assert.deepEqual(conflicts, []);
  assert.deepEqual(merged.status, { a: '1', b: '2', c: 'C' });
});

test('different fields of the same variant edit merge', () => {
  const base = { edits: { v: { comment: '' } } };
  const mine = { edits: { v: { comment: 'mine' } } };
  const theirs = { edits: { v: { comment: '', selected_transcript_key: 'T2' } } };
  const { merged, conflicts } = merge(base, mine, theirs);
  assert.deepEqual(conflicts, []);
  assert.deepEqual(merged.edits.v, { comment: 'mine', selected_transcript_key: 'T2' });
});

test('both changed the same item: conflict, theirs kept until chosen', () => {
  const base = { status: { a: '1' }, comment: 'x' };
  const mine = { status: { a: '2' }, comment: 'mine' };
  const theirs = { status: { a: 'C' }, comment: 'theirs' };
  const { merged, conflicts } = merge(base, mine, theirs);
  assert.deepEqual(conflicts.map(c => c.path), [['status', 'a'], ['comment']]);
  assert.equal(merged.status.a, 'C');
  assert.equal(merged.comment, 'theirs');
  for (const c of conflicts) context._reportSetPath(merged, c.path, c.mine);
  assert.equal(merged.status.a, '2');
  assert.equal(merged.comment, 'mine');
});

test('the same change on both sides is not a conflict', () => {
  const { merged, conflicts } = merge({ tags: [] }, { tags: ['x'] }, { tags: ['x'] });
  assert.deepEqual(conflicts, []);
  assert.deepEqual(merged.tags, ['x']);
});

test('removing a status on one side wins when the other did not touch it', () => {
  const base = { status: { a: '1', b: '2' } };
  const mine = { status: { b: '2' } };
  const theirs = { status: { a: '1', b: '2', c: '1' } };
  const { merged, conflicts } = merge(base, mine, theirs);
  assert.deepEqual(conflicts, []);
  assert.deepEqual(merged.status, { b: '2', c: '1' });
});

test('removed by me, changed by them: conflict; choosing mine removes it', () => {
  const merged0 = merge({ status: { a: '1' } }, { status: {} }, { status: { a: '2' } });
  assert.equal(merged0.conflicts.length, 1);
  const { merged, conflicts } = context._reportMerge({ status: { a: '1' } }, { status: {} }, { status: { a: '2' } });
  context._reportSetPath(merged, conflicts[0].path, conflicts[0].mine);
  assert.equal('a' in merged.status, false);
});

test('snapshot keeps only reviewer fields', () => {
  const snap = JSON.parse(JSON.stringify(context._reportSnapshot({
    status: { a: '1' }, revision: 4, updated_at: 't', category_revision: 'r', yield: 1, comment: 'c',
  })));
  assert.deepEqual(snap, { status: { a: '1' }, comment: 'c' });
});
