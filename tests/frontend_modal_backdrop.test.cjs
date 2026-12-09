const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const test = require('node:test');
const root = path.join(__dirname, '../frontend');
const source = fs.readFileSync(path.join(root, 'modal_backdrop.js'), 'utf8');

function fixture() {
  const listeners = new Map();
  const windowListeners = new Map();
  const backdrop = { id: 'gene-search-modal' };
  const card = { id: 'card' };
  const nested = { id: 'nested-modal' };
  let hit;
  const document = {
    addEventListener(type, callback, capture) {
      assert.equal(capture, true, type + ' must run before delegated handlers');
      listeners.set(type, callback);
    },
    elementFromPoint: () => hit,
  };
  const window = { addEventListener(type, callback) { windowListeners.set(type, callback); } };
  vm.runInNewContext(source, { document, window });
  const event = (type, target, options = {}) => {
    const e = { target, detail: 1, button: 0, pointerId: 1, isPrimary: true,
      clientX: 10, clientY: 10, ...options };
    if (type === 'pointerup') hit = Object.hasOwn(options, 'hit') ? options.hit : target;
    listeners.get(type)(e);
    return e;
  };
  return { event, backdrop, card, nested, windowListeners,
    isClick: (e, node = backdrop) => window.NgsModalBackdrop.isClick(e, node) };
}

test('press and release directly on the same backdrop closes, including small click jitter', () => {
  const { event, backdrop, isClick } = fixture();
  event('pointerdown', backdrop);
  event('pointermove', backdrop, { clientX: 12 });
  event('pointerup', backdrop, { clientX: 12 });
  assert.equal(isClick(event('click', backdrop)), true);
  assert.equal(isClick(event('click', backdrop)), false, 'completed gesture is consumed');
});

test('text selection from the card to the backdrop is not a backdrop click even if click targets the common ancestor', () => {
  const { event, backdrop, card, isClick } = fixture();
  event('pointerdown', card);
  event('pointermove', backdrop, { clientX: 200 });
  event('pointerup', backdrop, { clientX: 200 });
  assert.equal(isClick(event('click', backdrop)), false);
});

test('backdrop-to-card, backdrop-to-different-modal and card-to-card do not dismiss', () => {
  for (const pair of [['backdrop', 'card'], ['backdrop', 'nested'], ['card', 'card']]) {
    const f = fixture();
    f.event('pointerdown', f[pair[0]]);
    f.event('pointerup', f[pair[1]]);
    const click = f.event('click', f.backdrop);
    assert.equal(f.isClick(click), false, pair.join(' → '));
    assert.equal(f.isClick(click, f.nested), false);
  }
});

test('even a drag returning to its origin does not dismiss; new normal click still works', () => {
  const { event, backdrop, isClick } = fixture();
  event('pointerdown', backdrop);
  event('pointermove', backdrop, { clientX: 50 });
  event('pointermove', backdrop, { clientX: 10 });
  event('pointerup', backdrop);
  assert.equal(isClick(event('click', backdrop)), false);
  event('pointerdown', backdrop);
  event('pointerup', backdrop);
  assert.equal(isClick(event('click', backdrop)), true);
});

test('pointer capture cannot make a release over card or outside viewport an outside click', () => {
  const { event, backdrop, card, isClick } = fixture();
  event('pointerdown', backdrop);
  event('pointerup', backdrop, { hit: card });
  assert.equal(isClick(event('click', backdrop)), false);
  event('pointerdown', backdrop);
  event('pointerup', backdrop, { hit: null });
  assert.equal(isClick(event('click', backdrop)), false);
});

test('cancellation, blur, right-click, secondary pointer, and synthetic/keyboard click cannot dismiss', () => {
  const f = fixture(), { event, backdrop, isClick } = f;
  event('pointerdown', backdrop); event('pointercancel', backdrop);
  event('pointerup', backdrop); assert.equal(isClick(event('click', backdrop)), false);
  event('pointerdown', backdrop); event('pointerup', backdrop); f.windowListeners.get('blur')();
  assert.equal(isClick(event('click', backdrop)), false);
  event('pointerdown', backdrop, { button: 2 }); event('pointerup', backdrop, { button: 2 });
  assert.equal(isClick(event('click', backdrop)), false);
  event('pointerdown', backdrop, { isPrimary: false }); event('pointerup', backdrop);
  assert.equal(isClick(event('click', backdrop)), false);
  event('pointerdown', backdrop); event('pointerup', backdrop);
  assert.equal(isClick(event('click', backdrop, { detail: 0 })), false);
  assert.equal(isClick(event('click', backdrop)), false);
});

test('only the clicked nested backdrop is eligible; bubbling cannot dismiss its parent', () => {
  const { event, backdrop, nested, isClick } = fixture();
  event('pointerdown', nested); event('pointerup', nested);
  const click = event('click', nested);
  assert.equal(isClick(click, nested), true);
  assert.equal(isClick(click, backdrop), false);
});

test('all production backdrop handlers use the shared guard and both HTML pages load it first', () => {
  const read = file => fs.readFileSync(path.join(root, file), 'utf8');
  const main = read('index.html'), phenotype = read('phenotype/index.html');
  for (const html of [main, phenotype]) {
    assert.ok(html.indexOf('modal_backdrop.js') >= 0);
    assert.ok(html.indexOf('modal_backdrop.js') < html.indexOf('documents.js'));
    assert.ok(html.indexOf('modal_backdrop.js') < html.indexOf('pheno_predict.js'));
  }
  const count = (file, n) =>
    assert.equal((read(file).match(/NgsModalBackdrop\?\.isClick\(/g) || []).length, n, file);
  count('app.js', 3); // two one-shot report dialogs and generic .modal
  count('host_settings.js', 1);
  count('documents.js', 2);
  count('hpo_graph.js', 1);
  count('pheno_predict.js', 1);
  count('phenotype/app.js', 2); // counseling records and gene drawer
  assert.match(read('app.js'), /if \(t\.id === "sample-loading-modal" \|\| t\.id === "report-conflict-modal"\) return/);
});
