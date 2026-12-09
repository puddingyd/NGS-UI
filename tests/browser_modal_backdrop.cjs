// Actual drag across a modal boundary, using the production backdrop guard
// and generic modal handler. Synthetic text only; no running backend needed.
const { chromium } = require('playwright');
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');
const root = path.resolve(__dirname, '../frontend');
const source = fs.readFileSync(path.join(root, 'app.js'), 'utf8');
const start = source.indexOf('function showModal(id)');
const end = source.indexOf('// ---- Shared category editor', start);
assert(start >= 0 && end >= 0);
(async () => {
  const browser = await chromium.launch({ headless: true,
    executablePath: process.env.CHROME_EXECUTABLE_PATH || undefined });
  try {
    const page = await browser.newPage({ viewport: { width: 900, height: 700 } });
    await page.setContent(`<!doctype html><style>
      .modal {position:fixed;inset:0;display:grid;place-items:center;background:rgba(0,0,0,.5)}
      .hidden {display:none}
      .modal-card {width:380px;height:240px;background:white;padding:30px}
      #nested-modal .modal-card {width:260px;height:140px}
      #selection {font:18px sans-serif;user-select:text}
    </style>
    <div id="gene-search-modal" class="modal"><div class="modal-card"><p id="selection">This is selectable variant text. Drag outside the modal without closing it.</p>
    <textarea id="comment">unsaved reviewer comment</textarea>
    <button data-close="gene-search-modal">Close</button></div></div>
    <div id="nested-modal" class="modal hidden"><div class="modal-card">Nested modal</div></div>
    <div id="sample-loading-modal" class="modal hidden"><div class="modal-card">Loading</div></div>
    <div id="report-conflict-modal" class="modal hidden"><div class="modal-card">Conflict</div></div>
    <div id="category-manager-modal" class="modal hidden"></div>`);
    await page.addScriptTag({ path: path.join(root, 'modal_backdrop.js') });
    await page.addScriptTag({ content: source.slice(start, end) });
    const modal = page.locator('#gene-search-modal');
    const box = await page.locator('#selection').boundingBox();
    const card = await modal.locator('.modal-card').boundingBox();
    const outside = { x: card.x + card.width + 50, y: box.y + 10 };
    const drag = async (from, to) => {
      await page.mouse.move(from.x, from.y);
      await page.mouse.down();
      await page.mouse.move(to.x, to.y, { steps: 15 });
      await page.mouse.up();
    };
    await drag({ x: box.x + 7, y: box.y + 10 }, outside);
    assert.equal(await modal.isVisible(), true);
    assert((await page.evaluate(() => getSelection().toString())).length > 0, 'text remains selected');
    assert.equal(await page.locator('#comment').inputValue(), 'unsaved reviewer comment');
    // Outside-to-inside and outside-to-outside drags are not clicks.
    await drag(outside, { x: box.x + 7, y: box.y + 10 });
    await drag(outside, { x: outside.x + 20, y: outside.y + 40 });
    assert.equal(await modal.isVisible(), true);
    await page.mouse.click(outside.x, outside.y);
    assert.equal(await modal.isHidden(), true);
    // Nested backdrop closes only the nested modal.
    await page.evaluate(() => { showModal('gene-search-modal'); showModal('nested-modal'); });
    await page.mouse.click(30, 30);
    assert.equal(await page.locator('#nested-modal').isHidden(), true);
    assert.equal(await modal.isVisible(), true);
    await modal.locator('[data-close]').click();
    assert.equal(await modal.isHidden(), true);
    await page.evaluate(() => showModal('gene-search-modal'));
    await page.keyboard.press('Escape');
    assert.equal(await modal.isHidden(), true);
    for (const id of ['sample-loading-modal', 'report-conflict-modal']) {
      await page.evaluate(id => showModal(id), id);
      await page.mouse.click(30, 30);
      await page.keyboard.press('Escape');
      assert.equal(await page.locator('#' + id).isVisible(), true);
      await page.evaluate(id => hideModal(id), id);
    }
    console.log('Modal text selection, drags, genuine clicks, nested backdrop, buttons, Escape and protected modals passed.');
  } finally { await browser.close(); }
})().catch(error => { console.error(error); process.exitCode = 1; });
