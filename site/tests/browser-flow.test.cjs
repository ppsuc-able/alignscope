const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const { webcrypto } = require('node:crypto');

test('page initializes, computes results, and imports a FASTA file', async () => {
  const html = fs.readFileSync(path.join(__dirname, '../dist/index.html'), 'utf8');
  const script = fs.readFileSync(path.join(__dirname, '../dist/app.js'), 'utf8');
  const ids = [...html.matchAll(/\bid="([^"]+)"/g)].map(match => match[1]);
  const elements = new Map();
  const makeElement = () => ({
    value: '', dataset: {}, disabled: true, children: [], textContent: '',
    listeners: {}, classList: { toggle() {}, add() {}, remove() {} },
    addEventListener(name, handler) { this.listeners[name] = handler; },
    append(...children) { this.children.push(...children); },
    replaceChildren() { this.children = []; },
  });
  for (const id of ids) elements.set(id, makeElement());
  for (const [id, value] of Object.entries({ mode: 'global', match: '2', mismatch: '-3', 'gap-open': '-5', 'gap-extend': '-1', seed: '42', radius: '1' })) {
    elements.get(id).value = value;
  }
  const context = {
    crypto: webcrypto,
    TextEncoder,
    setTimeout,
    fetch: async () => ({ ok: true, json: async () => JSON.parse(fs.readFileSync(path.join(__dirname, '../dist/data/cases.json'), 'utf8')) }),
    document: {
      getElementById(id) { assert.ok(elements.has(id), `Missing element #${id}`); return elements.get(id); },
      createElement: makeElement,
      addEventListener() {},
    },
  };
  const canvasContext = new Proxy({}, { get(target, key) { return target[key] || (() => {}); } });
  elements.get('pair-canvas').width = 920;
  elements.get('pair-canvas').height = 300;
  elements.get('pair-canvas').getContext = () => canvasContext;
  vm.runInNewContext(script, context, { filename: 'app.js' });

  assert.notEqual(elements.get('metric-score').textContent, '—');
  assert.equal(elements.get('metric-configs').textContent, '9');
  assert.equal(elements.get('scan-rows').children.length, 9, elements.get('message').textContent);
  assert.equal(elements.get('export-md').disabled, false);

  for (let attempt=0;attempt<30 && elements.get('case-cards').children.length===0;attempt++) {
    await new Promise(resolve => setTimeout(resolve, 10));
  }
  assert.equal(elements.get('record-count').textContent, '7', elements.get('case-status').textContent);
  assert.equal(elements.get('case-cards').children.length, 5);
  assert.match(elements.get('case-status').textContent, /只提供.*版本与坐标/);
  assert.equal(elements.get('case-cards').children[0].children.at(-1).disabled, true);
  assert.equal(elements.get('run-library').disabled, true);

  const fileInput = elements.get('file-a');
  await fileInput.listeners.change({ target: { files: [{ size: 8, name: 'input.fa', text: async () => '>A\nACGT' }], value: '' } });
  assert.equal(elements.get('seq-a').value, '>A\nACGT');
  assert.equal(elements.get('seq-a').dataset.simulated, 'false');
  assert.match(elements.get('result-meta').textContent, /用户输入序列/);
});
