const test = require('node:test');
const assert = require('node:assert/strict');
const cases = require('../../examples/parity_cases.json');
const { align } = require('../dist/app.js');

test('browser alignment matches shared Python fixtures', () => {
  for (const item of cases) {
    const config = { mode:item.mode, match:2, mismatch:-3, open:-5, extend:-1 };
    const result = align(item.a, item.b, config);
    assert.ok(Math.abs(result.score-item.score)<1e-9, JSON.stringify(item));
    assert.deepEqual(result.pairs, item.pairs, JSON.stringify(item));
  }
});
