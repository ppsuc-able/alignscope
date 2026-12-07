const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const { align } = require('../dist/app.js');

const casePath = path.join(__dirname, '../../local-data/refseq_cases.json');
const scorePath = path.join(__dirname, '../../examples/refseq_scores.local.json');
const available = fs.existsSync(casePath) && fs.existsSync(scorePath);

test('browser scores for five locally fetched RefSeq pairs match Python fixtures', { skip: !available }, () => {
  const library = JSON.parse(fs.readFileSync(casePath, 'utf8'));
  const fixture = JSON.parse(fs.readFileSync(scorePath, 'utf8'));
  const config = { mode:fixture.config.mode, match:fixture.config.match,
    mismatch:fixture.config.mismatch, open:fixture.config.gap_open,
    extend:fixture.config.gap_extend };
  assert.equal(fixture.scores.length, library.cases.length);
  for (const entry of fixture.scores) {
    const item = library.cases.find(candidate => candidate.id === entry.case_id);
    assert.ok(item, entry.case_id);
    const a = library.records[item.a];
    const b = library.records[item.b];
    assert.equal(a.sha256, entry.sha256_a);
    assert.equal(b.sha256, entry.sha256_b);
    assert.ok(Math.abs(align(a.sequence, b.sequence, config).score - entry.score) < 1e-9,
      entry.case_id);
  }
});
