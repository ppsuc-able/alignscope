const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const { createHash, webcrypto } = require('node:crypto');
const { verifyCaseLibrary } = require('../dist/app.js');

const library = JSON.parse(fs.readFileSync(path.join(__dirname, '../dist/data/cases.json'), 'utf8'));

test('public RefSeq catalog contains metadata and no sequence strings', async () => {
  assert.equal(fs.existsSync(path.join(__dirname, '../dist/data/cases.local.json')), false,
    'Local sequence cache must stay outside the publishable dist directory');
  assert.equal(await verifyCaseLibrary(library), 7);
  assert.equal(library.cases.length, 5);
  for (const record of Object.values(library.records)) {
    assert.equal(record.sequence, undefined);
    assert.equal(record.sha256, undefined);
    assert.match(record.accession, /^NM_\d+\.\d+$/);
    assert.equal(record.source_url, `https://www.ncbi.nlm.nih.gov/nuccore/${record.accession}`);
  }
});

test('catalog rejects invalid coordinates', async () => {
  const changed = structuredClone(library);
  changed.records.hbb_1.stop = changed.records.hbb_1.start - 1;
  await assert.rejects(verifyCaseLibrary(changed), /坐标/);
});

test('optional hydrated sequence cache is SHA-256 checked', async () => {
  globalThis.crypto = webcrypto;
  const hydrated = structuredClone(library);
  for (const record of Object.values(hydrated.records)) {
    record.sequence = 'A'.repeat(record.stop - record.start + 1);
    record.sha256 = createHash('sha256').update(record.sequence, 'ascii').digest('hex');
  }
  assert.equal(await verifyCaseLibrary(hydrated), 7);
  hydrated.records.hbb_1.sequence = 'C' + hydrated.records.hbb_1.sequence.slice(1);
  await assert.rejects(verifyCaseLibrary(hydrated), /SHA-256/);
});
