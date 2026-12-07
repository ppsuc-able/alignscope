const test = require('node:test');
const assert = require('node:assert/strict');
const { align, parseSequence, scanConfigs, substitution, analyze, reportMarkdown } = require('../dist/app.js');

const config = { mode: 'global', match: 2, mismatch: -3, open: -5, extend: -1 };

test('FASTA validation and IUPAC scoring', () => {
  assert.equal(parseSequence('>demo\nACGTN\n', 'A'), 'ACGTN');
  assert.throws(() => parseSequence('>a\nAC\n>b\nGT', 'A'), /只能包含一条/);
  assert.equal(substitution('R', 'A', config), -0.5);
});

test('global affine gaps and exact traceback', () => {
  const identical = align('ACGT', 'ACGT', config);
  assert.equal(identical.score, 8);
  assert.deepEqual(identical.pairs, [[0, 0], [1, 1], [2, 2], [3, 3]]);
  assert.equal(align('AAA', 'A', config).score, -4); // +2 plus length-2 gap (-5-1)
});

test('local mode returns an internal high-scoring block', () => {
  const result = align('TTACGG', 'CCACAA', { ...config, mode: 'local' });
  assert.equal(result.score, 4);
  assert.deepEqual(result.pairs, [[2, 2], [3, 3]]);
  assert.equal(align('AAAA', 'CCCC', { ...config, mode: 'local' }).score, 0);
});

test('scan radius produces distinct valid configurations', () => {
  const combos = scanConfigs(config);
  assert.equal(combos.length, 9);
  assert.ok(combos.some(x => x.mismatch === -3 && x.open === -5));
  assert.equal(new Set(combos.map(x => `${x.mismatch}/${x.open}`)).size, combos.length);
  assert.equal(scanConfigs(config, 2).length, 25);
  assert.throws(() => scanConfigs(config, 3), /扫描半径/);
});

test('identical sequences have stable pairs and a reproducible mentor summary', () => {
  const result = analyze('ACGT', 'ACGT', config, { radius: 2, simulated: true, seed: 42 });
  assert.equal(result.stability, 1);
  assert.equal(result.scan_results.length, 25);
  assert.equal(result.unstable_reference_pairs.length, 0);
  assert.ok(result.scan_results.every(item => item.jaccard === 1));
  const summary = reportMarkdown(result);
  assert.match(summary, /模拟 DNA（随机种子 42）/);
  assert.match(summary, /参考配对平均出现频率：100.0%/);
  assert.match(summary, /不是统计置信度/);
});

test('empty local alignments report missing stability instead of a made-up score', () => {
  const result = analyze('AAAA', 'CCCC', { ...config, mode: 'local' });
  assert.equal(result.reference.score, 0);
  assert.equal(result.stability, null);
  assert.equal(result.reference.pairs.length, 0);
  assert.equal(result.scan_results.find(item => item.is_reference).jaccard, null);
});
