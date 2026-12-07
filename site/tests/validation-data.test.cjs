const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');

test('published exploratory summary matches reproducible CSV source', () => {
  const root = path.resolve(__dirname, '../..');
  const source = fs.readFileSync(path.join(root, 'examples/validation_20261202/overview.csv'), 'utf8');
  const website = fs.readFileSync(path.join(root, 'site/dist/data/validation_overview.csv'), 'utf8');
  const page = fs.readFileSync(path.join(root, 'site/dist/index.html'), 'utf8');
  assert.equal(website, source);
  const [header, ...lines] = source.trim().split(/\r?\n/);
  const fields = header.split(',');
  assert.equal(lines.length, 2);
  for (const line of lines) {
    const values = line.split(',');
    const row = Object.fromEntries(fields.map((name, index) => [name, values[index]]));
    assert.equal(Number(row.case_count), 20);
    for (const metric of ['mean_reference_stability', 'mean_baseline_precision',
      'mean_baseline_recall', 'mean_stable_precision', 'mean_stable_recall',
      'mean_retained_fraction']) {
      assert.ok(page.includes(Number(row[metric]).toFixed(3)), `${row.scenario}: ${metric}`);
    }
  }
  assert.match(page, /不是生物学独立样本/);
});

test('published held-out summary matches the fixed synthetic run', () => {
  const root = path.resolve(__dirname, '../..');
  const source = fs.readFileSync(path.join(root, 'examples/holdout_20261205/overview.csv'), 'utf8');
  const website = fs.readFileSync(path.join(root, 'site/dist/data/holdout_overview.csv'), 'utf8');
  const page = fs.readFileSync(path.join(root, 'site/dist/index.html'), 'utf8');
  assert.equal(website, source);
  const [header, ...lines] = source.trim().split(/\r?\n/);
  const fields = header.split(',');
  assert.equal(lines.length, 4);
  for (const line of lines) {
    const values = line.split(',');
    const row = Object.fromEntries(fields.map((name, index) => [name, values[index]]));
    assert.equal(Number(row.count), 20);
    for (const metric of ['mean_reference_stability', 'mean_baseline_precision',
      'mean_baseline_recall', 'mean_stable_precision', 'mean_stable_recall',
      'mean_retained_fraction']) {
      assert.ok(page.includes(Number(row[metric]).toFixed(3)), `${row.scenario}: ${metric}`);
    }
  }
  assert.match(page, /留出种子模拟验证/);
});
