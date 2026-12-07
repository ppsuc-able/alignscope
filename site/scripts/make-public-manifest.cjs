// Convert a locally fetched sequence cache to a metadata-only public manifest.
// The output contains no sequence strings or sequence hashes.
const fs = require('node:fs');
const path = require('node:path');

const dataDir = path.join(__dirname, '../dist/data');
const source = JSON.parse(fs.readFileSync(path.join(__dirname, '../../local-data/refseq_cases.json'), 'utf8'));
const records = {};
for (const [id, item] of Object.entries(source.records)) {
  const { accession, gene, organism, start, stop, source_url } = item;
  records[id] = { accession, gene, organism, start, stop, source_url };
}
const publicManifest = {
  schema_version: 2,
  source_method: 'NCBI RefSeq accession.version and 1-based inclusive coordinates; fetch explicitly for local use',
  source_policy_url: 'https://www.ncbi.nlm.nih.gov/home/about/policies/',
  note: 'Metadata only. No biological sequence or alignment ground truth is bundled.',
  records,
  cases: source.cases,
};
fs.writeFileSync(path.join(dataDir, 'cases.json'), JSON.stringify(publicManifest, null, 2) + '\n');
console.log(`Public metadata manifest: ${Object.keys(records).length} records, ${source.cases.length} cases.`);
