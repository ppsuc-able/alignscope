// Explicitly fetch versioned RefSeq excerpts for LOCAL use or verify an existing local cache.
// Public repository and hosted website contain metadata only.
const fs = require('node:fs');
const path = require('node:path');
const { createHash } = require('node:crypto');

const publicPath = path.join(__dirname, '../dist/data/cases.json');
const localPath = path.join(__dirname, '../../local-data/refseq_cases.json');
const manifest = JSON.parse(fs.readFileSync(publicPath, 'utf8'));
const email = process.env.ALIGNSCOPE_NCBI_EMAIL;

async function main() {
  if (!email || !/^[^\s@]+@[^\s@]+\.[^\s@]+$/.test(email)) {
    throw new Error('请先设置 ALIGNSCOPE_NCBI_EMAIL 为你自己的联系邮箱。');
  }
  if (manifest.schema_version !== 2) throw new Error('公开元数据清单版本不受支持。');
  const records = {};
  for (const [key, record] of Object.entries(manifest.records)) {
    const url = new URL('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi');
    for (const [name, value] of Object.entries({
      db: 'nuccore', id: record.accession, seq_start: record.start, seq_stop: record.stop,
      rettype: 'fasta', retmode: 'text', tool: 'AlignScope', email,
    })) url.searchParams.set(name, String(value));
    const response = await fetch(url, { signal: AbortSignal.timeout(15000) });
    if (!response.ok) throw new Error(`${key}: NCBI HTTP ${response.status}`);
    const lines = (await response.text()).trim().split(/\r?\n/);
    if (!lines[0]?.startsWith(`>${record.accession}:${record.start}-${record.stop} `)) {
      throw new Error(`${key}: 返回的 accession 或坐标与清单不一致。`);
    }
    const sequence = lines.slice(1).join('').toUpperCase();
    if (!/^[ACGT]+$/.test(sequence) || sequence.length !== record.stop - record.start + 1 || sequence.length > 240) {
      throw new Error(`${key}: 返回的 DNA 长度或字符与坐标不一致。`);
    }
    const sha256 = createHash('sha256').update(sequence, 'ascii').digest('hex');
    records[key] = { ...record, sequence, sha256 };
    console.log(`${key}: ${record.accession}:${record.start}-${record.stop} SHA-256 ${sha256}`);
    await new Promise(resolve => setTimeout(resolve, 400));
  }
  if (fs.existsSync(localPath)) {
    const previous = JSON.parse(fs.readFileSync(localPath, 'utf8'));
    for (const [key, record] of Object.entries(records)) {
      const old = previous.records?.[key];
      if (old?.accession !== record.accession || old?.start !== record.start ||
          old?.stop !== record.stop || old?.sequence !== record.sequence || old?.sha256 !== record.sha256) {
        throw new Error(`${key}: NCBI 当前片段与本地缓存不同；未覆盖原文件，请人工复核。`);
      }
    }
    console.log(`核验完成：${Object.keys(records).length} 个片段与本地缓存一致。`);
    return;
  }
  const local = { ...manifest, retrieved_date: new Date().toISOString().slice(0, 10), records };
  fs.mkdirSync(path.dirname(localPath), { recursive: true });
  fs.writeFileSync(localPath, JSON.stringify(local, null, 2) + '\n', { flag: 'wx' });
  console.log(`已生成仅供本地使用的 ${localPath}；此文件被 .gitignore 排除。`);
}

main().catch(error => { console.error(`获取或核验失败：${error.message}`); process.exitCode = 1; });
