// Dependency-free local preview for the browser demonstration.
const http = require('node:http');
const fs = require('node:fs');
const path = require('node:path');

const root = path.join(__dirname, 'dist');
const files = new Map([
  ['/', ['index.html', 'text/html; charset=utf-8']],
  ['/index.html', ['index.html', 'text/html; charset=utf-8']],
  ['/style.css', ['style.css', 'text/css; charset=utf-8']],
  ['/app.js', ['app.js', 'text/javascript; charset=utf-8']],
  ['/data/cases.json', ['data/cases.json', 'application/json; charset=utf-8']],
  ['/data/cases.local.json', ['../../local-data/refseq_cases.json', 'application/json; charset=utf-8']],
  ['/data/validation_overview.csv', ['data/validation_overview.csv', 'text/csv; charset=utf-8']],
]);
const port = Number(process.env.ALIGNSCOPE_PORT || 4173);

if (!Number.isInteger(port) || port < 1024 || port > 65535) {
  throw new Error('ALIGNSCOPE_PORT must be an integer from 1024 to 65535.');
}

const server = http.createServer((req, res) => {
  const pathname = new URL(req.url, 'http://127.0.0.1').pathname;
  const entry = files.get(pathname);
  if (!entry || (req.method !== 'GET' && req.method !== 'HEAD')) {
    res.writeHead(404, { 'Content-Type': 'text/plain; charset=utf-8' });
    res.end('Not found');
    return;
  }
  const [filename, contentType] = entry;
  fs.readFile(path.join(root, filename), (error, body) => {
    if (error) {
      res.writeHead(error.code === 'ENOENT' ? 404 : 500, { 'Content-Type': 'text/plain; charset=utf-8' });
      res.end(error.code === 'ENOENT' ? 'Not found' : 'Unable to read site asset');
      return;
    }
    res.writeHead(200, {
      'Content-Type': contentType,
      'Content-Length': body.length,
      'Cache-Control': 'no-store',
      'X-Content-Type-Options': 'nosniff',
    });
    res.end(req.method === 'HEAD' ? undefined : body);
  });
});

server.listen(port, '127.0.0.1', () => {
  console.log(`AlignScope local site: http://127.0.0.1:${port}/`);
});
