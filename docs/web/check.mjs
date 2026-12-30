// Runs the compiled library on every mineral and on damaged files, in Node.js 24 or later: node docs/web/check.mjs [folder of the page]
import { readFileSync, readdirSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import assert from 'node:assert/strict';

const site = resolve(process.argv[2] ?? import.meta.dirname);
const { load } = await import(pathToFileURL(join(site, 'build', 'crystals.mjs')));
let got = {};
const keep = (name) => (...values) => { got[name] = values; };
const names = ['failed', 'described', 'drawn', 'planed', 'converted'];
const lib = await load({ imports: Object.fromEntries(names.map((n) => [n, keep(n)])) });
const ask = (name, text, format, ...args) => { got = {}; const b = new TextEncoder().encode(text); lib[name](b, b.length, format, ...args); return got; };

let files = 0, damaged = 0, refused = 0;
for (const f of readdirSync(join(site, 'data')).filter((f) => f.endsWith('.cif'))) {
  const text = readFileSync(join(site, 'data', f), 'utf8');
  const said = ask('describe', text, 0).described, volume = Number(/^_cell_volume\s+([\d.]+)/m.exec(text)[1]);
  assert(said, `${f}: ${got.failed}`);
  assert(Math.abs(said[4][6] / volume - 1) < 1e-3 && said[2].length > 20, `${f}: volume or reference`);
  assert(ask('draw', text, 0, 2, 1, 1).drawn[0].length > 0 && ask('plane', text, 0, 1, 1, 1, 1, 1, 1).planed[2].length >= 9, `${f}: drawing`);
  const copy = ask('describe', ask('convert_file', text, 0, 0).converted[0], 0).described;
  assert(Math.abs(copy[4][7] / said[4][7] - 1) < 1e-4 && copy[2] === said[2] && copy[3] === said[3], `${f}: written and read back`);
  const flat = ask('convert_file', text, 0, 1);      // a shared site cannot be written as a POSCAR
  if (flat.converted) assert.equal(ask('describe', flat.converted[0], 1).described[4][8], said[4][8]); else assert.match(flat.failed[0], /shared/);
  // cut short, and with a line left out: either it reads or it says why not, and the library goes on
  const lines = text.split('\n');
  for (let k = 0; k < lines.length; k += 20) for (const bad of [lines.slice(0, k), lines.toSpliced(k, 1)]) {
    const r = ask('describe', bad.join('\n'), 0); assert(r.described || r.failed?.[0].length > 5); damaged++; if (r.failed) refused++;
  }
  files++;
}
console.log(`${files} minerals read, drawn and written; ${damaged} damaged files, ${refused} refused with a reason`);
