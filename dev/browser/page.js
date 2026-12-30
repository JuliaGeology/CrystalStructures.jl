// The page of index.html: gives the text of a file to the library (build/crystals.wasm, in a worker) and shows what it sends back.
import { Julia } from './build/crystals.worker.mjs';
const $ = (id) => document.getElementById(id);
const MINERALS = await (await fetch('data/minerals.json')).json();

let file;               // { bytes, format (0: CIF, 1: POSCAR), name }
let axes = [];          // the axes a, b, c
let scene;              // what `drawn` sent
let polygon = [];       // the corners of the lattice plane
let worked;             // whether the last call sent something other than an error

const julia = new Julia({
  failed(message) { worked = false; $('error').textContent = message[0].toUpperCase() + message.slice(1) + '.'; },
  described(name, formula, reference, doi, n, sites, contacts) {
    $('name').textContent = name;
    $('formula').replaceChildren(...formula.split(/(\d+(?:\.\d+)?)/).map((s, i) => { const e = document.createElement(i % 2 ? 'sub' : 'span'); e.textContent = s; return e; }));
    $('reference').textContent = reference ? `${reference} ` : 'The file does not say which paper the structure is from.';
    if (/^10\.\S+$/.test(doi)) { const a = document.createElement('a'); a.href = `https://doi.org/${encodeURI(doi)}`; a.textContent = `doi:${doi}`; $('reference').append(a); }
    const f = (x, d) => x.toFixed(d);
    table($('numbers'), null, [['a, b, c', `${f(n[0], 4)}, ${f(n[1], 4)}, ${f(n[2], 4)} Å`], ['α, β, γ', `${f(n[3], 2)}, ${f(n[4], 2)}, ${f(n[5], 2)}°`], ['Volume', `${f(n[6], 2)} Å³`],
      ['Density', `${f(n[7], 0)} kg/m³`], ['Sites in the cell', n[8]], ['Symmetry operations', n[9]]]);
    axes = [0, 1, 2].map((i) => Array.from(n.slice(10 + 3 * i, 13 + 3 * i)));
    table($('contacts'), ['Pair', 'in the cell', 'shortest', 'mean', 'longest (Å)'], rows(contacts));
    table($('sites').firstElementChild, ['Site', 'element', 'share', 'x', 'y', 'z'], rows(sites));
  },
  drawn(atoms, labels, bonds, edges, triangles) { scene = { atoms, labels: labels.split('\n'), bonds, edges, triangles }; upload(); },
  planed(spacing, equivalents, corners) {
    const all = equivalents.trim().split('\n');
    $('plane').textContent = `Spacing ${spacing.toFixed(4)} Å. ${all.length === 1 ? 'No other plane is equal to it by symmetry.' : `${all.length} planes are equal by symmetry: ${all.join(', ')}`}`;
    polygon = corners; upload();
  },
  converted(text) { save(new Blob([text], { type: 'text/plain' }), julia.saveAs); },
}, { keep: true });

const rows = (text) => text.split('\n').filter(Boolean).map((line) => line.split('\t'));
function table(where, head, body) {
  const row = (cells, kind) => { const r = document.createElement('tr'); for (const c of cells) { const e = document.createElement(kind); e.textContent = c; r.append(e); } return r; };
  where.replaceChildren(...(head ? [row(head, 'th')] : []), ...body.map((cells) => row(cells, 'td')));
}
function save(blob, name) {
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
const whole = (id, low, high) => Math.min(high, Math.max(low, Math.round(Number($(id).value)) || 0));
const cells = () => ['na', 'nb', 'nc'].map((id) => whole(id, 1, 4));

async function ask(name, ...args) {
  if (!file) return false;
  worked = true; $('error').textContent = '';
  try { await julia[name](file.bytes, file.bytes.length, file.format, ...args); } catch (e) { worked = false; $('error').textContent = `This could not be worked out (${e.message}).`; }
  return worked;
}
const askPlane = () => ask('plane', ...['h', 'k', 'l'].map((id) => whole(id, -20, 20)), ...cells());

async function open(text, name) {
  const before = file;
  file = { bytes: new TextEncoder().encode(text), format: /^(poscar|contcar)|\.(vasp|poscar)$/i.test(name) ? 1 : 0, name: name.replace(/\.[^.]*$/, '') };
  if (!await ask('describe')) { file = before; return; }      // (what was there stays, with the message)
  home(); await ask('draw', ...cells()); await askPlane();
  document.body.dataset.done = name;
}

for (const m of MINERALS) $('minerals').append(new Option(m, m));
$('example').onfocus = () => $('example').select();
$('example').onchange = async () => { const m = $('example').value.trim().toLowerCase(); if (!m) return; if (!MINERALS.includes(m)) $('error').textContent = `There is no ${m} among the ${MINERALS.length} minerals here.`; else await open(await (await fetch(`data/${m}.cif`)).text(), `${m}.cif`); };
$('file').onchange = async () => { const f = $('file').files[0]; if (f) { $('example').value = ''; await open(await f.text(), f.name); } };
$('view').ondragover = (e) => { e.preventDefault(); $('view').classList.add('over'); };
$('view').ondragleave = () => $('view').classList.remove('over');
$('view').ondrop = async (e) => { e.preventDefault(); $('view').classList.remove('over'); const f = e.dataTransfer.files[0]; if (f) { $('example').value = ''; await open(await f.text(), f.name); } };
for (const id of ['na', 'nb', 'nc']) $(id).onchange = async () => { if (await ask('draw', ...cells())) await askPlane(); };
for (const id of ['h', 'k', 'l']) $(id).onchange = askPlane;
for (const id of ['polyhedra', 'bonds', 'showplane']) $(id).onchange = () => upload();
for (const b of document.querySelectorAll('[data-along]')) b.onclick = () => { along(Number(b.dataset.along)); paint(); };
for (const b of document.querySelectorAll('[data-to]')) b.onclick = () => { if (file) { julia.saveAs = b.dataset.to === '1' ? `${file.name}.vasp` : `${file.name}-copy.cif`; ask('convert_file', Number(b.dataset.to)); } };
$('png').onclick = () => { if (scene) { paint(); $('canvas').toBlob((b) => save(b, `${file.name}.png`)); } };

// --- Drawing, with WebGL: atoms and bonds are copies of one ball and one rod, seen without perspective

const canvas = $('canvas'), gl = canvas.getContext('webgl2', { antialias: true, alpha: true });
let turn = [1, 0, 0, 0, 1, 0, 0, 0, 1], zoom = 1, middle = [0, 0, 0], reach = 1;      // `turn`: the rows are right, up and towards the eye
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const unit = (a) => { const n = Math.hypot(...a) || 1; return a.map((x) => x / n); };
const turned = (p) => { const q = p.map((x, i) => x - middle[i]); return [0, 3, 6].map((i) => dot(turn.slice(i, i + 3), q)); };

// look down the axis `i`, with another one as nearly upwards as can be
function along(i) { const eye = unit(axes[i]), up = axes[i === 2 ? 1 : 2], right = unit(cross(up, eye)); turn = [...right, ...cross(eye, right), ...eye]; }
function rotate(dx, dy) {
  const [cx, sx, cy, sy] = [Math.cos(dx), Math.sin(dx), Math.cos(dy), Math.sin(dy)], [r, u, e] = [0, 3, 6].map((i) => turn.slice(i, i + 3));
  const r2 = r.map((x, i) => cx * x + sx * e[i]), e2 = e.map((x, i) => cx * x - sx * r[i]);
  turn = [...r2, ...u.map((x, i) => cy * x - sy * e2[i]), ...e2.map((x, i) => cy * x + sy * u[i])];
}
function home() { along(0); rotate(-0.45, 0.3); zoom = 1; }

const LIGHT = `vec3 shade(vec3 c, vec3 n) { float d = max(dot(n, normalize(vec3(-0.4, 0.6, 1.0))), 0.0); float s = pow(max(dot(n, normalize(vec3(-0.2, 0.3, 1.0))), 0.0), 40.0); return c * (0.4 + 0.65 * d) + 0.25 * s; }`;
const HEAD = `#version 300 es
precision highp float; uniform mat3 turn; uniform vec3 middle; uniform vec2 scale; uniform float reach;
vec4 seen(vec3 p) { vec3 q = turn * (p - middle); return vec4(q.xy * scale, -q.z / (4.0 * reach), 1.0); }`;
function program(vertex, fragment) {
  const p = gl.createProgram();
  for (const [kind, text] of [[gl.VERTEX_SHADER, vertex], [gl.FRAGMENT_SHADER, fragment]]) {
    const s = gl.createShader(kind); gl.shaderSource(s, text); gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
    gl.attachShader(p, s);
  }
  gl.linkProgram(p); return p;
}
const shaded = `#version 300 es
precision highp float; in vec3 n; in vec3 c; out vec4 o; ${LIGHT} void main() { o = vec4(shade(c, normalize(n)), 1.0); }`;
const flat = `#version 300 es
precision highp float; in vec4 c; out vec4 o; void main() { o = vec4(c.rgb * c.a, c.a); }`;
const balls = gl && program(`${HEAD} in vec3 shape; in vec4 ball; in vec3 color; out vec3 n; out vec3 c; void main() { n = turn * shape; c = color; gl_Position = seen(ball.xyz + ball.w * shape); }`, shaded);
const rods = gl && program(`${HEAD} in vec3 shape; in vec3 from; in vec3 to; in vec3 color; out vec3 n; out vec3 c;
void main() { vec3 a = to - from, e = normalize(a), u = normalize(cross(e, abs(e.x) < 0.7 ? vec3(1, 0, 0) : vec3(0, 1, 0))), v = cross(e, u); vec3 s = shape.x * u + shape.y * v; n = turn * s; c = color; gl_Position = seen(from + shape.z * a + 0.09 * s); }`, shaded);
const sheets = gl && program(`${HEAD} in vec3 point; in vec4 color; out vec4 c; void main() { c = color; gl_Position = seen(point); }`, flat);

function ballShape(n = 24) {
  const at = (i, j) => { const t = Math.PI * i / n, f = Math.PI * j / n; return [Math.sin(t) * Math.cos(f), Math.sin(t) * Math.sin(f), Math.cos(t)]; }, out = [];
  for (let i = 0; i < n; i++) for (let j = 0; j < 2 * n; j++) out.push(...at(i, j), ...at(i + 1, j), ...at(i + 1, j + 1), ...at(i, j), ...at(i + 1, j + 1), ...at(i, j + 1));
  return out;
}
function rodShape(n = 14) {
  const at = (j, z) => [Math.cos(2 * Math.PI * j / n), Math.sin(2 * Math.PI * j / n), z], out = [];
  for (let j = 0; j < n; j++) out.push(...at(j, 0), ...at(j + 1, 0), ...at(j + 1, 1), ...at(j, 0), ...at(j + 1, 1), ...at(j, 1));
  return out;
}
const SHAPES = gl && [balls, rods].map((p, k) => { const data = new Float32Array(k ? rodShape() : ballShape()), b = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, data, gl.STATIC_DRAW); return { b, n: data.length / 3 }; });
let parts = [];        // what to paint: { program, vao, mode, n, copies }

// `layout`: the names and sizes of the numbers of each vertex, or of each copy of a shape
function part(prog, layout, data, mode, shape) {
  if (!data.length) return;
  const vao = gl.createVertexArray(), b = gl.createBuffer(), width = layout.reduce((s, [, n]) => s + n, 0); let at = 0;
  gl.bindVertexArray(vao);
  if (shape) { const i = gl.getAttribLocation(prog, 'shape'); gl.bindBuffer(gl.ARRAY_BUFFER, shape.b); gl.enableVertexAttribArray(i); gl.vertexAttribPointer(i, 3, gl.FLOAT, false, 0, 0); }
  gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(data), gl.STATIC_DRAW);
  for (const [name, n] of layout) { const i = gl.getAttribLocation(prog, name); gl.enableVertexAttribArray(i); gl.vertexAttribPointer(i, n, gl.FLOAT, false, 4 * width, 4 * at); if (shape) gl.vertexAttribDivisor(i, 1); at += n; }
  parts.push({ prog, vao, b, mode, n: shape ? shape.n : data.length / width, copies: shape ? data.length / width : 0 });
}

const SIZE = 0.35;      // of the balls, as a share of the radii
function upload() {
  if (!scene || !gl) return;
  for (const p of parts) { gl.deleteVertexArray(p.vao); gl.deleteBuffer(p.b); }
  parts = [];
  const { atoms, bonds, edges, triangles } = scene, atom = (i) => atoms.subarray(7 * i, 7 * i + 7), data = [];
  let low = [Infinity, Infinity, Infinity], high = low.map((x) => -x);
  for (let i = 0; i < atoms.length; i += 7) for (let k = 0; k < 3; k++) { low[k] = Math.min(low[k], atoms[i + k]); high[k] = Math.max(high[k], atoms[i + k]); }
  for (let i = 0; i < edges.length; i++) { low[i % 3] = Math.min(low[i % 3], edges[i]); high[i % 3] = Math.max(high[i % 3], edges[i]); }
  middle = low.map((x, k) => (x + high[k]) / 2);
  reach = 1; for (const list of [atoms, edges]) for (let i = 0, w = list === atoms ? 7 : 3; i < list.length; i += w) reach = Math.max(reach, Math.hypot(...middle.map((x, k) => list[i + k] - x)) + 0.6);
  for (let i = 0; i < atoms.length; i += 7) data.push(...atoms.subarray(i, i + 3), SIZE * atoms[i + 3], ...atoms.subarray(i + 4, i + 7));
  part(balls, [['ball', 4], ['color', 3]], data, gl.TRIANGLES, SHAPES[0]);
  if ($('bonds').checked) {      // each half in the colour of its atom
    const halves = [];
    for (let i = 0; i < bonds.length; i += 2) { const p = atom(bonds[i]), q = atom(bonds[i + 1]), m = [0, 1, 2].map((k) => (p[k] + q[k]) / 2); halves.push(...p.subarray(0, 3), ...m, ...p.subarray(4), ...q.subarray(0, 3), ...m, ...q.subarray(4)); }
    part(rods, [['from', 3], ['to', 3], ['color', 3]], halves, gl.TRIANGLES, SHAPES[1]);
  }
  const lines = []; for (let i = 0; i < edges.length; i += 3) lines.push(edges[i], edges[i + 1], edges[i + 2], 0.5, 0.5, 0.5, 1);
  part(sheets, [['point', 3], ['color', 4]], lines, gl.LINES);
  const faces = [];
  if ($('polyhedra').checked) for (let i = 0; i < triangles.length; i += 12) for (let k = 0; k < 9; k += 3) faces.push(...triangles.subarray(i + k, i + k + 3), ...triangles.subarray(i + 9, i + 12), 0.28);
  if ($('showplane').checked) for (let i = 3; i + 5 < polygon.length; i += 3) for (const k of [0, i, i + 3]) faces.push(...polygon.subarray(k, k + 3), 0.16, 0.47, 0.84, 0.5);
  part(sheets, [['point', 3], ['color', 4]], faces, gl.TRIANGLES);
  paint();
}

const extent = () => { const s = zoom / reach, w = canvas.width / canvas.height; return w > 1 ? [s / w, s] : [s, s * w]; };
function paint() {
  if (!gl) { $('error').textContent = 'This browser has no WebGL 2, so there is no drawing.'; return; }
  const size = canvas.getBoundingClientRect(), dense = window.devicePixelRatio || 1;
  canvas.width = Math.round(size.width * dense); canvas.height = Math.round(size.height * dense);
  gl.viewport(0, 0, canvas.width, canvas.height); gl.clearColor(0, 0, 0, 0); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
  gl.enable(gl.DEPTH_TEST); gl.enable(gl.BLEND); gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
  const s = extent();
  for (const p of parts) {
    gl.useProgram(p.prog); const at = (name) => gl.getUniformLocation(p.prog, name);
    gl.uniformMatrix3fv(at('turn'), true, turn); gl.uniform3fv(at('middle'), middle); gl.uniform2fv(at('scale'), s); gl.uniform1f(at('reach'), reach);
    gl.depthMask(!(p.prog === sheets && p.mode === gl.TRIANGLES));      // what is seen through hides nothing
    gl.bindVertexArray(p.vao);
    if (p.copies) gl.drawArraysInstanced(p.mode, 0, p.n, p.copies); else gl.drawArrays(p.mode, 0, p.n);
  }
  gl.depthMask(true); gl.bindVertexArray(null);
  const n = cells();
  axes.forEach((a, i) => { const long = Math.hypot(...a) * n[i], q = turned(a.map((x) => x * n[i] * (1 + 0.5 / long))), e = $(`axis${i}`); e.style.left = `${50 * (1 + q[0] * s[0])}%`; e.style.top = `${50 * (1 - q[1] * s[1])}%`; });
}

let held;
canvas.onpointerdown = (e) => { held = [e.clientX, e.clientY]; canvas.setPointerCapture(e.pointerId); $('tip').hidden = true; };
canvas.onpointerup = canvas.onpointercancel = () => { held = undefined; };
canvas.onpointerleave = () => { $('tip').hidden = true; };
canvas.onpointermove = (e) => {
  if (!scene) return;
  if (held) { rotate(-(e.clientX - held[0]) / 150, (e.clientY - held[1]) / 150); held = [e.clientX, e.clientY]; paint(); return; }
  const b = canvas.getBoundingClientRect(), s = extent(), x = 2 * (e.clientX - b.left) / b.width - 1, y = 1 - 2 * (e.clientY - b.top) / b.height; let best = -1, near = -Infinity;
  for (let i = 0; i < scene.atoms.length; i += 7) { const q = turned(Array.from(scene.atoms.subarray(i, i + 3))); if (Math.hypot(q[0] - x / s[0], q[1] - y / s[1]) < SIZE * scene.atoms[i + 3] && q[2] > near) { near = q[2]; best = i / 7; } }
  $('tip').hidden = best < 0;
  if (best >= 0) { $('tip').textContent = scene.labels[best]; $('tip').style.left = `${e.clientX - b.left + 12}px`; $('tip').style.top = `${e.clientY - b.top + 12}px`; }
};
canvas.addEventListener('wheel', (e) => { e.preventDefault(); zoom = Math.min(20, Math.max(0.3, zoom * Math.exp(-e.deltaY / 500))); paint(); }, { passive: false });
new ResizeObserver(() => { if (scene) paint(); }).observe(canvas);

// `?mineral=quartz` opens that one first
const first = new URLSearchParams(location.search).get('mineral');
$('example').value = MINERALS.includes(first) ? first : 'spinel'; $('example').onchange();
