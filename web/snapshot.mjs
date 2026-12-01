// Draws the stone to a standalone SVG for the README: node --experimental-strip-types snapshot.mjs OUT
import { readFileSync, writeFileSync } from 'node:fs';
import { drawScene, drawTree, sceneAt, visibleNodes } from './src/draw.ts';
import { run } from './src/planar.ts';
import { Q } from './src/rational.ts';

const css = readFileSync(new URL('public/style.css', import.meta.url), 'utf8');
const engraving = css.slice(css.indexOf('/* engraving */'), css.indexOf('@media (max-width: 860px)'));
const root = css.slice(css.indexOf(':root {') + 7, css.indexOf('color-scheme'));
const F = (a, b, c) => ({ a: [Q.of(a), Q.of(b)], b: Q.of(c), kind: 'given' });
const frame = [F(1, 0, 10), F(0, 1, 10)];
function panel(sides, c, method, at, gem) {
  const given = sides.map((s) => F(...s));
  const r = run({ c: c.map((v) => Q.of(v)), facets: [...given, ...frame] }, method, 40, 63);
  const t = Math.round((r.events.length - 1) * at);
  return { art: `<g style="--gem:${gem}">${drawScene(sceneAt(r, t, given, frame, c))}</g>`, tree: drawTree(visibleNodes(r, t)), gem };
}
const a = panel([[-1, 3, 6], [7, 1, 35]], [7, 9], 'cuts', 1, '140, 47, 57');
const b = panel([[2, 3, 33], [5, 2, 44], [-4, 3, 11], [3, -4, 14], [-3, -4, -13]], [4, 5], 'simplex', 1, '190, 120, 30');
const c = panel([[-7, 8, 5], [8, -7, 4], [5, 6, 71]], [1, 1], 'branch', 1, '45, 105, 135');
const defs = `<defs><pattern id="hatch" width="5" height="5" patternUnits="userSpaceOnUse" patternTransform="rotate(38)"><path d="M0 0V5" class="hatch"/></pattern><pattern id="hatch2" width="4" height="4" patternUnits="userSpaceOnUse" patternTransform="rotate(-52)"><path d="M0 0V4" class="hatch fine"/></pattern><clipPath id="frame"><rect x="40" y="20" width="420" height="420"/></clipPath></defs>`;
const cell = (p, x, text) => `<g transform="translate(${x} 20)">${p.art}<text x="250" y="492" text-anchor="middle" font-size="19" font-style="italic" fill="#2a2017">${text}</text></g>`;
writeFileSync(
  process.argv[2],
  `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1500 540" font-family="Palatino, Georgia, serif"><style>svg{${root.trim()}}${engraving}</style>${defs}<rect width="1500" height="540" fill="#f6efdf"/><rect x="8" y="8" width="1484" height="524" fill="none" stroke="#2a2017"/>${cell(b, 10, 'Simplex: along the edges to the best corner')}${cell(a, 505, 'Cuts: ground down to the lattice')}${cell(c, 1000, 'Cleaving: split until nothing better is left')}</svg>\n`,
);
