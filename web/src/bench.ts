// Fig. 1: the interactive stone.

import { drawDial, drawScene, drawTree, fromPx, fromPy, px, py, sceneAt, segment, SIZE, visibleNodes } from './draw.ts';
import { run, type Facet, type Method, type Run } from './planar.ts';
import { Q } from './rational.ts';

interface Side {
  a: number;
  b: number;
  c: number;
}
interface Stone {
  name: string;
  gem: string;
  objective: [number, number];
  sides: Side[];
}

const STONES: Stone[] = [
  { name: 'Garnet, after Gomory', gem: '140, 47, 57', objective: [7, 9], sides: [{ a: -1, b: 3, c: 6 }, { a: 7, b: 1, c: 35 }] },
  { name: 'Emerald, two machines', gem: '38, 110, 84', objective: [5, 4], sides: [{ a: 6, b: 4, c: 24 }, { a: 1, b: 2, c: 6 }] },
  { name: 'Topaz, five flats', gem: '190, 120, 30', objective: [4, 5], sides: [{ a: 2, b: 3, c: 33 }, { a: 5, b: 2, c: 44 }, { a: -4, b: 3, c: 11 }, { a: 3, b: -4, c: 14 }, { a: -3, b: -4, c: -13 }] },
  { name: 'Aquamarine, long and narrow', gem: '45, 105, 135', objective: [1, 1], sides: [{ a: -7, b: 8, c: 5 }, { a: 8, b: -7, c: 4 }, { a: 5, b: 6, c: 71 }] },
  { name: 'Amethyst sliver, no whole point', gem: '95, 60, 120', objective: [2, 3], sides: [{ a: 3, b: 3, c: 14 }, { a: -3, b: -3, c: -13 }] },
];

const $ = <T extends Element>(id: string): T => {
  const e = document.getElementById(id);
  if (!e) throw new Error(`no element ${id}`);
  return e as unknown as T;
};

// Frame sides: the stone is always inside 0..SIZE.
const FRAME: Facet[] = [
  { a: [Q.of(1), Q.of(0)], b: Q.of(SIZE), kind: 'given' },
  { a: [Q.of(0), Q.of(1)], b: Q.of(SIZE), kind: 'given' },
];

const toFacet = (s: Side): Facet => ({ a: [Q.of(s.a), Q.of(s.b)], b: Q.of(s.c), kind: 'given' });
const clampInt = (v: number, lo: number, hi: number): number => Math.max(lo, Math.min(hi, Math.round(v)));

// Integer normal closest to a direction, at most nine in each entry.
export function integerDirection(x: number, y: number): [number, number] {
  const m = Math.max(Math.abs(x), Math.abs(y)) || 1;
  let best: [number, number] = [1, 0];
  let bestErr = Infinity;
  for (let k = 1; k <= 9; ++k) {
    const p: [number, number] = [Math.round((x / m) * k), Math.round((y / m) * k)];
    const err = Math.abs(Math.atan2(p[0] * y - p[1] * x, p[0] * x + p[1] * y)) + k * 0.002;
    if (err < bestErr) {
      bestErr = err;
      best = p;
    }
  }
  return best;
}

export function startBench(): void {
  const svg = $<SVGSVGElement>('stone');
  const art = $<SVGGElement>('art');
  const handleLayer = $<SVGGElement>('handles');
  const preset = $<HTMLSelectElement>('preset');
  const scrub = $<HTMLInputElement>('scrub');
  const ledger = $<HTMLUListElement>('ledger');
  const play = $<HTMLButtonElement>('play');
  const dial = $<SVGSVGElement>('dial');

  let sides: Side[] = [];
  let objective: [number, number] = [1, 1];
  let method: Method = 'cuts';
  let result: Run;
  let t = 0;
  let timer = 0;

  STONES.forEach((s, i) => preset.add(new Option(s.name, String(i))));

  function solve(): void {
    result = run({ c: objective.map((v) => Q.of(v)), facets: [...sides.map(toFacet), ...FRAME] }, method, 40, 63);
    scrub.max = String(result.events.length - 1);
  }

  function show(): void {
    t = Math.max(0, Math.min(result.events.length - 1, t));
    scrub.value = String(t);
    $('count').textContent = `${t} of ${result.events.length - 1}`;
    art.innerHTML = drawScene(sceneAt(result, t, sides.map(toFacet), FRAME, objective));
    const log = $<HTMLOListElement>('log');
    log.replaceChildren(
      ...result.events.slice(Math.max(0, t - 4), t + 1).map((e) => {
        const li = document.createElement('li');
        li.textContent = e.text;
        return li;
      }),
    );
    const nodes = visibleNodes(result, t);
    const tree = drawTree(nodes);
    const ts = $<SVGSVGElement>('tree');
    ts.setAttribute('viewBox', `0 0 ${tree.width} ${tree.height}`);
    ts.innerHTML = tree.markup;
    ts.style.display = nodes.length > 0 ? 'block' : 'none';
    $('tree-note').textContent =
      nodes.length === 0 ? 'Choose cleaving above to grow the tree.' : `${nodes.length} ${nodes.length === 1 ? 'piece' : 'pieces'}. Gold is a whole point, crossed is empty, pale cannot improve.`;
    const last = result.events[result.events.length - 1]!;
    $('verdict').textContent = t === result.events.length - 1 ? last.text : result.events[t]!.text;
    $<HTMLButtonElement>('back').disabled = t === 0;
    $<HTMLButtonElement>('step').disabled = t === result.events.length - 1;
    $('objective').textContent = linear(objective);
  }

  function linear(c: readonly [number, number]): string {
    const term = (v: number, n: string): string => `${Math.abs(v) === 1 ? '' : Math.abs(v) + ' '}${n}`;
    if (c[0] === 0 && c[1] === 0) return '0';
    if (c[0] === 0) return (c[1] < 0 ? '− ' : '') + term(c[1], 'y');
    const first = (c[0] < 0 ? '− ' : '') + term(c[0], 'x');
    return c[1] === 0 ? first : `${first} ${c[1] < 0 ? '−' : '+'} ${term(c[1], 'y')}`;
  }

  function stop(): void {
    if (timer) clearInterval(timer);
    timer = 0;
    play.textContent = 'Run';
  }

  // After an edit the finished result is shown at once.
  function edited(): void {
    stop();
    solve();
    t = result.events.length - 1;
    show();
    drawDialNow();
    placeHandles();
  }

  function drawDialNow(): void {
    dial.innerHTML = drawDial(objective);
    dial.setAttribute('aria-valuetext', linear(objective));
    dial.setAttribute('aria-valuenow', String(Math.round((Math.atan2(objective[1], objective[0]) * 180) / Math.PI)));
  }

  // ---- handles
  function handle(label: string, square: boolean, move: (x: number, y: number) => void, key: (dx: number, dy: number) => void): SVGGElement {
    const g = document.createElementNS('http://www.w3.org/2000/svg', 'g');
    g.setAttribute('class', 'handle');
    g.setAttribute('tabindex', '0');
    g.setAttribute('role', 'slider');
    g.setAttribute('aria-label', label);
    g.innerHTML = `<circle class="hit" r="22"/>` + (square ? '<rect class="grip" x="-7" y="-7" width="14" height="14"/>' : '<circle class="grip" r="9"/>');
    g.addEventListener('pointerdown', (e) => {
      e.preventDefault();
      g.setPointerCapture(e.pointerId);
      g.focus({ preventScroll: true });
      const on = (ev: PointerEvent): void => {
        const box = svg.getBoundingClientRect();
        const k = 480 / box.width;
        move(fromPx((ev.clientX - box.left) * k), fromPy((ev.clientY - box.top) * k));
      };
      const off = (): void => {
        g.removeEventListener('pointermove', on);
        g.removeEventListener('pointerup', off);
        g.removeEventListener('pointercancel', off);
      };
      g.addEventListener('pointermove', on);
      g.addEventListener('pointerup', off);
      g.addEventListener('pointercancel', off);
    });
    g.addEventListener('keydown', (e) => {
      const d: Record<string, [number, number]> = { ArrowRight: [1, 0], ArrowLeft: [-1, 0], ArrowUp: [0, 1], ArrowDown: [0, -1] };
      const v = d[e.key];
      if (!v) return;
      e.preventDefault();
      key(v[0], v[1]);
    });
    return g;
  }

  let grips: { move: SVGGElement; tilt: SVGGElement; arm: SVGLineElement }[] = [];

  function buildHandles(): void {
    handleLayer.replaceChildren();
    grips = sides.map((_, i) => {
      const arm = document.createElementNS('http://www.w3.org/2000/svg', 'line');
      arm.setAttribute('class', 'arm');
      const moveG = handle(
        `Move facet ${i + 1}`,
        false,
        (x, y) => {
          const s = sides[i]!;
          s.c = clampInt(s.a * x + s.b * y, -99, 199);
          edited();
          fillLedger();
        },
        (dx, dy) => {
          const s = sides[i]!;
          s.c = clampInt(s.c + dx + dy, -99, 199);
          edited();
          fillLedger();
        },
      );
      const tiltG = handle(
        `Tilt facet ${i + 1}`,
        true,
        (x, y) => {
          const s = sides[i]!;
          const m = middle(s);
          // The line through the fixed middle and the pointer; keep the side it faces.
          let [nx, ny] = [y - m[1], -(x - m[0])];
          if (Math.hypot(nx, ny) < 0.2) return;
          if (nx * s.a + ny * s.b < 0) [nx, ny] = [-nx, -ny];
          turnTo(s, nx, ny, m);
        },
        (dx, dy) => {
          const s = sides[i]!;
          const m = middle(s);
          const step = ((dx + dy) * 6 * Math.PI) / 180;
          const a = Math.atan2(s.b, s.a) + step;
          turnTo(s, Math.cos(a), Math.sin(a), m);
        },
      );
      handleLayer.append(arm, tiltG, moveG);
      return { move: moveG, tilt: tiltG, arm };
    });
    placeHandles();
  }

  function turnTo(s: Side, nx: number, ny: number, m: readonly [number, number]): void {
    const [a, b] = integerDirection(nx, ny);
    if (a === s.a && b === s.b) return;
    s.a = a;
    s.b = b;
    s.c = clampInt(a * m[0] + b * m[1], -99, 199);
    edited();
    fillLedger();
  }

  function middle(s: Side): [number, number] {
    const seg = segment(toFacet(s));
    if (seg) return [(seg[0][0] + seg[1][0]) / 2, (seg[0][1] + seg[1][1]) / 2];
    // Off the plate: the nearest point of the frame in the direction of the line.
    const k = s.c / (s.a * s.a + s.b * s.b || 1);
    return [Math.max(0, Math.min(SIZE, s.a * k)), Math.max(0, Math.min(SIZE, s.b * k))];
  }

  function placeHandles(): void {
    sides.forEach((s, i) => {
      const g = grips[i];
      if (!g) return;
      const m = middle(s);
      const len = Math.hypot(s.a, s.b) || 1;
      const seg = segment(toFacet(s));
      let d: [number, number] = [(-s.b / len) * 1.5, (s.a / len) * 1.5];
      if (seg) {
        const half = Math.hypot(seg[1][0] - seg[0][0], seg[1][1] - seg[0][1]) / 2;
        const k = Math.min(1.5, Math.max(0.9, half * 0.6)) / 1.5;
        d = [d[0] * k, d[1] * k];
      }
      const inside = (p: readonly [number, number]): boolean => p[0] >= 0 && p[0] <= SIZE && p[1] >= 0 && p[1] <= SIZE;
      let p: [number, number] = [m[0] + d[0], m[1] + d[1]];
      if (!inside(p)) p = [m[0] - d[0], m[1] - d[1]];
      g.move.setAttribute('transform', `translate(${px(m[0]).toFixed(1)} ${py(m[1]).toFixed(1)})`);
      g.tilt.setAttribute('transform', `translate(${px(p[0]).toFixed(1)} ${py(p[1]).toFixed(1)})`);
      for (const [k, v] of [['x1', px(m[0])], ['y1', py(m[1])], ['x2', px(p[0])], ['y2', py(p[1])]] as const) g.arm.setAttribute(k, v.toFixed(1));
      const text = `${linear([s.a, s.b])} ≤ ${s.c}`;
      for (const h of [g.move, g.tilt]) h.setAttribute('aria-valuetext', text);
      g.move.setAttribute('aria-valuenow', String(s.c));
      g.tilt.setAttribute('aria-valuenow', String(Math.round((Math.atan2(s.b, s.a) * 180) / Math.PI)));
    });
  }

  // ---- ledger
  function fillLedger(): void {
    const active = document.activeElement;
    if (active instanceof HTMLInputElement && ledger.contains(active)) return; // do not disturb typing
    ledger.replaceChildren(
      ...sides.map((s, i) => {
        const li = document.createElement('li');
        const num = (k: keyof Side, label: string): HTMLInputElement => {
          const e = document.createElement('input');
          e.type = 'number';
          e.step = '1';
          e.min = k === 'c' ? '-99' : '-9';
          e.max = k === 'c' ? '199' : '9';
          e.value = String(s[k]);
          e.setAttribute('aria-label', `Facet ${i + 1}, ${label}`);
          e.addEventListener('change', () => {
            const v = clampInt(Number(e.value) || 0, Number(e.min), Number(e.max));
            const was = s[k];
            s[k] = v;
            if (s.a === 0 && s.b === 0) s[k] = was;
            e.value = String(s[k]);
            edited();
          });
          return e;
        };
        const span = (text: string, ...e: Element[]): HTMLElement => {
          const q = document.createElement('span');
          q.className = 'eq';
          q.append(...e, text);
          return q;
        };
        const del = document.createElement('button');
        del.type = 'button';
        del.textContent = 'Remove';
        del.setAttribute('aria-label', `Remove facet ${i + 1}`);
        del.addEventListener('click', () => {
          sides.splice(i, 1);
          buildHandles();
          edited();
          fillLedger();
        });
        li.append(span(' x +', num('a', 'coefficient of x')), span(' y ≤', num('b', 'coefficient of y')), num('c', 'right-hand side'), del);
        return li;
      }),
    );
    $<HTMLButtonElement>('add').disabled = sides.length >= 7;
  }

  function choose(k: number): void {
    const s = STONES[k]!;
    stop();
    sides = s.sides.map((v) => ({ ...v }));
    objective = [...s.objective];
    document.documentElement.style.setProperty('--gem', s.gem);
    solve();
    t = 0;
    buildHandles();
    fillLedger();
    drawDialNow();
    show();
  }

  preset.addEventListener('change', () => choose(Number(preset.value)));
  document.querySelectorAll<HTMLInputElement>('input[name="method"]').forEach((r) =>
    r.addEventListener('change', () => {
      if (!r.checked) return;
      method = r.value as Method;
      stop();
      solve();
      t = 0;
      show();
    }),
  );
  scrub.addEventListener('input', () => {
    stop();
    t = Number(scrub.value);
    show();
  });
  $('step').addEventListener('click', () => {
    stop();
    ++t;
    show();
  });
  $('back').addEventListener('click', () => {
    stop();
    --t;
    show();
  });
  play.addEventListener('click', () => {
    if (timer) {
      stop();
      return;
    }
    if (t >= result.events.length - 1) t = -1;
    play.textContent = 'Pause';
    const tick = (): void => {
      ++t;
      show();
      if (t >= result.events.length - 1) stop();
    };
    timer = window.setInterval(tick, 700);
    tick();
  });
  $('add').addEventListener('click', () => {
    const taken = sides.length * 37;
    const a = (taken * Math.PI) / 180;
    const [x, y] = integerDirection(Math.abs(Math.cos(a)) + 0.1, Math.abs(Math.sin(a)) + 0.1);
    sides.push({ a: x, b: y, c: clampInt((x + y) * 5, -99, 199) });
    buildHandles();
    edited();
    fillLedger();
  });

  // ---- dial
  dial.setAttribute('tabindex', '0');
  dial.setAttribute('role', 'slider');
  dial.setAttribute('aria-label', 'Direction of the objective, in degrees');
  dial.setAttribute('aria-valuemin', '-180');
  dial.setAttribute('aria-valuemax', '180');
  const aim = (x: number, y: number): void => {
    const c = integerDirection(x, y);
    if (c[0] === objective[0] && c[1] === objective[1]) return;
    objective = c;
    edited();
  };
  dial.addEventListener('pointerdown', (e) => {
    e.preventDefault();
    dial.focus({ preventScroll: true });
    dial.setPointerCapture(e.pointerId);
    const on = (ev: PointerEvent): void => {
      const b = dial.getBoundingClientRect();
      aim(ev.clientX - b.left - b.width / 2, b.top + b.height / 2 - ev.clientY);
    };
    const off = (): void => {
      dial.removeEventListener('pointermove', on);
      dial.removeEventListener('pointerup', off);
      dial.removeEventListener('pointercancel', off);
    };
    dial.addEventListener('pointermove', on);
    dial.addEventListener('pointerup', off);
    dial.addEventListener('pointercancel', off);
    on(e);
  });
  dial.addEventListener('keydown', (e) => {
    const d = e.key === 'ArrowLeft' || e.key === 'ArrowUp' ? 1 : e.key === 'ArrowRight' || e.key === 'ArrowDown' ? -1 : 0;
    if (!d) return;
    e.preventDefault();
    const before = objective;
    for (let k = 1; k <= 8 && objective === before; ++k) {
      const a = Math.atan2(before[1], before[0]) + (d * k * 4 * Math.PI) / 180;
      aim(Math.cos(a), Math.sin(a));
    }
  });

  choose(0);
}
