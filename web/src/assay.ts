// Fig. 2: checking certificates.

import { Checker, Rejected, showLine } from './vipr.ts';

interface Entry {
  file: string;
  title: string;
  note: string;
  answer: string;
}

const $ = <T extends Element>(id: string): T => {
  const e = document.getElementById(id);
  if (!e) throw new Error(`no element ${id}`);
  return e as unknown as T;
};

const REASON: Record<string, string> = { asm: 'assume', lin: 'combine', rnd: 'round', uns: 'join' };

// Changes one digit in the derivations or the claim. Deterministic for a given attempt.
export function spoil(text: string, attempt: number): { text: string; what: string } {
  const from = text.indexOf('RTP');
  const sites = [...text.slice(from).matchAll(/(?<=[\s{])-?\d+(?:\/\d+)?(?=\s)/g)].filter((m) => !/^0$/.test(m[0]));
  if (sites.length === 0) return { text, what: '' };
  const m = sites[(attempt * 7919 + 13) % sites.length]!;
  const at = from + m.index;
  const was = m[0];
  const i = was.startsWith('-') ? 1 : 0;
  const now = was.slice(0, i) + String((Number(was[i]) % 9) + 1) + was.slice(i + 1);
  return { text: text.slice(0, at) + now + text.slice(at + was.length), what: `${was} became ${now}` };
}

export function startAssay(): void {
  const select = $<HTMLSelectElement>('proof');
  const finding = $<HTMLParagraphElement>('finding');
  const button = $<HTMLButtonElement>('check');
  let list: Entry[] = [];
  let original = '';
  let text = '';
  let spoiled = '';
  let attempts = 0;
  let job = 0; // increases whenever a running check must stop

  function say(message: string, cls = ''): void {
    finding.textContent = message;
    finding.className = `verdict ${cls}`;
  }

  function streak(share: number, cls: 'run' | 'ok' | 'bad'): void {
    // A streak drawn across a black touchstone.
    let o = '';
    const colour = cls === 'bad' ? '#d8765f' : '#e3b04b';
    for (let k = 0; k < 14; ++k) {
      const y = 14 + k * 2.7 + Math.sin(k * 5.3) * 2;
      const end = 10 + 460 * share * (0.97 + 0.03 * Math.sin(k * 3.1 + 1));
      o += `<path d="M${10 + Math.abs(Math.sin(k * 2.2)) * 8} ${y.toFixed(1)}H${Math.max(10, end).toFixed(1)}" stroke="${colour}" stroke-width="${(1 + Math.abs(Math.sin(k * 1.7)) * 1.6).toFixed(1)}" opacity="${(0.35 + 0.5 * Math.abs(Math.cos(k * 1.3))).toFixed(2)}"/>`;
    }
    $('streak').innerHTML = share > 0 ? o : '';
  }

  function facts(rows: [string, string][]): void {
    $('facts').replaceChildren(
      ...rows.flatMap(([k, v]) => {
        const dt = document.createElement('dt');
        dt.textContent = k;
        const dd = document.createElement('dd');
        dd.textContent = v;
        return [dt, dd];
      }),
    );
  }

  function load(t: string): void {
    ++job;
    text = t;
    button.textContent = 'Check every line';
    $('lines').replaceChildren();
    streak(0, 'run');
    try {
      const h = new Checker(text).header;
      facts([
        ['variables', `${h.names.length}, ${h.integer.filter(Boolean).length} integer`],
        ['constraints', String(h.givens)],
        ['derived lines', String(h.derivations)],
        ['claim', h.claim.kind === 'infeasible' ? 'no integer point' : `optimum ${h.claim.lower ?? '?'}`],
      ]);
      say(spoiled ? `Spoiled: ${spoiled}. Not checked yet.` : 'Not checked yet.');
    } catch (e) {
      facts([]);
      say(`Rejected while reading: ${(e as Error).message}.`, 'bad');
    }
  }

  async function pick(): Promise<void> {
    const entry = list[Number(select.value)];
    if (!entry) return;
    $('proof-note').textContent = entry.note;
    spoiled = '';
    const mine = ++job;
    const r = await fetch(`proofs/${entry.file}`);
    if (!r.ok) {
      say(`Could not load ${entry.file}.`, 'bad');
      return;
    }
    const body = await r.text();
    if (mine !== job) return;
    original = body;
    load(original);
  }

  function check(): void {
    const mine = ++job;
    const lines = $<HTMLOListElement>('lines');
    lines.replaceChildren();
    let c: Checker;
    try {
      c = new Checker(text);
    } catch (e) {
      say(`Rejected while reading: ${(e as Error).message}.`, 'bad');
      streak(0.02, 'bad');
      return;
    }
    button.textContent = 'Checking';
    const total = c.header.derivations;
    let spent = 0;
    const finish = (message: string, cls: 'ok' | 'bad', share: number): void => {
      button.textContent = 'Check every line';
      streak(share, cls);
      say(message, cls);
    };
    const chunk = (): void => {
      if (mine !== job) return;
      const t0 = performance.now();
      try {
        // Short bursts keep the page responsive; a short proof is slowed down enough to be seen.
        const burst = Math.max(1, Math.ceil(total / 90));
        let n = 0;
        let last;
        while (!c.finished && n < burst && performance.now() - t0 < 14) {
          last = c.step();
          ++n;
        }
        spent += performance.now() - t0;
        if (last) {
          const li = document.createElement('li');
          const why = document.createElement('span');
          why.className = 'why';
          why.textContent = `${last.index}. ${REASON[last.reason] ?? last.reason}`;
          const what = document.createElement('span');
          what.textContent = showLine(last.line, c.header.names, 3);
          li.append(why, what);
          lines.append(li);
          while (lines.children.length > 9) lines.firstElementChild!.remove();
        }
        const done = c.lines.length - c.header.givens;
        streak(total === 0 ? 1 : done / total, 'run');
        say(`${done} of ${total} lines hold.`);
        if (c.finished) {
          const t1 = performance.now();
          const verdict = c.conclude();
          spent += performance.now() - t1;
          finish(`Accepted. ${verdict} ${total} ${total === 1 ? 'line' : 'lines'}, ${spent.toFixed(0)} ms of arithmetic.`, 'ok', 1);
          return;
        }
        setTimeout(chunk, 12);
      } catch (e) {
        const done = c.lines.length - c.header.givens;
        const where = e instanceof Rejected ? ` after ${done} of ${total} lines` : '';
        finish(`Rejected${where}: ${(e as Error).message}.`, 'bad', total === 0 ? 0.02 : Math.max(0.02, done / total));
      }
    };
    chunk();
  }

  button.addEventListener('click', check);
  $('spoil').addEventListener('click', () => {
    const s = spoil(original, attempts++);
    spoiled = s.what;
    load(s.text);
  });
  select.addEventListener('change', () => void pick());
  $<HTMLInputElement>('upload').addEventListener('change', (e) => {
    const f = (e.target as HTMLInputElement).files?.[0];
    if (!f) return;
    void f.text().then((body) => {
      original = body;
      spoiled = '';
      $('proof-note').textContent = `Your file, ${f.name}.`;
      load(body);
    });
  });

  void fetch('proofs/index.json')
    .then((r) => r.json())
    .then((l: Entry[]) => {
      list = l;
      list.forEach((p, i) => select.add(new Option(p.title, String(i))));
      select.value = '2';
      return pick();
    })
    .catch(() => say('The recorded certificates could not be loaded.', 'bad'));
}
