import { el } from './dom.js';
import { Renderer } from './render.js';
import { GRID, Sim, area, contains, unionArea, type Box, type Dot, type Step, type StepKind } from './sim.js';

const DEFAULT_BOXES: Box[] = [
    { x0: 90, y0: 130, x1: 330, y1: 350 },
    { x0: 230, y0: 240, x1: 560, y1: 520 },
    { x0: 620, y0: 90, x1: 900, y1: 330 },
    { x0: 420, y0: 180, x1: 860, y1: 640 },
    { x0: 110, y0: 560, x1: 400, y1: 930 },
    { x0: 300, y0: 440, x1: 700, y1: 820 },
    { x0: 700, y0: 700, x1: 960, y1: 950 },
    { x0: 150, y0: 300, x1: 780, y1: 760 },
];
const DURATION: Record<StepKind, number> = {
    arrive: 800, forget: 1100, shrink: 1100, scatter: 1100, overflow: 1100, done: 700,
};

const canvas = el<HTMLCanvasElement>('universe');
const playButton = el<HTMLButtonElement>('play');
const threshInput = el<HTMLInputElement>('thresh');
const speedInput = el<HTMLSelectElement>('speed');
const reducedMotion = matchMedia('(prefers-reduced-motion: reduce)').matches;

const fmt = (n: number) => Math.round(n).toLocaleString('en-US');
const dots = (n: number) => `${fmt(n)} dot${n === 1 ? '' : 's'}`;
const prob = (expbit: number) => expbit === 0 ? '1' : `1/${fmt(2 ** expbit)}`;
const signedPct = (x: number) => `${x < 0 ? '−' : '+'}${Math.abs(x * 100).toFixed(1)}%`;
const newSeed = () => Math.floor(Math.random() * 2 ** 32);

let boxes = [...DEFAULT_BOXES];
let sim: Sim;
let steps: Iterator<Step, void> | null = null;
let step: Step | null = null;
let t = 1;
let playing = false;
let lastFrame: number | null = null;
let draft: Box | null = null;
let highlight: Dot | null = null;
let settled: { boxes: number; estimate: number; exact: number; summed: number } | null = null;

const renderer = new Renderer(canvas, () => draw());

function draw(): void {
    if (sim) renderer.draw({ boxes: sim.boxes, bucket: sim.bucket, step, t, draft, highlight, reducedMotion });
}

function restart(): void {
    sim = new Sim(Number(threshInput.value), newSeed());
    steps = step = settled = null;
    t = 1;
    updatePanel();
}

/** Moves to the next step; false once every box has been processed. */
function advance(): boolean {
    for (;;) {
        if (!steps) {
            const next = boxes[sim.boxes.length];
            if (!next) {
                step = null;
                t = 1;
                updatePanel();
                return false;
            }
            steps = sim.add(next);
        }
        const r = steps.next();
        if (!r.done) {
            step = r.value;
            t = 0;
            if (step.kind === 'done') {
                settled = {
                    boxes: sim.boxes.length,
                    estimate: sim.estimate(),
                    exact: unionArea(sim.boxes),
                    summed: sim.boxes.reduce((a, b) => a + area(b), 0),
                };
            }
            updatePanel();
            return true;
        }
        steps = null;
    }
}

function duration(s: Step): number {
    const idle = (s.kind === 'forget' || s.kind === 'shrink') && s.removed.length === 0;
    return (idle ? 0.7 : 1) * DURATION[s.kind];
}

function frame(now: number): void {
    const dt = lastFrame === null ? 0 : Math.min(now - lastFrame, 100);
    lastFrame = now;
    if (step && t < 1) t = Math.min(1, t + dt * Number(speedInput.value) / duration(step));
    if (t >= 1 && playing && !advance()) setPlaying(false);
    draw();
    if (playing || t < 1) requestAnimationFrame(frame);
    else lastFrame = null;
}

function animate(): void {
    if (lastFrame === null) {
        lastFrame = performance.now();
        requestAnimationFrame(frame);
    }
}

function setPlaying(on: boolean): void {
    playing = on;
    updatePlayButton();
    if (on) animate();
}

const finished = () => !step && sim.boxes.length === boxes.length;

function updatePlayButton(): void {
    playButton.textContent = playing ? 'Pause' : finished() ? 'Replay' : 'Play';
}

function caption(): string {
    if (!step) return '';
    const i = sim.boxes.length;
    const n = area(sim.boxes[i - 1]!);
    const p = prob(step.expbit);
    switch (step.kind) {
        case 'arrive':
            return `Box ${i} arrives. It covers ${fmt(n)} points.`;
        case 'forget':
            return step.removed.length === 0
                ? `No dots lie inside box ${i}, so nothing to forget.`
                : `${dots(step.removed.length)} inside box ${i} forgotten. This box now decides for all of its points, `
                    + 'so the overlap cannot be counted twice.';
        case 'shrink':
            return `Box ${i} alone would overfill the bucket, so p is halved `
                + `${step.halvings === 1 ? 'once' : `${step.halvings} times`} to ${p}`
                + (step.kept.length + step.removed.length === 0 ? '.'
                    : `, and every dot flips a coin each time: ${dots(step.removed.length)} dropped.`);
        case 'scatter':
            return `Each point of box ${i} is picked with p = ${p}. That gives ${dots(step.added.length)} `
                + `(${(n * 2 ** -step.expbit).toFixed(1)} expected), placed at random.`;
        case 'overflow':
            return `The bucket reached its limit of ${sim.thresh}. p is halved to ${p} and every dot flips a coin: `
                + `${dots(step.removed.length)} dropped.`;
        case 'done':
            return `Box ${i} is done. Every point covered so far is in the bucket with probability exactly ${p}, `
                + 'however many boxes cover it.';
    }
}

function updateBucketList(): void {
    highlight = null;
    const active = step ? sim.boxes.length - 1 : -1;
    const removed = new Set(step?.removed);
    const listed = [...sim.bucket, ...removed].sort((a, b) => b.id - a.id);
    el('bucket-list').replaceChildren(...listed.map(d => {
        const li = document.createElement('li');
        const mark = document.createElement('span');
        const gone = removed.has(d);
        const fresh = !gone && d.box === active;
        mark.className = 'mark';
        mark.textContent = gone ? '×' : fresh ? '+' : '';
        li.classList.toggle('gone', gone);
        li.classList.toggle('fresh', fresh);
        const text = document.createElement('span');
        text.className = 'sample';
        text.textContent = `${String(d.x).padStart(4)},${String(d.y).padStart(4)}`;
        li.append(mark, text);
        li.addEventListener('pointerenter', () => { highlight = d; draw(); });
        li.addEventListener('pointerleave', () => { highlight = null; draw(); });
        return li;
    }));
    el('bucket-empty').hidden = listed.length > 0;
}

function updatePanel(): void {
    updateBucketList();
    el('caption').textContent = caption();
    for (const li of document.querySelectorAll<HTMLElement>('#steps li')) {
        li.classList.toggle('active', li.dataset['step'] === step?.kind);
    }
    const size = step ? step.kept.length : sim.bucket.length;
    el('bucket-count').textContent = `${size} / ${sim.thresh}`;
    el('bucket-fill').style.width = `${Math.min(100, 50 * size / sim.thresh)}%`;
    el('prob').textContent = prob(step ? step.expbit : sim.expbit);
    el('settled-label').textContent = settled ? `Result after box ${settled.boxes}` : 'No result yet';
    el('estimate').textContent = settled ? fmt(settled.estimate) : '–';
    el('exact').textContent = settled ? fmt(settled.exact) : '–';
    el('error').textContent = settled ? signedPct(settled.estimate / settled.exact - 1) : '–';
    el('summed').textContent = settled
        ? `${fmt(settled.summed)} (${signedPct(settled.summed / settled.exact - 1)})` : '–';
    el('box-count').textContent = `${sim.boxes.length} of ${boxes.length}`;
    el('thresh-value').textContent = threshInput.value;
    updatePlayButton();
}

function addBox(b: Box): void {
    boxes.push(b);
    updatePanel();
    setPlaying(true);
}

function randomBox(): Box {
    const side = () => 120 + Math.floor(Math.random() * 380);
    const [w, h] = [side(), side()];
    const x0 = Math.floor(Math.random() * (GRID - w));
    const y0 = Math.floor(Math.random() * (GRID - h));
    return { x0, y0, x1: x0 + w, y1: y0 + h };
}

playButton.addEventListener('click', () => {
    if (!playing && finished()) restart();
    setPlaying(!playing);
});
el('step').addEventListener('click', () => {
    if (finished()) restart();
    playing = false;
    advance();
    draw();
    animate();
});
el('restart').addEventListener('click', () => { restart(); setPlaying(true); });
el('random-box').addEventListener('click', () => addBox(randomBox()));
el('clear').addEventListener('click', () => {
    boxes = [];
    restart();
    setPlaying(false);
    draw();
});
el('default-boxes').addEventListener('click', () => {
    boxes = [...DEFAULT_BOXES];
    restart();
    setPlaying(true);
});
threshInput.addEventListener('input', () => {
    restart();
    draw();
});

let dragFrom: { x: number; y: number } | null = null;
canvas.addEventListener('pointerdown', e => {
    if (e.pointerType === 'touch' || e.button !== 0) return; // touch must keep scrolling the page
    dragFrom = renderer.toGrid(e);
    canvas.setPointerCapture(e.pointerId);
});
canvas.addEventListener('pointermove', e => {
    const p = renderer.toGrid(e);
    if (dragFrom) {
        draft = {
            x0: Math.min(dragFrom.x, p.x), y0: Math.min(dragFrom.y, p.y),
            x1: Math.max(dragFrom.x, p.x), y1: Math.max(dragFrom.y, p.y),
        };
        draw();
        return;
    }
    const covering = sim.boxes.flatMap((b, i) => contains(b, p) ? [i + 1] : []);
    const last = covering.at(-1);
    el('hover').textContent = last === undefined
        ? 'This point is in no box, so it is never sampled.'
        : covering.length === 1 ? `This point is covered by box ${last} only.`
            : `This point is covered by boxes ${covering.join(', ')}. Only the last one, box ${last}, decides whether it is in the bucket.`;
});
canvas.addEventListener('pointerleave', () => { el('hover').textContent = el('hover').dataset['hint']!; });
const endDrag = (commit: boolean) => {
    const b = draft;
    dragFrom = draft = null;
    if (commit && b && b.x1 - b.x0 >= 8 && b.y1 - b.y0 >= 8) addBox(b);
    draw();
};
canvas.addEventListener('pointerup', () => endDrag(true));
canvas.addEventListener('pointercancel', () => endDrag(false));

restart();
if (!reducedMotion) setPlaying(true);
