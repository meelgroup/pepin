export const GRID = 1024;

/** Half-open rectangle of grid points: x0 <= x < x1, y0 <= y < y1. */
export interface Box { x0: number; y0: number; x1: number; y1: number }
/** Ids increase in the order the dots were sampled. */
export interface Dot { id: number; x: number; y: number; box: number }

export type StepKind = 'arrive' | 'forget' | 'shrink' | 'scatter' | 'overflow' | 'done';
export interface Step {
    kind: StepKind;
    kept: Dot[];
    removed: Dot[];
    added: Dot[];
    /** The sampling probability is 2^-expbit. */
    expbit: number;
    halvings: number;
}

export const area = (b: Box): number => (b.x1 - b.x0) * (b.y1 - b.y0);
export const contains = (b: Box, p: { x: number; y: number }): boolean =>
    p.x >= b.x0 && p.x < b.x1 && p.y >= b.y0 && p.y < b.y1;

export function unionArea(boxes: readonly Box[]): number {
    const cuts = (v: number[]) => [...new Set(v)].sort((a, b) => a - b);
    const xs = cuts(boxes.flatMap(b => [b.x0, b.x1]));
    const ys = cuts(boxes.flatMap(b => [b.y0, b.y1]));
    let total = 0;
    for (let i = 1; i < xs.length; i++) {
        for (let j = 1; j < ys.length; j++) {
            const cell = { x0: xs[i - 1]!, y0: ys[j - 1]!, x1: xs[i]!, y1: ys[j]! };
            if (boxes.some(b => contains(b, { x: cell.x0, y: cell.y0 }))) total += area(cell);
        }
    }
    return total;
}

export class Rng {
    constructor(private s: number) {}

    /** mulberry32 */
    u32(): number {
        this.s = (this.s + 0x6D2B79F5) | 0;
        let t = this.s;
        t = Math.imul(t ^ (t >>> 15), t | 1);
        t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
        return (t ^ (t >>> 14)) >>> 0;
    }
    /** Uniform in [0, 1) with 53 bits. */
    float(): number {
        return ((this.u32() >>> 5) * 2 ** 26 + (this.u32() >>> 6)) / 2 ** 53;
    }
    below(n: number): number { return Math.floor(this.float() * n); }

    /** Binomial(n, 2^-expbit) by skipping between successes: O(n*p) */
    binomial(n: number, expbit: number): number {
        if (expbit === 0) return n;
        const logq = Math.log1p(-(2 ** -expbit));
        let count = 0;
        let at = -1;
        for (;;) {
            at += 1 + Math.floor(Math.log(1 - this.float()) / logq);
            if (at >= n) return count;
            count++;
        }
    }
    /** k distinct values from [0, n), Floyd's algorithm */
    distinct(k: number, n: number): number[] {
        const chosen = new Set<number>();
        for (let j = n - k; j < n; j++) {
            const t = this.below(j + 1);
            chosen.add(chosen.has(t) ? j : t);
        }
        return [...chosen];
    }
}

/** The algorithm of PepinInt::add_clause, on 2D boxes instead of DNF clauses. */
export class Sim {
    readonly boxes: Box[] = [];
    bucket: Dot[] = [];
    expbit = 0;
    private rng: Rng;
    private nextId = 0;

    constructor(readonly thresh: number, seed: number) { this.rng = new Rng(seed); }

    estimate(): number { return this.bucket.length * 2 ** this.expbit; }

    *add(box: Box): Generator<Step, void> {
        const idx = this.boxes.push(box) - 1;
        yield this.step('arrive');

        const [inside, outside] = split(this.bucket, d => contains(box, d));
        this.bucket = outside;
        yield this.step('forget', { removed: inside });

        const n = area(box);
        let halvings = 0;
        while (n > this.thresh * 2 ** (this.expbit + halvings)) halvings++;
        if (halvings > 0) yield this.halve('shrink', halvings);

        // Pepin draws only the count here and picks points after the thinning below;
        // placing them first has the same distribution and can be shown.
        const width = box.x1 - box.x0;
        const added = this.rng.distinct(this.rng.binomial(n, this.expbit), n)
            .map(i => ({ id: this.nextId++, x: box.x0 + i % width, y: box.y0 + Math.floor(i / width), box: idx }));
        this.bucket = this.bucket.concat(added);
        yield this.step('scatter', { added });

        while (this.bucket.length >= this.thresh) yield this.halve('overflow', 1);
        yield this.step('done');
    }

    run(boxes: readonly Box[]): number {
        for (const b of boxes) for (const _ of this.add(b)) { /* drain */ }
        return this.estimate();
    }

    private halve(kind: StepKind, halvings: number): Step {
        this.expbit += halvings;
        const [kept, removed] = split(this.bucket, () => {
            for (let i = 0; i < halvings; i++) if (this.rng.u32() >>> 31) return false;
            return true;
        });
        this.bucket = kept;
        return this.step(kind, { removed, halvings });
    }

    private step(kind: StepKind, extra: Partial<Step> = {}): Step {
        return {
            kind, kept: this.bucket, removed: [], added: [],
            expbit: this.expbit, halvings: 0, ...extra,
        };
    }
}

function split<T>(xs: readonly T[], pred: (x: T) => boolean): [T[], T[]] {
    const yes: T[] = [];
    const no: T[] = [];
    for (const x of xs) (pred(x) ? yes : no).push(x);
    return [yes, no];
}
