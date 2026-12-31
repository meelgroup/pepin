import { GRID, type Box, type Dot, type Step } from './sim.js';

export interface Scene {
    /** Boxes already in the stream; the last one is active while `step` is set. */
    boxes: readonly Box[];
    bucket: readonly Dot[];
    step: Step | null;
    /** Progress of the current step's animation, 0..1 */
    t: number;
    draft: Box | null;
    highlight: Dot | null;
    reducedMotion: boolean;
}

const clamp01 = (x: number) => Math.min(1, Math.max(0, x));
const easeOut = (x: number) => 1 - (1 - x) ** 3;

export class Renderer {
    private ctx: CanvasRenderingContext2D;
    private px = 1;
    private dotR = 4;
    private colors!: Record<'surface' | 'ink' | 'muted' | 'dot' | 'fresh', string>;

    constructor(private canvas: HTMLCanvasElement, private onChange: () => void) {
        this.ctx = canvas.getContext('2d')!;
        this.readColors();
        matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => {
            this.readColors();
            this.onChange();
        });
        new ResizeObserver(() => { this.resize(); this.onChange(); }).observe(canvas);
        this.resize();
    }

    toGrid(e: PointerEvent): { x: number; y: number } {
        const r = this.canvas.getBoundingClientRect();
        const g = (v: number) => Math.round(clamp01(v) * GRID);
        return { x: g((e.clientX - r.left) / r.width), y: g((e.clientY - r.top) / r.height) };
    }

    private readColors(): void {
        const css = getComputedStyle(document.documentElement);
        const v = (n: string) => css.getPropertyValue(n).trim();
        this.colors = {
            surface: v('--surface'), ink: v('--ink'), muted: v('--muted'),
            dot: v('--dot'), fresh: v('--fresh'),
        };
    }

    private resize(): void {
        const dpr = window.devicePixelRatio || 1;
        this.px = this.canvas.clientWidth || 1;
        this.dotR = this.px < 500 ? 3 : 4;
        this.canvas.width = this.canvas.height = Math.round(this.px * dpr);
        this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    }

    draw(s: Scene): void {
        this.scene(s);
        if (s.highlight) this.ring(s.highlight);
    }

    private scene(s: Scene): void {
        const { ctx, px, colors } = this;
        ctx.globalAlpha = 1;
        ctx.fillStyle = colors.surface;
        ctx.fillRect(0, 0, px, px);

        const active = s.step ? s.boxes.length - 1 : -1;
        s.boxes.forEach((b, i) => {
            if (i !== active) this.box(b, colors.muted, 0.14, 1, String(i + 1));
        });
        if (active >= 0) {
            const slide = s.step!.kind === 'arrive' && !s.reducedMotion ? 1 - easeOut(s.t) : 0;
            this.box(s.boxes[active]!, colors.fresh, 0.16, 2, String(active + 1), slide * GRID);
        }
        if (s.draft) this.box(s.draft, colors.fresh, 0.1, 1, '');

        const step = s.step;
        const colorOf = (d: Dot) => d.box === active ? colors.fresh : colors.dot;
        if (!step) {
            for (const d of s.bucket) this.dot(d, colorOf(d), 1);
            return;
        }
        const added = new Set(step.added);
        for (const d of step.kept) if (!added.has(d)) this.dot(d, colorOf(d), 1);
        step.added.forEach((d, i) => {
            const start = 0.7 * i / step.added.length;
            this.dot(d, colors.fresh, s.reducedMotion ? 1 : easeOut(clamp01((s.t - start) / 0.3)));
        });
        if (s.t < 1) {
            const fade = 1 - clamp01((s.t - 0.6) / 0.4);
            for (const d of step.removed) this.cross(d, fade);
        }
    }

    private box(b: Box, color: string, alpha: number, line: number, label: string, dx = 0): void {
        const { ctx } = this;
        const k = this.px / GRID;
        const [x, y, w, h] = [(b.x0 + dx) * k, b.y0 * k, (b.x1 - b.x0) * k, (b.y1 - b.y0) * k];
        ctx.fillStyle = ctx.strokeStyle = color;
        ctx.globalAlpha = alpha;
        ctx.fillRect(x, y, w, h);
        ctx.globalAlpha = 1;
        ctx.lineWidth = line;
        ctx.strokeRect(x, y, w, h);
        if (label && w > 18 && h > 18) {
            ctx.fillStyle = this.colors.ink;
            ctx.font = '600 12px system-ui, sans-serif';
            ctx.textBaseline = 'top';
            ctx.fillText(label, x + 5, y + 5);
        }
    }

    private dot(d: Dot, color: string, scale: number): void {
        if (scale <= 0) return;
        const { ctx } = this;
        const k = this.px / GRID;
        ctx.beginPath();
        ctx.arc((d.x + 0.5) * k, (d.y + 0.5) * k, this.dotR * scale, 0, 2 * Math.PI);
        ctx.fillStyle = color;
        ctx.strokeStyle = this.colors.surface;
        ctx.lineWidth = 3;
        ctx.stroke();
        ctx.fill();
    }

    private ring(d: Dot): void {
        const { ctx } = this;
        const k = this.px / GRID;
        ctx.beginPath();
        ctx.arc((d.x + 0.5) * k, (d.y + 0.5) * k, this.dotR + 6, 0, 2 * Math.PI);
        ctx.strokeStyle = this.colors.ink;
        ctx.lineWidth = 2;
        ctx.stroke();
    }

    private cross(d: Dot, alpha: number): void {
        const { ctx } = this;
        const k = this.px / GRID;
        const [x, y, r] = [(d.x + 0.5) * k, (d.y + 0.5) * k, this.dotR];
        ctx.globalAlpha = alpha;
        ctx.strokeStyle = this.colors.ink;
        ctx.lineWidth = 2;
        ctx.beginPath();
        ctx.moveTo(x - r, y - r); ctx.lineTo(x + r, y + r);
        ctx.moveTo(x + r, y - r); ctx.lineTo(x - r, y + r);
        ctx.stroke();
        ctx.globalAlpha = 1;
    }
}
