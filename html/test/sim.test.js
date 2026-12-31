import test from 'node:test';
import assert from 'node:assert/strict';
import { Rng, Sim, area, contains, unionArea } from '../js/sim.js';

const BOXES = [
    { x0: 100, y0: 120, x1: 300, y1: 320 },
    { x0: 200, y0: 200, x1: 620, y1: 600 },
    { x0: 150, y0: 500, x1: 420, y1: 900 },
    { x0: 400, y0: 80, x1: 960, y1: 520 },
    { x0: 210, y0: 210, x1: 215, y1: 214 },
];

function meanAndErr(xs) {
    const mean = xs.reduce((a, b) => a + b, 0) / xs.length;
    const varc = xs.reduce((a, b) => a + (b - mean) ** 2, 0) / (xs.length - 1);
    return [mean, Math.sqrt(varc / xs.length)];
}
function assertMean(xs, expected) {
    const [mean, err] = meanAndErr(xs);
    assert.ok(Math.abs(mean - expected) < 4.5 * err, `mean ${mean} +- ${err}, expected ${expected}`);
}

test('unionArea matches brute force', () => {
    const rng = new Rng(7);
    for (let i = 0; i < 200; i++) {
        const boxes = Array.from({ length: 1 + rng.below(6) }, () => {
            const x0 = rng.below(20), y0 = rng.below(20);
            return { x0, y0, x1: x0 + 1 + rng.below(12), y1: y0 + 1 + rng.below(12) };
        });
        let n = 0;
        for (let x = 0; x < 32; x++) for (let y = 0; y < 32; y++) {
            if (boxes.some(b => contains(b, { x, y }))) n++;
        }
        assert.equal(unionArea(boxes), n);
    }
});

test('binomial has the right mean', () => {
    for (const [n, k] of [[10, 1], [5000, 6], [1 << 20, 14]]) {
        const rng = new Rng(n);
        assertMean(Array.from({ length: 5000 }, () => rng.binomial(n, k)), n / 2 ** k);
    }
    assert.equal(new Rng(1).binomial(12, 0), 12);
});

test('bucket invariants hold after every box', () => {
    for (let seed = 0; seed < 300; seed++) {
        const sim = new Sim(60, seed);
        BOXES.forEach((b, i) => {
            for (const s of sim.add(b)) {
                if (s.kind === 'forget') assert.ok(!s.kept.some(d => contains(b, d)));
            }
            assert.ok(sim.bucket.length < sim.thresh);
            assert.equal(new Set(sim.bucket.map(d => `${d.x},${d.y}`)).size, sim.bucket.length);
            for (const d of sim.bucket) {
                const last = BOXES.slice(0, i + 1).findLastIndex(c => contains(c, d));
                assert.equal(d.box, last);
            }
        });
    }
});

test('estimate is unbiased, overlaps included', () => {
    const overlap = { x0: 400, y0: 200, x1: 620, y1: 520 };
    const total = [], inOverlap = [];
    for (let seed = 0; seed < 20000; seed++) {
        const sim = new Sim(60, seed * 7919);
        total.push(sim.run(BOXES));
        inOverlap.push(sim.bucket.filter(d => contains(overlap, d)).length * 2 ** sim.expbit);
    }
    assertMean(total, unionArea(BOXES));
    assertMean(inOverlap, area(overlap));
});

test('few points are counted exactly', () => {
    const boxes = [{ x0: 0, y0: 0, x1: 4, y1: 4 }, { x0: 2, y0: 2, x1: 6, y1: 6 }];
    assert.equal(new Sim(100, 1).run(boxes), 28);
});
