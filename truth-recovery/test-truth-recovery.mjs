// node truth-recovery/test-truth-recovery.mjs
// Measured invariants for the truth-recovery yardstick. Exits non-zero on failure.
import { generate, makeRng, SCENARIOS } from './dgp.mjs';
import { runCell } from './harness.mjs';

let pass = 0, fail = 0;
const ok = (name, c) => c ? pass++ : (console.log('FAIL ' + name), fail++);

// DGP reproducible
{
  const a = generate(0.3, 0.05, 12, 'step_strong', makeRng(7));
  const b = generate(0.3, 0.05, 12, 'step_strong', makeRng(7));
  ok('dgp reproducible', JSON.stringify(a.yi) === JSON.stringify(b.yi) && a.newTheta === b.newTheta);
}
// every scenario yields k positive-variance studies + a finite newTheta
{
  const rng = makeRng(1);
  let good = true;
  for (const s of SCENARIOS) {
    const g = generate(0.3, 0.05, 10, s, rng);
    good = good && g.yi.length === 10 && g.vi.every(v => v > 0) && isFinite(g.newTheta);
  }
  ok('dgp shape', good);
}
// On clean data: HKSJ coverage of true mu is near nominal and >= RE-Wald.
{
  const c = runCell(0.3, 0.05, 15, 'none', 1000, makeRng(20260613));
  ok('HKSJ clean near-nominal (>0.92)', c.REML.covHKSJ > 0.92);
  ok('HKSJ >= RE-Wald (clean)', c.REML.covHKSJ >= c.REML.covRE);
}
// The t_{k-1} prediction interval under-covers a new study even with no
// selection (the documented finding); and strong selection wrecks true-mu CI.
{
  const clean = runCell(0.3, 0.05, 10, 'none', 1500, makeRng(11));
  ok('PI under-covers on clean data (<0.93)', clean.REML.covPI < 0.93);
  const sel = runCell(0.3, 0.05, 25, 'step_strong', 800, makeRng(12));
  ok('strong selection collapses HKSJ coverage (<0.3)', sel.REML.covHKSJ < 0.3);
}

console.log(`\n${pass} passed, ${fail} failed`);
process.exit(fail ? 1 : 0);
