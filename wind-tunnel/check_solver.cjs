const assert = require('node:assert/strict');
const Solver = require('./solver.js');

function near(a, b, tol, message) { assert.ok(Math.abs(a - b) <= tol, `${message}: ${a} vs ${b}`); }

// TRT relaxation and D2Q9 reflection mappings.
const s = new Solver({ nx: 96, ny: 40, diameter: 8, re: 80, obstacle: false });
near(s.tauPlus, 0.5 + 3 * 0.045 * 8 / 80, 1e-14, 'tauPlus');
near(s.tauMinus, 0.5 + Solver.LATTICE.lambda / (s.tauPlus - 0.5), 1e-14, 'tauMinus');
const { cx, cy, opp } = Solver.LATTICE;
for (let q = 0; q < 9; q++) assert.equal(opp[opp[q]], q, 'opposite mapping is involutive');
const flipY = [0, 1, 4, 3, 2, 8, 7, 6, 5];
for (let q = 0; q < 9; q++) { assert.equal(cx[flipY[q]], cx[q]); assert.ok(cy[flipY[q]] === -cy[q] || (cy[flipY[q]] === 0 && cy[q] === 0)); }

// Uniform stream with specular top/bottom walls and no obstacle.
s.step(200);
for (let y = 2; y < s.ny - 2; y++) for (let x = 3; x < s.nx - 3; x++) {
  const i = y * s.nx + x;
  near(s.ux[i], s.inlet, 2e-6, 'uniform ux'); near(s.uy[i], 0, 2e-6, 'uniform uy');
}
assert.equal(s.diagnostics().finite, true);

// Exact unidirectional shear diffusion: u=U+A cos(2pi*y/H) exp(-nu*k²*t).
// Wall-normal derivative vanishes at slip boundaries. At x=64 and t=40,
// the finite-speed lattice stencil has not reached the inlet/outlet.
const shear = new Solver({nx:128, ny:32, diameter:16, re:20, obstacle:false});
const amplitude=.005, wave=2*Math.PI/shear.ny, nu=shear.inlet*shear.diameter/shear.re;
for(let y=0;y<shear.ny;y++) for(let x=0;x<shear.nx;x++) {
  const i=y*shear.nx+x, u=shear.inlet+amplitude*Math.cos(wave*(y+.5));
  for(let q=0;q<9;q++) shear._f[q*shear._n+i]=shear._eq(q,1,u,0);
}
shear.step(40); shear.diagnostics();
let shearError=0;
for(let y=0;y<shear.ny;y++) {
  const exact=shear.inlet+amplitude*Math.cos(wave*(y+.5))*Math.exp(-nu*wave*wave*40);
  shearError=Math.max(shearError,Math.abs(shear.ux[y*shear.nx+64]-exact));
}
assert.ok(shearError/amplitude < .005, `shear diffusion error relative to perturbation: ${shearError/amplitude}`);

// Stationary cylinder at three Reynolds numbers, 4,000 steps per case.
const timings = [];
for (const re of [20, 80, 150]) {
  const flow = new Solver({ nx: 160, ny: 80, diameter: 16, re, inlet: 0.04 });
  const t0 = performance.now();
  flow.step(4000);
  const elapsed = (performance.now() - t0) / 1000;
  const d = flow.diagnostics();
  assert.ok(d.finite && d.rhoMin > 0 && d.rhoMax < 2, `stationary Re=${re}: ${JSON.stringify(d)}`);
  assert.ok(d.maxSpeed < 0.2, `stationary speed at Re=${re}: ${d.maxSpeed}`);
  timings.push({ re, stepsPerSecond: Math.round(flow.steps / elapsed), convectiveUnitsPerSecond: +(flow.inlet * flow.steps / flow.diameter / elapsed).toFixed(2), diagnostics: d });
}

// A bounded moving body changes the wake and preserves finite positive state.
const moving = new Solver({ nx: 128, ny: 64, diameter: 12, re: 80, inlet: 0.04 });
const initialFluidMass=moving.diagnostics().mass;
moving.setTarget(60, 40);
const start = moving.body.x;
moving.step(1000);
assert.ok(moving.body.x > start && moving.body.x - start <= 35.0001, 'body displacement bounded');
const md = moving.diagnostics();
assert.ok(md.finite && md.rhoMin > 0 && md.maxSpeed < 0.3, `moving body: ${JSON.stringify(md)}`);
// A sanity bound, not a conservation test: inlet/outlet exchange mass, and the
// staircase mask/refill changes fluid volume when the body crosses cells.
assert.ok(Math.abs(md.mass/initialFluidMass-1) < .05, 'open-domain fluid-mass sanity bound');
assert.equal(moving.contains(moving.body.x, moving.body.y), true);
console.log(JSON.stringify({ shearRelativeError:shearError/amplitude, timings, moving: md, movingFluidMassChange:md.mass/initialFluidMass-1 }, null, 2));

if (process.argv.includes('--extended')) {
  for (const shape of ['circle','ellipse','box']) {
    const flow = new Solver({re:150}); flow.setShape(shape);
    flow.step(3000);
    const stationary=flow.diagnostics();
    flow.setTarget(flow.body.x+50,flow.body.y+38); flow.step(2000);
    const moved=flow.diagnostics();
    for(const d of [stationary,moved]) assert.ok(d.finite&&d.rhoMin>.85&&d.rhoMax<1.15&&d.maxSpeed<.25, `${shape}: ${JSON.stringify(d)}`);
    console.log(JSON.stringify({shape,grid:[flow.nx,flow.ny],re:flow.re,stationary,moved}));
  }
}
