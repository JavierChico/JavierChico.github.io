(function (root) {
  'use strict';

  const cx = new Int8Array([0, 1, 0, -1, 0, 1, -1, -1, 1]);
  const cy = new Int8Array([0, 0, 1, 0, -1, 1, 1, -1, -1]);
  const opp = new Uint8Array([0, 3, 4, 1, 2, 7, 8, 5, 6]);
  const weights = new Float64Array([4 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 36, 1 / 36, 1 / 36, 1 / 36]);
  const flipY = new Uint8Array([0, 1, 4, 3, 2, 8, 7, 6, 5]);
  const now = () => (typeof performance !== 'undefined' ? performance.now() : Date.now());
  const LAMBDA = 1 / 12;   // 3/16 was unstable with these open/slip boundaries below tauPlus ~ 0.53

  class WindTunnelSolver {
    constructor({ nx = 384, ny = 192, diameter = 24, re = 80, inlet = 0.045, obstacle = true } = {}) {
      if (nx < 12 || ny < 8 || diameter <= 0 || inlet <= 0) throw new RangeError('Invalid lattice dimensions or flow parameters');
      this.nx = nx | 0; this.ny = ny | 0; this.diameter = diameter; this.inlet = inlet; this.re = re;
      this.steps = 0;
      this._startedAt = now();
      this.obstacle = obstacle;
      this.body = { x: 0.32 * this.nx, y: 0.5 * this.ny, shape: 'circle' };
      this._target = { x: this.body.x, y: this.body.y };
      this._n = this.nx * this.ny;
      this._f = new Float64Array(9 * this._n);
      this._post = new Float64Array(9 * this._n);
      this._next = new Float64Array(9 * this._n);
      this._rho = new Float64Array(this._n);
      this.ux = new Float32Array(this._n); this.uy = new Float32Array(this._n);
      this._solid = new Uint8Array(this._n);
      this._oldSolid = new Uint8Array(this._n);
      this._wallUx = 0; this._wallUy = 0;
      this._setRelaxation();
      this.reset();
    }
    _setRelaxation() {
      this.tauPlus = 0.5 + 3 * this.inlet * this.diameter / this.re;
      if (!(this.tauPlus > 0.5001)) throw new RangeError('Reynolds number gives an impractically small tauPlus');
      this.omegaPlus = 1 / this.tauPlus;
      this.tauMinus = 0.5 + LAMBDA / (this.tauPlus - 0.5);
      this.omegaMinus = 1 / this.tauMinus;
    }
    _idx(x, y) { return y * this.nx + x; }
    _eq(q, rho, u, v) {
      const cu = 3 * (cx[q] * u + cy[q] * v);
      return weights[q] * rho * (1 + cu + 0.5 * cu * cu - 1.5 * (u * u + v * v));
    }
    _insideShape(x, y, margin = 0) {
      const a = this.diameter / 2 + margin;
      const dx = x - this.body.x, dy = y - this.body.y;
      if (this.body.shape === 'box') {
        const halfX = a, halfY = 0.7 * a, corner = 0.18 * a;
        const qx = Math.abs(dx) - (halfX - corner), qy = Math.abs(dy) - (halfY - corner);
        return Math.hypot(Math.max(qx, 0), Math.max(qy, 0)) + Math.min(Math.max(qx, qy), 0) <= corner;
      }
      if (this.body.shape === 'ellipse') return dx * dx / (a * a) + dy * dy / (a * a * 0.55 * 0.55) <= 1;
      return dx * dx + dy * dy <= a * a;
    }
    _buildSolid() {
      this._solid.fill(0);
      if (!this.obstacle) return;
      const r = this.diameter / 2 + 1;
      for (let y = Math.max(1, Math.floor(this.body.y - r)); y <= Math.min(this.ny - 2, Math.ceil(this.body.y + r)); y++) for (let x = Math.max(1, Math.floor(this.body.x - r)); x <= Math.min(this.nx - 2, Math.ceil(this.body.x + r)); x++) {
        if (this._insideShape(x + 0.5, y + 0.5)) this._solid[this._idx(x, y)] = 1;
      }
    }
    _reconstructNewFluid(oldSolid) {
      const r = this.diameter / 2 + 2;
      for (let y = Math.max(1, Math.floor(this.body.y - r)); y <= Math.min(this.ny - 2, Math.ceil(this.body.y + r)); y++) for (let x = Math.max(1, Math.floor(this.body.x - r)); x <= Math.min(this.nx - 2, Math.ceil(this.body.x + r)); x++) {
        const i = this._idx(x, y);
        if (oldSolid[i] && !this._solid[i]) {
          let rho = 0, u = 0, v = 0, n = 0;
          for (let q = 1; q < 9; q++) {
            const xx = x + cx[q], yy = y + cy[q], j = this._idx(xx, yy);
            if (!this._solid[j] && !oldSolid[j]) {
              // Read current populations: render fields may be one timestep old.
              let rj = 0, mx = 0, my = 0;
              for (let k = 0; k < 9; k++) { const value = this._f[k*this._n+j]; rj += value; mx += cx[k]*value; my += cy[k]*value; }
              rho += rj; u += mx/rj; v += my/rj; n++;
            }
          }
          rho = n ? rho / n : 1;
          u = n ? u / n : this.inlet; v = n ? v / n : 0;
          // Newly uncovered cells start at the local neighbouring equilibrium state.
          this._rho[i] = rho; this.ux[i] = u; this.uy[i] = v;
          for (let q = 0; q < 9; q++) this._f[q * this._n + i] = this._eq(q, rho, u, v);
        }
      }
    }
    reset() {
      this._startedAt = now();
      this.steps = 0; this._wallUx = 0; this._wallUy = 0; this.body.x = 0.32 * this.nx; this.body.y = 0.5 * this.ny; this._target.x = this.body.x; this._target.y = this.body.y;
      this._buildSolid();
      for (let y = 0; y < this.ny; y++) for (let x = 0; x < this.nx; x++) {
        const i = this._idx(x, y); this._rho[i] = 1; this.ux[i] = this.inlet; this.uy[i] = 0;
        for (let q = 0; q < 9; q++) this._f[q * this._n + i] = this._eq(q, 1, this.inlet, 0);
      }
      this._publishMacros();
    }
    setTarget(x, y) {
      const m = this.diameter / 2 + 2;
      this._target.x = Math.max(m, Math.min(this.nx - 1 - m, x));
      this._target.y = Math.max(m + 1, Math.min(this.ny - 2 - m, y));
    }
    setRe(re) { if (!(re > 0 && Number.isFinite(re))) throw new RangeError('Re must be positive and finite'); this.re = re; this._setRelaxation(); }
    setShape(shape) {
      if (!['circle', 'ellipse', 'box'].includes(shape)) throw new RangeError('shape must be circle, ellipse, or box');
      this.body.shape = shape; this.reset();
    }
    contains(x, y, margin = 0) { return this.obstacle && this._insideShape(x, y, margin); }
    _moveBody() {
      const dx = this._target.x - this.body.x, dy = this._target.y - this.body.y, d = Math.hypot(dx, dy);
      if (d === 0) { this._wallUx = 0; this._wallUy = 0; return; }
      const scale = d > 0.035 ? 0.035 / d : 1;
      this._oldSolid.set(this._solid);
      const oldSolid = this._oldSolid;
      const ox = this.body.x, oy = this.body.y;
      this.body.x += dx * scale; this.body.y += dy * scale;
      this._wallUx = this.body.x - ox; this._wallUy = this.body.y - oy;
      if (this._wallUx || this._wallUy) {
        this._buildSolid(); this._reconstructNewFluid(oldSolid);
      }
    }
    _collide() {
      const n = this._n, f = this._f, p = this._post, solid = this._solid;
      const op = this.omegaPlus, om = this.omegaMinus;
      for (let i = 0; i < n; i++) {
        if (solid[i]) continue;
        const f0 = f[i], f1 = f[n+i], f2 = f[2*n+i], f3 = f[3*n+i], f4 = f[4*n+i], f5 = f[5*n+i], f6 = f[6*n+i], f7 = f[7*n+i], f8 = f[8*n+i];
        const rho = f0+f1+f2+f3+f4+f5+f6+f7+f8;
        const u = (f1-f3+f5-f6-f7+f8)/rho, v = (f2-f4+f5+f6-f7-f8)/rho;
        if (!(rho > 0 && rho < 2 && u*u+v*v < .16)) throw new Error(`Flow unstable at step ${this.steps}; reset the experiment.`);
        this._rho[i] = rho; this.ux[i] = u; this.uy[i] = v;
        const base = 1 - 1.5*(u*u+v*v);
        p[i] = f0 - op*(f0 - (4/9)*rho*base);
        // Explicit symmetric pairs avoid repeated strided loads in this hot loop.
        let e = op*(.5*(f1+f3)-rho/9*(base+4.5*u*u));
        let o = om*(.5*(f1-f3)-rho*u/3);
        p[n+i]=f1-e-o; p[3*n+i]=f3-e+o;
        e=op*(.5*(f2+f4)-rho/9*(base+4.5*v*v)); o=om*(.5*(f2-f4)-rho*v/3);
        p[2*n+i]=f2-e-o; p[4*n+i]=f4-e+o;
        let c=u+v;
        e=op*(.5*(f5+f7)-rho/36*(base+4.5*c*c)); o=om*(.5*(f5-f7)-rho*c/12);
        p[5*n+i]=f5-e-o; p[7*n+i]=f7-e+o;
        c=v-u;
        e=op*(.5*(f6+f8)-rho/36*(base+4.5*c*c)); o=om*(.5*(f6-f8)-rho*c/12);
        p[6*n+i]=f6-e-o; p[8*n+i]=f8-e+o;
      }
      // Inlet column is a Dirichlet equilibrium node. Prescribing only the incoming populations
      // was linearly unstable at small tauPlus (diverged after ~4600 steps at tauPlus = 0.513).
      for (let q = 0; q < 9; q++) { const e = this._eq(q, 1, this.inlet, 0); for (let i = 0; i < n; i += this.nx) p[q*n+i] = e; }
    }
    _stream() {
      const n = this._n, nx = this.nx, ny = this.ny, rhoIn = 1;
      const post = this._post, next = this._next, solid = this._solid;
      next.set(post.subarray(0,n),0);
      for (let q = 1; q < 9; q++) {
        const offset = q*n, oppositeOffset = opp[q]*n, reflectedOffset = flipY[q]*n;
        const delta = -cy[q]*nx-cx[q];
        const correction = 6*weights[q]*(cx[q]*this._wallUx+cy[q]*this._wallUy);
        const inletEq = this._eq(q, rhoIn, this.inlet, 0);
        for (let y = 0; y < ny; y++) {
          const row=y*nx, sy=y-cy[q];
          if (sy < 0 || sy >= ny) {
            for(let x=1;x<nx-1;x++) next[offset+row+x]=post[reflectedOffset+row+x-cx[q]];
          } else {
            for(let i=row+1;i<row+nx-1;i++) {
              if(solid[i]) continue;
              const si=i+delta;
              next[offset+i]=solid[si] ? post[oppositeOffset+i]+correction*this._rho[i] : post[offset+si];
            }
          }
          for (let edge=0;edge<2;edge++) {
            const x=edge*(nx-1);
            const i=row+x, sx=x-cx[q];
            if(sx<0) next[offset+i]=inletEq;
            else if(sx>=nx) next[offset+i]=post[offset+row+nx-2];
            else if(sy<0||sy>=ny) next[offset+i]=post[reflectedOffset+row+sx];
            else next[offset+i]=post[offset+i+delta];
          }
        }
      }
      // Preserve coherent populations after streaming; next is the live state.
      const oldF = this._f;
      this._f = this._next;
      this._next = oldF;
    }
    _publishMacros() {
      const n = this._n;
      let rhoMin = Infinity, rhoMax = -Infinity, maxSpeed = 0, mass = 0, finite = true;
      for (let i = 0; i < n; i++) {
        if (this._solid[i]) { this._rho[i] = 1; this.ux[i] = this._wallUx; this.uy[i] = this._wallUy; continue; }
        const f=this._f, f0=f[i], f1=f[n+i], f2=f[2*n+i], f3=f[3*n+i], f4=f[4*n+i], f5=f[5*n+i], f6=f[6*n+i], f7=f[7*n+i], f8=f[8*n+i];
        const rho=f0+f1+f2+f3+f4+f5+f6+f7+f8;
        const u=(f1-f3+f5-f6-f7+f8)/rho, v=(f2-f4+f5+f6-f7-f8)/rho, speed=Math.sqrt(u*u+v*v);
        this._rho[i] = rho; this.ux[i] = u; this.uy[i] = v;
        if (!Number.isFinite(rho) || !Number.isFinite(u) || !Number.isFinite(v)) finite = false;
        rhoMin = Math.min(rhoMin, rho); rhoMax = Math.max(rhoMax, rho); maxSpeed = Math.max(maxSpeed, speed); mass += rho;
      }
      this._lastStats = { finite, rhoMin, rhoMax, maxSpeed, mass };
    }
    step(count = 1) {
      if (!Number.isInteger(count) || count < 1) throw new RangeError('step count must be a positive integer');
      for (let k = 0; k < count; k++) {
        this._moveBody(); this._collide(); this._stream(); this.steps++;
      }
      return this;
    }
    diagnostics() {
      this._publishMacros();
      const elapsedSeconds = Math.max(0, (now() - this._startedAt) / 1000);
      return { ...this._lastStats, steps: this.steps, tauPlus: this.tauPlus, tauMinus: this.tauMinus,
        elapsedSeconds, stepsPerSecond: elapsedSeconds ? this.steps / elapsedSeconds : 0,
        convectiveUnitsPerSecond: elapsedSeconds ? this.inlet * this.steps / this.diameter / elapsedSeconds : 0 };
    }
  }
  WindTunnelSolver.LATTICE = { cx, cy, opp, weights, lambda: LAMBDA };
  root.WindTunnelSolver = WindTunnelSolver;
  if (typeof module !== 'undefined' && module.exports) module.exports = WindTunnelSolver;
})(typeof globalThis !== 'undefined' ? globalThis : this);
