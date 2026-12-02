// Generated from fft.js, solver.js and app.js for local file previews.
/**
 * fft.js - Highly optimized, zero-allocation, strided 2D Fast Fourier Transform.
 * Specialized for row (stride=1) and column (stride=N) operations.
 * Bypasses all multiplications/divisions in index calculations within hot loops.
 */

class FFT1D {
  constructor(N) {
    this.N = N;
    this.levels = Math.log2(N);
    if (!Number.isInteger(this.levels)) {
      throw new Error(`FFT size N must be a power of 2, got ${N}`);
    }

    // Precompute bit-reversal lookup table
    this.rev = new Int32Array(N);
    for (let i = 0; i < N; i++) {
      let r = 0;
      for (let j = 0; j < this.levels; j++) {
        if ((i & (1 << j)) !== 0) {
          r |= (1 << (this.levels - 1 - j));
        }
      }
      this.rev[i] = r;
    }

    // Precompute twiddle factors (cos/sin tables) to avoid math overhead in hot loops
    this.cosTable = new Float64Array(N * this.levels);
    this.sinTable = new Float64Array(N * this.levels);
    for (let level = 1; level <= this.levels; level++) {
      const m = 1 << level;
      const theta = -2 * Math.PI / m;
      const wOffset = (level - 1) * N;
      for (let j = 0; j < m / 2; j++) {
        this.cosTable[wOffset + j] = Math.cos(j * theta);
        this.sinTable[wOffset + j] = Math.sin(j * theta);
      }
    }
  }

  /**
   * Highly optimized Row FFT/IFFT (stride = 1).
   * Sequential memory accesses, zero index multiplications in hot loops.
   */
  fftRow(re, im, offset, isInverse = false) {
    const N = this.N;
    const rev = this.rev;

    // 1. Bit-reversal permutation (stride = 1)
    for (let i = 0; i < N; i++) {
      const j = rev[i];
      if (i < j) {
        const iIdx = offset + i;
        const jIdx = offset + j;
        
        const tempRe = re[iIdx];
        re[iIdx] = re[jIdx];
        re[jIdx] = tempRe;
        
        const tempIm = im[iIdx];
        im[iIdx] = im[jIdx];
        im[jIdx] = tempIm;
      }
    }

    // 2. Cooley-Tukey Decimation-in-Time Butterfly (stride = 1)
    const levels = this.levels;
    for (let level = 1; level <= levels; level++) {
      const m = 1 << level;
      const mHalf = m >> 1;
      const wOffset = (level - 1) * N;

      for (let k = 0; k < N; k += m) {
        const uStart = offset + k;
        const tStart = uStart + mHalf;
        for (let j = 0; j < mHalf; j++) {
          const wr = this.cosTable[wOffset + j];
          let wi = this.sinTable[wOffset + j];
          if (isInverse) wi = -wi;

          const uIdx = uStart + j;
          const tIdx = tStart + j;

          const tRe = re[tIdx];
          const tIm = im[tIdx];

          // Complex multiplication: t * w
          const tr = tRe * wr - tIm * wi;
          const ti = tRe * wi + tIm * wr;

          re[tIdx] = re[uIdx] - tr;
          im[tIdx] = im[uIdx] - ti;

          re[uIdx] = re[uIdx] + tr;
          im[uIdx] = im[uIdx] + ti;
        }
      }
    }

    // 3. Scaling for Inverse FFT
    if (isInverse) {
      for (let i = 0; i < N; i++) {
        const idx = offset + i;
        re[idx] /= N;
        im[idx] /= N;
      }
    }
  }

  /**
   * Highly optimized Column FFT/IFFT (stride = N).
   * Pointer increments for index updates, zero index multiplications in hot loops.
   */
  fftCol(re, im, offset, isInverse = false) {
    const N = this.N;
    const rev = this.rev;

    // 1. Bit-reversal permutation (stride = N)
    for (let i = 0; i < N; i++) {
      const j = rev[i];
      if (i < j) {
        const iIdx = offset + i * N;
        const jIdx = offset + j * N;
        
        const tempRe = re[iIdx];
        re[iIdx] = re[jIdx];
        re[jIdx] = tempRe;
        
        const tempIm = im[iIdx];
        im[iIdx] = im[jIdx];
        im[jIdx] = tempIm;
      }
    }

    // 2. Cooley-Tukey Butterfly (stride = N)
    const levels = this.levels;
    for (let level = 1; level <= levels; level++) {
      const m = 1 << level;
      const mHalf = m >> 1;
      const wOffset = (level - 1) * N;

      const mHalfN = mHalf * N;

      for (let k = 0; k < N; k += m) {
        const uStart = offset + k * N;
        const tStart = uStart + mHalfN;
        
        let uIdx = uStart;
        let tIdx = tStart;
        for (let j = 0; j < mHalf; j++) {
          const wr = this.cosTable[wOffset + j];
          let wi = this.sinTable[wOffset + j];
          if (isInverse) wi = -wi;

          const tRe = re[tIdx];
          const tIm = im[tIdx];

          // Complex multiplication: t * w
          const tr = tRe * wr - tIm * wi;
          const ti = tRe * wi + tIm * wr;

          re[tIdx] = re[uIdx] - tr;
          im[tIdx] = im[uIdx] - ti;

          re[uIdx] = re[uIdx] + tr;
          im[uIdx] = im[uIdx] + ti;

          uIdx += N;
          tIdx += N;
        }
      }
    }

    // 3. Scaling for Inverse FFT
    if (isInverse) {
      for (let i = 0; i < N; i++) {
        const idx = offset + i * N;
        re[idx] /= N;
        im[idx] /= N;
      }
    }
  }
}

class FFT2D {
  constructor(N) {
    this.N = N;
    this.fft1d = new FFT1D(N);
  }

  /**
   * Performs an in-place 2D Forward FFT using row-column decomposition.
   */
  forward(re, im) {
    const N = this.N;
    // 1. FFT along each row (stride = 1)
    for (let r = 0; r < N; r++) {
      this.fft1d.fftRow(re, im, r * N, false);
    }
    // 2. FFT along each column (stride = N)
    for (let c = 0; c < N; c++) {
      this.fft1d.fftCol(re, im, c, false);
    }
  }

  /**
   * Performs an in-place 2D Inverse FFT using row-column decomposition.
   */
  inverse(re, im) {
    const N = this.N;
    // 1. IFFT along each row (stride = 1)
    for (let r = 0; r < N; r++) {
      this.fft1d.fftRow(re, im, r * N, true);
    }
    // 2. IFFT along each column (stride = N)
    for (let c = 0; c < N; c++) {
      this.fft1d.fftCol(re, im, c, true);
    }
  }
}
/**
 * solver.js - Pseudospectral 2D Navier-Stokes solver with periodic boundary conditions.
 * Mirrors the exact physics and equations from spectral_vorticity_integrator.py.
 */


class FluidSolver {
  constructor(N = 128, Re = 1e4) {
    this.N = N;
    this.Re = Re;
    this.L = 1.0;
    this.initBuffers();
  }

  /**
   * Allocates all grid-specific buffers and precomputes spectral wavenumbers.
   */
  initBuffers() {
    const N = this.N;
    const size = N * N;

    this.fft = new FFT2D(N);

    // 1. Physical fields
    this.w = new Float64Array(size);         // Vorticity field
    this.w_temp = new Float64Array(size);    // Intermediate RK2 vorticity
    this.u = new Float64Array(size);         // Velocity X
    this.v = new Float64Array(size);         // Velocity Y
    this.rhs = new Float64Array(size);       // Primary RK2 RHS
    this.rhs_temp = new Float64Array(size);  // Secondary RK2 RHS
    this.psi = new Float64Array(size);       // Streamfunction (physical)
    this.velMag = new Float64Array(size);    // Preallocated velocity magnitude

    // 2. Fourier space coefficients (real/imaginary pairs)
    this.w_re = new Float64Array(size);
    this.w_im = new Float64Array(size);
    
    this.psi_re = new Float64Array(size);
    this.psi_im = new Float64Array(size);

    this.u_re = new Float64Array(size);
    this.u_im = new Float64Array(size);

    this.v_re = new Float64Array(size);
    this.v_im = new Float64Array(size);

    this.wx_re = new Float64Array(size);
    this.wx_im = new Float64Array(size);

    this.wy_re = new Float64Array(size);
    this.wy_im = new Float64Array(size);

    this.diff_re = new Float64Array(size);
    this.diff_im = new Float64Array(size);

    // 3. Precompute Wavenumbers (kx, ky) and Laplacian eigenvalues (K2)
    // dx = dy = L / N
    const dx = this.L / N;
    this.kx = new Float64Array(size);
    this.ky = new Float64Array(size);
    this.K2 = new Float64Array(size);

    for (let r = 0; r < N; r++) {
      // Ky wavenumber (columns)
      const ky_val = 2 * Math.PI * (r < N / 2 ? r : r - N);
      for (let c = 0; c < N; c++) {
        // Kx wavenumber (rows)
        const kx_val = 2 * Math.PI * (c < N / 2 ? c : c - N);
        const idx = r * N + c;
        this.kx[idx] = kx_val;
        this.ky[idx] = ky_val;
        
        let k2 = kx_val * kx_val + ky_val * ky_val;
        if (r === 0 && c === 0) k2 = 1.0; // Avoid division by zero
        this.K2[idx] = k2;
      }
    }
  }

  /**
   * Resizes the grid to a new resolution N, bilinearly interpolating the current state.
   * @param {number} newN - New grid size (must be power of 2).
   */
  resize(newN) {
    if (newN === this.N) return;
    
    console.log(`Resizing solver grid from ${this.N} to ${newN}...`);
    const oldW = this.w;
    const oldN = this.N;

    this.N = newN;
    this.initBuffers();

    // Bilinearly interpolate the existing vorticity field to the new grid size
    const scale = oldN / newN;
    for (let cy = 0; cy < newN; cy++) {
      const oy = cy * scale;
      const y0 = Math.floor(oy);
      const y1 = (y0 + 1) % oldN;
      const dy = oy - y0;

      for (let cx = 0; cx < newN; cx++) {
        const ox = cx * scale;
        const x0 = Math.floor(ox);
        const x1 = (x0 + 1) % oldN;
        const dx = ox - x0;

        const w00 = oldW[y0 * oldN + x0];
        const w10 = oldW[y0 * oldN + x1];
        const w01 = oldW[y1 * oldN + x0];
        const w11 = oldW[y1 * oldN + x1];

        const interpolatedVorticity = 
          (1 - dx) * (1 - dy) * w00 +
          dx * (1 - dy) * w10 +
          (1 - dx) * dy * w01 +
          dx * dy * w11;

        this.w[cy * newN + cx] = interpolatedVorticity;
      }
    }
  }

  /**
   * Sets the Reynolds number.
   * @param {number} Re - Reynolds number.
   */
  setReynolds(Re) {
    this.Re = Re;
  }

  /**
   * Computes the Right-Hand Side of the vorticity equation:
   * RHS = D(w) - [u*w_x + v*w_y]
   * @param {Float64Array} w_in - Input physical vorticity field.
   * @param {Float64Array} rhs_out - Output array to write the physical RHS into.
   */
  computeRHS(w_in, rhs_out) {
    const N = this.N;
    const size = N * N;

    // 1. Copy input physical vorticity into our Fourier real buffer, zeroing imaginary part
    for (let i = 0; i < size; i++) {
      this.w_re[i] = w_in[i];
      this.w_im[i] = 0.0;
    }

    // 2. Transform vorticity to spectral space
    this.fft.forward(this.w_re, this.w_im);

    // 3. Solve Poisson for streamfunction: psi_hat = -w_hat / K^2
    for (let i = 0; i < size; i++) {
      this.psi_re[i] = -this.w_re[i] / this.K2[i];
      this.psi_im[i] = -this.w_im[i] / this.K2[i];
    }
    // Zero out the DC component (mean flow streamfunction)
    this.psi_re[0] = 0.0;
    this.psi_im[0] = 0.0;

    // 4. Compute velocities in Fourier space:
    // u_hat = i * ky * psi_hat  =>  u_re = -ky * psi_im,  u_im = ky * psi_re
    // v_hat = -i * kx * psi_hat =>  v_re = kx * psi_im,   v_im = -kx * psi_re
    for (let i = 0; i < size; i++) {
      const kx = this.kx[i];
      const ky = this.ky[i];
      
      this.u_re[i] = -ky * this.psi_im[i];
      this.u_im[i] = ky * this.psi_re[i];
      
      this.v_re[i] = kx * this.psi_im[i];
      this.v_im[i] = -kx * this.psi_re[i];
      
      // 5. Compute vorticity gradients in Fourier space:
      // wx_hat = i * kx * w_hat => wx_re = -kx * w_im, wx_im = kx * w_re
      // wy_hat = i * ky * w_hat => wy_re = -ky * w_im, wy_im = ky * w_re
      this.wx_re[i] = -kx * this.w_im[i];
      this.wx_im[i] = kx * this.w_re[i];
      
      this.wy_re[i] = -ky * this.w_im[i];
      this.wy_im[i] = ky * this.w_re[i];

      // 6. Compute Diffusion in Fourier space:
      // diff_hat = -K^2 * w_hat / Re
      this.diff_re[i] = -this.K2[i] * this.w_re[i] / this.Re;
      this.diff_im[i] = -this.K2[i] * this.w_im[i] / this.Re;
    }

    // 7. Transform velocities, gradients, and diffusion back to physical space
    // NOTE: Streamfunction (psi_re) IFFT is skipped here and handled on-demand to save huge processing time!
    this.fft.inverse(this.u_re, this.u_im);
    this.fft.inverse(this.v_re, this.v_im);
    this.fft.inverse(this.wx_re, this.wx_im);
    this.fft.inverse(this.wy_re, this.wy_im);
    this.fft.inverse(this.diff_re, this.diff_im);

    // 8. Compute total RHS in physical space: RHS = Diffusion - Advection
    // Advection = u * w_x + v * w_y
    for (let i = 0; i < size; i++) {
      this.u[i] = this.u_re[i];     // Store velocities
      this.v[i] = this.v_re[i];

      const advection = this.u_re[i] * this.wx_re[i] + this.v_re[i] * this.wy_re[i];
      const diffusion = this.diff_re[i];
      rhs_out[i] = diffusion - advection;
    }
  }

  /**
   * Steps the vorticity field forward in time using Runge-Kutta 2 (Heun's Method).
   * @param {number} dt - Timestep.
   */
  step(dt) {
    const size = this.N * this.N;

    // 1. Compute RHS at current state: rhs1 = RHS(w)
    this.computeRHS(this.w, this.rhs);

    // 2. Predict intermediate state: w_temp = w + dt * rhs1
    for (let i = 0; i < size; i++) {
      this.w_temp[i] = this.w[i] + dt * this.rhs[i];
    }

    // 3. Compute RHS at intermediate state: rhs2 = RHS(w_temp)
    this.computeRHS(this.w_temp, this.rhs_temp);

    // 4. Correct final state: w = w + 0.5 * dt * (rhs1 + rhs2)
    for (let i = 0; i < size; i++) {
      this.w[i] = this.w[i] + 0.5 * dt * (this.rhs[i] + this.rhs_temp[i]);
    }
  }

  /**
   * Steps the vorticity field forward in time using a high-performance 1st-order Euler step.
   * Only requires 1 RHS calculation per step, doubling physics performance!
   * @param {number} dt - Timestep.
   */
  stepEuler(dt) {
    const size = this.N * this.N;

    // 1. Compute RHS at current state: rhs = RHS(w)
    this.computeRHS(this.w, this.rhs);

    // 2. Advance state: w = w + dt * rhs
    for (let i = 0; i < size; i++) {
      this.w[i] = this.w[i] + dt * this.rhs[i];
    }
  }

  /**
   * Computes the physical streamfunction field psi on-demand from the current physical vorticity.
   * Only needs to be executed once per frame, and only when streamfunction contours or heightmaps are rendered.
   */
  updatePhysicalPsi() {
    const size = this.N * this.N;

    // 1. Copy current vorticity to Fourier buffers
    for (let i = 0; i < size; i++) {
      this.w_re[i] = this.w[i];
      this.w_im[i] = 0.0;
    }

    // 2. Transform to spectral space
    this.fft.forward(this.w_re, this.w_im);

    // 3. Solve Poisson for streamfunction: psi_hat = -w_hat / K^2
    for (let i = 0; i < size; i++) {
      this.psi_re[i] = -this.w_re[i] / this.K2[i];
      this.psi_im[i] = -this.w_im[i] / this.K2[i];
    }
    this.psi_re[0] = 0.0;
    this.psi_im[0] = 0.0;

    // 4. Transform back to physical space
    this.fft.inverse(this.psi_re, this.psi_im);

    // 5. Store in the physical streamfunction array
    for (let i = 0; i < size; i++) {
      this.psi[i] = this.psi_re[i];
    }
  }

  /**
   * Computes the velocity magnitude in-place into the preallocated velMag buffer.
   * Eliminates the need to allocate Float64Arrays dynamically during rendering.
   */
  updateVelocityMagnitude() {
    const size = this.N * this.N;
    for (let i = 0; i < size; i++) {
      this.velMag[i] = Math.sqrt(this.u[i] * this.u[i] + this.v[i] * this.v[i]);
    }
  }

  /**
   * Automatically calculates a stable timestep based on the CFL condition.
   * dt = C * dx / max(|u|, |v|)
   * @param {number} maxCFL - Safety Courant number (typically 0.1 - 0.3 for explicit schemes).
   * @returns {number} Stable timestep.
   */
  calculateStableTimestep(maxCFL = 0.2) {
    const N = this.N;
    const dx = this.L / N;
    let maxVelSq = 1e-8; // Avoid division by zero

    for (let i = 0; i < N * N; i++) {
      const u = this.u[i];
      const v = this.v[i];
      const velSq = u * u + v * v;
      if (velSq > maxVelSq) {
        maxVelSq = velSq;
      }
    }

    const maxVel = Math.sqrt(maxVelSq);
    // Limit dt to be between 1e-4 and 5e-3 to keep simulation running nicely
    const dt = (maxCFL * dx) / maxVel;
    return Math.max(1e-4, Math.min(5e-3, dt));
  }

  /**
   * Resets the vorticity field to zero (clear canvas).
   */
  clear() {
    const size = this.N * this.N;
    this.w.fill(0.0);
    this.u.fill(0.0);
    this.v.fill(0.0);
    this.psi.fill(0.0);
    this.velMag.fill(0.0);
  }

  /**
   * Injects a localized Gaussian packet of vorticity.
   * Handles periodic boundary conditions naturally.
   * @param {number} cx - Normalized coordinate X [0, 1].
   * @param {number} cy - Normalized coordinate Y [0, 1].
   * @param {number} radius - Vortex core radius (normalized scale).
   * @param {number} strength - Vorticity amplitude.
   */
  injectVortex(cx, cy, radius, strength) {
    const N = this.N;
    const size = N * N;

    for (let r = 0; r < N; r++) {
      let dy = (r / N) - cy;
      // Periodic wraps in y
      if (dy > 0.5) dy -= 1.0;
      if (dy < -0.5) dy += 1.0;

      for (let c = 0; c < N; c++) {
        let dx = (c / N) - cx;
        // Periodic wraps in x
        if (dx > 0.5) dx -= 1.0;
        if (dx < -0.5) dx += 1.0;

        const r2 = dx * dx + dy * dy;
        const rLimit = radius * radius;
        
        // Compute Gaussian factor up to 3 sigma
        if (r2 < rLimit * 9) {
          const factor = Math.exp(-r2 / (2 * rLimit));
          const idx = r * N + c;
          this.w[idx] += strength * factor;
        }
      }
    }
  }

  /**
   * Injects an elegant vortex dipole perpendicular to the drag direction.
   * Simulates fluid stirring by creating self-propelling vortex pairs.
   * @param {number} cx - Normalized start coordinate X.
   * @param {number} cy - Normalized start coordinate Y.
   * @param {number} dx - Drag delta X.
   * @param {number} dy - Drag delta Y.
   * @param {number} radius - Dipole core size.
   * @param {number} strength - Stirring multiplier.
   */
  injectDipole(cx, cy, dx, dy, radius, strength) {
    const len = Math.sqrt(dx * dx + dy * dy);
    if (len < 1e-6) return;

    // Perpendicular vector for the dipole separation
    const px = -dy / len;
    const py = dx / len;

    // Spacing between the vortex centers
    const spacing = radius * 0.7;

    const posCx = cx + px * spacing;
    const posCy = cy + py * spacing;
    const negCx = cx - px * spacing;
    const negCy = cy - py * spacing;

    // Injected vorticity is proportional to drag speed
    const amplitude = strength * len * 15.0;

    // Inject positive and negative pair
    this.injectVortex(posCx, posCy, radius, amplitude);
    this.injectVortex(negCx, negCy, radius, -amplitude);
  }

  /**
   * Injects random small-scale vorticity noise to kickstart turbulence.
   */
  injectNoise(density = 0.05) {
    const N = this.N;
    for (let i = 0; i < N * N; i++) {
      if (Math.random() < density) {
        this.w[i] += (Math.random() - 0.5) * 5.0;
      }
    }
  }

  /**
   * Calculates enstrophy (vorticity variance: \Omega = 0.5 * \int w^2 dx dy)
   * Normalized by grid cell count.
   */
  getEnstrophy() {
    const size = this.N * this.N;
    let sum = 0.0;
    for (let i = 0; i < size; i++) {
      sum += this.w[i] * this.w[i];
    }
    return 0.5 * sum / size;
  }

  /**
   * Calculates average kinetic energy (E = 0.5 * \int (u^2 + v^2) dx dy)
   * Normalized by grid cell count.
   */
  getKineticEnergy() {
    const size = this.N * this.N;
    let sum = 0.0;
    for (let i = 0; i < size; i++) {
      sum += this.u[i] * this.u[i] + this.v[i] * this.v[i];
    }
    return 0.5 * sum / size;
  }
}
/**
 * app.js - Main Application Controller for SpectralFluids2D.
 * Connects the UI controls, manages the simulation loop, handles mouse interaction,
 * and renders the fluid vorticity and particle trails.
 */


// --- APPLICATION STATE ---
let solver = null;
let isPlaying = true;
let currentN = 128;
let currentPalette = 'coolwarm';
let currentRenderMode = 'vorticity';
let enableStreamlines = true;
let enableContours = false;
let stepRequested = false;

// Optimization and Performance States
let currentIntegrationScheme = 'rk2';
let currentCfl = 0.20;

// Brush settings
let brushType = 'dipole';
let brushRadius = 0.04;
let brushStrength = 1.0;

// Performance diagnostics
let lastFrameTime = performance.now();
let fpsInterval = 1000;
let lastFpsUpdate = performance.now();
let framesThisSecond = 0;
let averageSolverTime = 0.0;
let solverTimeAccumulator = 0;
let solverStepsCount = 0;

// Canvas details
const canvas = document.getElementById('fluid-canvas');
const ctx = canvas.getContext('2d');
let canvasWidth = canvas.width;
let canvasHeight = canvas.height;

// Helper canvas for hardware-accelerated bilinear upscaling
const helperCanvas = document.createElement('canvas');
const helperCtx = helperCanvas.getContext('2d');

// Mouse dragging state
let isDragging = false;
let lastMouseX = 0;
let lastMouseY = 0;
let mouseStartInterval = 0;

// Particle System for Streamlines
const MAX_PARTICLE_COUNT = 2000;
let currentParticleCount = 1200;
const TRAIL_LENGTH = 6; // Historical positions to keep for trailing
class FlowParticle {
  constructor() {
    this.reset();
  }

  reset() {
    this.x = Math.random();
    this.y = Math.random();
    this.history = [];
    for (let i = 0; i < TRAIL_LENGTH; i++) {
      this.history.push({ x: this.x, y: this.y });
    }
    this.life = Math.random() * 150 + 50; // Random lifetime
    this.speedFactor = Math.random() * 0.4 + 0.8;
  }
}
const particles = Array.from({ length: MAX_PARTICLE_COUNT }, () => new FlowParticle());

// --- INITIALIZATION ---
function init() {
  // 1. Create the physics solver
  solver = new FluidSolver(currentN, getReynoldsFromSlider());
  
  // Set up initial conditions with some random nice vortices
  resetToNoise();

  // 2. Setup DOM Event Listeners
  setupUIEventListeners();

  // 3. Initialize the particle system
  resizeHelperCanvas();

  // 4. Start the simulation loop
  requestAnimationFrame(loop);
}

// --- CORE SIMULATION & RENDERING LOOP ---
function loop(timestamp) {
  // A. Calculate Frame FPS
  const delta = timestamp - lastFrameTime;
  lastFrameTime = timestamp;
  
  framesThisSecond++;
  if (timestamp - lastFpsUpdate >= fpsInterval) {
    const fps = Math.round((framesThisSecond * 1000) / (timestamp - lastFpsUpdate));
    document.getElementById('stat-fps').textContent = fps;
    framesThisSecond = 0;
    lastFpsUpdate = timestamp;
    
    // Update average solver step time
    if (solverStepsCount > 0) {
      averageSolverTime = solverTimeAccumulator / solverStepsCount;
      document.getElementById('stat-time').textContent = `${averageSolverTime.toFixed(1)} ms`;
      solverTimeAccumulator = 0;
      solverStepsCount = 0;
    } else {
      document.getElementById('stat-time').textContent = `0.0 ms`;
    }
  }

  // B. Physics Step (if playing)
  let currentDt = 0.002;
  
  if (isPlaying) {
    const t0 = performance.now();
    
    // Calculate adaptive time-step based on CFL condition for stability
    currentDt = solver.calculateStableTimestep(currentCfl);
    
    // Step equations forward using selected scheme
    if (currentIntegrationScheme === 'euler') {
      solver.stepEuler(currentDt);
    } else {
      solver.step(currentDt);
    }
    
    const t1 = performance.now();
    solverTimeAccumulator += (t1 - t0);
    solverStepsCount++;

    // C. Update diagnostics in the UI
    updateDiagnostics();
  }

  // D. Flow Particles Update (Active only when playing or stepping)
  if (enableStreamlines && (isPlaying || stepRequested)) {
    if (stepRequested) {
      currentDt = solver.calculateStableTimestep(currentCfl);
    }
    updateParticles(currentDt);
    if (!isPlaying) {
      stepRequested = false; // Reset stepping flag after one update
    }
  }

  // E. Update physical Streamfunction only on-demand when actively rendering
  if (currentRenderMode === 'streamfunction' || enableContours) {
    solver.updatePhysicalPsi();
  }

  // F. Render Fluid Field
  renderFluid();

  // G. Render Streamline Contours and Particles on top
  if (enableStreamlines) {
    renderParticleTrails();
  }

  // Queue next frame
  requestAnimationFrame(loop);
}

// --- PHYSICS INJECTION & INTERACTIONS ---
function handleCanvasInteraction(clientX, clientY, isMoving) {
  const rect = canvas.getBoundingClientRect();
  const cx = (clientX - rect.left) / rect.width;
  const cy = (clientY - rect.top) / rect.height;

  // Clamp within bounds [0, 1]
  const clampedX = Math.max(0, Math.min(1, cx));
  const clampedY = Math.max(0, Math.min(1, cy));

  if (!isMoving) {
    // Initial click/touch - inject a single vortex
    const strength = brushStrength * (brushType === 'negative' ? -3.0 : 3.0);
    if (brushType === 'dipole') {
      // Small default dipole on tap
      solver.injectDipole(clampedX, clampedY, 0.01, 0.01, brushRadius, brushStrength);
    } else if (brushType === 'noise') {
      solver.injectNoise(0.1);
    } else {
      solver.injectVortex(clampedX, clampedY, brushRadius, strength);
    }
  } else {
    // Dragging - calculate velocity
    const dx = clampedX - lastMouseX;
    const dy = clampedY - lastMouseY;

    if (brushType === 'dipole') {
      solver.injectDipole(clampedX, clampedY, dx, dy, brushRadius, brushStrength);
    } else if (brushType === 'positive') {
      solver.injectVortex(clampedX, clampedY, brushRadius, brushStrength * 0.4);
    } else if (brushType === 'negative') {
      solver.injectVortex(clampedX, clampedY, brushRadius, -brushStrength * 0.4);
    } else if (brushType === 'noise') {
      solver.injectNoise(0.01 * brushStrength);
    }
  }

  lastMouseX = clampedX;
  lastMouseY = clampedY;
}

// --- PARTICLE DYNAMIC VECTOR SYSTEM ---
function updateParticles(dt) {
  const N = solver.N;
  const u = solver.u;
  const v = solver.v;
  
  // Visual tuning multiplier to make trails look elegant and active
  const visualMultiplier = 2.0;

  for (let i = 0; i < currentParticleCount; i++) {
    const p = particles[i];
    p.life--;

    if (p.life <= 0) {
      p.reset();
      continue;
    }

    // 1. Bilinearly interpolate fluid velocity at the particle's fractional position (p.x, p.y)
    const px = p.x * N;
    const py = p.y * N;
    
    const x0 = Math.floor(px) % N;
    const x1 = (x0 + 1) % N;
    const y0 = Math.floor(py) % N;
    const y1 = (y0 + 1) % N;
    
    const tx = px - Math.floor(px);
    const ty = py - Math.floor(py);

    // Fetch velocity grid values
    const u00 = u[y0 * N + x0];
    const u10 = u[y0 * N + x1];
    const u01 = u[y1 * N + x0];
    const u11 = u[y1 * N + x1];

    const v00 = v[y0 * N + x0];
    const v10 = v[y0 * N + x1];
    const v01 = v[y1 * N + x0];
    const v11 = v[y1 * N + x1];

    // Bilinear velocity values
    const interpU = (1 - tx) * (1 - ty) * u00 + tx * (1 - ty) * u10 + (1 - tx) * ty * u01 + tx * ty * u11;
    const interpV = (1 - tx) * (1 - ty) * v00 + tx * (1 - ty) * v10 + (1 - tx) * ty * v01 + tx * ty * v11;

    // 2. Shift history
    for (let h = TRAIL_LENGTH - 1; h > 0; h--) {
      p.history[h].x = p.history[h - 1].x;
      p.history[h].y = p.history[h - 1].y;
    }
    p.history[0].x = p.x;
    p.history[0].y = p.y;

    // 3. Move particle with periodic wrapping, scaled by the solver's physical timestep
    p.x = (p.x + interpU * dt * visualMultiplier * p.speedFactor + 1.0) % 1.0;
    p.y = (p.y + interpV * dt * visualMultiplier * p.speedFactor + 1.0) % 1.0;
  }
}

// --- OPTIMIZED IMAGE RENDERING PIPELINE ---
function resizeHelperCanvas() {
  helperCanvas.width = currentN;
  helperCanvas.height = currentN;
}

function renderFluid() {
  const N = solver.N;
  const size = N * N;
  
  // A. Create/Get high-performance ImageData array on helper canvas size
  const imgData = helperCtx.createImageData(N, N);
  const data = imgData.data;

  // Select target field to render
  let renderField = solver.w; // default vorticity
  if (currentRenderMode === 'streamfunction') {
    renderField = solver.psi;
  } else if (currentRenderMode === 'velocity') {
    solver.updateVelocityMagnitude();
    renderField = solver.velMag;
  }

  // Find max amplitude for normalization to map colors cleanly
  let maxAbs = 1e-4;
  for (let i = 0; i < size; i++) {
    const abs = Math.abs(renderField[i]);
    if (abs > maxAbs) maxAbs = abs;
  }

  // Pre-calculate streamfunction properties for contours
  let maxPsi = 1e-4;
  if (enableContours) {
    for (let i = 0; i < size; i++) {
      const abs = Math.abs(solver.psi[i]);
      if (abs > maxPsi) maxPsi = abs;
    }
  }

  // Pre-calculate inverse factors to avoid divisions in pixel loop (speeds up CPU significantly)
  const invMaxAbs = 1.0 / maxAbs;
  const invMaxPsi = enableContours ? 1.0 / maxPsi : 1.0;

  // B. Write pixel color mappings in-place
  for (let y = 0; y < N; y++) {
    for (let x = 0; x < N; x++) {
      const idx = y * N + x;
      const pixelOffset = idx * 4;

      const val = renderField[idx];
      const norm = val * invMaxAbs; // scaled [-1.0, 1.0] or [0.0, 1.0]

      // Colors
      let r = 0, g = 0, b = 0;

      // Apply selected Color Palette
      if (currentPalette === 'neon') {
        // Neon Vortex: positive (magenta/orange), negative (cyan/blue), zero (charcoal dark)
        if (norm >= 0) {
          // positive vorticity - Magenta
          r = Math.round(14 + norm * 241); // 14 -> 255
          g = Math.round(14 + norm * 0);   // 14 -> 14
          b = Math.round(20 + norm * 160); // 20 -> 180
        } else {
          // negative vorticity - Cyan
          const mag = -norm;
          r = Math.round(14 + mag * 0);
          g = Math.round(14 + mag * 210);
          b = Math.round(20 + mag * 235);
        }
      } else if (currentPalette === 'coolwarm') {
        // Traditional scientific blue-white-red
        if (norm >= 0) {
          // positive - red
          r = 255;
          g = Math.round(250 * (1 - norm));
          b = Math.round(250 * (1 - norm));
        } else {
          // negative - blue
          const mag = -norm;
          r = Math.round(250 * (1 - mag));
          g = Math.round(250 * (1 - mag));
          b = 255;
        }
      } else if (currentPalette === 'magma') {
        // Volcanic Magma: black -> purple -> orange -> bright yellow
        const mag = Math.abs(norm); // use magnitude
        r = Math.round(Math.pow(mag, 1.5) * 255);
        g = Math.round(Math.pow(mag, 2.5) * 200);
        b = Math.round(Math.pow(mag, 4.0) * 100 + mag * 40);
      } else {
        // Monochrome slate gray
        const mag = Math.round((Math.abs(norm) * 200) + 15);
        r = mag; g = mag; b = mag;
      }

      // C. Live Streamfunction Contour Line Overlay Hack
      // Draws mathematical streamlines instantly at zero extra compute cost!
      if (enableContours) {
        const psiVal = solver.psi[idx] * invMaxPsi;
        // Multiplication-free rounding modulo check instead of Math.sin (hundreds of times faster!)
        const scaled = (psiVal + 1.0) * 16.0;
        const frac = scaled - Math.round(scaled);
        if (Math.abs(frac) < 0.12) {
          // Overlay bright contour line
          r = Math.round(r * 0.5 + 120);
          g = Math.round(g * 0.5 + 120);
          b = Math.round(b * 0.5 + 120);
        }
      }

      data[pixelOffset] = r;     // Red
      data[pixelOffset + 1] = g; // Green
      data[pixelOffset + 2] = b; // Blue
      data[pixelOffset + 3] = 255; // Alpha (fully opaque)
    }
  }

  // C. Put ImageData on the N x N helper canvas
  helperCtx.putImageData(imgData, 0, 0);

  // D. Upscale helper canvas to main display canvas with hardware bilinear filtering
  ctx.imageSmoothingEnabled = true;
  ctx.drawImage(helperCanvas, 0, 0, canvasWidth, canvasHeight);
}

// Render moving flow particles on top
function renderParticleTrails() {
  ctx.lineWidth = 1.8;
  ctx.lineCap = 'round';

  for (let i = 0; i < currentParticleCount; i++) {
    const p = particles[i];
    
    // Draw each point in the trail history
    for (let h = 0; h < TRAIL_LENGTH - 1; h++) {
      const ptCurrent = p.history[h];
      const ptNext = p.history[h + 1];

      // Skip drawing if the particle wrapped around the periodic boundary
      if (Math.abs(ptCurrent.x - ptNext.x) > 0.5 || Math.abs(ptCurrent.y - ptNext.y) > 0.5) {
        continue;
      }

      const x1 = ptCurrent.x * canvasWidth;
      const y1 = ptCurrent.y * canvasHeight;
      const x2 = ptNext.x * canvasWidth;
      const y2 = ptNext.y * canvasHeight;

      // Taper opacity and size based on trail age (glowing trail effect)
      const opacity = (1.0 - (h / TRAIL_LENGTH)) * 0.45;
      
      if (currentPalette === 'neon') {
        ctx.strokeStyle = `hsla(185, 95%, 75%, ${opacity})`;
      } else if (currentPalette === 'magma') {
        ctx.strokeStyle = `hsla(45, 95%, 65%, ${opacity})`;
      } else if (currentPalette === 'coolwarm') {
        ctx.strokeStyle = `rgba(30, 30, 45, ${opacity * 1.5})`;
      } else {
        ctx.strokeStyle = `rgba(255, 255, 255, ${opacity * 0.8})`;
      }

      ctx.beginPath();
      ctx.moveTo(x1, y1);
      ctx.lineTo(x2, y2);
      ctx.stroke();
    }
  }
}

// --- DIAGNOSTICS & UI UPDATES ---
function updateDiagnostics() {
  const energy = solver.getKineticEnergy();
  const enstrophy = solver.getEnstrophy();

  document.getElementById('stat-energy').textContent = energy.toFixed(4);
  document.getElementById('stat-enstrophy').textContent = enstrophy.toFixed(2);
}

function resetToNoise() {
  solver.clear();
  // Inject some random initial large and mid-scale vortices
  for (let i = 0; i < 8; i++) {
    const cx = Math.random();
    const cy = Math.random();
    const radius = Math.random() * 0.05 + 0.03;
    const strength = (Math.random() - 0.5) * 8.0;
    solver.injectVortex(cx, cy, radius, strength);
  }
  // And some small-scale noise
  solver.injectNoise(0.08);
}

function getReynoldsFromSlider() {
  const sliderVal = parseFloat(document.getElementById('slider-reynolds').value);
  // Logarithmic scaling: 10^sliderVal
  return Math.pow(10, sliderVal);
}

// --- UI INTERACTION EVENT HANDLERS ---
function setupUIEventListeners() {
  // A. Simulation Actions
  const btnPlayPause = document.getElementById('btn-play-pause');
  const txtPlayPause = document.getElementById('txt-play-pause');
  const iconPlay = btnPlayPause.querySelector('.icon-play');
  const iconPause = btnPlayPause.querySelector('.icon-pause');

  btnPlayPause.addEventListener('click', () => {
    isPlaying = !isPlaying;
    if (isPlaying) {
      txtPlayPause.textContent = 'Pause';
      iconPause.classList.remove('hidden');
      iconPlay.classList.add('hidden');
    } else {
      txtPlayPause.textContent = 'Play';
      iconPause.classList.add('hidden');
      iconPlay.classList.remove('hidden');
    }
  });

  document.getElementById('btn-step').addEventListener('click', () => {
    if (!isPlaying) {
      const dt = solver.calculateStableTimestep(currentCfl);
      if (currentIntegrationScheme === 'euler') {
        solver.stepEuler(dt);
      } else {
        solver.step(dt);
      }
      updateDiagnostics();
      stepRequested = true; // Trigger exactly one-frame particle update
    }
  });

  document.getElementById('btn-clear').addEventListener('click', () => {
    solver.clear();
    updateDiagnostics();
  });

  document.getElementById('btn-reset').addEventListener('click', () => {
    resetToNoise();
    updateDiagnostics();
  });

  // B. Physical Controls
  const sliderRe = document.getElementById('slider-reynolds');
  const valRe = document.getElementById('val-reynolds');
  sliderRe.addEventListener('input', () => {
    const Re = getReynoldsFromSlider();
    solver.setReynolds(Re);
    
    // Pretty formatting
    if (Re >= 1e6) {
      valRe.textContent = '1,000,000 (Turbulent)';
    } else if (Re >= 1e3) {
      valRe.textContent = Re.toLocaleString(undefined, { maximumFractionDigits: 0 });
    } else {
      valRe.textContent = Re.toFixed(0);
    }
  });

  const resRadios = document.getElementsByName('resolution');
  resRadios.forEach(radio => {
    radio.addEventListener('change', (e) => {
      const newN = parseInt(e.target.value);
      currentN = newN;
      solver.resize(newN);
      resizeHelperCanvas();
      
      // Reset all drifting particles to ensure they stay on coordinate grid
      particles.forEach(p => p.reset());
    });
  });

  // Integration Scheme Selector Listener
  const integrationRadios = document.getElementsByName('integration');
  integrationRadios.forEach(radio => {
    radio.addEventListener('change', (e) => {
      currentIntegrationScheme = e.target.value;
    });
  });

  // CFL Timestep Selector Listener
  const sliderCfl = document.getElementById('slider-cfl');
  const valCfl = document.getElementById('val-cfl');
  sliderCfl.addEventListener('input', (e) => {
    const val = parseFloat(e.target.value);
    currentCfl = val;
    valCfl.textContent = val.toFixed(2);
  });

  // C. Brush controls
  const selectBrush = document.getElementById('select-brush');
  selectBrush.addEventListener('change', (e) => {
    brushType = e.target.value;
  });

  const sliderBrushSize = document.getElementById('slider-brush-size');
  const valBrushSize = document.getElementById('val-brush-size');
  sliderBrushSize.addEventListener('input', (e) => {
    const val = parseFloat(e.target.value);
    brushRadius = val / 100.0; // convert percentage to normalized scale [0, 1]
    valBrushSize.textContent = `${val}%`;
  });

  const sliderBrushStrength = document.getElementById('slider-brush-strength');
  const valBrushStrength = document.getElementById('val-brush-strength');
  sliderBrushStrength.addEventListener('input', (e) => {
    const val = parseFloat(e.target.value);
    brushStrength = val;
    valBrushStrength.textContent = val.toFixed(1);
  });

  // D. Rendering & Visualization Controls
  const toggleStreamlines = document.getElementById('toggle-streamlines');
  toggleStreamlines.addEventListener('change', (e) => {
    enableStreamlines = e.target.checked;
    if (!enableStreamlines) {
      particles.forEach(p => p.reset());
    }
  });

  // Flow Particle Count Listener
  const sliderParticles = document.getElementById('slider-particles');
  const valParticles = document.getElementById('val-particles');
  sliderParticles.addEventListener('input', (e) => {
    const val = parseInt(e.target.value);
    currentParticleCount = val;
    valParticles.textContent = val.toLocaleString();
  });

  const toggleContours = document.getElementById('toggle-contours');
  toggleContours.addEventListener('change', (e) => {
    enableContours = e.target.checked;
  });

  const selectPalette = document.getElementById('select-palette');
  selectPalette.addEventListener('change', (e) => {
    currentPalette = e.target.value;
  });

  const selectRenderMode = document.getElementById('select-render-mode');
  selectRenderMode.addEventListener('change', (e) => {
    currentRenderMode = e.target.value;
  });

  // E. Canvas Interactions
  canvas.addEventListener('mousedown', (e) => {
    isDragging = true;
    handleCanvasInteraction(e.clientX, e.clientY, false);
  });

  window.addEventListener('mousemove', (e) => {
    if (isDragging) {
      handleCanvasInteraction(e.clientX, e.clientY, true);
    }
  });

  window.addEventListener('mouseup', () => {
    isDragging = false;
  });

  // Mobile Touch Support
  canvas.addEventListener('touchstart', (e) => {
    isDragging = true;
    const touch = e.touches[0];
    handleCanvasInteraction(touch.clientX, touch.clientY, false);
    e.preventDefault(); // Stop mobile scrolling
  });

  window.addEventListener('touchmove', (e) => {
    if (isDragging && e.touches.length > 0) {
      const touch = e.touches[0];
      handleCanvasInteraction(touch.clientX, touch.clientY, true);
    }
  }, { passive: false });

  window.addEventListener('touchend', () => {
    isDragging = false;
  });
}

// Run app init on load
window.addEventListener('DOMContentLoaded', init);