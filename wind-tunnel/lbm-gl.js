/* WebGL2 D2Q9 two-relaxation-time lattice Boltzmann solver.
   Same boundary semantics as the CPU reference in solver.js: an equilibrium inflow column on the left,
   zero-gradient outflow on the right, specular (slip) top/bottom, staircase moving
   halfway bounce-back on the body. Populations are stored as deviations f - w in float32.
   Optional: a viscous sponge before the outlet and a small initial transverse disturbance. */
(function (root) {
  'use strict';
  const LAMBDA = 1 / 12;   // 3/16 was unstable with these open/slip boundaries below tauPlus ~ 0.53
  /* Shapes, in units of R = D/2. `length` is the Reynolds length L in units of R; `bound` a bounding radius;
     `angle` the default angle in degrees (positive raises the upstream end). */
  const SHAPES = {
    circle:    {id: 0, length: 2,     bound: 1,    angle: 0, label: 'diameter'},
    ellipse:   {id: 1, length: 2,     bound: 1,    angle: 0, label: 'length'},
    box:       {id: 2, length: 2,     bound: 1.03, angle: 0, label: 'length'},
    plate:     {id: 3, length: 2,     bound: 1.01, angle: 0, label: 'height'},
    dsection:  {id: 4, length: 2,     bound: 1,    angle: 0, label: 'diameter'},
    triangle:  {id: 5, length: 2,     bound: 1.34, angle: 0, label: 'length along the flow'},
    trefoil:   {id: 6, length: 2,     bound: 1,    angle: 0, label: 'outer diameter'},
    aerofoil:  {id: 7, length: 3,     bound: 1.51, angle: 8, label: 'chord'},
    shark:     {id: 8, length: 3.125, bound: 1.82, angle: 0, label: 'length'},
  };

  const VERT = `#version 300 es
  void main(){ vec2 p = vec2(float((gl_VertexID<<1)&2), float(gl_VertexID&2)); gl_Position = vec4(2.*p-1., 0., 1.); }`;

  // Shared body geometry. Lattice units; node (i,j) is centred at (i+.5, j+.5); y points up.
  // sdBody is a signed distance (exact or a sign-correct approximation), negative inside.
  const BODY_GLSL = `
  uniform int shape; uniform float R, theta;
  const float BOUND[9] = float[9](${Object.values(SHAPES).map(v => v.bound.toFixed(3)).join(',')});
  // Shark silhouette (snout upstream; dorsal, pectoral and asymmetric tail fins), lattice outline / 16.
  const vec2 SHARK[25] = vec2[25](
    vec2(-1.50000,0.00000), vec2(-1.31250,0.18750), vec2(-0.93750,0.34375), vec2(-0.43750,0.43750), vec2(-0.18750,0.46875), vec2(0.06250,0.93750), vec2(0.21875,0.96875), vec2(0.31250,0.43750), vec2(0.81250,0.28125), vec2(1.12500,0.15625), vec2(1.50000,0.81250), vec2(1.62500,0.81250), vec2(1.37500,0.06250), vec2(1.50000,-0.50000), vec2(1.37500,-0.53125), vec2(1.12500,-0.12500), vec2(0.81250,-0.25000), vec2(0.31250,-0.37500), vec2(0.06250,-0.40625), vec2(-0.06250,-0.75000), vec2(-0.18750,-0.75000), vec2(-0.31250,-0.40625), vec2(-0.62500,-0.40625), vec2(-1.06250,-0.31250), vec2(-1.37500,-0.15625));
  float sdBoxR(vec2 p, vec2 h, float c){ vec2 q = abs(p) - h + c; return length(max(q, 0.)) + min(max(q.x, q.y), 0.) - c; }
  float sdPolygon(vec2 p){
    float d = dot(p - SHARK[0], p - SHARK[0]), s = 1.;
    for (int i = 0, j = 24; i < 25; j = i, i++) {
      vec2 e = SHARK[j] - SHARK[i], w = p - SHARK[i], b = w - e*clamp(dot(w, e)/dot(e, e), 0., 1.);
      d = min(d, dot(b, b));
      bvec3 c = bvec3(p.y >= SHARK[i].y, p.y < SHARK[j].y, e.x*w.y > e.y*w.x);
      if (all(c) || all(not(c))) s = -s;
    }
    return s*sqrt(d);
  }
  float sdAerofoil(vec2 p){
    // NACA 4424-like: 4% camber at 40% chord, 24% thickness, chord 3 (closed trailing edge).
    float c = 3., x = (p.x + 1.5)/c, xc = clamp(x, 0., 1.), m = .04, k = .4;
    float yc = xc < k ? m/(k*k)*(2.*k*xc - xc*xc) : m/((1.-k)*(1.-k))*(1. - 2.*k + 2.*k*xc - xc*xc);
    float yt = 1.2*(.2969*sqrt(xc) - .126*xc - .3516*xc*xc + .2843*xc*xc*xc - .1036*xc*xc*xc*xc);
    float dy = abs(p.y/c - yc) - yt, dx = max(-x, x - 1.);
    return c*(dx > 0. ? length(vec2(dx, max(dy, 0.))) : dy);
  }
  float sdUnit(vec2 p){
    float r = length(p);
    if (r > BOUND[shape] + .1) return r - BOUND[shape];   // cheap early exit far from the body
    if (shape == 1) { vec2 ab = vec2(1., .55); float k0 = length(p/ab), k1 = length(p/(ab*ab)); return k0*(k0 - 1.)/max(k1, 1e-6); }
    if (shape == 2) return sdBoxR(p, vec2(1., .7), .18);
    if (shape == 3) return sdBoxR(p, vec2(.125, 1.), .1);
    if (shape == 4) return max(r - 1., p.x);
    if (shape == 5) {   // equilateral triangle, height 2, vertex upstream, centroid at the origin
      const float k = 1.7320508; float a = 2./k; vec2 q = vec2(abs(p.y) - a, -p.x + a/k);
      if (q.x + k*q.y > 0.) q = vec2(q.x - k*q.y, -k*q.x - q.y)/2.;
      q.x -= clamp(q.x, -2.*a, 0.); return -length(q)*sign(q.y);
    }
    if (shape == 6) { float a = atan(p.y, p.x); return .7*(r - (.7 + .3*cos(3.*a))); }
    if (shape == 7) return sdAerofoil(p);
    if (shape == 8) return sdPolygon(p);
    return r - 1.;
  }
  float sdBodyAt(vec2 d, float th){ float c = cos(th), s = sin(th); return R*sdUnit(vec2(c*d.x + s*d.y, -s*d.x + c*d.y)/R); }
  float sdBody(vec2 d){ return sdBodyAt(d, theta); }
  bool insideBody(vec2 d){ return sdBody(d) <= 0.; }`;

  const LBM_COMMON = `#version 300 es
  precision highp float; precision highp int; precision highp sampler2D;
  const ivec2 C[9] = ivec2[9](ivec2(0,0),ivec2(1,0),ivec2(0,1),ivec2(-1,0),ivec2(0,-1),ivec2(1,1),ivec2(-1,1),ivec2(-1,-1),ivec2(1,-1));
  const float W[9] = float[9](4./9.,1./9.,1./9.,1./9.,1./9.,1./36.,1./36.,1./36.,1./36.);
  const int OPP[9] = int[9](0,3,4,1,2,7,8,5,6);
  const int FLIPY[9] = int[9](0,1,4,3,2,8,7,6,5);
  layout(location=0) out vec4 o0; layout(location=1) out vec4 o1; layout(location=2) out vec4 o2; layout(location=3) out vec4 o3;
  ${BODY_GLSL}
  // Deviation of the equilibrium from the weights: w*(rho*(1 + 3cu + 4.5cu^2 - 1.5u^2) - 1).
  float feqDev(int q, float rho, vec2 u){ float cu = dot(vec2(C[q]), u);
    return W[q]*((rho - 1.) + rho*(3.*cu + 4.5*cu*cu - 1.5*dot(u,u))); }
  void writeOut(float f[9], vec4 vel){ o0 = vec4(f[0],f[1],f[2],f[3]); o1 = vec4(f[4],f[5],f[6],f[7]); o2 = vec4(f[8],0.,0.,0.); o3 = vel; }
  `;

  const INIT_FS = LBM_COMMON + `
  uniform vec2 body; uniform float U, perturb, D;
  void main(){
    vec2 x = gl_FragCoord.xy; vec2 d = x - body; float f[9];
    if (insideBody(d)) { for (int q=0;q<9;q++) f[q] = 0.; writeOut(f, vec4(0.,0.,1.,1.)); return; }
    // Optional smooth transverse disturbance centred 1.5D downstream; it decays below wake onset.
    vec2 g = (x - body - vec2(1.5*D, 0.)) / D;
    vec2 u = vec2(U, perturb*U*exp(-dot(g,g)));
    for (int q=0;q<9;q++) f[q] = feqDev(q, 1., u);
    writeOut(f, vec4(u, 1., 0.));
  }`;

  const STEP_FS = LBM_COMMON + `
  uniform sampler2D t0, t1, t2, t3; uniform ivec2 N; uniform vec2 bodyPrev; uniform float thetaPrev;
  uniform vec2 body, ub; uniform float U, nu, nuSponge, spongeStart, omega;
  vec2 wallVel(vec2 x){ vec2 r = x - body; return ub + omega*vec2(-r.y, r.x); }
  float getF(int q, ivec2 p){
    if (q < 4) return texelFetch(t0, p, 0)[q];
    if (q < 8) return texelFetch(t1, p, 0)[q-4];
    return texelFetch(t2, p, 0).x;
  }
  bool solidAt(ivec2 p){ return insideBody(vec2(p) + .5 - body); }
  void main(){
    ivec2 p = ivec2(gl_FragCoord.xy); float f[9];
    if (solidAt(p)) {
      // Solid placeholder: equilibrium at the body velocity (used by uncovered nodes).
      vec2 uw = wallVel(vec2(p) + .5);
      for (int q=0;q<9;q++) f[q] = feqDev(q, 1., uw);
      writeOut(f, vec4(uw, 1., 1.)); return;
    }
    if (p.x == 0) {
      // Inlet column: Dirichlet equilibrium at the inflow velocity (all populations).
      for (int q=0;q<9;q++) f[q] = feqDev(q, 1., vec2(U, 0.));
      writeOut(f, vec4(U, 0., 1., 0.)); return;
    }
    if (sdBodyAt(vec2(p) + .5 - bodyPrev, thetaPrev) <= 0.) {
      // Newly uncovered node: equilibrium at the wall velocity with the mean density of the
      // neighbouring fluid nodes (previous step), not a fixed density.
      float rs = 0., n = 0.;
      for (int q=1;q<9;q++){ ivec2 s = clamp(p + C[q], ivec2(0), N - 1); vec4 m = texelFetch(t3, s, 0); if (m.w < .5) { rs += m.z; n += 1.; } }
      float rho = n > 0. ? rs/n : 1.; vec2 uw = wallVel(vec2(p) + .5);
      for (int q=0;q<9;q++) f[q] = feqDev(q, rho, uw);
      writeOut(f, vec4(uw, rho, 0.)); return;
    }
    f[0] = getF(0, p);
    for (int q=1;q<9;q++){
      ivec2 s = p - C[q];
      if (s.x < 0) f[q] = feqDev(q, 1., vec2(U, 0.));
      else if (s.x >= N.x) f[q] = getF(q, ivec2(N.x-2, p.y));
      else if (s.y < 0 || s.y >= N.y) f[q] = getF(FLIPY[q], ivec2(s.x, p.y));
      else if (solidAt(s)) f[q] = getF(OPP[q], p) + 6.*W[q]*dot(vec2(C[q]), wallVel(vec2(p) + .5 - .5*vec2(C[q])));
      else f[q] = getF(q, s);
    }
    float drho = 0.; vec2 j = vec2(0.);
    for (int q=0;q<9;q++){ drho += f[q]; j += vec2(C[q])*f[q]; }
    float rho = 1. + drho; vec2 u = j / rho;
    float s = clamp((float(p.x) + .5 - spongeStart) / (float(N.x) - spongeStart), 0., 1.);
    float tp = .5 + 3.*(nu + (nuSponge - nu)*s*s);
    float wp = 1./tp, wm = 1./(.5 + ${LAMBDA} / (tp - .5));
    float g[9];
    g[0] = f[0] - wp*(f[0] - feqDev(0, rho, u));
    for (int q=1;q<9;q++){
      int o = OPP[q]; float eq = feqDev(q, rho, u), eo = feqDev(o, rho, u);
      float fp = .5*(f[q] + f[o]), fm = .5*(f[q] - f[o]);
      g[q] = f[q] - wp*(fp - .5*(eq + eo)) - wm*(fm - .5*(eq - eo));
    }
    writeOut(g, vec4(u, rho, 0.));
  }`;

  function compile(gl, type, source) {
    const s = gl.createShader(type); gl.shaderSource(s, source); gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
    return s;
  }
  function program(gl, vs, fs) {
    const p = gl.createProgram();
    gl.attachShader(p, compile(gl, gl.VERTEX_SHADER, vs)); gl.attachShader(p, compile(gl, gl.FRAGMENT_SHADER, fs));
    gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
    const loc = {}; const n = gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS);
    for (let i = 0; i < n; i++) { const name = gl.getActiveUniform(p, i).name; loc[name] = gl.getUniformLocation(p, name); }
    return {p, loc};
  }
  function floatTexture(gl, w, h, format = gl.RGBA32F) {
    const t = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, t);
    gl.texStorage2D(gl.TEXTURE_2D, 1, format, w, h);
    for (const k of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, k, gl.NEAREST);
    for (const k of [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T]) gl.texParameteri(gl.TEXTURE_2D, k, gl.CLAMP_TO_EDGE);
    return t;
  }

  class LatticeGL {
    constructor(gl, {nx = 640, ny = 320, diameter = 32, inlet = .08, re = 100, sponge = 0, perturb = 0} = {}) {
      if (!gl.getExtension('EXT_color_buffer_float')) throw new Error('This browser cannot render to floating-point textures.');
      Object.assign(this, {gl, nx, ny, diameter, inlet, sponge, perturb});
      this.steps = 0; this.body = {x: .25 * nx, y: .5 * ny, vx: 0, vy: 0, shape: 'circle', theta: 0, omega: 0};
      this.init = program(gl, VERT, INIT_FS); this.prog = program(gl, VERT, STEP_FS);
      this.vao = gl.createVertexArray();
      this.targets = [0, 1].map(() => {
        const tex = [0, 1, 2, 3].map(() => floatTexture(gl, nx, ny));
        const fbo = gl.createFramebuffer(); gl.bindFramebuffer(gl.FRAMEBUFFER, fbo);
        tex.forEach((t, i) => gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0 + i, gl.TEXTURE_2D, t, 0));
        gl.drawBuffers([0, 1, 2, 3].map(i => gl.COLOR_ATTACHMENT0 + i));
        if (gl.checkFramebufferStatus(gl.FRAMEBUFFER) !== gl.FRAMEBUFFER_COMPLETE) throw new Error('Floating-point framebuffer unavailable.');
        return {tex, fbo};
      });
      gl.bindFramebuffer(gl.FRAMEBUFFER, null);
      this.setRe(re); this.reset();
    }
    get velocity() { return this.targets[0].tex[3]; }   // (ux, uy, rho, solid) of the current state
    /* Reynolds length of the current shape, in lattice cells. */
    get length() { return SHAPES[this.body.shape].length * this.diameter / 2; }
    setShape(shape) { if (!SHAPES[shape]) throw new RangeError('Unknown shape'); this.body.shape = shape; this.setRe(this.re); }
    setRe(re) {
      if (!(re > 0)) throw new RangeError('Re must be positive');
      this.re = re; this.nu = this.inlet * this.length / re;
      if (!(this.nu > 1e-4)) throw new RangeError('Reynolds number too large for this lattice');
    }
    _bodyUniforms(loc) {
      const gl = this.gl;
      gl.uniform1i(loc.shape, SHAPES[this.body.shape].id); gl.uniform1f(loc.R, this.diameter / 2);
      gl.uniform1f(loc.theta, this.body.theta); gl.uniform2f(loc.body, this.body.x, this.body.y);
    }
    reset() {
      const gl = this.gl, {p, loc} = this.init;
      this.steps = 0; this.body.vx = this.body.vy = this.body.omega = 0; this._prev = null;
      gl.useProgram(p); gl.bindVertexArray(this.vao); gl.disable(gl.BLEND);
      gl.bindFramebuffer(gl.FRAMEBUFFER, this.targets[0].fbo); gl.viewport(0, 0, this.nx, this.ny);
      this._bodyUniforms(loc);
      gl.uniform1f(loc.U, this.inlet); gl.uniform1f(loc.perturb, this.perturb); gl.uniform1f(loc.D, this.diameter);
      gl.drawArrays(gl.TRIANGLES, 0, 3);
    }
    step() {
      const gl = this.gl, {p, loc} = this.prog, [a, b] = this.targets;
      gl.useProgram(p); gl.bindVertexArray(this.vao); gl.disable(gl.BLEND);
      gl.bindFramebuffer(gl.FRAMEBUFFER, b.fbo); gl.viewport(0, 0, this.nx, this.ny);
      for (let i = 0; i < 4; i++) { gl.activeTexture(gl.TEXTURE0 + i); gl.bindTexture(gl.TEXTURE_2D, a.tex[i]); }
      gl.uniform1i(loc.t0, 0); gl.uniform1i(loc.t1, 1); gl.uniform1i(loc.t2, 2); gl.uniform1i(loc.t3, 3);
      const prev = this._prev || this.body;
      gl.uniform2f(loc.bodyPrev, prev.x, prev.y); gl.uniform1f(loc.thetaPrev, prev.theta);
      gl.uniform2i(loc.N, this.nx, this.ny);
      this._bodyUniforms(loc); gl.uniform2f(loc.ub, this.body.vx, this.body.vy); gl.uniform1f(loc.omega, this.body.omega);
      gl.uniform1f(loc.U, this.inlet); gl.uniform1f(loc.nu, this.nu);
      // Sponge: viscosity rises quadratically to 0.1 over the last `sponge` lattice cells.
      gl.uniform1f(loc.nuSponge, this.sponge > 0 ? Math.max(this.nu, .1) : this.nu);
      gl.uniform1f(loc.spongeStart, this.nx - Math.max(this.sponge, 1));
      gl.drawArrays(gl.TRIANGLES, 0, 3);
      this.targets.reverse(); this.steps++;
      this._prev = {x: this.body.x, y: this.body.y, theta: this.body.theta};
    }
    /* Synchronous read of (ux, uy, rho, solid) for checks; avoid in the animation loop. */
    readVelocity(x = 0, y = 0, w = this.nx, h = this.ny) {
      const gl = this.gl, out = new Float32Array(4 * w * h);
      gl.bindFramebuffer(gl.FRAMEBUFFER, this.targets[0].fbo); gl.readBuffer(gl.COLOR_ATTACHMENT3);
      gl.readPixels(x, y, w, h, gl.RGBA, gl.FLOAT, out);
      return out;
    }
  }
  LatticeGL.prototype.bodyUniforms = LatticeGL.prototype._bodyUniforms;
  LatticeGL.BODY_GLSL = BODY_GLSL; LatticeGL.SHAPES = SHAPES; LatticeGL.VERT = VERT;
  LatticeGL.program = program; LatticeGL.floatTexture = floatTexture;
  root.LatticeGL = LatticeGL;
})(typeof globalThis !== 'undefined' ? globalThis : this);
