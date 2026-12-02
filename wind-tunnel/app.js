/* Wind tunnel page: GPU lattice Boltzmann flow, GPU passive tracers, pointer/keyboard control. */
(() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const canvas = $('tunnel-canvas');
  const status = message => { $('status').textContent = message; };
  const OPTIONS = {nx: 640, ny: 320, diameter: 32, inlet: .08, re: 100, sponge: 96, perturb: .1};
  const PW = 256, PH = 160, MAX_PARTICLES = PW * PH;
  const PARTICLE_EVERY = 4;           // lattice steps per tracer update and trail segment
  const BODY_VMAX = .08, BODY_ACCEL = BODY_VMAX / 200, BODY_GAIN = .02;   // lattice units per step

  const gl = canvas.getContext('webgl2', {alpha: false, antialias: false, premultipliedAlpha: false, preserveDrawingBuffer: false});
  if (!gl || !gl.getExtension('EXT_color_buffer_float')) {
    status('This simulation needs WebGL2 with floating-point rendering, which this browser does not provide.');
    $('toggle-play').disabled = true; return;
  }
  let lbm;
  try { lbm = new LatticeGL(gl, OPTIONS); }
  catch (error) { status('The GPU simulation could not start: ' + error.message); $('toggle-play').disabled = true; return; }
  const {nx, ny, diameter} = OPTIONS;
  const home = {x: .25 * nx, y: .5 * ny};
  const {program, floatTexture, BODY_GLSL, VERT, SHAPES} = LatticeGL;
  // One flow time is L/U for the current shape's Reynolds length L.
  const stepsPerFlowTime = () => lbm.length / OPTIONS.inlet;

  /* ---------- tracers ---------- */
  const PARTICLE_FS = `#version 300 es
  precision highp float; precision highp int; precision highp sampler2D;
  uniform sampler2D parts, vel; uniform vec2 N, body; uniform float dt, U, seed; uniform int rake, respawnAll;
  out vec4 o;
  ${BODY_GLSL}
  uint hash(uint x){ x ^= x >> 16; x *= 0x7feb352du; x ^= x >> 15; x *= 0x846ca68bu; x ^= x >> 16; return x; }
  float rnd(uint k){ return float(hash(k) & 0xffffffu) / 16777216.; }
  vec2 velocity(vec2 x){
    vec2 g = clamp(x - .5, vec2(0.), N - 1.001); ivec2 i = ivec2(floor(g)); vec2 a = g - vec2(i);
    vec2 v00 = texelFetch(vel, i, 0).xy, v10 = texelFetch(vel, i + ivec2(1,0), 0).xy;
    vec2 v01 = texelFetch(vel, i + ivec2(0,1), 0).xy, v11 = texelFetch(vel, i + ivec2(1,1), 0).xy;
    return mix(mix(v00, v10, a.x), mix(v01, v11, a.x), a.y);
  }
  vec2 spawnY(uint k, float xs){
    float y = rake == 1 ? (floor(rnd(k*3u+1u)*23.) + 1.)*N.y/24. + (rnd(k*3u+2u) - .5)*.6 : 1. + rnd(k*3u+1u)*(N.y - 2.);
    return vec2(xs, y);
  }
  void main(){
    ivec2 t = ivec2(gl_FragCoord.xy); uint id = uint(t.y*${PW} + t.x);
    uint k = hash(id ^ floatBitsToUint(seed));
    vec4 P = texelFetch(parts, t, 0);
    if (respawnAll == 1) {
      vec2 p = spawnY(k, 1. + rnd(k)*(N.x - 3.));
      for (int n = 0; n < 8 && insideBody(p - body + vec2(0.)) ; n++) p = spawnY(hash(k + uint(n) + 7u), 1. + rnd(k + uint(n))*(N.x - 3.));
      o = vec4(p, p); return;
    }
    vec2 x = P.xy, m = x + .5*dt*velocity(x), y = x + dt*velocity(m);
    bool bad = any(isnan(y)) || y.x < .5 || y.x > N.x - 1. || y.y < .5 || y.y > N.y - .5 || insideBody(m - body) || insideBody(y - body);
    if (bad) { vec2 p = spawnY(k, .5 + rnd(k)*U*dt); o = vec4(p, p); }
    else o = vec4(y, x);
  }`;
  // Trails: line from previous to current position; dots: current position.
  const SEGMENT_VS = `#version 300 es
  precision highp float; precision highp sampler2D;
  uniform sampler2D parts; uniform vec2 N; uniform float pointSize; uniform int dots;
  void main(){
    int id = dots == 1 ? gl_VertexID : gl_VertexID / 2;
    vec4 P = texelFetch(parts, ivec2(id % ${PW}, id / ${PW}), 0);
    vec2 p = (dots == 1 || gl_VertexID % 2 == 1) ? P.xy : P.zw;
    gl_Position = vec4(2.*p/N - 1., 0., 1.); gl_PointSize = pointSize;
  }`;
  const SEGMENT_FS = `#version 300 es
  precision highp float; uniform float level; out vec4 o; void main(){ o = vec4(level); }`;
  const FADE_FS = `#version 300 es
  precision highp float; out vec4 o; void main(){ o = vec4(0.); }`;
  const DISPLAY_FS = `#version 300 es
  precision highp float; precision highp sampler2D;
  uniform sampler2D acc; uniform vec3 bg, ink; uniform vec2 N, body, view, target; uniform float showTarget;
  out vec4 o;
  ${BODY_GLSL}
  void main(){
    vec2 uv = gl_FragCoord.xy / view, x = uv * N; float px = N.x / view.x;
    // Cut the exponential tail so a trail visibly ends after about one e-folding time.
    float a = clamp((texture(acc, uv).r - .3) / .7, 0., 1.);
    float solid = clamp(.5 - sdBody(x - body)/px, 0., 1.);
    float ring = showTarget * .35 * clamp(1. - abs(length(x - target) - 3.)/px, 0., 1.);
    o = vec4(mix(bg, ink, max(max(a, solid), ring)), 1.);
  }`;
  const particleProg = program(gl, VERT, PARTICLE_FS);
  const segmentProg = program(gl, SEGMENT_VS, SEGMENT_FS);
  const fadeProg = program(gl, VERT, FADE_FS);
  const displayProg = program(gl, VERT, DISPLAY_FS);
  const vao = gl.createVertexArray();
  const parts = [0, 1].map(() => {
    const tex = floatTexture(gl, PW, PH), fbo = gl.createFramebuffer();
    gl.bindFramebuffer(gl.FRAMEBUFFER, fbo); gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, tex, 0);
    return {tex, fbo};
  });
  let acc = null, accW = 0, accH = 0;

  /* ---------- state ---------- */
  let running = false, visible = true, hiddenPaused = false, errorState = false, userParticles = false;
  let target = {...home}, targetTheta = 0, dragging = false, dragOffset = {x: 0, y: 0};
  let bg = [1, 1, 1], ink = [0, 0, 0], respawnAll = true, sinceParticles = 0, stepDebt = 0, lastFrame = 0;
  let rateSteps = 0, rateWall = performance.now(), rate = 0, statsTime = 0, maxStepsPerFrame = 80, slowFrames = 0;
  let checkTime = 0;

  function parseColour(value) {
    const c = document.createElement('canvas').getContext('2d'); c.fillStyle = '#000'; c.fillStyle = value;
    c.fillRect(0, 0, 1, 1); const d = c.getImageData(0, 0, 1, 1).data; return [d[0] / 255, d[1] / 255, d[2] / 255];
  }
  function colours() {
    const css = getComputedStyle(document.documentElement);
    bg = parseColour(css.getPropertyValue('--bg').trim()); ink = parseColour(css.getPropertyValue('--ink').trim());
    clearTrails(); render();
  }
  function resize() {
    const rect = canvas.getBoundingClientRect(), dpr = Math.min(devicePixelRatio || 1, 2);
    const w = Math.max(1, Math.round(rect.width * dpr)), h = Math.max(1, Math.round(rect.height * dpr));
    if (w === canvas.width && h === canvas.height && acc) return;
    canvas.width = w; canvas.height = h;
    if (acc) gl.deleteTexture(acc.tex);
    const tex = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, tex);
    gl.texStorage2D(gl.TEXTURE_2D, 1, gl.RGBA16F, w, h);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
    const fbo = acc?.fbo || gl.createFramebuffer(); gl.bindFramebuffer(gl.FRAMEBUFFER, fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, tex, 0);
    acc = {tex, fbo}; accW = w; accH = h;
    if (!userParticles) {
      const n = Math.max(4000, Math.min(12000, Math.round(rect.width * rect.height / 60 / 2000) * 2000));
      $('particle-count').value = n; $('particle-count-value').textContent = n.toLocaleString('en-GB');
    }
    clearTrails(); render();
  }
  function clearTrails() {
    if (!acc) return;
    gl.bindFramebuffer(gl.FRAMEBUFFER, acc.fbo); gl.clearColor(0, 0, 0, 0); gl.clear(gl.COLOR_BUFFER_BIT);
  }
  const particleCount = () => Math.min(MAX_PARTICLES, +$('particle-count').value);
  // Trail length slider: e-folding time of a trail, in units of D/U with D = 32 cells.
  const trailTime = () => +$('trail-length').value * .04;

  function updateParticles(dt) {
    const {p, loc} = particleProg, [a, b] = parts;
    gl.useProgram(p); gl.bindVertexArray(vao); gl.disable(gl.BLEND);
    gl.bindFramebuffer(gl.FRAMEBUFFER, b.fbo); gl.viewport(0, 0, PW, PH);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, a.tex); gl.uniform1i(loc.parts, 0);
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, lbm.velocity); gl.uniform1i(loc.vel, 1);
    gl.uniform2f(loc.N, nx, ny); lbm.bodyUniforms(loc);
    gl.uniform1f(loc.dt, dt); gl.uniform1f(loc.U, OPTIONS.inlet); gl.uniform1f(loc.seed, Math.random() * 1e6);
    gl.uniform1i(loc.rake, $('seeding').value === 'rake' ? 1 : 0); gl.uniform1i(loc.respawnAll, respawnAll ? 1 : 0);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
    parts.reverse();
    if (respawnAll) { respawnAll = false; clearTrails(); }
  }
  function drawSegments(dtSteps) {
    gl.bindFramebuffer(gl.FRAMEBUFFER, acc.fbo); gl.viewport(0, 0, accW, accH); gl.bindVertexArray(vao);
    gl.enable(gl.BLEND);
    // Exponential fading of older trail segments, then max-blend the new ones.
    const T = trailTime() * diameter / OPTIONS.inlet;   // trails measured in D/U, the same for every shape
    const decay = T > 0 ? Math.exp(-dtSteps / T) : 0;
    gl.useProgram(fadeProg.p); gl.blendEquation(gl.FUNC_ADD); gl.blendColor(0, 0, 0, decay);
    gl.blendFunc(gl.ZERO, gl.CONSTANT_ALPHA); gl.drawArrays(gl.TRIANGLES, 0, 3);
    gl.blendEquation(gl.MAX);
    const {p, loc} = segmentProg; gl.useProgram(p);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, parts[0].tex); gl.uniform1i(loc.parts, 0);
    gl.uniform2f(loc.N, nx, ny); gl.uniform1f(loc.level, 1);
    gl.uniform1i(loc.dots, 0); gl.drawArrays(gl.LINES, 0, 2 * particleCount());
    gl.uniform1i(loc.dots, 1); gl.uniform1f(loc.pointSize, Math.max(1.5, 1.6 * accW / canvas.clientWidth));
    gl.uniform1f(loc.level, 1); gl.drawArrays(gl.POINTS, 0, particleCount());
    gl.disable(gl.BLEND); gl.blendEquation(gl.FUNC_ADD);
  }
  function render() {
    if (!acc) return;
    const {p, loc} = displayProg;
    gl.bindFramebuffer(gl.FRAMEBUFFER, null); gl.viewport(0, 0, canvas.width, canvas.height);
    gl.useProgram(p); gl.bindVertexArray(vao); gl.disable(gl.BLEND);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, acc.tex); gl.uniform1i(loc.acc, 0);
    gl.uniform3f(loc.bg, ...bg); gl.uniform3f(loc.ink, ...ink);
    gl.uniform2f(loc.N, nx, ny); gl.uniform2f(loc.view, canvas.width, canvas.height);
    lbm.bodyUniforms(loc);
    const lag = Math.hypot(target.x - lbm.body.x, target.y - lbm.body.y) > 4;
    gl.uniform2f(loc.target, target.x, target.y); gl.uniform1f(loc.showTarget, lag ? 1 : 0);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
  }

  /* Body motion: speed-limited, acceleration-limited approach to the target (prescribed kinematics). */
  function moveBody() {
    // Rotation first: angular speed limited so the fastest surface point moves at most 0.4U.
    const b = lbm.body, reach = SHAPES[b.shape].bound * diameter / 2;
    const wmax = .4 * OPTIONS.inlet / reach, dth = targetTheta - b.theta;
    const want = Math.max(-wmax, Math.min(wmax, .02 * dth));
    b.omega += Math.max(-wmax / 200, Math.min(wmax / 200, want - b.omega));
    if (Math.abs(dth) < 1e-4 && Math.abs(b.omega) < wmax / 200) b.omega = 0;
    b.theta += b.omega;
    // Translation gets the remaining budget, so no surface point moves faster than U.
    const vmax = Math.max(.3 * BODY_VMAX, BODY_VMAX - Math.abs(b.omega) * reach);
    const dx = target.x - b.x, dy = target.y - b.y, d = Math.hypot(dx, dy);
    let wx = 0, wy = 0;
    if (d > 1e-3) {
      // Also keep the speed relative to the oncoming flow, |v - U e_x|, at most 1.5U:
      // upstream motion is limited to U/2, so the effective Reynolds number stays below 1.5 Re.
      const ex = dx / d, U = OPTIONS.inlet, vrel = U * (ex + Math.sqrt(ex * ex + 1.25));
      const s = Math.min(vmax, vrel, BODY_GAIN * d) / d; wx = dx * s; wy = dy * s;
    }
    let ax = wx - b.vx, ay = wy - b.vy; const a = Math.hypot(ax, ay);
    if (a > BODY_ACCEL) { ax *= BODY_ACCEL / a; ay *= BODY_ACCEL / a; }
    b.vx += ax; b.vy += ay;
    if (d < .02 && Math.hypot(b.vx, b.vy) < BODY_ACCEL) { b.vx = b.vy = 0; }
    b.x += b.vx; b.y += b.vy;
  }
  function advance(steps) {
    for (let n = 0; n < steps; n++) {
      moveBody(); lbm.step(); sinceParticles++;
      if (sinceParticles >= PARTICLE_EVERY) { updateParticles(sinceParticles); drawSegments(sinceParticles); sinceParticles = 0; }
    }
  }
  function checkHealth() {
    // Sparse check of the whole field: a full read stalls the pipeline briefly, so do it rarely.
    const v = lbm.readVelocity();
    let rhoMin = Infinity, rhoMax = -Infinity, finite = true;
    for (let i = 0; i < v.length; i += 4 * 7) { const r = v[i + 2]; if (!Number.isFinite(r + v[i] + v[i + 1])) finite = false; rhoMin = Math.min(rhoMin, r); rhoMax = Math.max(rhoMax, r); }
    if (!finite || rhoMin < .8 || rhoMax > 1.2) fail('The flow left the stable range. Reset to start again.');
  }
  function frame(now) {
    requestAnimationFrame(frame);
    const wall = Math.min(.1, (now - (lastFrame || now)) / 1000); lastFrame = now;
    if (running && visible) {
      // Adapt the work per frame to what this GPU sustains at the display rate.
      if (wall > .028) { if (++slowFrames > 6) { maxStepsPerFrame = Math.max(8, Math.floor(maxStepsPerFrame * .8)); slowFrames = 0; } }
      else { slowFrames = 0; if (wall < .02) maxStepsPerFrame = Math.min(400, maxStepsPerFrame + 1); }
      stepDebt += +$('speed').value * stepsPerFlowTime() * wall;
      const steps = Math.min(maxStepsPerFrame, Math.floor(stepDebt));
      stepDebt = Math.min(stepDebt - steps, maxStepsPerFrame);
      advance(steps);
      if (now - checkTime > 2000) { checkTime = now; checkHealth(); }
      if (now - rateWall > 600) { rate = (lbm.steps - rateSteps) / stepsPerFlowTime() / ((now - rateWall) / 1000); rateWall = now; rateSteps = lbm.steps; }
    }
    render();
    if (now - statsTime > 250) {
      statsTime = now;
      $('simulation-time').textContent = (lbm.steps / stepsPerFlowTime()).toFixed(1);
      $('flow-rate').textContent = running ? rate.toFixed(1) : '—';
      const lag = Math.hypot(target.x - lbm.body.x, target.y - lbm.body.y) > 4;
      $('body-state').textContent = lag ? (running ? 'Moving to target' : 'Target set; press Start') : 'Object held still';
    }
  }

  function fail(message) { errorState = true; setRunning(false); status(message); }
  function setRunning(value) {
    running = value; stepDebt = 0; rateWall = performance.now(); rateSteps = lbm.steps;
    $('toggle-play').textContent = value ? 'Pause' : 'Start'; $('toggle-play').setAttribute('aria-pressed', String(value));
    if (!errorState) status(value ? 'Running. Drag the object to disturb the flow.' : 'Paused.');
  }
  function resetFlow() {
    errorState = false; target = {...home}; lbm.body.x = home.x; lbm.body.y = home.y; lbm.body.theta = targetTheta;
    lbm.reset(); respawnAll = true; updateParticles(0); clearTrails(); rateSteps = 0;
  }
  function move(x, y) {
    // Keep clear of the slip edges, the inlet and the outlet sponge.
    const m = SHAPES[lbm.body.shape].bound * diameter / 2 + .75 * diameter;
    target = {x: Math.max(m, Math.min(nx - OPTIONS.sponge - 4 * diameter, x)), y: Math.max(m, Math.min(ny - m, y))};
  }

  $('toggle-play').addEventListener('click', () => { if (!errorState) setRunning(!running); });
  $('reset-flow').addEventListener('click', () => { resetFlow(); status(running ? 'Flow reset.' : 'Flow reset. Press Start to begin.'); });
  $('centre-body').addEventListener('click', () => move(home.x, home.y));
  function setAngle(degrees, immediate = false) {
    degrees = Math.max(-180, Math.min(180, Math.round(degrees)));
    $('angle').value = degrees; $('angle-value').textContent = degrees + '°';
    targetTheta = -degrees * Math.PI / 180;   // positive angle raises the upstream end
    if (immediate) { lbm.body.theta = targetTheta; lbm.body.omega = 0; }
  }
  function showShape() {
    const shape = SHAPES[lbm.body.shape];
    $('reynolds-length').textContent = `L is the ${shape.label}, ${Math.round(lbm.length)} cells.`;
  }
  $('shape').addEventListener('change', event => {
    lbm.setShape(event.target.value); setAngle(SHAPES[event.target.value].angle, true); showShape();
    resetFlow(); move(target.x, target.y); status('Shape changed; the flow has been reset.');
  });
  $('angle').addEventListener('input', event => setAngle(+event.target.value));
  $('reynolds').addEventListener('input', event => { $('reynolds-value').textContent = event.target.value; lbm.setRe(+event.target.value); });
  $('speed').addEventListener('input', event => { $('speed-value').textContent = event.target.value; });
  $('particle-count').addEventListener('input', () => { userParticles = true; $('particle-count-value').textContent = (+$('particle-count').value).toLocaleString('en-GB'); clearTrails(); });
  $('trail-length').addEventListener('input', () => { $('trail-length-value').textContent = $('trail-length').value; });
  $('seeding').addEventListener('change', () => { respawnAll = true; updateParticles(0); });

  const position = event => { const r = canvas.getBoundingClientRect(); return {x: (event.clientX - r.left) / r.width * nx, y: (1 - (event.clientY - r.top) / r.height) * ny}; };
  const near = (p, slackPx) => {
    const b = lbm.body, r = SHAPES[b.shape].bound * diameter / 2 + slackPx * nx / canvas.clientWidth;
    return Math.hypot(p.x - b.x, p.y - b.y) < r;
  };
  canvas.addEventListener('pointerdown', event => {
    const p = position(event); if (!near(p, 20)) return;
    event.preventDefault(); canvas.focus({preventScroll: true, focusVisible: false}); dragging = true;
    dragOffset = {x: lbm.body.x - p.x, y: lbm.body.y - p.y};
    canvas.setPointerCapture(event.pointerId); canvas.style.cursor = 'grabbing';
    if (!running && !errorState) setRunning(true);
  });
  canvas.addEventListener('pointermove', event => {
    const p = position(event);
    if (dragging) move(p.x + dragOffset.x, p.y + dragOffset.y);
    else canvas.style.cursor = near(p, 12) ? 'grab' : 'default';
  });
  const endDrag = () => { dragging = false; canvas.style.cursor = 'default'; };
  canvas.addEventListener('pointerup', endDrag); canvas.addEventListener('pointercancel', endDrag);
  canvas.addEventListener('keydown', event => {
    if (event.code === 'Space') { event.preventDefault(); if (!errorState) setRunning(!running); return; }
    if (event.key === '[' || event.key === ']') { event.preventDefault(); setAngle(+$('angle').value + (event.key === ']' ? 5 : -5)); return; }
    const dirs = {ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, 1], ArrowDown: [0, -1]};
    if (dirs[event.key]) { event.preventDefault(); const [x, y] = dirs[event.key], d = event.shiftKey ? 16 : 4; move(target.x + d * x, target.y + d * y); }
  });
  document.addEventListener('visibilitychange', () => {
    if (document.hidden) { hiddenPaused = running; if (running) setRunning(false); }
    else if (hiddenPaused && !errorState) { hiddenPaused = false; setRunning(true); }
  });
  new IntersectionObserver(entries => { visible = entries[0].isIntersecting; }).observe(canvas);
  canvas.addEventListener('webglcontextlost', event => { event.preventDefault(); running = false; status('The graphics context was lost. Reload the page to restart.'); });
  new MutationObserver(colours).observe(document.documentElement, {attributes: true, attributeFilter: ['data-theme']});
  matchMedia('(prefers-color-scheme: dark)').addEventListener('change', colours);
  new ResizeObserver(resize).observe(canvas);

  colours(); resize(); showShape(); resetFlow();
  const reduced = matchMedia('(prefers-reduced-motion: reduce)').matches;
  setRunning(!reduced);
  if (reduced) status('Paused because reduced motion is preferred. Press Start to run.');
  requestAnimationFrame(frame);

  // Hooks for reproducible checks from the console (not used by the page itself).
  window.windTunnel = {
    lbm, get running() { return running; }, get rate() { return rate; }, get maxStepsPerFrame() { return maxStepsPerFrame; },
    setRunning, move, advance, resetFlow,
    probe(x, y, total, every = 20) {   // u_y time series at a lattice point; runs synchronously
      const out = [];
      for (let n = 0; n < total; n += every) { advance(every); out.push(lbm.readVelocity(x, y, 1, 1)[1]); }
      return out;
    },
  };
})();
