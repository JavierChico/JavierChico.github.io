# Wind tunnel: implementation and verification

Local prototype, 26 November 2026. No deployment.

## Why the solver moved to the GPU

The first version ran a CPU lattice Boltzmann solver at roughly 280 steps per second on a 384 × 192 lattice (Apple M1 Pro), about 0.5 flow times D/U per real second. A shedding period at Re = 100 is about 6 D/U and onset takes tens of D/U, so shedding took minutes to appear and the object lagged the pointer badly. The page now runs the same scheme in WebGL2 fragment shaders.

## Implemented model (`lbm-gl.js`, `app.js`)

- D2Q9 two-relaxation-time lattice Boltzmann. Float32 populations stored as deviations f − w. Uniform 640 × 320 lattice; D = 32 cells (tunnel 20D × 10D, blockage D/H = 0.1); U = 0.08 lattice units (Mach ≈ 0.14); Re = 20–200.
- `nu = U*D/Re`, `tauPlus = 0.5 + 3*nu`, `(tauPlus-0.5)*(tauMinus-0.5) = 1/12`. The previous magic parameter, 3/16, was linearly unstable with these open and slip boundaries for tauPlus below about 0.53. Even obstacle-free uniform flow diverged, starting at the inlet/top-wall corner. Production tauPlus is at least 0.538 at Re 200; with 1/12, the threshold measured in the same test is about 0.52.
- The inlet column is a Dirichlet equilibrium node at (ρ, u) = (1, U, 0). Before this change, only the incoming populations were prescribed, and that diverged after about 4,600 steps at tauPlus = 0.513 in both the CPU and GPU solvers. Outlet: zero-gradient copy of incoming populations. Top/bottom: specular reflection (slip).
- Outlet sponge: over the last 96 cells (3D), viscosity rises quadratically to 0.1 lattice units, absorbing vortices before the open outlet. The object is kept at least 4D upstream of it.
- Shapes (all signed-distance functions in units of R = D/2 = 16 cells, shared by solver, tracers and display):
  - circle, ellipse and rounded rectangle;
  - flat plate, 4 × 32 cells;
  - D-section: half-cylinder, flat face downstream;
  - equilateral triangle, 32 cells along the flow, vertex upstream;
  - trefoil: r = R(0.7 + 0.3 cos 3φ);
  - NACA four-digit aerofoil: 4% camber at 40% chord, 24% thickness, 48-cell chord;
  - 25-vertex shark silhouette, 50 cells long.

  Re = UL/ν uses each shape's conventional length L. It is 32 cells for all but the aerofoil (chord, 48) and the shark (length, 50). Solid-cell counts match analytic areas: triangle 602 vs 592, plate 128 vs 128, aerofoil 370 vs about 379.
- Body: staircase mask evaluated analytically on the GPU at each step. Moving halfway bounce-back with the rigid-body wall velocity u_b + ω × r, evaluated at the link midpoint; correction 6 w ρ_w (c·u_w) with ρ_w = 1. A node that the body has just uncovered is detected from the previous body pose. It restarts at equilibrium with the wall velocity and the mean density of its fluid neighbours. This refill is not exactly mass- or momentum-conserving. A fixed density of 1 caused pressure pulses that destabilized a fast-turning plate.
- Prescribed kinematics, with no two-way force coupling. Rotation is planned first, with surface speed from rotation at most 0.4U. Translation then gets the rest, so the total surface speed stays at most U. The body's speed relative to the oncoming flow, |v − U e_x|, is also at most 1.5U, so upstream motion is limited to U/2 and the effective Reynolds number stays below 1.5 Re. Without this, dragging the plate broadside upstream at U drove vortex-core densities below 0.5 and the run diverged. Acceleration is limited to U/200 per step, angular acceleration likewise.
- Start-up: uniform flow plus a smooth transverse disturbance of amplitude 0.1U centred 1.5D downstream of the body. This avoids waiting for round-off to break symmetry. It is documented on the page.
- Tracers: up to 40,960 GPU particles; midpoint-rule advection with bilinear velocity every 4 lattice steps. They are drawn into a float accumulation buffer with exponential fading, and the tail is cut at about one e-folding time. Smoke-line (rake) release is the default.
- Speed: the page asks for 1–8 D/U per second (default 4). The work per frame adapts if frames take more than 28 ms.

`solver.js` remains the double-precision CPU reference with identical boundary semantics, including the equilibrium inlet column and Λ = 1/12. Its default grid (384 × 192, D = 24, U = 0.045) is the original prototype's, not the page's.

## Reproduce checks

From `site/`:

```
node wind-tunnel/check_solver.cjs              # CPU reference: relaxation, reflection, analytic shear, short stability
node wind-tunnel/check_solver.cjs --extended   # plus 384 x 192 grid, three shapes, Re 150, stationary and moving
```

GPU checks: serve `site/` and open `wind-tunnel/check_gpu.html` (about a minute).

## Results (Apple M1 Pro, Chrome headless with Metal ANGLE, 26 November 2026)

- **CPU checks:** pass; analytic shear-diffusion error 0.29% of the perturbation amplitude. **Extended CPU checks:** pass.
- **GPU vs CPU** (160 × 80, D = 16, U = 0.08, inlet column excluded because the CPU reports pre-overwrite moments there): steady Re 30 after 12,000 steps, max |Δu|/U = 1.7e-4; unsteady Re 100 after 3,000 steps, 3.9e-5. After about 60 D/U, the two shedding wakes drift apart in phase (about 4% of U), as expected when an unstable wake is seeded by float32 versus float64 round-off.
- **Strouhal number**, stationary circle on the page's lattice, probe 3D downstream, last 75 D/U of 150:

  | Re | St (this solver) | Williamson (1988) unbounded fit | ratio |
  |---|---|---|---|
  | 60 | 0.1517 | 0.1358 | 1.118 |
  | 100 | 0.1758 | 0.1643 | 1.070 |
  | 150 | 0.1948 | 0.1834 | 1.062 |
  | 200 | 0.2076 | 0.1970 | 1.054 |

  The fit is St = −3.3265/Re + 0.1816 + 1.6e-4 Re (Phys. Fluids 31, 2742, https://doi.org/10.1063/1.866978). The bias is consistent in sign with 10% blockage and coarse staircase resolution. Their separate contributions, and grid or domain convergence, have not been studied. Onset, defined as the probe's |v| first exceeding 0.1U, occurs at t ≈ 18, 8, 6 and 6 D/U for Re = 60, 100, 150 and 200. At Re 40 the start-up disturbance decays: probe amplitude falls from 0.04U to 0.002U over 120 D/U.
- **Stability sweep:** circle, ellipse and rounded rectangle at Re 20 and 200. Each ran 30 D/U stationary, then 12 D/U of zig-zag motion between extreme targets, then 10 D/U at rest. All fields stayed finite, with fluid density between 0.954 and 1.025 and peak speed at most 2.0U.
- **Shapes and turning, Re 200, all nine shapes:** 4,000 steps at rest, then nine phases of 4,000 steps. The phases combine spins through ±180°, 90° and 30° with simultaneous drags across the tunnel, including broadside upstream and downstream sweeps. All runs stayed finite. Minimum fluid density during the sequence was 0.858 (plate) to 0.928 (circle); the page stops at 0.8. At Re 150, the new shapes alone ran 25 L/U stationary: finite, density 0.960–1.013.
- **Aerofoil wake:** a probe 2.8D behind and below the trailing edge shows no late-time oscillation at Re 100 for 8°, 15° and 20°. At Re 200 the oscillation amplitude is 0.013U at 8° and 0.098U at 15°.
- **Throughput with the new shapes:** 4,600 steps/s for the 32-cell shapes and 3,500 for the shark (polygon test). Default 4 L/U/s needs 1,600–2,500 steps/s. The circle Strouhal and GPU-versus-CPU results above were unchanged after the geometry refactor.
- **Speed:** 5,100 lattice steps/s, including 4,000 tracers; this is 12.8 D/U per second of headroom (about 1 GLUPS). At the default 4 D/U/s, the page holds 60 frames per second and reports 4.00. Direct `file://` preview behaves the same.
- **Interaction:** a real CDP pointer drag of 4.2D over about 1.5 s left the body 0.06D behind the pointer at release; it settled within 0.15 s.
- **Display:** in both themes, at 1280 px desktop and 390 px mobile, the canvas background pixels equal `--bg` exactly and the tracers equal `--ink`. Theme switches update live, with no horizontal overflow.

Note: Orca's embedded browser throttles animation frames to about 1 Hz when its window is not in the foreground. It is not a reliable place to judge speed; use a normal browser window.

## Remaining scientific limits

- Two-dimensional, finite domain with slip walls.
- Staircase surface, so forces and boundary-layer thickness are not reported.
- Weakly compressible: Mach ≈ 0.14, up to about 0.28 transiently while dragging fast.
- No grid, domain or sponge convergence study.
- No oscillating-cylinder comparison.
- Above Re ≈ 190 a real cylinder wake becomes three-dimensional, which this model cannot represent.
