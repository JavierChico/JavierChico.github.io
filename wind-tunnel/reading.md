# Ideas behind the flow

Three short companions to the [wind tunnel](index.html). The experiment is a two-dimensional numerical illustration at modest Reynolds numbers. Particle trails help reveal motion; they are not a measurement of pressure, force or boundary-layer thickness.

## Reynolds number {#reynolds}

Imagine keeping an object and the incoming flow speed fixed while changing the fluid's viscosity. The competition is between the transport of momentum by the flow and its diffusion by viscosity. Using an object length D and an incoming speed U, their characteristic times are D/U and D²/ν. Their ratio gives the Reynolds number:

**Re = UD/ν.**

With length scaled by D, velocity by U, time by D/U and pressure by ρU², incompressible Newtonian flow obeys

**∂u/∂t + (u · ∇)u = −∇p + Re⁻¹∇²u, ∇ · u = 0.**

Here ν is kinematic viscosity. For this experiment, D is the object's maximum dimension: the circle diameter or the horizontal extent of the ellipse and rounded rectangle. The slider changes ν while keeping U and D fixed. The displayed clock is the dimensionless time tU/D, not seconds of an experiment with a specified physical size.

Matching Re is useful, but it is not sufficient by itself: geometry, confinement, initial conditions and boundary motion matter too. Dragging the object introduces its velocity and acceleration. Re based on the incoming flow is still a useful reference; it does not fully describe the resulting unsteady problem. Changing Re during a run also produces a transient rather than immediately selecting a developed wake.

**Try it.** Keep the circle still, compare Re = 20 and Re = 100, and allow several flow times for the wake to develop. Reset between comparisons if you want the same initial condition. The larger-Re case need not look different immediately.

[Reference: the DFG cylinder benchmark definitions](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark2_re100.html). That benchmark has different lateral boundaries and inlet flow from this experiment; its numerical reference values cannot be transferred directly.

## Boundary layers {#boundary-layers}

At a solid surface, viscous fluid takes the local velocity of that surface: the no-slip condition. This applies to the moving object too. Fluid adjacent to a translating object is driven by its motion; merely preventing fluid from entering the object would describe a different problem.

When inertia dominates away from a surface, the adjustment to no-slip can be concentrated in a thin boundary layer. A useful scaling comes from steady attached flow over a flat plate. Balancing streamwise advection U²/L against transverse viscous diffusion νU/δ² gives

**δ/L ∼ Re<sub>L</sub>⁻¹ᐟ², Re<sub>L</sub> = UL/ν.**

This is a scaling under particular assumptions, not a universal thickness formula around a moving curved object. Surface curvature, pressure gradients, separation and unsteadiness change the problem. In particular, an adverse pressure gradient can decelerate near-surface flow and lead to separation, feeding a wake downstream.

The distinction between the object and the computational edges matters. The object is no-slip; the top and bottom edges are slip boundaries. Slip removes tangential viscous stress there, but still prevents normal flow across those edges. They approximate distant surroundings only when their influence is sufficiently small.

This simulation has a uniform grid and an object only 32 cells across. It can illustrate flow deflection and wake development, but it does not resolve a thin boundary layer accurately enough to extract a trustworthy thickness or wall stress. Increasing Re without increasing resolution would make that limitation more severe.

**Try it.** Move the object slowly across the incoming flow, stop, and watch the fluid continue evolving. Use short particle trails near the surface: long trails obscure the distinction between where a particle has been and where the nearby fluid is moving now.

[Reference: MIT notes on the Blasius laminar boundary layer](https://web.mit.edu/13.021/demos/lectures/lecture16.pdf).

## Vortex shedding {#vortex-shedding}

A steady incoming flow does not guarantee a steady wake. For a circular cylinder, increasing Reynolds number can destabilize the steady wake and produce an alternating sequence of vortices. The resulting periodic state is associated with the Bénard–von Kármán instability. Its onset and frequency depend on the physical configuration, including confinement; a visually plausible vortex street does not establish a solver's quantitative accuracy.

If a developed wake has a shedding frequency f, its dimensionless frequency is the Strouhal number:

**St = fD/U.**

Count the time between equivalent events, such as successive vortices shed from the same side. Consecutive vortices on opposite sides are approximately half a cycle apart. In a numerical comparison, the flow must first settle into its developed regime, and results must be checked against spatial and temporal resolution and the domain boundaries.

Dragging introduces another source of vortices. A swirl shed while accelerating an object is not, by itself, evidence of a self-sustained wake instability. Hold the object still after moving it and distinguish the departing disturbance from any subsequent repeated shedding. A perfectly symmetric numerical state may also delay the growth of an unstable asymmetric mode; a small physical disturbance can reveal it without prescribing an artificial vortex pattern.

A particle trail is a short portion of a **pathline**: the route followed by a fluid tracer through time. A streamline is everywhere tangent to the velocity field at one instant. These coincide in steady flow, but generally differ in the moving-object experiment. Particles are passive markers here: changing their number, release pattern or trail length does not change the computed fluid.

**Try it.** Choose the circle at Re = 100 with smoke lines and hold it still: the street appears within roughly ten flow times. Count the flow-time clock over several vortices from one side. Then drag the object sideways and hold it again, and watch the old street being carried away while a new one forms. At Re = 40, just below the onset near Re ≈ 47 reported by Provansal, Mathis and Boyer, the start-up disturbance decays slowly and no street forms.

For a stationary circle on this lattice, the measured Strouhal number is 0.176 at Re = 100 and 0.208 at Re = 200. That is 5–12% above Williamson's fit to unbounded-flow experiments over Re = 60–200, which predicts 0.164 and 0.197. This is consistent with the 10% blockage by the slip walls, which is expected to raise the frequency, and with the coarse staircase surface; their separate contributions have not been quantified. The figures come from the page `check_gpu.html` next to the simulator.

**Try it with other shapes.** Bodies with sharp edges, such as the plate, triangle and D-section, separate at their corners and shed strongly. The thick aerofoil at a small angle keeps the flow attached and leaves a thin, steady, deflected wake; that deflection is the counterpart of lift. On this lattice, the aerofoil wake stays steady at Re = 100 even at 20°, but sheds at Re = 200 from about 15°. Turning a shape breaks its up–down symmetry, and the street then forms on a tilted, uneven wake. These observations come from the simulation; the shapes other than the circle have not been compared with reference data.

[Reference: Williamson (1988), Defining a universal and continuous Strouhal–Reynolds number relationship for the laminar vortex shedding of a circular cylinder, Physics of Fluids 31, 2742](https://doi.org/10.1063/1.866978).

[Reference: Provansal, Mathis & Boyer (1987), Bénard–von Kármán instability: transient and forced regimes](https://doi.org/10.1017/S0022112087002222). [The DFG benchmark](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark2_re100.html) gives an example of how developed wake periods and forces are assessed in a specified channel geometry.
