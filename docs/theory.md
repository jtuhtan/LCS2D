# Theory & numerics

A compact but complete account of what LCS2D computes and how. Notation
follows Shadden et al. (2005).

## The flow map

A velocity field **v**(x, t) advects a fluid particle according to

    dx/dt = v(x, t),    x(t0) = x0 .

The **flow map** Φ(x0; t0, T) sends an initial position x0 at time t0 to
its position at t0 + T. All LCS diagnostics are properties of this map:
they ask *how strongly neighboring initial positions are pulled apart*.

For a steady field only the integration duration matters (not the start
time), and trajectories coincide with streamlines: the interesting
stretching happens near hyperbolic (saddle-type) stagnation points and
the separatrices connecting them. For an unsteady field (below) the start
time matters, LCS move with the flow, and they generally differ from
anything the instantaneous streamlines show.

## FTLE — finite-time Lyapunov exponent

Linearizing the flow map about x0 gives the deformation-gradient
(Jacobian) matrix J = ∇Φᵀ(x0). The **right Cauchy–Green strain tensor**

    C = Jᵀ J

is symmetric positive semi-definite; its largest eigenvalue λmax(C) is the
squared factor by which an infinitesimal disc around x0 is stretched along
its most-stretching direction. The FTLE is the average exponential rate:

    σ(x0) = ln λmax(C) / (2 |T|) .

Ridges of σ computed **forward** in time (T > 0) mark *repelling* material
lines; ridges of σ computed **backward** (T < 0) mark *attracting* ones.
Together they form the transport skeleton of the flow.

### The auxiliary-grid discretization

J is approximated by central differences over four auxiliary particles
placed a small distance δ from each seed (up/down/left/right — the
"secondary seeds" of the legacy MATLAB code). After advecting all five
points:

    J = [ (x⁺ − x⁻)/2δ   (xᵘ − xᵈ)/2δ ]
        [ (y⁺ − y⁻)/2δ   (yᵘ − yᵈ)/2δ ]

where superscripts denote the particles started right/left/up/down of the
seed. λmax of the 2×2 tensor C is evaluated in closed form. Because δ is
independent of the seed spacing, ridges sharper than the seed grid are
still detected — the classic advantage of the auxiliary grid over
differencing neighboring seeds.

Choose δ well below the seed spacing (default: `res/100`). The computed
field should be *insensitive* to δ; if it is not, δ is too large (the
difference is no longer local) or absurdly small (floating-point
cancellation — position differences approach machine epsilon).

## FSLE — finite-size Lyapunov exponent

The FSLE asks the converse question: not "how far do particles separate in
a fixed time" but **"how long until they separate by a fixed factor?"**
With initial separation d0 = δ and threshold df = α·d0, the first time τ
at which *any* of the four auxiliary particles is at least df from the
primary gives

    λ(x0) = ln(α) / τ .

Seeds that never reach the threshold within `t_max` are assigned λ = 0
(and τ = NaN in the output). Unlike the FTLE offset, d0 is a *physical*
scale — sweeping it probes stretching at different scales (Aurell et
al. 1997; d'Ovidio et al. 2004).

## Stochastic sensitivity S2

No velocity field is exact. Balasuriya (2020) asks how far a particle's
final position could stray if the velocity carried small random errors,
modelled as

    dx = v(x) dt + ε dW ,

and defines the stochastic sensitivity S2(x0) as the largest variance,
over all directions, of the final deviation divided by ε². To leading
order the deviation is Gaussian with covariance

    Σ = ∫₀ᵀ A(s) A(s)ᵀ ds ,   A(s) = J(T) J(s)⁻¹ ,

where J(s) is the flow-map Jacobian from time 0 to s along the trajectory.
Factoring out J(T),

    Σ = J(T) K J(T)ᵀ ,   K = ∫₀ᵀ J(s)⁻¹ J(s)⁻ᵀ ds ,

so LCS2D accumulates the 2×2 matrix K with the trapezoidal rule while
the FTLE stencil is advected (J(s) from the same auxiliary particles),
and S2 = λmax(Σ). One S2 field therefore costs about as much as one
FTLE field, with no Monte-Carlo runs. Badza, Mattner and Balasuriya
(2023) scale it with the data's spatial resolution h and velocity
uncertainty v_r (ε = √(h v_r)):

    S_v(x0) = √(h v_r S2(x0))      (a length)

and call {x0 : S_v(x0) < L} the **robust set** at length scale L. In their
comparison of eight LCS methods on noisy, data-derived flows, these robust
sets were among the most self-consistent results.

Checks: uniform strain u = ax, v = −ay gives S2 = (e^{2aT} − 1)/(2a)
exactly (second-order convergence in dt is tested); a rigid rotation
gives S2 = T, pure diffusion.

## Lagrangian descriptors

A Lagrangian descriptor integrates a positive quantity along each
trajectory over a forward window [0, τ] and/or a backward window
[−τ, 0] (Mancho et al. 2013). The arclength form

    M(x0) = ∫ |v(x(s))| ds

is the one Badza et al. (2023) found robust to velocity noise; the p-norm
form

    M_p(x0) = ∫ ( |u|^p + |v|^p ) ds ,   0 < p ≤ 1 ,

is the default of the `ldds` package (Aguilar-Sanjuan et al. 2021). Sharp
changes (singular features) of the forward part mark stable manifolds,
those of the backward part unstable manifolds; `direction="both"` adds
them. The integral is accumulated with the trapezoidal rule at every
integrator step.

## Single-trajectory diagnostics (TSE, TRA)

FTLE, FSLE and S2 need the separation of neighbouring particles. Haller,
Aksamit and Encinas-Bartos (2021) derived stretching and rotation
measures that need **one trajectory only**. For a trajectory sampled at
t₀ < t₁ < … < t_N with velocities vᵢ:

    TSE     = ln(|v_N| / |v₀|) / (t_N − t₀)
    TSE_bar = Σᵢ |ln(|vᵢ₊₁| / |vᵢ|)| / (t_N − t₀)
    TRA_bar = Σᵢ arccos(⟨vᵢ, vᵢ₊₁⟩ / (|vᵢ| |vᵢ₊₁|)) / (t_N − t₀)

(the corrected forms of the 2022 erratum). TSE_bar measures the strength
of hyperbolic stretching; TRA_bar, the average rate of turning, marks
eddies: local maxima surrounded by closed contours are eddy centres
(Encinas-Bartos, Aksamit and Haller 2022, who extracted ocean eddies from
sparse drifters this way). Both are *quasi-objective*: they approximate
observer-independent quantities in frames where Lagrangian time scales
dominate Eulerian ones and trajectory accelerations dominate the
rotation induced by the spatial mean vorticity.

`trajectory_diagnostics_field` samples the velocity at every integrator
step, so the sums converge to their time integrals; `track_diagnostics`
works on observed tracks (velocities by second-order finite differences
or as measured), where the sampling interval of the data sets the
resolution. Checks: rigid rotation gives TRA_bar = ω and TSE = 0; on the
unstable axis of a saddle TSE = TSE_bar = a.

## Unsteady fields

An `UnsteadyField` holds frames u(x, y, tₖ), v(x, y, tₖ) on one regular
grid at equally spaced times tₖ. The velocity at any (x, y, t) is bilinear
in space within the frame and linear in time between the two frames
around t:

    v(x, t) = (1 − a) v(x, tₖ) + a v(x, tₖ₊₁),   a = (t − tₖ) / Δt_frame .

Linear interpolation in time is exact for fields linear in t and
second-order otherwise (the error falls fourfold when Δt_frame halves;
tested). The Runge–Kutta stages sample at t, t + h/2 and t + h, so the
integrator stays fourth-order in its own step for a smooth field.

Every diagnostic takes a start time t0. Forward FTLE over [t0, t0 + T]
marks repelling LCS at t0, backward FTLE over [t0 − T, t0] attracting
LCS at t0 (Shadden et al. 2005); `ftle_series` slides the window to
watch them move. Stochastic sensitivity uses the same flow-map Jacobians
(the factorisation Σ = J(T) K J(T)ᵀ holds for unsteady flows by the chain
rule); TSE and TRA-bar become fully meaningful only here, where their
quasi-objectivity conditions are stated.

Windows must lie inside the recording: the field refuses to extrapolate
unless built with `time_bounds="hold"`, which freezes the end frames.
Internally a steady field is a stack of one frame and the same compiled
kernels serve both, so steady results are unchanged (tested to 10⁻¹²
against a steady field given as two identical frames).

Checks: a saddle drifting at speed c, u = c + a(x − ct), v = −ay, is
linear in x and t, so frames reproduce it exactly; trajectories match
x(t) = ct + (x₀ − ct₀) e^{a(t − t₀)} to 10⁻¹³ forward and backward, and
the FTLE equals a. The time-periodic double gyre (A = 0.1, ε = 0.25,
ω = 2π/10; `unsteady_double_gyre`, `lcs2d gyre --unsteady`) with ε = 0
reproduces the steady gyre.

## Particles that leave the domain

Velocity is zero outside the grid, so a particle that reaches an open
edge freezes there, and an FTLE stencil that straddles the edge measures
the boundary, not the flow: a uniform stream (exact FTLE 0) shows values
far above any true ridge at its outflow. Every field function therefore
flags these seeds in `extra["exited"]` (and counts them in
`params["n_exited"]`): a seed is flagged when a stencil particle ended
outside the grid, or within one step of an edge with the flow carrying
it outward. Particles sliding along a wall are not flagged.
`ftle_field(..., on_exit="nan")` (CLI `--on-exit nan`) blanks them; the
default keeps the 2.0 behaviour.

## Numerical integration

Trajectories are integrated with the classical 4th-order **Runge–Kutta**
scheme (local error O(dt⁵)); `--integrator euler` selects forward Euler,
which is what the legacy MATLAB code used, for comparison only. The
requested time is hit exactly by rounding to a whole number of steps and
adjusting dt accordingly.

The default step obeys a CFL-style bound of dt = min(dx, dy)/max|v| for
FTLE — at most one grid cell per step. With RK4 the step is limited by
accuracy, not stability, and this default was verified on the
double-gyre benchmark to match a 4×-finer step to ~10⁻⁴ relative error
(halve `--dt` once on your own data as the same self-check). FSLE and
plain advection use the more conservative 0.5·min(dx, dy)/max|v|: the
FSLE separation time τ is quantized in units of dt, so its step size is
a measurement-resolution choice, not just an accuracy one.

**Velocity sampling** is bilinear on the regular grid: exact for linear
fields, C⁰ across cell edges, and cheap enough to evaluate four times per
step for RK4. Points outside the domain (or in NaN-masked cells) return
zero velocity, so escaping particles freeze at the boundary. Interpret
ridges that hug the domain edge with this rule in mind, and use `--margin`
to keep seeds away from unreliable borders.

**Backward time** is handled by integrating with a negative dt — no field
manipulation needed, and forward/backward runs use identical machinery.

## Verification

The test suite (and `lcs2d selftest`) checks the implementation against
flows with exact answers:

* **Uniform strain** (u = ax, v = −ay): FTLE = a everywhere; FSLE crossing
  time τ = ln(α)/a. The engine matches to ~10⁻¹² (FTLE) and to the
  time-discretization limit (FSLE).
* **Rigid rotation** (u = −y, v = x): closed orbits return to their start
  after 2π; RK4 error ~10⁻⁷ at dt = 0.01.
* **Double gyre**: the forward-FTLE ridge lies on the separatrix x = 1.
* **Stochastic sensitivity** on uniform strain and rigid rotation (exact
  closed forms), **TRA_bar, TSE, Lagrangian descriptors** on rigid
  rotation, uniform strain and a uniform stream.
* **Uniform stream**: every nonzero FTLE value is flagged as exited.
* **Drifting saddle** given as frames: exact trajectories and FTLE = a,
  forward and backward; second-order convergence of the time
  interpolation; a steady field given as frames reproduces every steady
  result.
* The NumPy and Numba backends must agree to machine precision.

## References

* Shadden, S.C., Lekien, F., Marsden, J.E. (2005). Definition and
  properties of Lagrangian coherent structures from finite-time Lyapunov
  exponents in two-dimensional aperiodic flows. *Physica D* 212, 271–304.
* Haller, G. (2015). Lagrangian coherent structures. *Annual Review of
  Fluid Mechanics* 47, 137–162.
* Aurell, E., Boffetta, G., Crisanti, A., Paladin, G., Vulpiani, A.
  (1997). Predictability in the large: an extension of the concept of
  Lyapunov exponent. *J. Phys. A* 30, 1–26.
* d'Ovidio, F., Fernández, V., Hernández-García, E., López, C. (2004).
  Mixing structures in the Mediterranean Sea from finite-size Lyapunov
  exponents. *Geophys. Res. Lett.* 31, L17203.
* Aguilar-Sanjuan, B., García-Garrido, V.J., Krajňák, V., Naik, S.,
  Wiggins, S. (2021). LDDS: Python package for computing and visualizing
  Lagrangian descriptors for dynamical systems. *Journal of Open Source
  Software* 6(65), 3482. doi:10.21105/joss.03482
* Badza, A., Mattner, T.W., Balasuriya, S. (2023). How sensitive are
  Lagrangian coherent structures to uncertainties in data? *Physica D:
  Nonlinear Phenomena*, 133580. doi:10.1016/j.physd.2022.133580
* Balasuriya, S. (2020). Stochastic sensitivity: a computable Lagrangian
  uncertainty measure for unsteady flows. *SIAM Review* 62(4), 781–816.
  doi:10.1137/18M1222922
* Encinas-Bartos, A.P., Aksamit, N.O., Haller, G. (2022). Quasi-objective
  eddy visualization from sparse drifter data. *Chaos* 32.
  doi:10.1063/5.0099859
* Haller, G., Aksamit, N.O., Encinas-Bartos, A.P. (2021). Quasi-objective
  coherent structure diagnostics from single trajectories. *Chaos* 31,
  043131. doi:10.1063/5.0044151 (erratum: arXiv:2101.05903v4)
* Mancho, A.M., Wiggins, S., Curbelo, J., Mendoza, C. (2013). Lagrangian
  descriptors: a method for revealing phase space structures of general
  time dependent dynamical systems. *Commun. Nonlinear Sci. Numer.
  Simul.* 18(12), 3530–3557. doi:10.1016/j.cnsns.2013.05.002
* Tuhtan, J.A. (2012). [Investigating Lagrangian Coherent Structures in
  Environmental Flows](https://www.academia.edu/5643321/Investigating_Lagrangian_Coherent_Structures_in_Environmental_Flows)
  — background for the original MATLAB implementation.
