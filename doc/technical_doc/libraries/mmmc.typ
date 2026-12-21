= Hybrid ADMC--PBMC Coupling (MMMC)

*Source:* `src/MMMC` \
*CMake target:* `lib_MMMC` \
*Alias:* `uepm::MMMC` \
*Executable:* `device_mmmc.epm` \
*Language:* C++20

== Purpose and Validity Domain

MMMC combines two carrier-transport descriptions in one device simulation:

- PBMC resolves microscopic momentum, band or valley state, kinetic energy,
  group velocity, drift, and scattering;
- ADMC is an overdamped drift--diffusion process. It resolves position,
  mobility, diffusion, and ensemble drift, but it has no microscopic momentum
  or kinetic-energy state.

The coupling is therefore statistical. A transfer cannot preserve every PBMC
state variable in both directions. It must preserve charge, numerical weight,
position, time, carrier type, and the macroscopic transport moments that are
meaningful in both models.

MMMC is intended for configurations in which the ADMC region remains close to
local thermal equilibrium. A region containing hot carriers, strongly
non-equilibrium distributions, or impact-ionization physics should remain
PBMC. Moving such a carrier into ADMC deliberately discards information that
ADMC cannot represent.

== State Semantics

#table(
  columns: (1.25fr, 1.45fr, 1.55fr),
  align: (left, left, left),
  table.header([Quantity], [PBMC], [ADMC]),
  [Position], [Mesh coordinates in um], [SI coordinates in m],
  [Velocity], [Microscopic band/group velocity],
  [Finite-step displacement divided by the step duration],
  [Drift velocity], [Emerges statistically from the microscopic ensemble],
  [$bold(v)_d = s_q mu bold(E)$],
  [Kinetic energy], [Explicit, in eV], [Not represented],
  [Momentum or wave vector], [Explicit local $bold(k)$], [Not represented],
  [Temperature], [Local lattice temperature], [Local lattice temperature],
  [Numerical weight], [Explicit and conserved], [Explicit and conserved],
)

Here $s_q=-1$ for electrons and $s_q=+1$ for holes. Both models carry the
same signed weighted charge $w s_q q_e$.

=== Why the exported velocities differ

For an ADMC step of duration $Delta t$,

$ Delta bold(r)
  = bold(v)_d Delta t
    + sqrt(2 D Delta t) bold(xi), $

where each component of $bold(xi)$ is a standard normal random variable. The
stored `total_velocity_m_per_s` is

$ bold(v)_"step"
  = frac(Delta bold(r), Delta t)
  = bold(v)_d + sqrt(frac(2D, Delta t)) bold(xi). $

It is a finite-step diagnostic, not a microscopic velocity. Its random part
scales as $Delta t^(-1/2)$ even though the displacement has the correct
$sqrt(Delta t)$ diffusion scaling.

PBMC instead exports the instantaneous band/group velocity stored after the
step. Position drift uses the trapezoidal velocity

$ frac(Delta bold(r), Delta t)
  = frac(bold(v)_"old" + bold(v)_"new", 2), $

and scattering may subsequently replace the stored velocity. Consequently,
raw PBMC and ADMC speed histograms are not comparable.

== Spatial Transport Policy

The active transport method is selected from an axis-aligned box configured
under `mmmc.transport_bbox_um`. The value of `mmmc.box_method` specifies which
model is used inside the box:

- `PBMC`: PBMC inside and ADMC outside;
- `ADMC`: ADMC inside and PBMC outside.

The legacy `mmmc.pbmc_bbox_um` syntax remains PBMC-inside and cannot be
combined with `box_method: ADMC`.

An optional outer buffer of width $W$ is configured by
`mmmc.bbox_buffer_width_um`. Let $d$ be the distance outside the configured
box, clipped to $[0,W]$, and let $u=d/W$. For a PBMC-inside box, the ADMC
probability in the buffer is the smoothstep

$ p_"ADMC"(u) = u^2 (3 - 2u). $

For an ADMC-inside box, the probability is $1-p_"ADMC"(u)$. The buffer is
$C^1$ at both ends.

Each particle receives a reproducible threshold in $(0,1)$ obtained by hashing
its index with the policy seed. The particle uses ADMC when the local ADMC
probability exceeds that threshold. Thus, each particle has a stable switching
surface distributed through the buffer. The method is not redrawn randomly at
every timestep.

```yaml
mmmc:
  box_method: ADMC
  transport_bbox_um:
    x_min: 1.0
    x_max: 2.0
    y_min: 0.0
    y_max: 0.25
    z_min: 0.0
    z_max: 0.0
  bbox_buffer_width_um: 0.1
```

== Transport and Transfer Sequence

One MMMC iteration currently performs:

1. one PBMC transport step for the PBMC pool;
2. one ADMC transport step for the ADMC pool;
3. boundary and contact processing in each model;
4. evaluation of the spatial policy at the new positions;
5. conversion of particles whose selected model changed;
6. current, charge-deposition, history, and diagnostic bookkeeping.

Transfers preserve particle index, carrier type, numerical weight, time,
position, containing mesh element, and contact-crossing state. Position and
electric-field units are converted explicitly between the two model
conventions.

=== PBMC to ADMC

PBMC to ADMC is a coarse-graining operation. The microscopic energy,
$bold(k)$, and valley or band state have no ADMC equivalent and are discarded.
The current conversion copies the PBMC velocity into the initial ADMC drift
and step-velocity fields. The following ADMC step recomputes mobility,
diffusion, and drift from the local environment and overwrites those values.

This transitional copy is a known semantic limitation: an export or current
sample taken after conversion but before the next ADMC step can temporarily
interpret a microscopic PBMC velocity as an ADMC drift velocity. A future
revision should initialize the ADMC environment during conversion and retain
the completed source-step displacement separately.

=== ADMC to PBMC: flux-conditioned injection

ADMC has no microscopic velocity that can be transferred into PBMC. In
particular, `total_velocity_m_per_s` contains the timestep-dependent Brownian
increment and is deliberately ignored.

The conversion constructs a fresh PBMC microscopic state using a
velocity-weighted half-space distribution. Let $bold(n)$ be the unit normal
pointing into the destination PBMC region. The desired crossing distribution
is

$ f_"cross"(bold(v))
  = C (bold(v) dot bold(n)) f_"thermal"(bold(v)),
  quad bold(v) dot bold(n) > 0. $

For the implemented parabolic contact-flux sampler, kinetic energy follows a
Gamma distribution with shape 2 and scale $k_B T$,

$ E tilde "Gamma"(2, k_B T), quad mean(E) = 2 k_B T. $

Direction is cosine-weighted over the inward hemisphere. For independent
uniform variables $u_1,u_2 in [0,1)$,

$ cos theta = sqrt(u_1), quad
  phi = 2 pi u_2. $

The direction is assembled from $bold(n)$ and two tangent vectors before the
PBMC valley transformation is applied. Every converted particle therefore
satisfies

$ bold(v) dot bold(n) > 0. $

This condition removes the immediate artificial outward velocities produced
by isotropic bulk sampling. It does not, by itself, prove continuity of the
ensemble flux.

=== Directional crossing acceptance

MMMC can filter model conversions in the probabilistic buffer with two
directional acceptance probabilities:

```yaml
mmmc:
  bbox_buffer_width_um: 0.05
  crossing_acceptance:
    mode: manual
    pbmc_to_admc: 1.0
    admc_to_pbmc: 0.25
```

Both values must lie in $[0,1]$ and default to one, which exactly preserves the
unfiltered behavior. A fresh reproducible hash draw is made for every particle,
direction, and completed timestep. A rejected conversion leaves the particle
in its source model for that step.

The filter only acts where $0 < p_"ADMC" < 1$, namely in the overlap buffer.
In a pure PBMC or pure ADMC region, conversion to the owning model is always
forced. The hard spatial partition is therefore preserved; only the location
and timing of conversion inside the overlap are modified. With a zero-width
buffer the acceptance parameters have no effect.

For zero-field equilibrium, `mode: equilibrium_flux` replaces the manual
ADMC-to-PBMC value by a local flux-matching value:

```yaml
mmmc:
  crossing_acceptance:
    mode: equilibrium_flux
    pbmc_to_admc: 1.0
```

For ADMC diffusion coefficient $D$, timestep $Delta t$, and equilibrium PBMC
incident half-space flux velocity $angle.l v_n^+ angle.r$, the implemented
acceptance is

$ a_(A P) = clamp(a_(P A) angle.l v_n^+ angle.r sqrt((pi Delta t)/D), 0, 1). $

The PBMC flux velocity is computed from the temperature, valley populations,
and effective mass projected on the local interface normal. The acceptance
therefore adapts to local diffusion, temperature, face orientation, and
timestep. The configured manual `admc_to_pbmc` value is ignored in this mode.

This law matches the two zero-field incident trial fluxes; it is not a general
non-equilibrium detailed-balance proof. For target stationary populations
$N_P^*$ and $N_A^*$, raw attempt rates $k_(P A)$ and $k_(A P)$, and acceptance
factors $a_(P A)$ and $a_(A P)$, detailed balance requires

$ N_P^* k_(P A) a_(P A) = N_A^* k_(A P) a_(A P). $

The attempt and accepted-transfer counts exported by the interface diagnostics
allow these factors to be measured and calibrated rather than guessed.

=== Interface normal

For PBMC inside the box, the source ADMC position is used to identify the face
through which the carrier entered. This remains correct when one ADMC step
overshoots deeply into the box. For PBMC outside an ADMC box, the destination
position identifies the outward face. The normal is reversed automatically
when `box_method` is reversed.

At corners, the face associated with the greatest outside distance is chosen.
Inside the box, the nearest non-degenerate two-dimensional face is used.

=== Frozen and non-zero fields

The current flux-conditioned conversion is appropriate for the present frozen
zero-field mode. When non-zero fields are enabled, the half-space distribution
must be extended to include the local ADMC drift. Simply adding the ADMC
finite-step velocity is incorrect. The required distribution is a
drift-shifted, flux-weighted thermal distribution.

== Flux Continuity

Charge conservation is necessary but not sufficient for a valid hybrid
interface. For the same physical material, the desired macroscopic conditions
are

$ n_"PBMC" = n_"ADMC", quad
  bold(J)_"PBMC" dot bold(n) = bold(J)_"ADMC" dot bold(n). $

Potential sources of flux error include:

- disagreement between PBMC-derived and ADMC-configured mobility or
  diffusion;
- complete-timestep overshoot across the switching region;
- loss of PBMC kinetic-energy memory during coarse graining;
- repeated reverse transfers close to a switching surface;
- use of a zero-drift half-space sampler when a non-zero drift is present;
- insufficient particle or time averaging of the noisy ADMC displacement.

The large magnitude of ADMC step velocity is not itself a flux error. Flux is
determined by weighted displacements and crossings. Nevertheless, decreasing
the timestep without changing the diagnostic interpretation increases the
variance of velocity-based instantaneous current estimates.

The buffer should be large compared with both characteristic step lengths:

$ sqrt(2 D Delta t) lt.double W, quad
  norm(bold(v)_"PBMC") Delta t lt.double W. $

The code does not currently enforce these inequalities.

== Interface Diagnostics

Every completed MMMC run writes `interface_diagnostics.csv`. Initial policy
assignment is excluded because assigning the initial population to a model is
not a physical crossing.

#table(
  columns: (1.6fr, 2.4fr),
  align: (left, left),
  table.header([Column group], [Meaning]),
  [`iteration`, `time_s`], [Completed transport step and physical time.],
  [`pbmc_particle_count`, `admc_particle_count`],
  [Numerical population in each model after transfer.],
  [`pbmc_total_weight`, `admc_total_weight`],
  [Physical-carrier weight represented by each model.],
  [`pbmc_buffer_*`, `admc_buffer_*`],
  [Count and weight whose endpoint lies in the probabilistic buffer.],
  [`pbmc_to_admc_attempt_count`, `admc_to_pbmc_attempt_count`],
  [Requested model changes before directional acceptance filtering.],
  [`*_filter_eligible_count`, `*_rejected_count`],
  [Buffer attempts to which filtering applied, and the rejected subset.],
  [`pbmc_to_admc_*`, `admc_to_pbmc_*`],
  [Accepted directional model-transfer count and weight during the step.],
  [`net_weight_rate_per_s_pbmc_to_admc_positive`],
  [Net weighted model-transfer rate, positive from PBMC to ADMC.],
  [`signed_charge_transfer_current_A_pbmc_to_admc_positive`],
  [Signed charge carried by model transfers divided by $Delta t$.],
  [`rapid_recross_*_10_steps`],
  [Reverse transfer by the same indexed carrier within ten completed steps.],
  [`mean_rapid_recross_interval_steps`],
  [Mean step interval for rapid recrosses detected on that row.],
  [`buffer_exit_count`, `mean_buffer_residence_steps`],
  [Endpoint-detected buffer exits and their mean residence duration.],
)

For transfer event $i$, define $s_i=+1$ for PBMC to ADMC and $s_i=-1$ for
ADMC to PBMC. The net weight rate is

$ R_w = frac(sum_i s_i w_i, Delta t). $

With $sigma_i=-1$ for electrons and $sigma_i=+1$ for holes, the signed
charge-transfer current is

$ I_"transfer" = frac(q_e, Delta t) sum_i s_i sigma_i w_i. $

This is a *model-transfer diagnostic*. It is neither a geometrically
area-normalized current density nor the Ramo induced current. In a smooth
buffer, different particles also switch on different threshold surfaces.

Buffer residence is sampled from step endpoints. A particle that enters and
leaves the complete buffer within one unresolved timestep is not observed by
this diagnostic.

== Recommended Validation

=== Zero-field equilibrium

Use a uniform material, uniform temperature and density, reflecting external
boundaries, and frozen zero electric field. Expected long-time behavior is:

- flat carrier density across the switching region;
- zero time-averaged signed interface flux;
- balanced directional transfer weights;
- no persistent accumulation on either side;
- low rapid-recross fraction once the timestep and buffer are resolved.

The test must be repeated with PBMC inside and ADMC inside. Results should be
stable when the box is translated through a uniform material.

=== Driven transport

Apply a weak field or controlled density gradient and compare:

1. a full PBMC reference;
2. a full ADMC reference;
3. MMMC with PBMC inside;
4. MMMC with ADMC inside.

Compare density, weighted crossing flux, contact current, Ramo current, and
their confidence intervals. Repeat for several timesteps, buffer widths,
interface locations, and random seeds.

=== Coefficient matching

Before interpreting an interface discrepancy, verify that homogeneous PBMC
and ADMC simulations produce compatible low-field mobility and diffusion at
the same temperature and doping. An interface algorithm cannot make two
incompatible bulk constitutive models predict the same flux.

== Current Limitations and Planned Extensions

- The coupling is two-dimensional and uses an axis-aligned box policy.
- Transfer is selected after complete source-model steps; crossing time is not
  resolved.
- PBMC to ADMC conversion temporarily copies microscopic velocity into ADMC
  velocity fields until the next ADMC update.
- ADMC to PBMC injection is flux-conditioned but not yet drift-shifted.
- No acceptance correction explicitly enforces equal directional fluxes.
- The buffer has stable particle-specific switching surfaces but no explicit
  entry/exit hysteresis.
- Buffer density is reported as population and weight, not divided by a
  geometrical buffer volume.
- Rapid recrossing uses a fixed ten-step diagnostic window.
- Brownian-bridge crossing times and substepping near the interface are not
  implemented.

The next physics-oriented improvements should be local ADMC initialization
during PBMC to ADMC transfer, source-model current accounting before
conversion, drift-shifted half-space injection, and timestep or substep
control based on the characteristic interface step lengths.
