# Roadmap: Another Physics First-Principles Audit

Last updated: 2026-11-28

## Current Route-G priority: relational/emergent time (2026-09-23)

**G-R17 two moving internal positions (2026-11-28).** G-R16 was committed
and pushed first as `341abc9`. Both event cursors now hop independently
before, during and after contact. At fixed total energy 10t, local coupling
g=t and slip s=t/8, summing every outgoing internal mode gives transmission
0.6780585070 before and 0.6860272634 after reversing B. Counting only
events with unchanged internal energy would reverse the sign. The exactly
solvable no-slip limit and the zero-contact and simultaneous-reversal null
tests are preserved. Next distinguish an ideal inclusive detector from a
calibrated momentum-dependent acceptance; controller cost stays separate.
[Derivation](route_g/tex/route_g_event_links.tex) ·
[Route-G roadmap](route_g/ROADMAP.md) · [numerics](route_g/output/gr17_slipping_cycles.md).

**G-R16 six-event contact (2026-11-28).** Two equal-energy cyclic orders
give different elastic exit probabilities when both bodies sample a local
density contact along a six-site encounter. With the same incident energy,
coupling and 36 equally weighted initial registrations, reversing B increases
transmission from 125/162 to 47/60. The difference vanishes through second
order in the coupling and when both bodies are reversed. This comparison
closes the contact calculation for a rigid ordered encounter. Testing the
mechanical assumption tying the event order to relative displacement is the
next physics question. Controller costs are an implementation side branch.
G-R15 was committed and pushed first as `77555ce`.
[Derivation in the existing TeX](route_g/tex/route_g_event_links.tex) ·
[Route-G roadmap](route_g/ROADMAP.md).

**G-R15 event memory (2026-10-15):** G-R14 was committed/pushed first as
`7cd615b`. One persistent memory qubit exchanges excitations with equal-gap
fresh reservoir qubits, all at the same diagonal occupation p. The exact
Hamiltonian gives kappa=cos²(J tau), T=kappa I+(1-kappa) pi 1^T, and one
characteristic functional for two clocks and a loop probe. Fix J tau=pi/4;
no memory or phase parameter is fitted separately by probe. Occupation and
lag-one covariance can independently calibrate p and kappa.
At p=1/2 the loop changes from −1/8 (fresh) to +11/32 (main exchange),
while both individual clock visibilities fall. The common-rate readable
band narrows; generic p still does not yield universal clock slowing.
All joint X/Y outcomes agree between a full 64-state unitary and the derived
transfer law. Same-p coherent reservoirs give different results, so the
diagonal preparation assumption is essential. 374 new checks and all
7,048/7,048 across 28 verifiers pass. G-R14 code/card/result hashes remain
unchanged. Sections 6–9 were appended to the SAME open TeX, which passes
the built-in compiler; no separate PDF was exported. The existing PDF is
the older G-R14 snapshot. The finite Hamiltonian mechanism is bounded-done,
not device calibration, event-order emergence or quantum-only time.
Next independently constrain a physical memory/reservoir and test the full
joint table, or establish a protected unpolarized supply. Controller costs
remain an implementation side branch. See [same TeX](route_g/tex/route_g_event_links.tex)
and [Route-G roadmap](route_g/ROADMAP.md).

**G-R14 event links (2026-10-15):** calibration intake was committed/pushed
first as `f51f18e`. One binary-register gate now gives mean event progress,
actual clock phase rates, a three-link loop and their coherence from the
same F_p(x)=1-p+p exp(-ix). No independent phase or damping fit is allowed.
Exact common fractional clock rate on an open charge band requires
p=0,1/2,1; the nontrivial p=1/2 case works on |aq|<pi, while generic p
fails despite common mean progress. Loop phase and visibility satisfy a
rank-two Gram equality. Reusing one register gives W=1 instead of the
fresh-register W=F_p(2pi/3)^3, exposing memory as indispensable information.
Joint clock/loop coherence supplies an additional prediction, not a product
of separately fitted marginals. All 223 new checks and 6,672/6,672 checks
across 27 verifiers pass; five-page TeX/PDF complete. Old G-R9/G-R13 hashes
are unchanged. The finite model is bounded-done, not emergent seconds or
a proof of Chen's theory. Its then-next memory/shared-probe step is now
addressed by G-R15 at Hamiltonian level; alternatively justify a protected balanced event rule if exact
clock universality is essential. Controller costs are an implementation
side branch. See [G-R14 derivation](route_g/tex/route_g_event_links.tex)
and [current Route-G roadmap](route_g/ROADMAP.md).

**Controller calibration selected (2026-10-13; side branch from 2026-10-15):** G-R13 is committed/pushed
as `5e1d8f9`; its 70 checks were rerun successfully. The next empirical task
is open: no matching hardware/controller, physical unit mapping or raw power
records have been supplied. Record the control-system energy boundary,
return/reset accounting and matched preparation quality before claiming a
hardware cost advantage. Keep the pulse fixed. For this implementation
branch, no new scan, TeX chapter or autonomous-trigger study is started;
the latter remains conditional on
choosing autonomous events. Required inputs are in the
[Route-G roadmap](route_g/ROADMAP.md#controller-cost-calibration-requires-a-physical-implementation).

**G-R13 (2026-10-11):** G-R12 was committed/pushed first as `7d6d425`.
On its unchanged gamma=.03, Delta=80, g=.1 21-state mediator, one sin²
relay envelope with square-law compensation improves unconditional
fidelity .996311117 → .998120722 and lowers terminal auxiliary probability
.003335852 → 5.02e-13. Complete net work changes +.263536868 → −.003314374;
separate-port positive input falls .263585530 → .171251419. Compensation
work is included. Duration grows by 8/3 and absolute exchanged work rises:
this is not a universal reduction of hardware cost or free preparation.
70 new checks and all 6,447 checks across 26 verifiers pass. The combined
nine-page PDF compiled and was visually reviewed; same-pulse solver
refinements are not new pulse scans.
The bounded test is closed. Its proposed controller calibration or an
autonomous passing trigger now belongs to the implementation side branch;
neither blocks G-R14. No pulse optimization or Route-F promotion.
Full derivation is appended to the original document, not a new paper.
See [G-R13 addendum](route_g/tex/route_g_correlated_preparation.tex) and
[current Route-G roadmap](route_g/ROADMAP.md).

**G-R12 (2026-10-09):** local correlated-hopping preparation and finite
mediator audit are bounded-done. C=i[K,D]/sqrt(2) shows that G-R9b's
density-contact restriction does not follow from translation symmetry
alone. Keep the original contact and fix the same 25-update pulse: full
nine-state target fidelities exceed 0.997. A 21-state relay completion
requires a leading Stark compensation and an all-channel energy ledger;
at Delta=80, 0.334% auxiliary probability still carries energy 0.2802.
High fidelity does not establish negligible control cost or autonomy.
189 new checks and all 6,375 checks across 25 verifiers pass; six-page
PDF compiled and visually reviewed. Its proposed smooth-protocol test is
now addressed by G-R13; hardware choice and autonomous triggers remain open.
The preceding work was committed/pushed as `bcdbfb1` before G-R12.
See [G-R12 derivation](route_g/tex/route_g_correlated_preparation.tex).

**G-R11 (2026-10-09):** the finite preparation/relative-record instrument
is now bounded-done. An explicit new collective apparatus coupling gives
a 72-dimensional energy-conserving unitary, distinct blank/failure labels,
success 2/3 and failure 1/3. Unread successful output is disturbed by the
exact 57/82 versus 25/82 dark-state mixture. No separate local phase
measurement or free autonomous preparation is substituted. Keeping the
same gate active restores blank: durable records require declared
decoupling. All 6,184 checks across 24 Route-G verifiers pass, including
the independent G-R9b side branch; the five-page PDF is visually reviewed.
Next choose a physical trigger/self-decoupling mechanism if autonomous
events remain the aim, or close this as a controlled effective model.
No new abstract prerequisite, metric/mass fit or Route-F gate is added.
See [G-R11 derivation](route_g/tex/route_g_preparation_record.tex) and
[current Route-G roadmap](route_g/ROADMAP.md).

**G-R10 (2026-10-09):** full-channel observation algebra and conditional
readout are now complete for the unchanged G-R9 vertex contact. The
extra degenerate outlet supports Dplus=(|0,2>−2|1,1>+|2,0>)/sqrt(6), an
exact stationary dark state with a nontrivial conditional clock orbit
that contains no update n. All phase outcomes are retained. This is
finite conditional quantum evolution, not physical seconds or a new
general Page–Wootters mechanism. The original input has only conserved
dark weight 2/3, so the same unitary contact cannot autonomously prepare
the pure clock. The unfiltered stationary mixture and full interaction
kernel are also computed rather than replaced by that state.
151 new checks pass. Its then-next test was one preparation/record instrument with
its energy/reference/outcome accounting, or keep the unfiltered mixed
state; G-R11 now addresses the instrument within explicit apparatus assumptions.
No metric, mass, fit or Route-F gate is promoted.
See [G-R10 derivation](route_g/tex/route_g_relational_readout.tex).

**G-R9 governing update (2026-10-09):** return to event relations and a
common spectrum before assuming physical time/space. G-R4–G-R8 remain
comparison models; their data/guide gates no longer block this mainline.
A positive three-node graph now gives analytic modes and two independent
copy dials. A loop-phase change can speed one gap and slow the other
at fixed trace: no universal slowdown is obtained. Ordered updates are
still postulated, so this is not yet emergent time or particle masses.

The important countercheck is structural: a fixed vertex contact opens
the extra degenerate |2,0> channel alongside |0,2> from |1,1>. Exact
swap symmetry bounds either probability by 1/2, unlike the ideal
selected-mode interaction's near-unit transfer. Weak-contact reduction
gives 4/9 per target; the full nine-state calculation retains leakage.
342 new checks and a six-page derivation are saved. Next retain the
three-channel observation model, or independently justify a selection
rule; do not fit away the extra channel. See [current roadmap](route_g/ROADMAP.md)
and [derivation](route_g/tex/route_g_event_network.tex).
The following G-R1–G-R8 milestones retain their historical scopes and
do not override this priority. All Route-F gates are unchanged.

After the source-concept audit, the user chose one subsystem's events
as the clock for another subsystem. The prior Minkowski/KK/TOF models
assumed physical spacetime and did not derive the original paper's time
concept. Preserve them as comparison/regression work; do not let their
detector/source gates block this new line.

**G-R1 is bounded-done:** a positive-local-energy finite Page-Wootters
model yields exact clock-conditioned Schrödinger evolution from a
stationary joint state. The state, quantum mechanics, tensor split,
spectra and clock POVM remain assumptions, not unconditional first
principles.109 new checks pass.

An exact coherent/dephased pair has identical full joint energy
statistics but different clock-conditioned probabilities: at the same
dial reading a specified outcome has probability1 versus1/3.
Energy density alone therefore does not specify the relational history.
No universal Ed-dependent slowdown, spacetime, mass spectrum or gravity is proved.

**G-R2 is bounded-done (2026-09-24):** two unitary record interactions,
exact sequential probabilities and saved outcomes. The cyclic dial is
not the event count. A finite epoch label and blank-input boundary are
explicit assumptions; the new positive history constraint replaces,
rather than silently reuses, the noninteracting G-R1 constraint.
Initial recording changes terminal P(+) from 0 to 2/9 in the exact
test.139 new checks pass; all4363 Route-G checks pass. The five-page
derivation includes preservation, periodic-closure obstruction and
the absent physical apparatus energy completion.
**G-R3 is bounded-done for one candidate (2026-09-24):**
Ed is ground-subtracted excitation energy per declared matter cell,
not assumed spatial volume or complete Ei. V=kappa H_B Ed/E0 and
a shielded reference give a normalized stationary two-clock model
with relative rate 1+kappa d. Common rescaling cancels. An unread
source distribution is not replaceable by mean Ed; the exact example
gives P0=5/9 rather than (3+2sqrt(2))/9.
A microscopic dispersive exchange audit permits both rate directions
and transition-dependent corrections. Thus this is an environmental
clock shift, not a universal slowing of time.273 new checks pass,
complete Route-G regression4636/4636; a six-page derivation is saved.
The G-R2 record apparatus is not silently treated as energy-complete.
**G-R4 is bounded-done as a physical-source audit (2026-09-24):**
one isotropic blackbody bath, -d.E interaction and independent Yb+
E2/E3 differential-polarizability inputs fix both shift signs negative.
Their static 300 K fractional shifts are -5.235e-16 and -7.223e-17,
about7.25-fold apart. This channel is not solely one universal rate
factor. An additional exactly common factor cancels from their ratio
and is not excluded. Conventional J/m^3 radiation density is explicitly
not identified with Chen Ed or G-R3 energy per operational cell.
91 new checks pass; complete Route-G regression4728/4728, with a
five-page derivation and source-pinned input card. These are predictions,
not new observations or full finite-temperature apparatus calculations.
**G-R5 (2026-09-24):** acquired and audited the PTB2021 archive and
ROCIT2025 comparison release, including2,324,201 same-package E2/E3
records. They lack the paired bath labels, independent radiometry and
correction ledger for our two-temperature test, which remains OPEN.
An outside second Yb+ E3 clock and full target/reference observation
model are now specified. A thermal-cancelling composite retains a common
target-reference residual, but unknown reference/link/gravity bias is
exactly degenerate with it. This is not a universal-time observation.
46 new checks pass, current total4776; the four-page derivation and
data request checklist are saved. Its missing-record gate remains open.
**G-R6 (2026-09-29):** user-approved EEP baseline preserves E2/E3 thermal
inputs and the outside E3 reference. A two-temperature/two-potential
logarithmic comparison separates thermal response, common gravitational
redshift and a mixed separability check. Potential and radiometry must be
independently measured, not inferred from the tested clock law.
At matched radiation states, uncertain fixed BBR shifts cancel in the
height contrast; radiation mismatch and transport/reference/link biases
remain. An unknown height-locked common bias is exactly degenerate with
a common redshift anomaly. The 1 m/300-310 K numerical card is illustrative,
not a new experiment. A separate published geodetic potential magnitude
3915.88(0.30) m^2/s^2 provides a real external redshift scale, not E2/E3
data or calibration of our apparatus.49 new checks pass. Four-page TeX/PDF and an explicit
acquisition card are saved; no Ed time law or quantum-gravity claim.
Next obtain independently calibrated four-setting records or user-authorized
experimental coordination, not another fit or detector scan.
**G-R7 (2026-09-29):** the approved quantum extension now derives
frequency, relative internal phase and ideal visibility from the same
conservative proper-time action. The E2/E3 clock is a shared-ground
qutrit, not two independent qubits. An exact pure/mixed counterexample
gives identical path visibility with different joint entanglement;
a joint witness and full density-matrix checks distinguish them.
The full scalar guide/ground/laser phase and physical radiative
visibility remain unspecified, rather than invented from BBR shifts.
66 new checks pass. The small-phase signal is linear but visibility
loss quadratic; prioritize a closed-path/state-resolved phase protocol,
with joint readout for any entanglement claim. E2's tens-of-ms lifetime
rules out assuming its ideal seconds-long contrast-zero hold without
additional dynamics. All G-R6 empirical gaps and Route-F gates remain.

**G-R8 (2026-09-29):** after commit/push `2aab1f1`, an explicit symmetric
guided 1 mm/20 ms closed sequence now fixes the full effective port phase,
including ramps, the scalar guide potential and common-height pulses.
Ground phase cancellation is derived for that potential, not inferred
from forces alone. A finite-mass harmonic diagnostic checks excited
wave-packet closure and its endpoint phase. Pure/dephased controls and
W=(I-XX+ZY+YZ)/4 give a joint entanglement test, with added noncommuting ZZ
control. Tiny ideal witness values need about 4e11 shots per setting;
this is not an experiment or hardware claim. Next calibrate or reject
one actual guide/coupler based on differential phase noise and unwanted
clock shifts, rather than adding mathematical precision or time laws.
The full protocol and conditional limits are in `route_g/ROADMAP.md`.
See [Route-G roadmap](route_g/ROADMAP.md) and
[interpretation card](route_g/RELATIONAL_TIME_CARD.md).
Route-F P/U/S priorities and all fit/portal gates remain independent.

## New independent Route G: Scheme A (2026-09-22)

Historical comparison program; its next steps do not override G-R above.

The user chose Scheme A and explicitly requested **Route G**.
[Route G](route_g/README.md) is a separate common-internal-spectrum
prototype, not a rename of historical Route A or a replacement for
Route F. A fixed positive-energy scalar on M4 x S1 gives one correlated
mass tower and two interaction-defined probe channels. No measured
particle masses, P54 parameters or per-particle geometries are fitted.

G0/G1 are bounded-done: a short action-to-response TeX/PDF and a
reproducible 331/331-check report are saved. Passive coordinates do not
change masses; physical backgrounds can. An alpha=0 degenerate sine
state is dark to both probes, even though the mass pole remains visible
through the other combination. This is a probe-rank effect, not negative
energy or particle disappearance.

**G2 now supplies a local dynamical collision**, adding one neutral
massive field X and a positive local quartic. Its localized wavepacket
can recoil: Phi_n+X_l -> Phi_m+X_(l+n-m) conserves energy and compact
momentum. The unchanged G1 quarter-holonomy card with MD=5,g=.05 and
p_i=.2 permits Phi_1+X_0 -> Phi_0+X_1, with p_f=1.02175458 and
tree sigma=6.27164081e-6 in inverse-square common energy units.
The G2 derivation and numerical report are complete within this
tree-level scope: 262/262 checks, plus the unchanged 331/331 G1 regression.
The old one-body bulk-emission no-go remains valid; incoming detector
recoil changes the physical process, not that proof.

**G2-R adds the joint output-mode/recoil prediction** without changing
the action or card. This bounded tree-level stage is complete, with
357/357 reproducible checks and a reviewed four-page derivation PDF.
Its 25 open channels give the all-scattering
output marginal m=(-2,-1,0,1) with weights
(.00785985,.27119405,.60288929,.11805680), the last elastic.
Detector mass resolves |j| but not sign. For nonelastic events, known
incoming conditions and outgoing ordinary momentum give model-dependent
sign reconstruction. For m=0, |j|=1, the two lines are
1.02175458 and 1.36191317; elastic sign ambiguity remains.
This reconstruction is not independent verification of the conservation
law used to derive it, nor a detector/localization model.

**G2-S/D now implements finite readout and the user-activated drive.**
A classical truncated-Gaussian incident ensemble and Gaussian momentum
readout are integrated with rates before conditioning. At engineering
widths sigma_i=sigma_d=.1, optimal sign error is 3.77384% undriven,
5.94485% with unobserved pump exchange, and 3.77589% with an ideal
independent sideband tag (not a constructed detector).
The 5% criterion is a declared decision rule, not empirical evidence.
There are 272/272 readout checks and 565/565 driven checks.

The powered branch explicitly changes g to g[1+.5 cos(.2 t)].
Its 66 first-order open channels carry work q Omega and preserve spatial
and compact momentum. Free masses remain unchanged; the background is a
prescribed reservoir, not a derived geometry. It adds six selected
recoil components; their closest opposite-sign gap is .01333122.
Thus power can increase rate while worsening sign discrimination.
G2/G2-R remain the unchanged undriven reference.

**G2-M selects momentum-only readout** at sigma_i=.1, sigma_d=.05,
with frozen threshold 1.25892910 and 2.20225% aggregate sign error.
A predeclared scale/offset/noise box has an eight-cell CDF upper
envelope about 4.46%, evaluated with convergence-tested quadrature.
Minority-sign error is nevertheless 6.23%; overall <=5% is not a
per-class guarantee. The noisy-tag alternative requires a full
confusion matrix: always saying q=0 scores 88.98% yet adds no information.
Frozen-readout 154/154 and noisy-tag 125/125 checks pass.
The bounded contract is complete; hardware realization remains open.

**G2-P now audits the physical anchor and probe candidate.** Dimensionless
error cannot fix Lambda=1/R; 877/877 synthetic rescaling checks preserve
all 66 channels and the 2.20225% error. Three calibrated signed-mode
masses determine the quadratic tower; a fourth gives a closure test.
A candidate uniform Higgs-density probe is derived, not activated:
it shifts masses and, if coupled to both towers, adds elastic scattering.
The same coupling correlates visibility with the open-tower Higgs width;
retaining the old X mass without an X self-quartic requires
lambda_X<=50 Lambda²/v². It is not a hardware design or a Route-F portal.
The [physical input card](route_g/PHYSICAL_INPUT_CARD.md) distinguishes
actual missing measurements from the synthetic tests.

**G2-X now selects a conditional physical branch:** an X-only Higgs
portal, Lambda=1–30 GeV spanning the Higgs threshold, and natural xenon
with the actual published XENON1T S2-only NR response. Full-tower Higgs
width and vacuum constraints are compared with required at-detector
flux for three expected accepted-window recoils; no unknown flux is
invented and no halo-WIMP exclusion is imported.

The physical readout changes the conclusion: over the admitted .7–50keV
window the nuclear scalar kernel factorizes in incident momentum, making
the normalized S2 shapes identical for both signs. This channel does
not realize the old2.20% direct-momentum classifier: its best S2-only
error is14.057%, merely guessing the majority sign. At Lambda=1, 5,
30 GeV, three accepted events require at least5.07e9,2.15e10,4.32e6
cm⁻²s⁻¹ within the declared coupling bounds. This is a required flux,
not a source prediction or discovery threshold. The G2-X calculation
is bounded-done, with573/573 new checks and3629/3629 total regression.
The GeV-scale drive
also remains an unrealized source, not an ordinary laboratory oscillator.

**G2-H now tests an actual accelerator source budget:** one LHC Run-2
interaction point,139 fb^-1, with SM Higgs production55.6 pb and the
same conditional invisible allowance. Even granting every produced
particle the longest xenon chord and efficiency one, the retained
elastic-window count is below3.96e-6 (generous stress5.35e-6).
This on-shell-source/readout chain is rejected; no detailed beam
simulation is warranted. The source closes where the old high-scale
coupling map became less restrictive.

Direct Higgs production is not the old Phi-X collision preparation.
It has equal, kinematically identical j=+-1 distributions; timing,
direction and independent momentum alone all give50% optimal sign
error in this tree channel. Source choice therefore changes the
identifiability question, not just its event normalization.
G2-H is bounded-done:389 new checks,4018 total, all passing.
Next consider production/missing-momentum inference without a second
tiny scattering probability; if signed conversion is essential,
first require a genuinely sign-sensitive preparation or coupling.
Off-shell/other sources and other response channels remain untested.
Do not substitute further Gaussian scans for this physical decision.

**G2-T separates mass metrology from signed-mode readout.** TOF plus
independent momentum reconstructs mass, with source-time/path correlations
and exact error boxes included. Neutral X has no specified momentum
sensor; S2 is neither a recoil-vector measurement nor tagged X TOF.
TOF plus directional elastic recoil can close the kinematic inversion,
but an illustrative10 keV Xe recoil requires about0.896 arcsec for an
angular-only1% mass budget. This is not hardware performance.
The existing Phi-source correlation remains conditional; an odd
amplitude alone is not sign-sensitive without a surviving interference
term or other signed response. No new interaction was activated.
The previous event ceiling survives any additional time gate.
The bounded mathematical audit is complete; real source tags and
momentum/energy sensing remain the next physical input gate, not more
Gaussian scans. See the [G2-T report](route_g/output/g2_tof_mode_audit.md).

Absolute probabilities, finite pulses or coherent interference
require specified 4D packets and pump envelope; the long-time
common-overlap rate is not an absolute encounter probability.
Tree-level EFT success is not quantum loop control or a particle fit.
See [the Route-G roadmap](route_g/ROADMAP.md). Background stabilization,
spin/chirality and a Route-F bridge remain separate open hypotheses.
G1 does not repair or promote the Route-F physical fit; the Route-F
priority recorded below is retained within that independent program.

Checkpoint 92ee811 (Route-F pending audits plus Route-G G1/G2) was
committed and pushed before starting G2-R on 2026-09-23, as requested.
Checkpoint 6bbd6fa saved and pushed completed G2-R before G2-S/D.

## Current Route-F priority: physics-first feasibility (2026-09-22)

The user has demoted the frozen P54PQ-v2 benchmark to **regression-only**.
Repairing it is no longer a research success condition. Existing kernels,
exact identities and convergence tests remain useful historical results,
not reasons to continue rescuing the same point.

**P-PHYS1 supersedes the next-step priorities recorded below:** first test
the shared two-matrix flavor structure against unification, seesaw and
proton-decay scales at declared low order. Deliver one reproducible
feasibility figure and explicit candidate rejection conditions. Only
surviving, explicitly conditional regions merit full finite matching and
physical-pole work. Failure of a bounded optimizer is not a model no-go;
untested proton flavor factors or scalar realizability are not passes.
The bounded screen is complete: corrected four-parent LO running gives
`MI=5.08e13`, `MX=1.90e15` and `sigma=8.91e13` GeV. Nine correlated
parent cards move MX but preserve MI by D parity. The near-fitting flavor
profile permits only `sigma<=1.80e13` GeV under the declared norm caps;
one fixed-sigma retry instead fails flavor (muon Yukawa +80.28%).
**No joint LO witness found; this is not a whole-model exclusion.**
Proton decay is given as amplitude inequalities, not a passed test.

The figure, concise formulae and scoped rejection conditions are in
`route_f/output/p54_physics_first_screen.md` and
`route_f/output/figures/p54_physics_first_feasibility.png`. The three
new scripts pass 52/52, 18/18 and 32/32 implementation checks.
Full matching/poles are not started for these failed candidates. Detailed
scope and bounded alternatives are at the top of `route_f/ROADMAP.md`;
no new scalar scan or long derivation was added.

The entries below retain their historical dates and conclusions; their
old next-step recommendations do not override this decision.

## Latest auxiliary Route-F checkpoint: coordinates and convergence (2026-09-17)

P-COORD1 tests the proposed pi unit change on the frozen P-MOM1 matrices.
Congruence of both loop and tree metrics proves the relative spectrum
unchanged: the leading insertion stays 2.46659. Tree-metric whitening
improves the known local kinetic condition number 6.90791 -> 3.43569;
pi rescaling does not. Nonlinear charts require the off-shell gradient
and connection terms, not a new apparent Hessian sign.

The threshold-derived map
`w=(sqrt(1+z/4)-1)/(sqrt(1+z/4)+1)`, `z=p_E^2/m^2`, genuinely enlarges
the convergence domain of an equal-mass one-loop momentum series.
Its coefficients and rigorous tail bound are derived without fitting.
At the actual lightest-vector mass and p_E^2=.05, eight terms reduce the
master's error from 34.63 (Taylor outside its disk) to 6.255e-6, with a
proven 6.517e-6 bound. The exact P-MOM1 calculation is not replaced.

The new verifier passes 183/183 checks with no new Hessians, coupling
cards or physical promotion. Formulae, JSON and a TeX/PDF derivation
are saved under `route_f` as `p54_coordinate_convergence` reports and
`p54_coordinate_spectral_convergence` documents. Numerical acceleration
is not quantum loop convergence. Unequal-mass/mixed extensions and a
retained-light-block EFT are options, not new blockers; physical
Nielsen/mixing, full matching and finite seesaw gates stay unchanged.
See **P-COORD1** in `route_f/ROADMAP.md`.

## Latest Route-F checkpoint: radial gauge momentum and exact action certification (2026-09-17)

P-MOM1 evaluates the unchanged action's complete one-loop radial bosonic
background kernel for the explicit common DR/MSbar background fixing.
Vector, scalar-vector and finite-xi direct ghost terms retain all
dimensional rational constants; no finite wave correction is fitted.
The new verifier passes 99/99 checks, including independent momentum
integrals, CW/tadpole/common-counterterm recovery, the prior scalar
kernels and the finite-xi Landau limit. No new full Hessians or quartic
scans were performed.

Separately, 109/109 exact integer checks certify both transverse action
identities for all 29 invariants and all 328 output covectors. The
P50/P36 inverse-gap theorem now has an exact action foundation, not only
floating verification. Its positive-hard-spectrum and scalar-one-loop
scope is unchanged; it is not a full physical exclusion theorem.

The leading local hard-scalar-plus-gauge insertion is still 2.46659
(previous scalar value 2.61032). At p_E^2=.05 omega^2, the bosonic radial
background kernel has eigenvalues (-.589137,.142534,2.188925) omega^2.
These are not particle masses; finite-xi convergence is not a Nielsen
identity. Physical poles require the fixed-bare BRST/Nielsen and complete
physical mixing/background-to-quantum calculation, with actual Yukawa
inputs and a controlled remainder. No benchmark or physical fit is promoted.

Full derivation: `route_f/tex/p54_same_prescription_gauge_momentum.tex`,
its exact-certificate fragment and PDF. The two new reports retain
208/208 checks and source hashes. Next: physical-block/Nielsen completion,
or a retained-light-block EFT guided by the certified vertex-to-gap bound;
no further blind quartic weakening. Wilson/box, lower gauge/ghost/Yukawa
matching and complete finite C_HN seesaw remain open. See **P-MOM1** in
`route_f/ROADMAP.md`; earlier checkpoints below are historical.

## Previous Route-F checkpoint: invariant attribution and inverse-gap control (2026-09-14)

P-INV1 decomposes the unchanged P54 action into its 29 real coefficient
directions, retaining all loop interference (445/445). The three
transverse Sigma quartics carry about 94% of the original leading kinetic
insertion, but weakening them alone closes propagator gaps and exposes
large Phi/mixed-field vertices. Two reducing blocks of ranks 50 and 36
give the conditional analytic bound `rho_Z >= .01471609503/tau`.
Projector integer algebra is exact; the action-to-block identities are
numerically checked (112/112) and still need symbolic/interval certification.

Six first-stage and two explicitly declared joint mixed-coupling cards
were recomputed with their own stationary masses, doublet tuning,
spectra, tadpoles and loop weights (183/183 and 36/36). All fail control;
positive curvature at one card coexists with `rho_Z=1.899`. Necessary
pure-H boundedness gates now expose a radial-test blind spot, but complete
mixed BFB and global vacua remain open. No default parameter is changed.

The radial fermion momentum subset is complete in terms of three
unfitted Majorana masses (56/56). Actual gauge vertices are saved, including
the nonzero-momentum scalar-vector derivative vertex absent from the CW
spectrum. Gauge/mixed integrals, dimensional rational terms and
finite-xi/Nielsen consistency still block a full physical stability claim.
Next priority is that common-prescription momentum completion and a
certified vertex-to-gap criterion, not further blind quartic scans.

Full derivation: `route_f/tex/p54_invariant_attribution_nonuniform_control.tex`
and its eight-page, visually verified PDF. The five new verifiers total
832/832 checks, with 49/49 source hashes verified. Full Wilson/box,
lower matching, finite `C_HN` seesaw and
physical fit remain unfinished. See **P-INV1** in `route_f/ROADMAP.md`.

## Previous Route-F checkpoint: Goldstone/IR control and bounded reselection (2026-09-13)

P-IR1 computes the actual Goldstone Ward and scalar momentum subgate
(65/65). Common counterterms cancel all 34 Goldstone hard mass shifts;
soft tadpoles vanish, but the zero-momentum potential Hessian has an
IR-singular Gram logarithm. External momentum cancels that regulator
dependence in the calculated scalar self-energy. Full gauge/ghost/
fermion momentum maps and a physical pole decision remain open.

The old point also has hard scalar kinetic correction **2.61** relative
to its tree metric. An analytical bound rules out uniform weakening of
all scalar coefficients at the old radii, gauge coupling and scale
as a BOSONIC repair. Four less-hierarchical parameter cards were then
tested (36/36 algebra/spectrum checks); none passes physical control.
One positive hard radial spectrum still has relative insertion **1.43**.
No accepted replacement point, default input change or flavor fit results.
Both new verifiers reuse cached action jets without new Hessian evaluations.

Detailed formulas and rejections are in
`route_f/tex/p54_goldstone_ir_background_control.tex`, its PDF, and the
`p54_goldstone_ir` / `p54_scalar_reselection` reports. The next useful
choices are invariant-resolved nonuniform parameter control or complete
gauged momentum/Nielsen analysis, not positivity-only fitting. Full
Wilson/box, lower gauge/ghost/Yukawa matching and finite CHN seesaw
remain unfinished. See **P-IR1** in `route_f/ROADMAP.md`.

## Previous Route-F checkpoint: common renormalization and a radial obstruction (2026-09-12)

P-REN1 closes the **common bosonic same-bare parameter/tadpole algebra**
(46/46), including tree-valley, mass-kernel and Wilson transport. The
finite counterterms cannot be removed at the old renormalized input.
The current action and scalar point have not been changed.

The actual radial hard-potential Hessian instead gives a negative mass
square `-0.758448 omega^2`. A global analytical bound on the three
Majorana masses proves that their maximal fixed-VEV one-loop correction
still leaves a negative direction (`-0.7146953 omega^2`). This excludes
a flavor-only rescue of the **frozen one-loop hard truncation**, not the
full model, soft-IR completion or gauge-independent pole spectrum.
Common background/perturbative control must precede a physical fit.

A new linear-CHN finite vertex/C5/Higgs-mass subset and induced
`D6=2 Y_h M_h^-1 C_hr` operator pass 20/20 checks. The latter feeds C5
through retained Majorana masses and resolves a mixed-threshold RG
residual. It must be tracked at that accuracy, or excluded with a
controlled additional mass-hierarchy expansion; full seesaw matching
and dimension-six evolution are not yet closed. Existing diagnostic
trajectories are unchanged. The fit interface now rejects missing
common-parameter, full-background, mass-control and CHN-closure flags
(18/18); the existing upper-vector regression remains 38/38.

Derivations: `route_f/tex/p54_common_renormalization_radial_bound_chn.tex`
and its PDF. Full evidence, scope and next options: **P-REN1** in
`route_f/ROADMAP.md`. Complete Wilson/box and lower gauge/ghost/Yukawa
matching remain open. Their formal calculation can continue without
promoting this benchmark to a viable physical fit. No new scalar point,
action parameter, vacuum/lattice scan, commit or push is introduced.

## Previous Route-F checkpoint: scalar/tadpole/Wilson and finite seesaw (2026-09-11)

P-MATCH-SCALAR2 adds four bounded calculations: upper scalar hard
matching/common tadpole propagation (**14/14**), factorizable upper
scalar-exchange Wilson response (**16/16**), lower finite scalar
determinant subtraction (**22/22**) and live finite gauge/quartic seesaw
terms (**24/24**). The original sequential regression remains **46/46**.
Detailed formulas are in
`route_f/tex/p54_scalar_tadpole_wilson_seesaw_matching.tex` and its PDF;
the authoritative completion limits are in `route_f/ROADMAP.md`.

The common broken-anchored counterterms cannot independently retune
the upper PS saddle. Its computed hard-plus-CT singlet response is about
22% of the VEV, and the heavy mass insertion has relative spectral radius
**6.76**. The current subset's inverse-propagator expansion is therefore
not controlled. Small projected source corrections do not resolve this;
the algebra tests are not a perturbativity certificate. This finding
does not yet exclude the complete model or authorize changing its action.

The lower nonlocal-minus-local scalar determinant has a nonzero finite
term, but its full source derivatives and gauge/ghost/Yukawa package
remain open. The actual nonzero CHN/type-II boundary cannot use the
restricted canonical type-I terminal formula as complete matching.
Finish those diagrams, common parameter/background control and correlated
finite seesaw before the full fermionic light eigenstate and global fit.
No new vacuum/lattice scan, fitted mass formula, commit or push was made.

## Previous Route-F checkpoint: source-preserving finite matching (2026-09-11)

P-MATCH-KJC1 closes the one-loop `(K,J,C)` transport algebra and a new
actual **upper heavy-vector Yukawa/kinetic subset**, not the full matching
or physical fit. See `route_f/tex/p54_source_preserving_finite_matching.tex`
and its PDF; details and future order are in `route_f/ROADMAP.md`.

- The vector calculation passes **38/38**, with the existing PS saddle,
  actual Spin(10) generators and DR/MSbar Landau prescription. It retains
  dimensionally finite numerator constants and generates mirror H/F
  Yukawa contributions without new family parameters.
- One-loop source/contact transport passes **108/108**. Different-colour
  action-defined probes detect upper triplet contact response; field
  normalization must transport both the kernel and sources. Dropping
  induced delta C or double-counting scalar legs is rejected.
- Full upper scalar/potential/Wilson matching, controlled retained-mass
  expansion, lower covariant finite matching and finite sequential
  seesaw remain open. The full fermionic light state and constrained fit
  have not been performed. Their shared guard now explicitly requires
  complete upper/lower KJC; the old canonical interface still passes 17/17.

## Previous Route-F checkpoint: common spectrum and physical channels (2026-09-10)

P-SPEC1 preserves the frozen P54 action and benchmark and closes a bounded
**tree scalar-exchange** subgate, not physical P2/P3 matching. See
`route_f/output/p54_spectral_channels.md` and
`route_f/tex/p54_spectral_channels_nested_elimination.tex`.
The new verifier passes **153/153** using the existing Hessian cache.

- Actual scalar, Yukawa and gauge-kinetic vertices define 33 real current
  slots. Pole-residue matrices retain all 295 physical real scalar modes;
  the declared currents have rank 19 and generate a 21-dimensional exact
  spectral realization. No observation projector, new action parameter,
  extra spatial dimension or particle-mass fit is introduced.
- Nested elimination preserves `(K,J,C)`: kernel, interaction sources and
  induced source-source term. Direct/staged/opposite-order reduction of
  the actual `9+231+55` split agrees. Dropping C loses the entire HH scalar
  exchange even when the retained mass kernel is correct.
- A hypothesized NN-PQ pole was rejected: the physical PQ tangent is in S,
  which has no direct Yukawa tensor. It remains a physical zero mode while
  invisible to these linear channels. This does not claim general axion
  decoupling. The massive spectral moment reproduces the existing CHN.
- Next: use the full source-dependent functional in the remaining common
  finite matching and subsequently the constrained flavor/light-state
  iteration. Extra-dimensional spectra are comparison-only and must use
  one shared geometry, boundary condition and probe profile for a tower.

## Route-F three-layer reset (2026-08-30; current authority)

The overall program is no longer serialized through the AP-E soliton
regularity problem.  Route F now has three independent layers:

- **P -- four-dimensional testable mainline:** the frozen renormalizable
  candidate is `P54PQ-v2`, namely `Spin(10) x U(1)_PQ` with
  `3 x 16_F + 54_H,R + 126_H,C + 10_H,C + 1_H,C`.  The singlet is required
  by the predictive two-Yukawa-matrix branch.  The shorter no-PQ theory is
  `P54N` and has three symmetric Yukawa matrices.  The corrected P54PQ-v2
  vacuum and complete tree-level spectrum are now computed. P2's historical
  threshold root at `sigma/omega=0.1265` is reproducible, but its physical
  matching interpretation is reopened by the 2026-09-05 active-census/
  matching-scale audit. The finite fixed-VEV bosonic full complex doublet
  matrix and corrected bosonic eigenpair are now computed. The corrected P3 audit
  finds strong frozen-tree flavor tension, not a full-model exclusion.
  The full fermion-inclusive eigenpair and PS Yukawa matching remain open;
  the same-action heavy-relaxed tree quartic is positive. The more
  flexible `210_H + 120_H` model is comparison/rescue only.
- **U -- family UV:** seek an anomaly-safe representation-valued index
  `Ind D_UV = 3 x 16`.  On `CP1` the primary hypothesis is
  `K^(1/2)=O(-1)`, `L_F=O(3)`, so the effective chiral bundle is
  `O(2)` with three positive zero modes.  The final `O(2)` is not assumed to
  mean exactly two colours, orbitals, or unit cells.
- **S -- independent soliton mathematics:** preserve AP-E1--18, the AP-E11
  complete-minor action, GTA, defect measures, Hessians, and Callias/WZW work
  as a standalone research line.

GTA, `mu=0`, classicality, determinant variation, and the former degree-one
portal no longer block P or U.  A future soliton--family portal would require
one common microscopic action; matching `CP1`, `O(2)`, or `c1=2` is not
physical identification.  The authoritative dependency graph and acceptance
gates are in `route_f/ROADMAP.md`.  The AP-E checkpoints below are retained as
the S-layer historical ledger.

P0-A action card completed 2026-08-30 Asia/Taipei:

- Wrote the complete corrected `P54PQ-v2` gauge, kinetic, two-matrix Yukawa,
  and scalar action together with tensor, self-duality, generator, PQ,
  vacuum, Clebsch, light-doublet, cutoff, and spectrum-interface conventions.
- The commonly printed eta1 contraction has PQ charge `-4`; the frozen card
  moves one conjugation to obtain the unique neutral
  `Sigma Sigma* Sigma phi + h.c.` term.  It also replaces the index-invalid
  chi4 `Phi_ij` by the forced free-index contraction `Phi_mn`.
- The independent invariant audit adds the previously omitted
  `chi7 Phi_ij phi_i phi_j S* + h.c.` term.  Exact scalar rephasing rank is
  two.  Three scalar CP phases survive, and the action counts are `60` raw,
  `49` classical quotient, and `48` continuous
  quantum-PQ observable parameters.
- `route_f/code/verify_p54_action_card.py` passes `20/20`.  The independent
  invariant/anomaly verifier passes `17/17`, with
  `A[Spin(10)^2-PQ]=-6`, `Nhat_QCD=-12`, and physical `N_DW=3` after the
  diagonal center quotient.
- P1 passes `14/14`: a full `328 x 328` Hessian has 38 zero modes
  (`33 gauge + 1 PQ + one complex light doublet`), no negative modes, and a
  35-row Standard-Model irrep spectrum whose real multiplicities sum to 328.
  The specified `omega>0` orientation is the lowest of 27 enumerated signed
  radial roots.  This closes the tree-level algebraic P1 gate, not running or
  phenomenological viability.  The hierarchy-restored P2 replay below
  supersedes this original next-step sentence.

P2 running/threshold fixed-point checkpoint completed 2026-08-30 Asia/Taipei:

Historical ledger only: the latest checkpoint below supersedes its physical
matching, scale and covariance interpretation. Numerical roots remain
available for regression; their existence did not validate the EFT census.

- The two-loop SM/Pati--Salam engine reproduces the published no-threshold
  scales and, with current inputs, gives `MI=4.60943e13 GeV`,
  `MU=1.18126e15 GeV`, `alphaU^-1=37.60198`, and `MI/MU=0.0390213`.
- The historical `sigma/omega=0.35` point is retained as a falsified
  regression.  Holding every cubic/quartic P1 coupling fixed and re-deriving
  only the radial quadratic masses yields a stable 35-sector branch with a
  single light doublet.  Exact PS Casimir projectors identify the
  `Sigma126:(10-pair,1,3)` breaking parent and avoid nearest-mass assignment.
- Scalar spectral traces plus the nine intermediate and 24 GUT vector
  thresholds give a fixed point at `sigma/omega=0.1265`, returning
  `MI/MU=0.126524923`.  The physical scales are `MI=1.07986e14 GeV`,
  `MU=8.53475e14 GeV`, and `alphaU^-1=39.70141`.  The parent-resolved verifier
  passes `11/11`; the integrated P2 verifier passes `21/21`.
- Independent 10% log-mass errors on 27 exactly degenerate mass blocks give
  total sigma `(0.04031,0.03829,0.24826)` in
  `(log10 MI,log10 MU,alphaU^-1)`.  Full matrices and the `6 x 27` Jacobian
  are stored in `route_f/output/p54_p2_two_site_matching.json`.
- The projected first-order loop condition is reimposed by
  `delta xi02=1.00000252572 h^T Pi_D h/omega^2`; the heavy-doublet gap is
  `0.0305570303 omega^2`.  The declared Landau-`MSbar` hard-mode calculation
  now gives `Pi_B^hard/omega^2=-0.0202366510950 I4` and
  `delta xi02,B=-0.0202367022071` at `muU=gU*omega`.  The full pole mass is
  not claimed; the heavy-Yukawa projection remains the explicit matching
  nuisance `eta_Y(mu)`.
- A parallel candidate repair adds two charge-`+2` Weyl `10_F` fields.  The
  operator `S 10_F 10_F` changes `A[Spin(10)^2-PQ]` from `-6` to `-2`, hence
  `Nhat=-4` and physical `N_DW=1` after the existing diagonal `Z4` quotient.
  Its universal one-loop shifts preserve differential unification.  Explicit
  two-loop replays at `y_F=(0.5,1,2)` keep `M_F` inside the PS interval and
  give `MI/MU=(0.125482,0.125873,0.126263)`; the extension remains separate
  because `y_F` is a new threshold parameter.

P2 bosonic CW checkpoint completed 2026-09-02 Asia/Taipei:

- `route_f/code/verify_p54_p2_bosonic_cw.py` passes `14/14`, using the exact
  Fréchet second variation of 290 hard scalar and 33 hard vector modes;
- the scalar/vector coefficients are respectively
  `-0.0182525705951 I4` and `-0.00198408049986 I4` in units of `omega^2`;
- the finite scale replay confirms that this is a running matching
  coefficient, not a physical uncertainty band;
- P3 may open only with
  `delta xi02(mu)=[kappa_B(mu)/omega^2+eta_Y(mu)]/w10` and an explicit test of
  the heavy-doublet gap.  The nuisance `eta_Y` may not be fixed to zero by
  convention.

P3 theory audit and correction completed 2026-09-05 Asia/Taipei:

- Corrected the distinct conjugations in `h Psi Psi phi*` and
  `f Psi Psi Sigma`. The geometric tree overlaps imply
  `|r|=1.104954845`, `|s|=0.033607317`, not the old pair.
  The sharp phase-uniform top bound is `0.00801414124` versus diagnostic
  `0.464725012`. This is substantial *tree* tension, not an unconditional
  exclusion of the loop-corrected model. PS Yukawa matching is missing.
- Withdraw the earlier `69.49`, `r>=62.9`, and empty `eta_Y`
  profile-domain claims. Gaussian chi-square bounds do not empty parameter
  domains. No global flavor/seesaw fit has been performed.
- P2 computed only the tree-light projection `P Pi_B P`.
  Full complex P/Q blocks, tadpoles and light-vector rotation remain open.
  The exact Schur condition is `A=b^dagger C^-1 b`, not merely `A=0`.
  Its vector rotation is first loop order and must be included in flavor.
- The newly computed same-action heavy-relaxed quartic is
  `lambda_EFT=V4[q^4]/6-J^T C^-1 J/2=0.409153539>0`.
  All 290 massive scalar modes, zero-mode orthogonality, two light directions,
  derivative-step and direct-path checks pass `7/7`.
  This supports local tree stability, not global/loop stability or a pole mass.
- The exact complex Majorana CW formula retains imaginary copy mixing.
  For an external published matrix pair only, conditional
  `eta_Y=1.28882418e-8` and retuned Q norm
  `9.68094794e-4 omega^2` give ratio `0.03168157` to the tree gap.
  This is not an actual fit or total boson-plus-fermion certificate.
- A fixed-geometry antisymmetric-only repair obeys `yt-yc<=2U` and
  cannot meet the diagnostic target. A PQ-preserving mirror operator
  `S*(16_i16_j)_10 phi/Lambda` adds the missing symmetric direction.
  Its rank-one example exactly reproduces three third-family diagonal
  entries; a vectorlike `16(+3)+anti16(-3)` completion has explicit
  kinetic/mixing/threshold costs, sizable UV couplings, and leaves
  `N_DW=3`. It is a proposal, not a fitted new branch.
- Minimal EC torsion is not a universal Yukawa correction; a central twist
  or Nieh--Yan term does not automatically repair flavor or PQ cosmology.
- Artifacts: `route_f/tex/p54_theory_audit_and_repair.tex`, its PDF,
  `output/p54_theory_audit.{json,md}`, and corrected P3 short report.
  Audit `14/14`, overlap extraction `5/5`, relaxed quartic `7/7`.
- Next: declare tadpole scheme -> full complex loop eigenpair -> PS
  Yukawa matching and action-derived inverse scalar/flavor feasibility.
  Only then assess extensions and physical predictions. U/S remain
  independent; no new soliton/lattice scan is required.

P3 fixed-VEV/full-doublet checkpoint completed 2026-09-05 Asia/Taipei:

- Previous audit committed and pushed as `cb60bdf` to `origin/main` before
  this checkpoint. The following calculations are new work after that push.
- A complete three-radial/two-phase singlet census fixes the invariant
  tadpole prescription. The canonical 126 mass counterterm is
  `-delta_nu2/2`, verified by both phase Ward identities.
- Full bosonic complex doublet matrix, all imaginary cross directions,
  corrected eigenpair and exact Schur retuning pass `18/18`.
  `delta_xi02=-0.0202627041913 omega^2`, heavy eigenvalues are
  `(0.03025666325,0.19979763559,0.43263922302) omega^2`, and light rotation
  is `0.0329814289 rad`. The original Q/gap norm test fails; the exact
  relative matrix bound nevertheless gives `C>=0.9890936 C0>0` at this
  truncation. Higher-loop control and all-sector loop stability are open.
- Independent Spin(10) Clifford matrices expose an absolute-normalization
  omission: `h_D=sqrt(2)Y10`, `f_D=2Y126/sqrt(3)`,
  `f_M=2sqrt(6)f_D`, hence `MR=sigma f_M`. The action card is corrected.
  The scalar action is unchanged; scalar/spinor phase and global
  matter-conjugation assignments must be consistently transported.
- Same-scheme fermionic tadpole/CW interface passes `11/11` synthetic
  tests, including basis covariance and all eight real doublet directions.
  These tests supply no fitted matrices. A mixed 54/126 triplet source
  calculation passes `10/10` and prohibits omitting type II by assumption.
- PS active-census audit `14/14` finds two failed historical physical
  consistency gates: the beta table needs an undeclared complex six, and
  the lower SU(2)L threshold has slope zero instead of the exact `-71`.
  The same-field-content four-parent logarithmic repair closes all six
  gauge directions. Finite staged matching and a new scale fit are open;
  the old scales/covariance are not certified physical outputs.
- Full derivations: `route_f/tex/p54_fixed_vev_full_doublet_matching.tex`
  and its PDF. New numerical ledgers are `p54_full_doublet_cw`,
  `p54_fermion_tadpole`, `p54_typeii_triplet_source`,
  `p54_spinor_intertwiners` and `p54_ps_active_census` under Route F.
- Next: complete canonical phase-resolved PS projection, finite
  site-resolved thresholds and full left/right Yukawa beta system, then
  iterate the fermion-inclusive Schur eigenpair in a constrained global
  flavor/seesaw fit. No physical best fit or model exclusion is claimed.

P2/P3 covariant EFT / finite operators / moving thresholds (2026-09-06; latest P authority):

- First committed and pushed the previous checkpoint as `4ad74e7` to
  `boypatrick/GUT_routeA`, `main`. The following new work is not part of
  that pushed checkpoint.
- Constructed the local lower PS-covariant scalar/vector action, including
  actual valley/metric vertices and an exact heavy resolvent API. No new
  scan or arbitrary global scale-separation condition is introduced.
- Actual upper pure-Yukawa finite diagrams generate calculable mirror
  bidoublet operators. The original four-matrix finite boundary is not
  closed; six PS invariants close the general real-Weyl beta system.
  These are not additional free UV family matrices.
- Computed the full scalar-cubic four-doublet kinetic subset, including
  hard-soft states and electroweak Ward identities. This is not the full
  two-site finite or gauge-independent pole matching.
- Proved by same-action tree exchange and finite-field radial relaxation
  that `omega C_HN/f_raw=-.0848692011507 i` on the exact tree light ray.
  The sterile EFT must include `NN H†H`; setting it to zero is not a P54
  matching condition. Gauge and PQ zero modes are not inverted.
- Implemented matrix running with live `mu=M_i(mu)` events, crossings,
  degenerate clusters, exact block-tree matching and below-last evolution,
  including the 2024 correction to Weinberg feedback. The enlarged CHN
  boundary and all finite sequential thresholds must be treated consistently.
- Detailed proof/code ledger: `route_f/tex/p54_covariant_eft_finite_yukawa_seesaw.tex`
  and its PDF; authoritative next actions are in `route_f/ROADMAP.md`.
  Full vector/ghost/scalar finite matching, physical scales and constrained
  global fit remain open; synthetic mass proxies are not predictions.

P2/P3 common-phase / PS-flow / local-feedback checkpoint (2026-09-05; historical):

- The previous checkpoint was committed and pushed first as `b8e7398`.
  The subsequent work is documented in
  `route_f/tex/p54_complex_phase_ps_matching.tex` and its PDF.
- Actual standard-matter/common-scalar phases are now matched (`28/28`).
  Up uses `(c1,c4)`, down uses `(conj(c2),conj(c3))` in the retained copy
  order. Old reciprocal/magnitude-only maps and their numerical bounds
  are superseded. At the bosonic point `(r,s)=(-.846738249455,165.843989136)`;
  use `(a,b,d,e)` in computation because small `d` crosses zero.
  `kappa_R=+i4sqrt(2)` and `kappa_LL=-i4sqrt(2)` are a common component
  convention, not a new physical CP phase. The type-I+II interference is
  now contracted in that same basis.
- Finite upper PS gauge matching is computed (`25/25` audit), retaining
  the same parameters at a PS stationary saddle. The integrated 55-real
  scalar block is positive, and `lambda_U=(2.94405268936,7.60297883009,
  7.60297883009)` includes the finite vector constants. Active tachyons
  remain in the EFT. The same heavy block is gapped at the actual broken
  vacuum; a covariant tree Schur mass/pullback metric has 13 exact zeros
  and no negatives. This is not the lower finite functional: induced
  kinetic/gauge operators and all site-resolved diagrams remain required.
- The complete four-parent PS one-loop matrix beta functions and two-loop
  gauge Yukawa trace are derived from actual 248-real-scalar/48-Weyl
  tensors, checked against SM-top and no-DeltaL limits, and numerically
  evolved. On the exact parity locus the tree boundary
  `F=sqrt(2)L=sqrt(2)R` is protected at one loop; four independent fitted
  family matrices are not justified. Finite matching/decoupling off that
  locus must use the general complex flow. Physical labels after global
  conjugation are `L:(bar10,3,1)`, `R:(10,1,3)`.
- Finite canonical matching algebra and stable loop kernels pass `17/17`
  synthetic-input tests. Actual P54 finite Yukawa diagrams are not filled
  with zeros. A same-phase, actual-Clebsch local feedback solver passes
  `36/36` on two synthetic family choices, including analytic eigenvector
  derivatives and a recomputed type-II source for every new light vector.
  Existing cubic jets were reused; no new lattice scan was performed.
- Next: upper-matched covariant PS action -> finite lower gauge and
  both-site Yukawa matching -> actual mass-ordered/SM/sequential-seesaw
  evolution -> physical scale and constrained self-consistent flavor fit.
  The all-active PS flow and local scalar inner solve are completed
  subroutines, not the full EFT tower or an experimental fit. No new
  physical best fit, scales, exclusion or pole-mass prediction is asserted.

## AP-E18 GTA/minimizing-diagonal checkpoint (2026-07-24; current S-layer authority)

AP-E18 resolves the requested GTA test with a negative universal result.
AP-E17 gives the additive estimate

`epsilon_(j_l)(B_(rho r_l)) = o(r_l^3)`

for every fixed `rho`.  It does not give an error small relative to a
microscopic ball `s_l << r_l`, so it is insufficient for a uniform
reverse-Hölder/Gehring argument.

Two recent regularity routes were checked and cannot be imported:

- the ambient derivative growth is `(p,q)=(2,6)`, whereas the 2024 relaxed
  strongly-quasiconvex theorem requires `q<3` for `n=3,p=2`;
- the complete-minor vector is curl/div constrained and has quadratic
  energy, but the Plücker graph and `S3` target constraints are nonlinear.
  Minimality is not available in the full linear `A`-free class used by the
  2025 higher-integrability theorem.

The decisive counterexample is a smooth rank-two needle straddling the
tangent-ball boundary:

`A_e=e^(-1/2), b_e=h_e=e^2`.

It obeys

`int|z_e|^2 ~ e^5`,
`int|Dz_e|^2 ~ e`,
`int|M2(Dz_e)|^2 ~ e`,
`M3(Dz_e)=0`,

but

`int|z_e|^2|Dz_e|^2 ~ 1`,
`int|z_e|^2|M2(Dz_e)|^2 ~ 1`.

For every annulus thickness `delta_e->0`, its GTA quotient is at least
`c/delta_e^2` if `delta_e>=h_e`, and at least
`c/(e^2 delta_e)` otherwise.  Both diverge, even though its annular graph
energy tends to zero.

At physical tangent radius `r_e=e`, the target displacement is only
`sqrt(e)` and the added energy is `O(r_e^4)=o(r_e^3)`.  The perturbation is
compactly homotopic to the identity, preserves degree, and is invisible to
the tangent defect measure.  Hence GTA is not stable under perturbations
allowed by the current additive minimizing-diagonal accuracy.

This does not prove that no well-selected GTA sequence exists.  The optional
S-layer continuation is to construct a **scale-polished recovery sequence**

`epsilon_l(B_s(y)) <= omega_l s^3`, `omega_l->0`,

uniformly down to a microscopic cutoff, or directly prove

`int |v_l-v_0|^2(1+R|Dv_l|^2+K|M2(Dv_l)|^2) -> 0`

plus a one-hemisphere collar.  The AP-E18 card passes `14/14`.  Within S,
full `mu=0`, local recovery, classicality, isolation, Hessian, and determinant
remain open; none blocks P or U.  The former portal dependency is retired.

## AP-E17 boundary-transfer/Dirac/capacity checkpoint (2026-07-24; superseded above)

The AP-E16 diagonal already transfers **normalized full local
quasiminimality** at every tangent scale:

`epsilon_(j_l)(B_(rho r_l))/mu(B_(r_l)) -> 0`.

The missing step was identified more precisely: the comparison still has the
oscillatory recovery-sequence trace, whereas strong quasiconvexity needs an
affine-barycenter interior comparison.

AP-E17 defines a graph-tight annulus condition (GTA).  On a shrinking
rescaled annulus it requires one target hemisphere, vanishing annular
complete-minor energy, and

`int |v_l-v_0|^2/delta_l^2
 (1+R|Dv_l|^2+K|M2(Dv_l)|^2) -> 0`.

Under GTA, radial projection of
`q+r_l[eta_l v_l+(1-eta_l)v_0]` is an exact sphere-valued boundary
modification.  It preserves the original trace, relative homotopy, and global
degree, while its normalized energy tends to the affine value `W(F_0)`.

The requested Dirac theorem is then closed.  For the homogeneous generalized
graph Young measure `(nu,lambda,nu_infinity)`,

`Wbar-W(F_0) = 1/2 <|F-F_0|^2
 +R|M2(F)-M2(F_0)|^2+K|M3(F)-M3(F_0)|^2> + lambda/2`.

Transferred quasiminimality makes the left side nonpositive; the right side
is nonnegative.  Therefore `nu=delta_(F_0)` and `lambda=0`, eliminating the
volumetric defect wherever GTA holds.

GTA is not yet a consequence of the current endpoint bounds.  A rank-two
microball of radius `h` and amplitude `h^(1/4)` has strong `L2` norm and
first-minor energy tending to zero, bounded second-minor energy, zero third
minor, but weighted gluing cost `h^(-3/2)`.  This proves that an ordinary
`W1,2` decomposition lemma cannot supply the missing complete-minor trace
estimate by itself.

For nonvolumetric tangents, AP-E17 proves the sharp WZ-capacity bound

`E_3(B_r) >= 3 K pi^3 |b(r)|^2/(2 r^3)`.

Thus energy of order `r^d` forces
`|b(r)|=O(r^((d+3)/2))`; a shrinking tangent cannot carry a nonzero integer
local degree.  Every nonvolumetric tangent is now classified as either:

1. **capacity-active:** a positive normalized sextic/WZ fraction survives,
   although its absolute charge tends to zero; or
2. **WZ-neutral:** no normalized topological capacity survives, so any
   remaining defect is analytic rather than topologically protected.

The AP-E17 card passes `12/12`.  In the historical AP-E ordering the next
theorem was GTA for the actual minimizing diagonal.  Under the 2026-08-30
reset it is an optional S-layer problem and no longer blocks P or U.

## AP-E16 tangent/Caccioppoli/Young-measure checkpoint (2026-07-24; superseded above)

The AP-E15 defect now has five nonnegative Hopf components
`mu_a,mu_n,mu_an,mu_c,mu_cs`.  At `mu`-a.e. point they share one normalized
tangent measure `tau`, with component limits

`(T_x,r)# mu_beta / mu(B_r(x)) -> theta_beta(x) tau`.

A diagonal smooth recovery sequence can simultaneously realize these
tangents and make the normalized compact-phase relaxation drop tend to zero.
This is the precise tangent-level content of fibre purification; it is not
strong convergence of the Hopf connection.

There is a new multi-order scaling obstruction.  For target amplitude
`s=r^alpha` and tangent mass `mu(B_r)~r^d`, the three graph energies scale as
`s^2 r`, `s^4/r`, and `s^6/r^3`.  One ordinary field blow-up can normalize
all three only for `(alpha,d)=(1,3)`.  Nonvolumetric defect points require
component tangents or generalized Young measures rather than a fictitious
single `W1,2` tangent field.

Inside a normal target ball, geodesic cutoff gives the conditional estimate

`Phi_j(s) <= theta Phi_j(t)
 + C/(t-s)^2 int_A |log_q u_j|^2
   (1+R|Du_j|^2+K|M2(Du_j)|^2)
 + C m^2 int_Bt |log_q u_j| + C epsilon_j(B_t)`,

where `theta<1` and `epsilon_j` is the full relative-homotopy local comparison
deficit.  Thus the purified Hopf-base Caccioppoli inequality is proved, but
an excess contraction still needs normal-ball control, uniform weighted
control, normalized full quasiminimality, and harmonic approximation.

Most importantly, unconditional contraction is false.  The exact
sphere-valued sequence

`u_N=(sqrt(1-N^-2(sin^2 Nx1+sin^2 Nx2)),0,
      N^-1 sin Nx1,N^-1 sin Nx2)`

remains nontrivial after exact fibre-phase purification and generates the
homogeneous base Young measure
`F_31=cos(theta_1), F_42=cos(theta_2)`.  Its barycentric gradient and
second minor vanish, its weighted cutoff tends to zero, but its diffuse
energy defect is `1/2+R/8`.  Therefore purification plus the AP-E15
two-limit weighted decay is not sufficient for `mu=0`.  The sequence is not
asymptotically minimizing—the constant comparison removes its positive
energy—so it does not refute the desired theorem for the selected `B=1`
minimizer.

The next valid gate has two branches:

1. in the volumetric branch, prove a recovery-compatible boundary
   modification which transfers normalized full local quasiminimality to the
   tangent Young measure; then use exact strong quasiconvexity to force a
   Dirac measure;
2. in nonvolumetric branches, use order-specific tangents and prove a
   concentration-capacity or topological lower-bound alternative.

Only after both branches exclude nonzero defects may one promote `mu=0`,
local recovery, regularity, isolation, and the bosonic Hessian.  Parallel
Dirac/Callias mathematics remains allowed, but determinant and portal
promotion remain false.  The AP-E16 continuum/algebraic card passes `12/12`
and performs no lattice scan.

## AP-E15 relaxation-defect and fibre-purification checkpoint (2026-07-23; superseded above)

The AP-E11 action is now frozen at
`(R,K,m^2)=(1,0.35,0.12)`.  No further lattice, triangulation, translated-
start, or grid-spacing scan belongs to the mainline.

For every recovery sequence whose complete minors have the selected weak
graph limit, the derivative-energy measures define a canonical nonnegative
Radon defect

`|Xi(Du_j)|^2 dx/2 ->* |Xi(Du)|^2 dx/2 + mu`,

where `Xi=(Du,sqrt(R) M2,sqrt(K) M3)`.  Its total mass is exactly the
relaxed-minus-naive energy gap, and `mu=0` is equivalent to strong convergence
of all three minor levels.

The Hopf fibre part is now sharply resolved.  Under `u -> exp(i chi)u`,
`n=h(u)` and `da` stay fixed while `a -> a+2 dchi`.  On `B_r`, the exact
phase functional has Hessian

`|dphi|^2 + (R/4)|dphi wedge Dn|^2
 + (K/16)|dphi wedge da|^2
 + m^2 Re(exp(i chi) z) phi^2`.

Poincare therefore gives strong convexity for
`lambda_r=1-m^2 r^2/pi^2>0`.  For a smooth fixed-degree minimizing sequence,
the optimal compact phase drop satisfies
`0<=Delta_j(B_r)<=E(u_j)-I_B->0`, and its minimizing phase obeys
`||dchi_j||^2<=2 Delta_j/lambda_r->0`.  Thus the compact-fibre-phase-reducible
vertical defect is zero.  This does not eliminate mixed concentration carried
by simultaneous Hopf-base oscillation.

The weighted cutoff defect is also proved to vanish at Lebesgue-a.e. centre:

`r^(-2) int_Br |u-u(x)|^2 |M2(Du)|^2 = O(r^3)+o(r) -> 0`.

The key new insight is a two-limit obstruction.  Fixed-map a.e. decay does
not exchange `r->0` with `j->infinity` along a recovery sequence.  A singular
`mu` may live on the exceptional set, while a diffuse base/mixed component
is not yet tied to the fixed-map estimate.  The next theorem must prove

`lim_(r->0) limsup_j r^-2 int_Br |u_j-q_(j,r)|^2 |M2(Du_j)|^2 = 0`

for `mu`-a.e. points, or an equivalent sequence-uniform excess contraction.
Only then may the chain proceed through full `mu=0`, local recovery,
regularity, and continuum isolation.  The bosonic Hessian remains forbidden
before classicality.  Dirac/Callias mathematics on the same prescribed
smooth Hopf base may proceed in parallel, but determinant and degree-one
portal promotion remain false.  The AP-E15 continuum card passes `11/11`
without a lattice scan.

## AP-E14 WZ/Morrey and Hopf div--curl checkpoint (2026-07-20; superseded above)

The requested Wess--Zumino part is now closed for the actual fixed relaxed
`B=1` representative.  If `J_u=det[u,Du]`, then

`sup_x dist(int_Br J_u,2 pi^2 Z)^2/r^3
 <= (4 pi/3) sup_x int_Br |M3(Du)|^2 -> 0`.

This is uniform absolute continuity of the fixed `L1` density `|M3|^2`; it
does not use minimality.  AP-E13's obstruction used a different,
non-equiintegrable map at every scale and therefore remains consistent.

Linear target oscillation is not closed.  The localized circle-valued defect
`u=(cos(log log(e/r)),sin(log log(e/r)),0,0)` has finite first-order energy,
zero second/third minors and WZ flux, but diameter-two oscillation at every
axis scale.  It can be inserted in a vacuum region without changing an
exterior smooth degree-one map.  Thus WZ decay, graph energy, and fixed degree
are insufficient; a theorem using actual relaxed minimality is still needed.

The parallel Hopf test is exact and decisive.  For `n=h(u)` and `a=2u*theta`,

`|Du|^2=(|a|^2+|Dn|^2)/4`,
`|M2|^2=(|a wedge Dn|^2+|da|^2)/16`, and
`|M3|^2=|a wedge da|^2/64`.

Only the signed Chern--Simons integral has exact phase cancellation.  A
periodic lift with rank-one base has `da=a wedge da=0` but strictly positive
`|a wedge Dn|^2`, so the full positive cutoff remainder cannot universally
become an exact div--curl pairing.  Three independently relaxed grids pass
the finite WZ/Morrey checks and the complete production card passes `12/12`,
but the grid trend is not a continuum Lipschitz theorem.

Next derive an inner-variation/monotonicity formula for the lower-
semicontinuous relaxation with an explicit defect stress, then eliminate its
rank-one vertical--horizontal Hopf defect and prove epsilon regularity.  The
same-action Hessian, determinant variation, and portal remain embargoed.

## AP-E13 annular endpoint checkpoint (2026-07-20; superseded above)

The requested universal annular target-valued endpoint replacement is false.
For the geodesic-sphere trace
`g_eps=(cos eps,sin eps omega)` on every sphere of `A_(rho,2rho)`, the shell
minor norms are `8 pi rho sin^2 eps`, `2 pi sin^4 eps/rho`, and zero.  Yet any
trace-preserving filling obeys

`int_Brho |M3(DU)|^2 >= V(eps)^2/|B_rho|`,

where `V(eps)=2 pi(eps-sin(2eps)/2)~4 pi eps^3/3` modulo the `S3` volume
`2 pi^2`.  Setting `eps=sqrt(rho)` makes the shell energy tend to zero while
the filling lower bound tends to `4 pi/3`.  No good-sphere selection changes
the trace, and the forced cubic-minor densities are not equiintegrable.

A corrected theorem is proved: if
`||log_q g||_infinity<=Lambda rho` in one normal target ball, geodesic
contraction preserves the trace and controls the filling by
`rho T1+Lambda^2 rho^3`, `rho T2+Lambda^2 rho T1`, and
`Lambda^2 rho T2` at minor orders one, two, and three.  Thus the missing input
is scale-compatible Morrey oscillation, or at minimum decay of the relative
Wess--Zumino flux faster than `rho^(3/2)`.

The parallel exact-strong-quasiconvexity route does not independently give
reverse Hölder: the highest cutoff term leaves
`rho^(-2)|u-q|^2|M2|^2`, whose control assumes either the same oscillation
bound or prior higher integrability.  The `9/9` card therefore closes the
conditional replacement and disproves the unconditional lemma, but does not
decide endpoint graph density or regularity of the actual relaxed minimizer.
Next prove WZ/Morrey decay from a monotonicity or frequency formula, or find a
Noether/Maurer--Cartan compensation that removes the cutoff remainder.  A
concrete parallel test, motivated by the 2026 Hopf-lifting/constraint-
preserving approximation theorem, is to split the `S3` field into its `S2`
Hopf projection and vertical gauge one-form and search for an exact div--curl
form of that remainder.  The
Hessian, determinant variation, and portal remain embargoed.

## AP-E12 endpoint density/regularity checkpoint (2026-07-20; superseded above)

AP-E12 executes the fixed-degree complete-minor graph-density priority and,
after it does not close, audits the relaxed-minimizer regularity fallback.
Four statements are now separated exactly:

- Complete-minor graph convergence automatically preserves the degree
  integral, hence smooth integer degrees are eventually equal.  Fixed degree
  is not an extra repair once target-valued graph density exists.
- The AP-E11 density has uniform Legendre--Hadamard constant one and an exact
  strong-quasiconvexity identity: its integrated affine excess is the sum of
  squared first-, second-, and third-minor increments.
- The direct radial Malý dipole cannot be a counterexample at this endpoint:
  finite `L2` second-minor energy needs `alpha>1/2`, whereas a non-vanishing
  forced filling cost needs `alpha<=1/2`; logarithmic corrections do not
  create overlap.
- This mechanism-specific no-go is not the missing density theorem.  Known
  Cartesian approximation loses exponent, and known area approximation is
  only `L1` in the minors.

The fallback is likewise fail-closed.  The classical stress
`P=F+R[(tr G)F-FG]+K F cof(G)` is explicit, but a minimizer of the relaxed
functional first needs local fixed-trace recovery before it satisfies the
naive weak Euler--Lagrange equation.  The present pointwise `(2,6)` growth in
dimension three lies outside the 2024 relaxed strongly-quasiconvex partial-
regularity range `q<3`, in addition to the unresolved `S3` constraint and
degree relaxation.

The production card passes `9/9`.  Three refined backgrounds show decreasing
single-tetrahedron energy fractions (`3.966e-3 -> 1.849e-3 -> 1.173e-3`), and
three strongly perturbed starts return to one finite-grid basin with relative
energy spread `3.38e-11` and symmetry-quotiented field RMS `1.31e-5`.
Numerics do not promote a continuum theorem.  Thus endpoint density remains
neither proved nor disproved; partial regularity, classicality, continuum
isolation, same-action Hessian, determinant variation, and portal remain
false.  Next target: an annular target-valued endpoint replacement with
minor equiintegrability, or a complete-minor reverse-Hölder theorem yielding
local `L^(2+delta)` control and a controlled `S3` projection.

## AP-E11 compatible-cochain checkpoint (2026-07-19; superseded above)

AP-E11 implements the requested structural repair.  On oriented tetrahedra,
`dn` is a primal one-cochain and the Alexander--Whitney front/back cup obeys
the exact graded Leibniz identity.  Antisymmetrized double and triple cups are
exactly the affine second and third minors.  Positive Whitney Hodge Gram
matrices make their norms rotation covariant, and the same triple cup,
contracted with the vertex field and the exact radial Jacobian, gives the
normalized-affine degree cochain.

The resulting compatible action has the exact periodic cell formula

`Q_(R,K)(A)=|A|^2/2+R|M_2(A)|^2/2+K|M_3(A)|^2/2`.

Periodic first-, second-, and third-minor means are null Lagrangians.  Jensen
therefore proves the zero corrector globally for the uniform six-tet and both
checkerboard five-tet cells; the numerical residual is `2.555e-14`.  The
13-case unanchored scan passes every declared quotient gate: joint-tail
energy/RMS/CDF spreads are `0.437%/3.489%/4.067%`, while triangulation spreads
are `0.463%/0.752%/3.556%`.  Every field is stationary, admissible, and has
three-target `B=[1,1,1]`.

The continuum theorem closes only at the correct relaxed level.  Dirichlet
equicoercivity, weak identification of complete minors and topological
current, polyconvex liminf, and nodal recovery prove Gamma convergence to the
fixed-degree lower-semicontinuous relaxation.  Smooth fixed-degree density in
the complete-minor graph norm, or regularity/isolation of the selected
relaxed minimizer, remains unproved.  Hence
`relaxed_regulator_stable=true`, but classical `regulator_stable=false`, and
the Hessian/determinant/portal authorization remains false.  The next
mainline is precisely that density or regularity theorem; no Hessian is legal
before it closes.

## AP-E10 stencil/cell/translation checkpoint (2026-07-18; superseded above)

AP-E10 resolves the two mathematical questions left first in AP-E9, with a
negative physical verdict.  The one-corner forward Skyrme stencil does not
have the required compensated compactness.  An exact three-periodic
sphere-valued sequence converges uniformly to the vacuum while one forward
two-minor remains `(3 sqrt(3)/2) eta^2`.  A two-periodic degree-zero sequence
has forward current `J_a -> -16 eta^3`; after an exact-boundary cutoff it
converges to the diffuse defect `-16 eta^3 chi^3 dx`.  The Skyrme bound still
proves `|J_a|^(4/3) <= |wedge^2 D^a n|^2/3`, so singular concentration of the
forward current is excluded.  What survives is a diffuse stencil alias, and
the algebraic forward current is not the normalized-affine degree current.

The finite-`R` periodic cell problem is now closed.  Every fixed-direction
bond graph in the uniform six-tet and checkerboard five-tet period-two cells
is cycle-balanced.  Jensen therefore proves the periodic corrector is exactly
zero.  The AP-E9 raw quartics are the homogenized densities, and their ratios
remain `4/3` and `3` on the two test gradients.  Thus finite-`R`
triangulation dependence survives homogenization and cannot be removed by one
rescaling of `gamma`.

The production scan adds a barycentre-aligned translation quotient, dynamic
centering followed by same-action re-relaxation, and 11 backgrounds through
`a=0.208333`, `L=7.5`.  All pass stationarity, admissibility, and
`B=[1,1,1]`.  The joint-tail energy spread passes at `1.656%`, but the
centered-radius spread (`9.612%`), successive profile distance (`7.072%`),
translated profile distance (`3.500%`), and five-/six-tet energy/radius
spreads (`5.143%`, `11.378%`) fail their gates.

Therefore the present action has an exact structural blocker:
`full_action_gamma_liminf=false`,
`regulator_stable_continuum_background=false`, and Hessian/determinant
authorization remains false.  The next mainline task is no longer a denser
scan.  Replace the one-corner term by a complete tetrahedral cochain action:
primal `dn`, compatible shifted cup product, positive calibrated Hodge star,
and a topological three-cochain agreeing with normalized-affine degree.  Only
after that replacement passes its own cell and quotient continuum gates may
the same-action Hessian start within the historical S program.  GW/domain-wall
and the actual `SO(3)` mod-two index remain parallel; the required portal is
now retired from the P/U dependency graph.

## AP-E9 scaling/Gamma-limit checkpoint (2026-07-18; superseded above)

AP-E9 separates three claims that AP-E8 had left coupled.  First, the full
fixed-box family is strongly `L2 x L2` equicoercive for every positive
`gamma(a)` and `-1/3<epsilon(a)<1`, because the base coordinate Dirichlet
term has a mesh-uniform positive coefficient and gives an affine-`H1` bound.
Second, this compactness is too weak to preserve degree.  Third, the
logarithmic barrier has sharp zero- and positive-`R` regimes, while its finite-
`R` homogenized density is still open.

Let `d=1-epsilon`, `w=gamma*a`, and `R=gamma*a^2/d^2`.  The exact edge bound
is `b_epsilon >= |Delta n|^4/(8d^2)`, and every fixed positive bounded
sublevel has a uniform relative edge margin iff `inf w>0`.  Smooth-field barrier disappearance is
equivalent to `R->0`.  For fixed epsilon and `gamma=c*a^(-p)`, the unique
joint window is therefore `1<=p<2`; `p=1` is the minimal recommended path.
Under the declared dual-cell embedding, the barrier-only Gamma limit is zero
on `L2(S3)` for `R->0` and forgets trace/degree.  For `inf R>0`, it gives
`W1,4`/Holder compactness and closes degree; `R->infinity` forces the vacuum.
A shrinking degree-one bubble disproves degree closure in the vanishing
regime.  At `p=2` the raw six-tet and five-tet Cauchy--Born tensors are
nonproportional, but the checkerboard Gamma density requires an unevaluated
periodic homogenized cell problem.

The 23-case scan covers six spacings, four volumes, `p=0,1,2`, both
checkerboard five-tet phases, the uniform six-tet mesh, and translated starts
at two spacings.  Every case is stationary, admissible, and `B=[1,1,1]`, but
the continuum gate fails: relaxed barrier slope `0.2196` versus expected one,
volume-radius spread `8.521%`, cross-mesh energy spreads about `5.4%` at both
`a=0.4` and `a=0.3`, and vanishing-regulator `p=0/p=1` energy spread `6.446%`.

Thus `C_B1_finite_grid=true` but `C_B1_physical_continuum=false`.  The full
Skyrme Gamma-liminf/recovery theorem, topological-current compactness, and the
finite-`R` barrier cell formula are the primary theorem blockers.  The
same-action Riemann Hessian and determinant
variation remain forbidden until that theorem and a regulator-stable
background both exist.  GW/domain-wall and the actual `SO(3)` mod-two index
remain parallel; the required degree-one portal is now retired from the P/U
dependency graph.

## AP-E8 topology-preserving finite-grid checkpoint (2026-07-17; superseded above)

The topology-preserving route was selected because it directly changes
AP-E7's proved finite-site no-sector obstruction.  The new action is

`E_TP = E_APE7 + gamma*a*sum_unique_Freudenthal_pairs b_epsilon(n_x dot n_y)`

with
`b_epsilon(t)=-log((t-epsilon)/(1-epsilon))+(t-1)/(1-epsilon)` for
`t>epsilon` and infinite energy otherwise.  The subtraction makes the new
term `O(a^2)` on a fixed uniformly smooth boundary-compatible field while the
logarithm still forbids a dislocation crossing.

- **Theorem:** pairwise admissibility gives normalized-affine norm at least
  `sqrt((1+3 epsilon)/4)=0.507444578255`.  Degree is constant along every
  finite-energy path.  Barrier sublevels stay inside the admissible component;
  compact `S3` variables and the coercive scalar potential prove an interior
  no-pin minimizer in every nonempty component.  Smooth degree-one sampling
  makes such components nonempty on sufficiently fine grids.
- **Numerics (`13/13`):** seven independently re-relaxed final fields cover
  `N=15,17,19,21` at `L=6` and `(N,L)=(16,6),(21,8),(26,10)` at `a=0.4`.
  Direct tangent-plus-scalar gradient densities are
  `1.052e-7--7.704e-7`; minimum pair dots are `0.077786--0.095975`; all three
  regular targets give `B=[1,1,1]`; no core or centre is fixed.
- **Controls:** four nearby `(gamma,epsilon)` values and a deterministically
  perturbed start retain an admissible stationary `B=1` endpoint.  Gradient,
  optimizer-continuation, and barrier-Hessian residuals are `9.38e-11`,
  `2.81e-11`, and `8.16e-9`.  A compact-supported exact-boundary test has
  barrier exponent `2.1591` and local slopes approaching two.
- **Boundary:** the fixed-`a` energy spread is `0.459%`, but the weighted
  radius changes about `18%`; gamma dependence is strong.  There is no
  equicoercivity, Gamma convergence, continuum stationary limit,
  barrier/triangulation independence, physical QC2D action, total determinant
  super-Hessian, HMC, or quantum continuum limit.

Therefore `C_B1_finite_grid=true` now genuinely supersedes the AP-E7 negative
result, while `C_B1_physical_continuum=false`, every complete pre-portal lane
remains false, and no degree-one portal is authorized.  Next: prove or refute
a regulator-stable continuum limit with alternative triangulations and
regulator trajectories; only then assemble the same-action physical Hessian.
The finite GW/domain-wall and actual `SO(3)` mapping-torus paths remain
parallel alternatives.

## AP-E7 regulator/topology/family checkpoint (2026-07-17; superseded above)

The ordered continuation has now been executed.  It closes several sharply
defined mathematical subproblems, but **no complete pre-portal physics lane**.

- **Common APS/PV (42/42):** the background-field gauge--scalar--ghost--fermion
  quadratic complex, common PV determinant prescription, finite local scheme,
  and a fixed-zero-cut APS cylinder problem are explicit.  The pure two-flavour
  heavy index is
  `I_h = integral[-c2(Vc)+x^2-p1/8]`, so its unbroken gauge/gravity phase is
  `exp(2 pi i I_h)=1` on every closed spin four-manifold.  A Higgsed
  GW-compatible source conditionally gives the no-stack pair `(+,+)`, but a
  full finite overlap Yukawa kernel has not been completed and the original
  target mapping-torus pair remains unselected.  Schur's lemma proves only the
  exact separated rank-two-projector obstruction at the restored point; the
  claim is not extended to arbitrary non-idempotent couplings.  The complete
  `5` charge trace is still `+2-2=0`, so all-scale `k=+2` remains open.
- **Discrete re-relaxation (16/16):** the fixed-boundary finite-site space
  `(S3)^(N_int) x R^(N_int)` is path-connected, so the naive action has no
  exact finite-`a` `B` components.  Five independent unconstrained relaxations
  at `(N,L)=(7,6),(9,6),(11,6),(9,8),(11,10)` all converge to `B_geom=0` and
  vacuum energy.  An admissibility guard preserves three-target `B_geom=1`
  but reaches the dislocation floor with nonzero gradient.  A fixed `3^3`
  core gives positive exact restricted `n+s` Hessians and positive same-grid
  proxy blocks, but its full residual is nonzero; `D_W dagger D_W` is not the
  Hessian of `-log det D_W`, so there is no physical super-Hessian.
- **Actual moduli and rank three (18/18):** `H^2(SO(3);Z)=Z2`; the nontrivial FR line
  has generator holonomy `-1`, while its determinant square is trivial.
  The conditional two-colour rule `(-1)^(N_c B)=+1` favours the trivial bosonic
  sector, but the actual Yukawa mapping-torus mod-two index and microscopic CPT
  map are not computed.  Independently, the basepoint-free section
  `s=(z0 w0^2,z1 w1^2,z0 w1^2+z1 w0^2)` produces a minimal rank-three mass
  `M=m(2P-I3)` with spectrum `{+m,-m,-m}` and `c1(E+)=x+2y`.  The numerical
  Berry test gives `(1.000000000000003,1.999999999999998)`, but the second
  `CP1` is a spectator and no physical same-soliton Yukawa/Fredholm embedding
  follows.
- **Portal (16/16):** the integrated gate treats FR and rank-three as alternatives,
  but keeps the conditions within either route conjunctive and still requires
  microscopic CPT and gauge-basic descent.  Every complete lane is false;
  no degree-one portal is started or constructed.

Next work must change one missing physical ingredient rather than repeat the
same calculation: (1) write the complete finite GW/domain-wall target kernel
or add explicit UV fields that evade the exact-projector obstruction; (2) add
a controlled admissibility/spherical-volume action and find an unanchored
stationary continuum sequence before computing determinant Hessians; or (3)
derive the actual `SO(3)` mapping-torus operator, or embed the three-band
projector into a localized charged-two-colour Yukawa family.  The portal
remains subsequent to one complete closure.

## AP-E6 same-background checkpoint (2026-07-16; superseded above)

The requested `Sp(4)`, relaxed-soliton, and same-soliton Callias lines have
now been executed one level deeper.  They yield exact bordism and no-go
results, but no complete pre-portal lane.

- **Exact gauge bordism, incomplete regulator:**
  `Omega_5^Spin(BSp(2))=Z2`, generated by a unit `Sp(2)` instanton on `S4`
  times the nonbounding spin circle.  The representation characters are
  `4:-1`, `5:+1`, `10:+1`; the two Dirac `5`s are gauge-bordism trivial.
  The revised card passes **39/39**.  The two target-space mapping-torus signs
  are nevertheless independent and unselected.  PV moments and local theta
  periodicity do not supply the missing full regulator or heavy/gravitational
  APS determinant ratio.
- **Canonical coupled `B=1` BVP (20/20):** the nonlinear hedgehog-sector `F,s` solve reaches
  `E/(4 pi)=6.1282155`, `s(0)=0.9171289646`, `B=1` at `R=16`.  Its canonical
  checksum is
  `81104f59a5f3f4337739fc2a217cafc8da91581c9f1fb40b4fdba6ce0f948d59`.
  The sparse constrained/projected `n+s` Hessian is differentiated exactly;
  the separate diquark/gauge/ghost blocks are not one same-grid aggregate.
  The sampled field has gradient density about `.35-.43` and its lattice
  estimator only reaches `B_a=.625` on the finest displayed grid.  Negative
  curvatures are off-shell diagnostics; aggregate-Hessian, discrete
  stationarity, topology, continuum stability, fermions, HMC, and quantum
  closure remain false.
- **Same checksum, physical-moduli no-go (25/25):** the hedgehog orbit is
  `SU(2)/Z2=SO(3)`, while the scalar `CP1` mode has volume-divergent norm.
  The static Callias boundary index is zero for the constant asymptotic mass.
  Moreover, a gapped two-level mass in a trivial rank-two bundle obeys
  `c1^2=0` and cannot realize `c1=x+2y`, whose square is `4xy`.  The correctly
  typed WZW character is only a restricted local ansatz; no physical `O(2)`
  determinant, CPT regulator, or full gauge-basic descent is obtained.
- **Portal (15/15):** the new independent conjunction still gives all three lane
  closures false.  No portal source has been written.

Ordered next work is: (1) complete a common APS/PV/bosonic regulator and
heavy threshold; (2) discretely re-relax the same field before interpreting
its Hessian and then add dynamical 4d fermions; (3) reformulate the family
question on the actual `SO(3)`/FR cover or build a rank-three mass family that
passes the new obstruction.  The degree-one Route-E portal remains fourth.

Full formulas and reproducible anchors are in
`route_f/tex/another_physics_route_e_derivation_ledger.tex` and the three
standalone `route_f/tex/ap_e6_*` notes.

## AP-E completion-frontier checkpoint (2026-07-16; superseded above)

The three requested pre-portal lanes have been executed as auditable
calculations. They produce new conditional mathematics and a new
semisimple candidate, but **none of the three lanes is physically closed**.
The integrated card passes **20/20** and enforces
'any_preportal_route_closed=false',
'degree_one_portal.constructed=false', and
'physics_promotion_allowed=false'.

- **Four-dimensional action/Hessian:** a Wilson/Symanzik-compatible
  'SU(2)c x U(1)g' action and the complete formal
  gauge--meson--ghost--fermion super-Hessian are now explicit. The **24/24**
  numerical card is only a deterministic '2^4' trivial-link
  frozen-background diagnostic. It obtains
  'B(0)=0.999981468235', positive declared meson/diquark blocks
  '0.621297848377/0.694069172619', a tachyonic control
  '-0.349308273811', and Wilson/Symanzik orders
  '1.99861/3.99628'. It is not HMC/Monte Carlo, a measure-positivity proof,
  the exact nonlinear Skyrme Jacobi Hessian, or a continuum quantum result.
- **APS generators:** explicit representatives
  'G3=S1_R x S3' and 'G2=T2_RR x S2' have mod-two circle and Arf indices
  one. The ambient chirality-paired spectra give only the stated reference
  phase '(+1,+1)'. Defect regulators realize all four characters
  '(+,+),(-,+),(+,-),(-,-)', proving regulator non-uniqueness rather than
  selecting the charged-QC2D determinant. The **58/58** card keeps both
  microscopic torsion signs open.
- **Semisimple search:** the best simple candidate in the scanned set is the
  simply connected cover 'Sp(4)=USp(4)=Spin(5)'. Its
  '5 -> 2_(+1)+2_(-1)+1_0' and
  '4 -> 2_0+1_(+1)+1_(-1)' branches evade the diagonal-centre obstruction.
  Two complex '4' copies are essential for the global 'SU(2)_phi' doublet;
  the neutral 'qq(phi dagger)^2' triplet is realized only at operator/group
  level. 'b0=15/2>0', but the light threshold is tuned and the full
  gauge-bordism, heavy eta, radiative-protection, and strong-soliton gates
  remain open. Direct 'SU(2)c x SU(2)H' is the minimal backup.
- **Same-soliton AP-E4:** the **27/27** card gives the conditional families
  Callias formula
  '(rank,c1(det Ind D))=(epsilon p,epsilon p q)', so rank-one 'O(+2)'
  requires 'epsilon p=1,q=2'. Fixed-polarization CPT/Serre duality requires
  'O(2) -> K tensor O(2)^vee=O(-4)', giving three conjugate modes; naive
  'O(-2)' gives one. Spatial transgression correctly maps
  'Hhat^5 -> Hhat^2', but the actual Yukawa family, uniform Fredholm gap,
  equivariant refinement, large-gauge/stabilizer descent, and same-soliton
  pullback are absent.
- **Portal ordering:** the repository records the future degree-one theorem
  ('deg F=+1', pullback of 'O(2)', physical orientation, anomaly-safe
  operator, and scale below every retained gap) but deliberately constructs
  no portal while all three route-closure booleans are false.

Canonical artifacts are the three standalone notes under 'route_f/tex/',
their verifiers/cards, and
'route_f/code/verify_ap_e5_completion_frontier.py'. The master formula and
rollback trail is synchronized in
'route_f/tex/another_physics_route_e_derivation_ledger.tex'.

Ordered continuation:

1. Choose the simply connected 'Sp(4)' candidate (direct product as backup),
   specify its complete Euclidean fermion/regulator action, prove the measure
   symmetry, and compute both target-bordism/mapping-torus eta phases plus
   the heavy-threshold counterterm.
2. Relax a charged 'B=1' solution at several 'a,L', assemble the exact sparse
   gauge-fixed nonlinear Jacobi/super-Hessian, project gauge/translation/
   isorotation modes, and then run multi-volume/multi-spacing dynamical
   lattice measurements of meson and diquark gaps.
3. On that same solution, specify the Yukawa--Callias family, derive or test
   emergent 'N=2' Ward identities, compute 'det Ind D', CPT transformation,
   equivariant WZW character, and every vertical/large-gauge holonomy.
4. Only after one complete lane closes should the degree-one Route-E portal
   be constructed and tested below all gaps.

## AP-E3 nonperturbative/global-UV and AP-E4 SQM checkpoint (2026-07-16)

This checkpoint supersedes the corresponding open-next-step wording below,
but it does not promote the Another-Physics/Route-E bridge to a physical
theorem.

- **Charged two-colour scan: nonlinear EFT gate executed, microscopic gauge
  theory still open.**  The new deterministic scan minimizes a declared
  six-real-field meson/charge-two-diquark potential, records both condensates
  and the complete homogeneous Hessian on a two-parameter matching grid, and
  solves the massive `B=1` SU(2) Skyrme hedgehog without linearising its field
  equation.  It checks baryon number, the Derrick virial relation, grid/box
  convergence, a generalized radial meson Hessian, the charged-diquark
  `l=0,1` blocks, and a tachyonic negative control.  This is a classical
  nonlinear EFT proxy, not four-dimensional lattice QC2D.  Full coupled 3D
  modes, quantum determinants, UV matching of its low-energy constants, and
  global unwinding remain fail-closed.
  The `18/18` benchmark fixes the auditable reference point:
  `mu_lift^2=-0.25`, gaps `(0.5,3.5,0.9)`, `|B-1|=4.06e-10`, relative
  Derrick residual `2.52e-8`, radial `omega_0^2=0.311400567`, charged
  `l=0` `omega_0^2=0.696506101`, and negative control `-1.430515810`.
- **Non-extendible WZW sector: bosonic global definition completed; fermionic
  torsion choice exposed.**  For
  `X=SU(2) x S2 ~= S3 x S2`, the integral mixed five-form defines a degree-five
  differential character and therefore a phase on every closed mapped
  four-cycle, whether or not the spacetime map extends to a five-manifold.
  The curvature lift is unique because `H^4(X;R/Z)=0`.  Spin refinement has
  additional data:
  `Omega_4^Spin(X)=Z + Z2 + Z2`; the two reduced signs can be represented by
  the spin-bordism class of the inverse image of a regular point in `S3` and
  the Arf class of the inverse image of a regular point in `S2`.  Their two
  APS/Dai--Freed signs must be selected by a microscopic determinant and are
  not fixed by the de Rham WZW form.
- **Pure `SU(3)` deep UV: original spectrum refuted, closest decoupling branch
  constructed.**  Breaking with an adjoint gives the faithful subgroup
  `[SU(2) x U(1)]/Z2`; every restricted representation obeys
  `2j+q=0 mod 2`.  Hence a colour singlet has even `q`, so the original
  charge-one singlet scalar cannot descend from any `SU(3)` representation.
  More strongly, an `O(2)` dressing `qq(phi^dagger)^2` would require equal
  odd doublet and even singlet charges and is impossible.  A pair of
  `bar(3)` scalars instead supplies light `1_(+2)` components after explicit
  adjoint mass splitting, while two vectorlike fundamentals admit a tuned
  `2_(+1)`/`1_(-2)` quark--lepton split.  This is an actual tree-level
  decoupling model, but its minimal gauge-invariant baryon uses one scalar
  and is a flavour doublet, not the required triplet; finite-threshold,
  radiative, monopole, and 2-group matching remain open.  Its covering-
  `U(1)` level normalization is not yet an all-bundle result for faithful
  `U(2)`; the correlated centre-flux/determinant-line match remains
  fail-closed.
- **AP-E4 moduli-space `N=2` SQM: physical tangent fermion independently
  derived, composability open.**  A supersymmetric non-Abelian vortex mother
  model has `CP1` orientational moduli; BPS collective-coordinate
  supersymmetry supplies a worldline Grassmann field transforming with the holomorphic tangent
  Jacobian.  Quantization yields the canonical Dolbeault module
  `Omega^(0,*)`, but the tangent Clifford generator does not by itself make
  wavefunctions `T=O(2)`-valued.  The declared canonical Spin-c
  re-quantization has one untwisted ground state, whereas the source-selected
  half-form ordering has none.  An independent `O(2)` WZ/magnetic or Fermi-index line gives
  `(h0,h1)=(3,0)` and the paired AP-E4 spectrum.  AP-E3's level-two WZW can
  supply that line only after proving that the same charged-two-colour
  `B=1` object has this supersymmetric `CP1` moduli action and after spatially
  transgressing the degree-five WZW character to the required differential
  line.  The present BPS
  vortex is an independent construction, not that proof.  Product
  compactification remains the anomaly-gated backup.  A further CPT gate is
  open: at fixed canonical polarization, `k=-2` has one negative mode;
  obtaining the conjugate three-state antibaryon requires an anti-canonical
  polarization map (equivalently an effective `O(-4)` description).
- **Ordering retained:** first replace the EFT proxy by controlled gauge-
  theory evidence and complete the coupled soliton Hessian; determine the two
  spin-torsion phases and choose a deep-UV group compatible with the
  charge-one/exactly-two branch; then establish a same-mother-model SQM (or an
  anomaly-free product compactification).  Only after those steps should the
  degree-one Route-E portal be built.  `physics_promotion_allowed=false`.

## Route-E relationship checkpoint (2026-07-14)

The new reversible derivation ledger is
`route_f/tex/another_physics_route_e_derivation_ledger.tex`; the canonical
research order and promotion gates are in `route_f/ROADMAP.md` F0-D.

- **Exact:** on the H3+-selected CP1/O(2) branch,
  `B(x,x) = 2 Delta = 2 sqrt(3) x^T K_tr x` in Route-E spherical
  coordinates, so two distinct centers are
  equivalent to a non-null Killing/contact norm.  The Hopf moment map gives a
  bounded charge/orientation polarity without introducing negative energy.
- **No-go:** an exactly U(1)-invariant Q-ball phase cannot modulate an
  invariant observable, and Route E's absolute `zeta` phase is removable.
  Any measurable phase must compare two independent structures.
- **Conditional bridge:** a sextic Q-ball plus an explicit messenger sector
  can yield `zeta_eff = g^2 Phi^2/Lambda^2`, but this is not yet a completed
  theory.  Stability, charge leakage, operator selection, canonical/full-6x6
  matching, H3+ origin, and integrated Route-E fits remain open.
- **Numerical status:** the expanded bridge verifier passes `27/27` checks and
  deliberately sets `physics_promotion_allowed=false`.

### AP-E1 execution result (2026-07-14)

- **Proved:** a local fixed-norm charge-one complex doublet has
  `S3/U(1)=CP1`; eliminating its auxiliary connection yields the induced
  Fubini--Study action.
- **Refuted:** a merely global common phase cannot be quotiented pointwise.
  Its fixed-charge reduction is a monopole rotor on `T*CP1`, not automatically
  the three-dimensional holomorphic space.
- **New blocker:** the Hopf line has Chern number one, while Route E uses
  `T_CP1=O(2)`.  The current `Q=10^6` benchmark would imply
  `dim H0(O(Q))=1,000,001`, so it cannot also be the `k=2` triplet.
- **Recommended continuation:** separate the macroscopic Q-ball charge from a
  level-two projective worldline sector, then derive the level rule, verify the
  LLL gap, construct the chiral operator, and solve the full stability problem.
- **Evidence:** `route_f/tex/ap_e1_projective_doublet_action.tex` contains the
  complete derivation; the arithmetic/source regression verifier passes
  `30/30` while keeping `physics_promotion_allowed=false`.  It now binds the
  TeX/Bib/script hashes and explicitly checks the Branch-B symplectic sign,
  the exceptional `k=0` orbit, the `|k|` spectrum, and orientation energy.

### AP-E2/AP-E3 execution result (2026-07-14)

- **AP-E2 exact regression: done, non-promoting.**  The dedicated verifier
  passes `30/30` deterministic checks and freezes
  `B_Kill(A_q,A_q)=2 Delta(p)=2 sqrt(3) x^T K_tr x`,
  `A_q^2=Delta I/4`, and `(p,p)_2=-2 Delta`.  It covers exact rational and
  100-decimal complex samples, `SL(2)` covariance, finite/infinite roots,
  finite/infinite double roots, the zero-section exclusion, the spherical to
  normalized-polynomial factor of two, and four deliberately wrong negative
  controls.  This preserves an exact conditional invariant theorem; it does
  not derive H3+, a carrier, dynamics, or a Berry level, so
  `physics_promotion_allowed=false`.
- **AP-E3 candidate-level result: conditionally proved, UV selection open.**
  For two *declared* orbitals with
  `H_Mott=sum_r[U N_r(N_r-1)/2-mu N_r]`, `0<mu<U` locks one doublet per
  orbital only for the bare onsite Hamiltonian.  For the full declared
  `H_portal=0` Mott--Hund--orientation model, define
  `C=mu+h/2+J_H/4`; the concise sufficient plateau condition is
  `C<U-J_H/8`, equivalently `mu<U-h/2-3J_H/8`.  A ferromagnetic
  `-J_H S_1.S_2`, `J_H>0`, then selects the symmetric spin-one pair.  Its
  coherent state obeys `|s;2>=|s> tensor |s>`, `A_2=2 A_1`, and
  `g_2=2 g_1`.  With the fixed convention `A=-i<s|ds>` and microscopic
  kinetic term `+i hbar a^dagger dot(a)`, the aligned `-h n.S` model has
  signed action `k=-2`: the ket eigenline is `O(-2)`.  Its dual prequantum
  line is `O(2)`, with `c1=+2` and `dim H0(CP1,O(2))=3`; reversing the
  orientation/coupling gives `k=+2`.  Thus the convention-independent result
  is `|k|=2`, while signed chirality remains open.  The `27/27` audit gives the
  Hund spectrum
  `(-1/4,-1/4,-1/4,3/4) J_H`, singlet gap `J_H`, Berry-additivity residual
  `2.24e-16`, and a convergent curvature-magnitude estimate ending at
  `2.000000501994128`.  For `U=4`, `mu=1.5`, `J_H=1`, `h=0.2`, the sufficient
  plateau-condition margin is `2.025`; the full spinful occupancy scan retains
  `(1,1)` as the unique ground sector with interacting charge gap `1.85`, and
  `4U>J_H` makes the large-occupancy tail coercive.
- **AP-E3 blocker:** the repository has not derived why the UV theory contains
  exactly two orbitals, why singleton/odd sectors are absent, or how this dimer
  embeds anomaly-consistently and couples to Route-E families below the
  retained interacting charge, singlet, and orientation gaps.  The bare Mott
  gap is only the starting point; exchange/portal corrections must remain
  smaller than the retained interacting gap.  The triplet is not yet proved
  to be chiral-family data, and the orientation/coupling sign that would select
  `k=+2` rather than the declared aligned action's `k=-2` is still a blocker.
  Therefore AP-E3 physics closure and promotion both remain false.
- **Alternatives retained:** a filled-fermion determinant may add Berry Chern
  numbers but must fix filling and orientation; a mixed WZW term may yield a
  quantized coefficient `k=n_c B` but requires a matching `n_c=2` UV coset;
  the tangent/Dirac route identifies `T_CP1=O(2)` only if AP-E4 derives a
  tangent-valued chiral zero mode and excludes partners.

### AP-E3 UV/AP-E4 execution result (2026-07-15; supersedes the open items above)

- **Exactly-two rule: proved within a declared constrained unit cell.**
  Bosonic Schwinger partons obey canonical CCR, and two independent compact
  Gauss laws `G_r=N_r-1=0`, `r=1,2`, give the exact physical cell
  `C2 tensor C2`.  They remove odd, singleton, `(2,0)`, and `(0,2)` sectors
  kinematically; one total-number Gauss law and even parity
  both fail as negative controls.  Their rank-ten/rank-twenty enumeration is
  limited to the declared `0<=N_r<=2` audit truncation, whereas the physical
  rank four is cutoff-independent.  Complete-cell positive-parent boundaries
  retain a gap at least `h`; arbitrary intercell/Haldane-like boundary phases
  remain a separate gate.
- **Physical orientation: signed `k=+2` derived.**  The electron Pauli sign
  gives `H_Z=+h n.(S_1+S_2)`, so the unique Hund-triplet ground state is
  anti-aligned.  Its line is the universal quotient square
  `Q tensor Q=O(2)` and
  `i hbar <Omega_-|d Omega_->=+2 hbar A_+`.  The dedicated audit passes
  `26/26`; at `J_H=1,h=0.2` it gives
  `spec=(-0.45,-0.25,-0.05,0.75)`, Berry-sign residual `1.63e-16`, and a
  Chern sequence converging to `2.00003212798`.
- **Mixed-WZW candidate: gauge-anomaly consistent, not all-scale closed.**
  The explicit `SU(2)_c x U(1)_g` model with two vectorlike Dirac flavours
  and a charge-one scalar doublet cancels `SU(2)^2 U(1)`, `U(1)^3`,
  gravitational-`U(1)`, and color Witten anomalies.  Gauged `U(1)_g` removes
  the off-diagonal Pauli--Guersey symmetry, while generalized-symmetry
  matching gives `kappa_L=-kappa_R=2` and
  `S_mix=2 pi hbar 2 integral(omega_3 wedge omega_2)`.  A `B=+1` worldline
  has `k=nB=+2`.  Nonperturbative mesonic-vacuum selection, diquark gaps,
  compact-`U(1)`/bordism consistency, soliton stability, a differential-
  cohomology definition on non-extendible sectors, and an all-scale completion
  beyond the abelian Landau pole remain open.
- **AP-E4 canonical Spin-c mathematics: complete, physical origin open.**
  Horizontal linearization proves `T^(1,0)CP1=O(2)`.  For
  `D_T^c=sqrt(2)(dbar_T+dbar_T^dagger)` at the AP-E1 radius `R=1/2`, the
  `22/22` audit proves three positive-chirality zero modes, no negative kernel,
  and the complete tower
  `lambda_(n,+/-)=+/-sqrt(n(n+3))/R`, multiplicity `2n+3` per sign.  The first
  gap is `4`, with five modes per sign.  Every massive level is paired.
  The audited `n=3` value is `6 sqrt(2)`, and nonzero `+/-` eigenstates are
  mixtures of the two chiral subspaces rather than chirality eigenstates.
  Ordinary spin Dirac twisted only by `T=O(2)` is the decisive control: it has
  two zero modes and gap `2 sqrt(3)`.  Therefore the canonical Spin-c
  half-canonical shift, a fermionic/moduli-or-compactification origin, anomaly
  cancellation, and family interpretation remain physical gates.
- **Promotion status:** AP-E3's exact-cell and sign questions are closed only
  inside their stated microscopic rule; AP-E4's operator mathematics is
  closed only for the declared canonical Spin-c choice.  No Route-E family
  count may be imported until a degree-one portal and the relevant four-/six-
  dimensional anomaly and stability gates pass.  `physics_promotion_allowed=false`.

Research proceeds in AP-E1--AP-E10 order.  AP-E1 and AP-E2 are complete at
their non-promoting geometry/algebra levels; AP-E3 now has an exact
constrained-cell `k=+2` theorem plus an anomaly-consistent intermediate
mixed-WZW candidate, and AP-E4 has a complete canonical-operator spectrum.
The active sequence is the charged-two-colour nonperturbative/bordism audit,
the AP-E4 fermionic Spin-c origin and anomaly completion, AP-E5 exact
Q-ball/Hopf stability, messenger realization, physical-phase quotient, H3+ origin,
integrated phenomenology, and an independent gravity track.

## Current status

The literal theory in `upload/Another physics.pdf` is not derivable as an unconditional
first-principles theory. The core PDF concepts are valuable as intuition, but several
literal claims conflict with standard first-principles constraints:

- Stable particle mass is the Poincare Casimir `P^mu P_mu = m^2 c^2`; it cannot
  periodically disappear with an internal phase while remaining the same elementary
  particle representation.
- Massive charged particles cannot reach light speed; an electron has `v<c` for every
  finite energy. Magnetic fields are the curvature of a `U(1)` gauge connection, not a
  consequence of electrons moving exactly at `c`.
- Event horizons forbid causal escape from inside a black hole. Jet-like ejection must be
  modeled outside the horizon, for example via disk/magnetosphere dynamics.
- A time-projection explanation of flat rotation curves with finite baryonic mass requires
  `f(r)^2 ~ 1/r`; if `f=dt_obs/dtau=1/sqrt(g_tt)`, this implies `g_tt ~ r`, violating
  asymptotic flatness for an isolated finite-mass source.
- Stable negative-energy or negative-mass elementary particles violate the positive-energy
  condition of relativistic quantum theory unless reinterpreted as holes, quasiparticles,
  tachyonic instabilities, or effective media excitations.

Therefore the unconditional result is a no-go theorem for the literal PDF theory.

## Salvageable concept

The viable direction is not to prove the original document literally, but to rebuild its
usable ideas as a conditional effective theory:

1. Replace `Ei` by a covariant information-current or order-parameter sector.
2. Replace `Ed` by a scalar density functional derived from stress-energy and/or an
   information metric.
3. Keep mass as a Poincare invariant; allow only medium-dependent effective masses or
   visibility weights to vary.
4. Treat time as metric/proper-time structure, not as an arbitrary scalar rescaling.
5. Treat electromagnetism as `U(1)` curvature and gravity as metric dynamics.
6. Treat entanglement as Hilbert-space correlation with no superluminal signalling.

## Candidate first-principles framework

Build an "Energy-Information Effective Unification" (EIEU) action:

```text
S = integral d^4x sqrt(-g) [
    M_Pl^2 R/2
  - 1/4 F^A_{mu nu} F_A^{mu nu}
  + L_matter(psi, Phi, A, g)
  - 1/2 (nabla phi)^2 - V(phi)
  + lambda_1 phi T^mu_mu / M
  + lambda_2 (nabla phi)^2 T^mu_mu / M^4
  + lambda_3 phi F^A_{mu nu} F_A^{mu nu} / M
]
```

Here `phi` is the repaired `Ed` carrier. `Ei` is not a new form of mass; it is encoded in
state counting, entropy, correlations, or effective couplings derived from this action.

## Required theorem targets

- No-go theorem: prove the literal PDF claims fail under Poincare invariance, positive
  energy, gauge invariance, and asymptotically flat GR.
- Conditional theorem: prove that the EIEU action is generally covariant, gauge invariant,
  locally causal, and unitary below its EFT cutoff when the kinetic terms have healthy signs.
- Observable map: derive corrections to
  - gravitational redshift and fifth-force tests,
  - galaxy rotation/lensing consistency,
  - particle mass/width visibility shifts,
  - atomic spectroscopy and equivalence-principle constraints.

## Verification plan

1. Algebraic checks:
   - massive-particle speed bound,
   - flat-curve time-projection asymptotic conflict,
   - positive-energy stability bound.
2. Numerical smoke tests:
   - compute `beta=v/c` for finite-energy electrons;
   - compute required `g_tt` for `f^2~1/r`;
   - show that flat rotation via pure time projection violates asymptotic flatness.
3. Model-building tests:
   - implement the EIEU weak-field limit;
   - compare rotation curve and lensing predictions together;
   - reject any parameter point that fits velocities but fails lensing/redshift bounds.

## Definition of done

The original PDF is closed as a literal theory: refuted.

The research program can continue only as a new conditional EFT/GUT-inspired framework
with explicit action, symmetries, conservation laws, cutoff, and falsifiable observables.

## GUT-from-PSLT audit update

Last updated: 2026-05-05

User request: derive a grand-unification theory from first principles, starting from PSLT
and Another Physics concepts, with unconditional proof/refutation and numerical checks.

### Current theorem status

The unconditional result is again a no-go for a literal derivation:

- PSLT, as written in `upload/main 3.pdf`, explicitly claims an EFT-level conditional
  closed chain, not a full action-level theorem proving the Standard Model family count.
- Another Physics, as written in `upload/Another physics.pdf`, contains useful intuitions
  (`Ei`, `Ed`, spectral visibility, time-density language) but its literal claims conflict
  with Poincare invariance, positive energy, gauge invariance, event-horizon causality,
  and asymptotically flat gravity.
- A true GUT must at minimum specify a compact gauge group, matter representations,
  anomaly cancellation, symmetry breaking, fermion masses, neutrino sector, proton-decay
  operators, gravity interface, and low-energy matching. Neither PSLT nor Another Physics
  alone supplies these as unconditional consequences.

Therefore the strict theorem is:

```text
No local, unitary, Lorentz-invariant, positive-energy quantum field theory can be
unconditionally derived from the literal PSLT+Another-Physics manuscripts as a unique
GUT unless extra action-level axioms are added.
```

### Salvage route: Spectral-Layer GUT EFT

The viable creative direction is a conditional framework:

1. Use PSLT only for a spectral-layer selection functional
   `P_N proportional to B_N g_N (1 - exp(-Gamma_N t_coh))`.
2. Use Another Physics only as a covariant information-density sector:
   `Ed -> phi` and `Ei -> conserved/state-counting information current`.
3. Choose a real GUT gauge group, preferably `SO(10)` for one-generation anomaly-free
   `16` representations and a natural right-handed neutrino.
4. Let PSLT explain why exactly three low-lying chiral layer copies are occupied, while
   the GUT explains gauge charges inside each copy.
5. Couple the information field only through gauge-invariant operators, never by making
   particle rest mass periodically disappear.

Candidate action:

```text
S = int d^4x sqrt(-g) [
    M_Pl^2 R/2
  - 1/4 Tr F_{mu nu} F^{mu nu}
  + sum_N psi_Nbar i gamma^mu D_mu psi_N
  + |D H|^2 - V_GUT(H, Sigma, phi)
  - 1/2 (partial phi)^2 - V_phi(phi)
  + sum_N y_N(phi) psi_N psi_N H
  + L_PSLT[g_N(phi), Gamma_N(phi,D,eta), B_N(phi)]
  + higher-dimensional operators / Lambda
]
```

The central conditional claim to test:

```text
SO(10) fixes anomaly-free gauge unification per occupied layer.
PSLT fixes the number of occupied layers.
Another-Physics/Ed becomes the scalar/information control variable for the occupancy
and visibility functions.
```

### Next verification steps

1. Prove anomaly cancellation for one `SO(10)` spinor `16`.
2. Prove that three copies remain anomaly free.
3. Prove PSLT occupancy is normalizable and gives a finite `R3`.
4. Numerically scan a simple PSLT weight model and show when `R3 > 0.9`.
5. State what would falsify the model:
   - no stable first-three-layer region,
   - proton decay above/below experimental consistency once operators are specified,
   - gauge coupling unification failure after threshold assumptions are fixed,
   - fifth-force or equivalence-principle violation from `phi`.

## Novel element set: topological spectral-layer GUT

Last updated: 2026-05-05

To make the PSLT-to-GUT path less phenomenological, add a topological protection layer:

1. **Topological generation index.** Put the internal spectral layer problem on a compact
   two-center deformation of `CP^1` and twist the internal Dirac/Dolbeault operator by
   the line bundle `O(2)`. Riemann-Roch gives
   `dim H^0(CP^1,O(2)) - dim H^1(CP^1,O(2)) = 3`, and positivity gives `H^1=0`.
   This protects three chiral zero modes under smooth two-center deformations.
2. **PSLT as visibility/gap dynamics, not the source of chirality.** PSLT's
   `W_N = B_N g_N (1-exp(-Gamma_N t))` suppresses higher visible layers and sets
   the occupancy of excited modes. The generation count is topological; the finite
   fourth-layer visibility is dynamical and falsifiable.
3. **Another-Physics `Ed` as a dilaton/information modulus.** Replace time-density
   literalism by a scalar `phi` that controls gauge kinetic functions and spectral geometry:
   `f_G(phi) Tr F^2`, `Omega(x;phi,D,eta)`, and PSLT parameters.
4. **Gauge unification from a critical information point.** At the critical phase-locked
   point `phi=phi_*`, impose `f_1(phi_*)=f_2(phi_*)=f_3(phi_*)`; away from it, threshold
   corrections are calculable as derivatives of `f_a(phi)`.
5. **Mass hierarchy as overlap integrals.** Yukawa matrices become
   `Y_ij = y0 int_X s_i(x) s_j(x) h(x;phi)`, where `s_i` are the three protected
   holomorphic sections of `O(2)`. Moving the two centers changes these overlaps
   exponentially, giving a geometric route to flavor hierarchy.

Verification added in this pass:

- Riemann-Roch/monomial count: `O(2)` on `CP^1` has exactly 3 holomorphic sections.
- SM anomaly sums for one `SO(10)`-compatible generation cancel exactly.
- PSLT smoke scan has broad parameter regions with balanced `P1,P2,P3` and small `P4`.
- One-loop gauge running shows non-SUSY SM does not exactly unify, while supersymmetric
  beta functions are much closer; threshold/dilaton corrections are therefore mandatory
  rather than optional.

## Paper-grade GUT development plan

Last updated: 2026-05-06 20:11 CST

Goal: turn the conditional `Spin(10) + topological spectral-layer + PSLT visibility`
framework into a paper-level theory. The next stage must stop being only a conceptual
proposal and become a chain of derivations with falsifiable numerical checks.

Recommended execution order:

1. **Breaking chain and hypercharge theorem.**
   Use the Pati-Salam route as the primary chain:
   `Spin(10) -> SU(4)_C x SU(2)_L x SU(2)_R -> SU(3)_C x SU(2)_L x U(1)_Y`,
   with
   `Y = T_{3R} + (B-L)/2`.
   This is preferred over the direct `SU(5) x U(1)_chi` chain because it keeps
   `B-L`, the right-handed neutrino, seesaw physics, and dangerous baryon-number
   operators visible at every intermediate step.

   Required derivation:
   `16 -> (4,2,1) + (bar 4,1,2)`, then decompose `4 -> (3,1/3)+(1,-1)`
   and `bar 4 -> (bar 3,-1/3)+(1,+1)` to recover exactly
   `Q, u^c, d^c, L, e^c, nu^c` with Standard Model hypercharges.

   Numerical/algebraic verification:
   write a table-driven checker for all states and verify charge assignments,
   dimensions, and anomaly sums.

2. **Yukawa texture from protected sections.**
   Use the three protected `O(2)` sections on `CP^1` as family wavefunctions.
   In a normalized basis, define
   `Y_ij^(a) = lambda_a int_X s_i(x) s_j(x) h_a(x;phi) dmu_phi(x)`,
   where `a = u,d,e,nu`, and `h_a` are Higgs/localization profiles controlled by the
   information modulus `phi`.

   First tractable toy model:
   approximate the normalized section basis by Bernstein-type functions on `[0,1]`,
   for example `s_0=(1-x)^2`, `s_1=sqrt(2)x(1-x)`, `s_2=x^2`, and use one or two
   Gaussian Higgs centers. The singular values of the overlap matrix become the
   mass hierarchy.

   Required verification:
   scan center position, width, and profile mixing; record whether the model can
   naturally produce hierarchical singular values without fine tuning. A paper-grade
   criterion is stability under small deformations of the centers and widths.

3. **Neutrino seesaw sector.**
   Because `Spin(10)` contains `nu^c` inside each `16`, add a `126_H` or equivalent
   `B-L` breaking operator to generate
   `M_R = y_R v_R`.
   The low-energy light-neutrino matrix is
   `m_nu = -m_D^T M_R^{-1} m_D`.

   Required derivation:
   show which representation or effective operator gives the Majorana mass while
   preserving the breaking chain. Then prove that the same topological family basis
   used for charged Yukawas also gives the neutrino Dirac texture.

   Numerical verification:
   infer the required right-handed neutrino scale from
   `M_R ~ m_D^2 / m_nu`. For example, if `m_D ~ 100 GeV` and `m_nu ~ 0.05 eV`,
   then `M_R ~ 2 x 10^14 GeV`. Scan whether this scale is compatible with the
   intermediate `B-L` breaking scale from the chosen chain.

4. **Proton-decay operators.**
   Separate unavoidable dimension-6 gauge-boson operators from model-dependent
   dimension-5 colored-Higgs operators.

   Gauge-boson operator template:
   `O_6 ~ (g_G^2/M_X^2) (q q q l)`,
   with rough lifetime scaling
   `tau_p ~ M_X^4 / (alpha_G^2 m_p^5)`.

   Model-dependent dangerous operators:
   if a supersymmetric or light-colored-triplet completion is used, include
   dimension-5 structures such as `QQQL/M_T` and `u^c u^c d^c e^c/M_T`.
   The theory must either suppress these by symmetry/localization or explicitly
   show that the triplet threshold is high enough.

   Required verification:
   from the same running and threshold fit that determines `M_G`, compute the
   dimension-6 lifetime estimate and flag whether the model is excluded, marginal,
   or viable after experimental comparison. Then scan the colored-triplet scale
   needed to suppress dimension-5 decay if that sector is present.

5. **Threshold corrections and matching equations.**
   Use one-loop matching as the first paper-grade threshold layer:
   `alpha_i^{-1}(M_Z) = alpha_G^{-1} + (b_i/2pi) log(M_G/M_Z) + Delta_i`,
   with
   `Delta_i = (1/2pi) sum_r b_i^r log(M_G/M_r) + delta_i^phi`.
   Here `delta_i^phi` is the PSLT/Another-Physics contribution through gauge kinetic
   functions `f_i(phi)`.

   Required derivation:
   solve only two independent differences,
   `alpha_1^{-1}-alpha_2^{-1}` and `alpha_2^{-1}-alpha_3^{-1}`, because the common
   shift is absorbed into `alpha_G`. Then express the required threshold vector
   as constraints on heavy multiplet mass splittings and `phi` derivatives.

   Numerical verification:
   compute the required `Delta_i-Delta_j` for the chosen chain; compare them to
   natural threshold sizes `O((1/2pi) log(M_G/M_r))`. If the required correction
   needs extreme mass ratios, the chain is disfavored.

6. **Paper falsifiability table.**
   Each section must end with a failure criterion:
   - breaking chain fails if hypercharges or anomalies do not match exactly;
   - Yukawa texture fails if hierarchy needs unstable fine tuning;
   - seesaw fails if `M_R` is incompatible with the `B-L` threshold;
   - proton decay fails if unavoidable operators are too large;
   - threshold corrections fail if unification requires unnatural splittings;
   - PSLT layer dynamics fails if three-family dominance is not robust.

Immediate next task:

Start with item 1. Build the complete Pati-Salam decomposition table for one `16`,
prove the hypercharge formula state by state, and implement a small algebraic checker.
Only after this succeeds should we fit Yukawa textures, because the texture labels
must correspond to the correctly embedded Standard Model fields.

## Item 1 result: Pati-Salam breaking chain verified

Last updated: 2026-05-05 21:33 CST

Script:
`code/verify_pati_salam_spin10.py`

Outputs:

- `output/pati_salam/pati_salam_report.md`
- `output/pati_salam/pati_salam_decomposition.csv`
- `output/pati_salam/pati_salam_components.csv`
- `output/pati_salam/pati_salam_verification.json`

Verified branching:

```text
Spin(10) 16 -> (4,2,1) + (bar4,1,2)
SU(4)_C -> SU(3)_C x U(1)_{B-L}
SU(2)_R x U(1)_{B-L} -> U(1)_Y
Y = T3R + (B-L)/2
```

Recovered Standard Model left-handed Weyl fields:

```text
Q    : (3,2)_{+1/6}
L    : (1,2)_{-1/2}
u^c  : (bar3,1)_{-2/3}
d^c  : (bar3,1)_{+1/3}
nu^c : (1,1)_0
e^c  : (1,1)_{+1}
```

Exact verification results:

- total left-handed Weyl dimension is `16`;
- all state-by-state hypercharges satisfy `Y = T3R + (B-L)/2`;
- `SU(4)^3` Pati-Salam anomaly cancels between `(4,2,1)` and `(bar4,1,2)`;
- both `SU(2)_L` and `SU(2)_R` have four doublets, so the Witten global anomaly is absent;
- Standard Model anomaly sums are exactly zero:
  `SU(3)^3`, `SU(3)^2-U(1)_Y`, `SU(2)^2-U(1)_Y`, `U(1)_Y^3`, and gravitational-`U(1)_Y`.

Nontrivial elements extracted for the paper:

1. **Hypercharge uniqueness lemma.**
   If `Y = a T3R + b(B-L)/2`, then the observed charges of `Q` and `u^c` force
   `a=b=1`. The Pati-Salam embedding therefore fixes the hypercharge direction
   rather than leaving it as a tunable phenomenological choice.
2. **Threshold-ready normalization.**
   On the full `16`,
   `Tr(T3L^2)=2`, `Tr(Y^2)=10/3`, hence
   `k_Y = Tr(Y^2)/Tr(T3L^2)=5/3`.
   This gives the GUT-normalized coupling `alpha_1=(5/3)alpha_Y`, which must be used
   in the threshold-correction section.
3. **Orthogonal broken Abelian direction.**
   The combination
   `X_PS = 2T3R - 3(B-L)/2`
   satisfies `Tr(Y X_PS)=0`. This gives a clean basis for the heavy neutral gauge
   boson and for later threshold corrections controlled by the `Ed -> phi` modulus.
4. **Layer-factorization check.**
   Since one `16` is anomaly free, any PSLT/topological layer multiplicity that gives
   complete `16` copies preserves anomaly cancellation automatically. Therefore PSLT
   may control the number and visibility of families, but it must not split incomplete
   chiral fragments below the GUT threshold unless a new anomaly-canceling mechanism
   is supplied.

Conclusion for item 1:

The Pati-Salam chain is internally consistent and is now the recommended breaking
chain for the paper. The next item should be the Yukawa texture module, using the
verified field labels above and the `O(2)` family basis.

## Item 2 result: CP1 O(2) Yukawa texture verified as a hierarchy mechanism

Last updated: 2026-05-05 21:40 CST

Script:
`code/scan_cp1_o2_yukawa.py`

Outputs:

- `output/yukawa_o2/cp1_o2_yukawa_report.md`
- `output/yukawa_o2/cp1_o2_yukawa_candidates.csv`
- `output/yukawa_o2/cp1_o2_yukawa_scan.json`

### Mathematical construction

Use the topological family space

```text
H^0(CP1,O(2)) = span{s_0,s_1,s_2}
```

with normalized wavefunctions under the Fubini-Study measure
`dmu_FS = sin(theta)dtheta dphi/(4pi)`:

```text
psi_0 = sqrt(3) cos^2(theta/2)
psi_1 = sqrt(6) exp(i phi) sin(theta/2) cos(theta/2)
psi_2 = sqrt(3) exp(2 i phi) sin^2(theta/2)
```

The exact normalization follows from

```text
int_CP1 z^m bar{z}^n (1+|z|^2)^(-2) dmu_FS = delta_mn m!(2-m)!/3!
```

for `m,n=0,1,2`, hence the coefficients `sqrt(3)`, `sqrt(6)`, `sqrt(3)`.

For each sector
`a in {u,d,e,nu_D}`, define a symmetric Spin(10)-type Yukawa matrix

```text
Y_ij^(a) = lambda_a int_CP1 psi_i(theta,phi) psi_j(theta,phi)
           h_a(theta,phi;phi_Ed) dmu_FS.
```

The first toy Higgs kernel is a PSLT/Ed two-center profile:

```text
h_a = K_1 + A exp(i chi) K_2
      + eps exp(i chi_eps) + q exp(i chi_q) P_2(cos theta),
K_A = exp[kappa_A (n dot n_A - 1)].
```

Interpretation:

- `K_1,K_2` are two phase-locked localization centers on the internal `CP1`;
- `A exp(i chi)` is a relative Berry/Ed phase and amplitude;
- `eps` is an isotropic leakage channel;
- `q P_2(cos theta)` is the leading curvature/quadrupole deformation;
- different `Spin(10)` Higgs sectors correspond to different kernels `h_u,h_d,h_e,h_nu`.

### Nontrivial elements for the paper

1. **Holomorphic moment-matrix principle.**
   Yukawa matrices are not inserted as arbitrary `3x3` matrices; they are degree-two
   holomorphic moment matrices of a scalar kernel on `CP1`.
2. **Rank staircase mechanism.**
   In the point-localized limit, one center gives
   `Y_ij proportional psi_i(x_0) psi_j(x_0)`, hence rank one. Two centers give rank
   at most two. The smallest singular value is generated by finite width plus
   curvature/leakage deformation. This naturally mirrors third, second, first
   generation ordering.
3. **Shared family topology with sector misalignment.**
   All sectors use the same protected `O(2)` family basis, while different Higgs
   kernels produce different symmetric textures. This gives a controlled origin for
   flavor hierarchy and later CKM/PMNS mixing.
4. **CP source from internal two-center phase.**
   The relative phase between two kernels makes `Y` complex symmetric. A later
   `120_H` antisymmetric overlap can be added if CKM/PMNS fitting demands it, but
   it is not needed for the first hierarchy existence test.

### Numerical verification

The scan first imports the item-1 field table and confirms that
`Q,u^c,d^c,L,e^c,nu^c` exist. It then performs exact quadrature on a
`54 x 108 = 5832` point grid. The orthonormality error of the `O(2)` basis is

```text
max |int psi_i^* psi_j dmu - delta_ij| = 1.998e-15.
```

Using `9000` random kernels per sector and stability tests under small geometric
perturbations, representative normalized singular values `[small, mid, large]` are:

```text
up              target [1.0e-5, 7.0e-3, 1]  found [1.233e-5, 6.888e-3, 1]
down            target [1.0e-3, 2.0e-2, 1]  found [9.307e-4, 1.892e-2, 1]
charged lepton  target [3.0e-4, 6.0e-2, 1]  found [2.897e-4, 6.385e-2, 1]
neutrino Dirac  target [1.0e-2, 2.0e-1, 1]  found [9.782e-3, 1.832e-1, 1]
```

Perturbation stability, measured as log10 interquartile width of the small and
middle singular ratios:

```text
up              (0.071, 0.075)
down            (0.058, 0.039)
charged lepton  (0.045, 0.075)
neutrino Dirac  (0.053, 0.023)
```

These widths are well below one order of magnitude, so the examples are not
single-point needle tunings.

Rank-staircase checks:

```text
up:
  single center [1.018e-8, 1.726e-4, 1]
  two centers   [1.205e-5, 6.859e-3, 1]
  full kernel   [1.233e-5, 6.888e-3, 1]

down:
  single center [1.396e-5, 5.022e-3, 1]
  two centers   [1.024e-4, 1.376e-2, 1]
  full kernel   [9.307e-4, 1.892e-2, 1]

charged lepton:
  single center [2.085e-8, 2.578e-4, 1]
  two centers   [2.278e-4, 6.387e-2, 1]
  full kernel   [2.897e-4, 6.385e-2, 1]
```

Conclusion for item 2:

The `CP1/O(2)` spectral-layer family basis can generate realistic-order hierarchical
Yukawa singular values through geometric two-center overlap kernels. This is not yet
a full flavor fit: the next flavor task is to fit CKM/PMNS mixing and decide whether
an antisymmetric `120_H` contribution is needed. For the main roadmap, item 2 is
sufficiently verified to proceed to item 3, the neutrino seesaw sector.

## Item 3 result: type-I seesaw reconstructed and geometrized

Last updated: 2026-05-05 21:46 CST

Script:
`code/verify_seesaw_item3.py`

Outputs:

- `output/seesaw/seesaw_item3_report.md`
- `output/seesaw/seesaw_reconstruction.json`
- `output/seesaw/majorana_veronese_kernel.csv`
- `output/seesaw/majorana_trace_lift_kernel.csv`

### Representation-theoretic derivation

From item 1, the field `nu^c` lies in the `Spin(10)` spinor `16`, specifically in
`(bar4,1,2)` after Pati-Salam branching. Its `B-L` charge is `+1`, so the bilinear
`nu^c_i nu^c_j` carries `B-L=+2`. Therefore a Majorana mass requires a `B-L=-2`
order parameter. In ordinary `Spin(10)` language this is supplied by a
`bar{126}_H` channel, or by the effective operator

```text
(16_i 16_j bar{16}_H bar{16}_H)/Lambda.
```

The neutral-fermion mass matrix is

```text
M_N = [ 0      m_D ]
      [ m_D^T  M_R ].
```

For `||m_D M_R^{-1}|| << 1`, block diagonalization by Schur complement gives

```text
m_light = -m_D M_R^{-1} m_D^T + O(m_D^4/M_R^3).
```

Conversely, for nonsingular `m_D` and `m_light`, the required Majorana matrix is
uniquely

```text
M_R = -m_D^T m_light^{-1} m_D.
```

This inverse-seesaw reconstruction was used with the item-2 `nu_D` texture and the
item-2 charged-lepton left rotation.

### Nontrivial elements for the paper

1. **Schur-complement theorem for the `CP1/O(2)` family basis.**
   The same protected three-family basis used for Dirac textures also supports the
   Majorana sector. The light-neutrino matrix is the Schur complement of the heavy
   `B-L=2` block.
2. **Inverse Majorana reconstruction.**
   Once a benchmark `m_light` is chosen, `M_R` is not arbitrary; it is fixed by
   `M_R = -m_D^T m_light^{-1} m_D`. This gives an immediate falsifiability test:
   the reconstructed `M_R` must be realizable by the allowed internal geometry and
   must have a plausible intermediate/GUT scale.
3. **Scalar Veronese no-go.**
   A pure scalar `CP1/O(2)` Majorana kernel cannot represent a generic complex
   symmetric `M_R`, because
   `psi_1^2 = 2 psi_0 psi_2`. Thus scalar moment matrices obey
   `(M_scalar)_11 = 2(M_scalar)_02`. The reconstructed `M_R` violates this relation.
4. **Majorana trace-lift channel.**
   The missing component is the spin-0 part in
   `Sym^2 H^0(O(2)) = spin-2 plus spin-0`. Add the Majorana-only contact/curvature
   matrix

   ```text
   C_0 = [[0,0,1],[0,-1,0],[1,0,0]]
   ```

   and represent

   ```text
   M_R/M_scale = sum_{a=1}^5 w_a v(x_a)v(x_a)^T + zeta C_0,
   v(x) = (psi_0(x),psi_1(x),psi_2(x)).
   ```

   This is a concrete new theoretical element: Dirac Yukawas can remain scalar
   moment matrices, while the `B-L=2` Majorana sector requires a curvature/contact
   trace-lift.

### Numerical verification

No web lookup was used. The benchmark was an approximate normal-ordering target:

```text
m1 = 1.0e-3 eV
Delta m21^2 = 7.42e-5 eV^2
Delta m31^2 = 2.517e-3 eV^2
sin^2(theta12,theta13,theta23) = (0.3040,0.0222,0.5730)
m_D largest singular value = 100 GeV
```

The item-2 `nu_D` singular ratios were

```text
[1, 0.1832365, 0.0097818].
```

Reconstructed light spectrum and PMNS angles after seesaw:

```text
m1,m2,m3 = (1.000000e-03, 8.671793e-03, 5.017968e-02) eV
sin^2(theta12,theta13,theta23) = (0.304000,0.022200,0.573000)
```

Heavy Majorana Takagi masses:

```text
M1,M2,M3 = (2.599776e10, 9.144789e13, 3.105386e15) GeV
```

Seesaw expansion parameter and residuals:

```text
||Theta||_2 = ||m_D M_R^-1||_2 = 4.393070e-11
seesaw matrix residual = 6.162603e-13
light mass residual = 5.818406e-13
```

Geometric kernel tests:

```text
pure scalar Veronese residual = 4.869104e-02
trace-lift residual = 2.627736e-16
trace-lift basis condition = 8.655981
```

Conclusion for item 3:

The item-2 `nu_D` texture can be connected to a mathematically consistent type-I
seesaw. The reconstructed heavy scale is plausible for a GUT/intermediate
`B-L` sector, and the trace-lift construction gives an exact `CP1/O(2)` geometric
realization of the required `M_R`. The result is still a reconstruction rather than
a prediction; the next stricter neutrino test is to restrict `M_R` to a small
number of PSLT/Ed centers and scan whether the same mass/mixing target remains
reachable without inverse-fitting. For the main roadmap, item 3 is verified enough
to proceed to item 4, proton-decay operators.

## Item 4 result: proton-decay operators separated and bounded

Last updated: 2026-05-05 21:53 CST

Scripts and reports:

- `code/verify_proton_decay_item4.py`
- `output/proton_decay/proton_decay_item4_report.md`
- `output/proton_decay/proton_decay_verification.json`
- `output/proton_decay/dimension6_gauge_lifetimes.csv`
- `output/proton_decay/dimension5_triplet_lifetimes.csv`

TeX draft:

- `paper/gut_framework.tex`
- `paper/gut_framework.pdf`

The TeX draft now records items 1 through 4 in one coherent manuscript skeleton,
so later threshold-correction work can extend the same file without losing the
previous derivations.

### Operator ledger

The two core baryon-violating four-fermion structures are

```text
O_QQQL = epsilon_{abc} (Q^a Q^b)(Q^c L),
O_UUDE = epsilon_{abc} (u^{c,a} u^{c,b})(d^{c,c} e^c),
```

with appropriate Lorentz and `SU(2)_L` contractions. The exact bookkeeping check gives:

```text
O_QQQL: Y=0, B=+1, L=+1, B-L=0, dim=6
O_UUDE: Y=0, B=-1, L=-1, B-L=0, dim=6
```

Thus the dangerous proton-decay operators preserve `B-L`. They are independent
from the item-3 `B-L=2` Majorana trace-lift, which generates neutrino mass but
does not itself force proton decay.

### Dimension-6 gauge exchange

For a heavy gauge boson `X`,

```text
L_eff = - g_G^2 J_X^dagger J_X / M_X^2 + O(M_X^-4),
C6 ~ g_G^2 / M_X^2.
```

The estimate used

```text
Gamma(p -> e+ pi0) ~= K |C6|^2,
K = m_p beta_H^2 (1+D+F)^2 A_R^2 / (64 pi f_pi^2)
  = 1.180182e-03 GeV^5.
```

Representative lifetimes:

```text
alpha_G^-1=24, M_X=1.0e15 GeV -> tau=6.446e31 yr
alpha_G^-1=24, M_X=3.0e15 GeV -> tau=5.222e33 yr
alpha_G^-1=24, M_X=1.0e16 GeV -> tau=6.446e35 yr
alpha_G^-1=24, M_X=2.0e16 GeV -> tau=1.031e37 yr
alpha_G^-1=40, M_X=3.0e15 GeV -> tau=1.450e34 yr
```

For the replaceable benchmark `tau > 1e34 yr`, the required masses are:

```text
alpha_G^-1=24: M_X > 3.529e15 GeV
alpha_G^-1=30: M_X > 3.157e15 GeV
alpha_G^-1=40: M_X > 2.734e15 GeV
```

This is the hard constraint for item 5: threshold corrections cannot lower the
broken gauge-boson mass below this window without reviving dimension-6 decay.

### Dimension-5 colored-triplet operators

In supersymmetric or holomorphic completions with color triplets,

```text
W5 = (C_L/M_T) QQQL + (C_R/M_T) u^c e^c u^c d^c,
C6_dressed ~= (alpha_2/4pi)(m_wino/m_sfermion^2)(S_T y_a y_b/M_T).
```

Here `S_T` is the new proposed `CP1/O(2)` triplet geometric filter:

```text
S_T^{ijkl} =
int psi_i psi_j psi_k psi_l h_T dmu
/ sqrt(int |psi_i psi_j psi_k psi_l|^2 dmu int |h_T|^2 dmu).
```

This filter is the item-4 nontrivial element: doublet kernels may generate
observed Yukawas while the colored-triplet kernel is displaced in the internal
geometry, suppressing first/third generation feed-through.

Using `M_T=1e16 GeV`, `m_wino=1e3 GeV`, `m_sfermion=1e5 GeV`, and the item-2
singular values:

```text
first-generation staircase: yprod=1.652e-10, S_T=1      -> tau=6.388e41 yr
second-generation leakage:  yprod=1.876e-06, S_T=1      -> tau=4.954e33 yr
third-gen unsuppressed:     yprod=1.440e-02, S_T=1      -> tau=8.412e25 yr
third-gen filtered:         yprod=1.440e-02, S_T=1e-5   -> tau=8.412e35 yr
```

For the same benchmark, unsuppressed third-generation feed-through requires

```text
S_T <= 9.172e-5      for 100 TeV sfermions,
S_T <= 9.172e-7      for 10 TeV sfermions.
```

Conclusion for item 4:

Dimension-6 proton decay is controlled by the heavy gauge threshold `M_X` and
cannot be removed by Yukawa geometry. Dimension-5 proton decay is model-dependent:
it is absent if there are no dangerous light triplets, and otherwise requires
either heavy superpartners or a strong `CP1/O(2)` triplet geometric filter. Item 4
is verified enough to proceed to item 5, threshold corrections, where unification
must be solved under the proton lower bound on `M_X`.

## Item 5 result: threshold corrections with proton-safe matching

Last updated: 2026-05-05 21:59 CST

Script and outputs:

- `code/scan_thresholds_item5.py`
- `output/thresholds/threshold_item5_report.md`
- `output/thresholds/threshold_summary.json`
- `output/thresholds/threshold_scan.csv`
- updated `paper/gut_framework.tex`
- updated `paper/gut_framework.pdf`

### Matching theorem

Use the one-loop convention

```text
alpha_i^-1(MZ) = alpha_G^-1 + b_i/(2pi) log(M_G/MZ) + Delta_i.
```

Only threshold differences are observable at this order. Fix the common
unobservable shift by

```text
sum_i Delta_i = 0.
```

For a fixed `M_G`, define

```text
u_i(M_G) = alpha_i^-1(MZ) - b_i/(2pi) log(M_G/MZ).
```

Then the required threshold vector is uniquely

```text
alpha_G^-1 = (u_1+u_2+u_3)/3,
Delta_i = u_i - alpha_G^-1.
```

This turns threshold matching into a two-dimensional vector problem in the
`Delta` difference plane.

### Proton-safe threshold cone

From item 4,

```text
M_X >= M_X^min(alpha_G)
```

where `M_X^min` is fixed by the benchmark `tau(p -> e+ pi0) > 1e34 yr`.
For every threshold point define

```text
rho_X^min = max(1, M_X^min(alpha_G)/M_G).
```

If `rho_X^min >> 1`, then the gauge boson responsible for dimension-6 proton
decay must be far above the nominal matching scale. Such a point may still be
mathematically matchable, but it is not a natural single-scale GUT threshold.
This is the item-5 nontrivial element: unification points must live inside the
proton-safe cone, not merely solve the gauge-coupling equations.

### Numerical inputs

No web lookup was used. Local benchmark values:

```text
alpha_em^-1(MZ) = 127.955
sin^2 theta_W(MZ) = 0.23122
alpha_s(MZ) = 0.1184
alpha_1 = (5/3) alpha_Y
alpha_i^-1(MZ) = (59.021547, 29.585755, 8.445946)
```

### SM one-loop baseline

Beta coefficients:

```text
b_SM = (41/10, -19/6, -7).
```

Pairwise crossings without thresholds:

```text
M12 = 1.031714e13 GeV
M23 = 1.019243e17 GeV
M13 = 2.472388e14 GeV
```

Best point with `M_X=M_G` and proton safety:

```text
M_G = 2.660725e15 GeV
alpha_G^-1 = 42.329763
Delta = (-3.539718, +2.881948, +0.657770)
||Delta||_2 = 4.611712
M_X^min = 2.657381e15 GeV
rho_X^min = 1
```

An illustrative threshold fit using only scalar fragments
`H_C=(3,1,-1/3)`, `Sigma_3=(1,3,0)`, `Sigma_8=(8,1,0)` exactly solves the
linear equations but requires

```text
max |log(M_G/M_r)| = 333.6105.
```

This is physically absurd. Therefore the purely SM one-loop branch is disfavored
unless a concrete intermediate spectrum or a controlled `E_d` gauge-kinetic
threshold supplies the large missing difference vector.

### MSSM-like one-loop baseline

Beta coefficients:

```text
b_MSSM = (33/5, 1, -3).
```

Pairwise crossings:

```text
M12 = 2.010611e16 GeV
M23 = 2.405823e16 GeV
M13 = 2.166712e16 GeV
```

Best proton-safe point:

```text
M_G = 2.150305e16 GeV
alpha_G^-1 = 24.274890
Delta = (-0.016084, +0.043783, -0.027698)
||Delta||_2 = 0.054248
M_X^min = 3.509119e15 GeV
rho_X^min = 1
```

The same illustrative scalar-fragment fit needs only

```text
max |log(M_G/M_r)| = 1.5159,
```

corresponding to masses within a factor `exp(1.5159) ~= 4.55` of `M_G`.
This is a natural threshold scale.

### Novel elements and constraints

1. **Complete-multiplet null direction.**
   Heavy complete GUT multiplets move only the common `alpha_G^-1`; they cannot
   repair relative unification. Only split multiplets or gauge-kinetic moduli
   affect the `Delta` plane.
2. **Proton-safe cone.**
   The scan rejects fake solutions that improve unification only by implicitly
   lowering `M_X` into a proton-decay-dangerous region.
3. **`E_d` gauge-kinetic threshold vector.**
   A controlled modulus contribution can be written
   `f_i(E_d)=f_G+eta_i E_d+...`, giving
   `delta_i^Ed ~= -4pi eta_i E_d`, with `sum_i delta_i^Ed=0`.
   This is allowed only after the heavy spectrum is fixed; it must not be used
   as an unconstrained arbitrary fit vector.

Conclusion for item 5:

The MSSM-like/supersymmetric-threshold branch is viable at one loop and proton
safe. The purely SM one-loop branch requires unnaturally large threshold
differences after imposing the proton bound. The paper-level framework should
therefore proceed with a supersymmetric or SUSY-threshold-inspired unification
branch, while treating the non-SUSY branch as disfavored unless a concrete
intermediate spectrum is supplied.

## Paper Skeleton and Two-Loop Heavy-Spectrum Fit - 2026-05-05

### Paper skeleton status

The current TeX draft has been promoted into a formal paper skeleton:

```text
paper/gut_framework.tex
paper/gut_framework.pdf
paper/refs.bib
```

Structural additions:

1. theorem/proposition/lemma/corollary/definition/assumption/remark environments;
2. a logical-flow TikZ figure for the Spin(10)-to-threshold chain;
3. booktabs tables for Pati-Salam fields, Yukawa singular-value ratios, and the
   two-loop heavy spectrum;
4. BibTeX references for Pati-Salam, early Spin(10), seesaw, and two-loop RGE
   foundations;
5. hidden PDF links and cleaned cross-references.

Verification:

```text
bibtex gut_framework
pdflatex -interaction=nonstopmode -halt-on-error gut_framework.tex
pdflatex -interaction=nonstopmode -halt-on-error gut_framework.tex
```

The latest compile gives a 10-page A4 PDF with no unresolved citations,
undefined references, overfull boxes, or underfull boxes.  Visual pages were
rendered with `pdftoppm` under `tmp/pdfs/gut_framework_visual/`.

### Two-loop RGE fit

The new script

```text
code/two_loop_spectrum_fit.py
```

implements the current gauge-only two-loop refinement:

```text
MZ -> MSUSY: SM two-loop gauge beta functions
MSUSY -> MG: MSSM two-loop gauge beta functions
MSUSY = 1.000e3 GeV
```

The heavy threshold basis used in the complete non-singlet spectrum fit is

```text
H_C + Hbar_C : (2/5, 0, 1)
Sigma_3     : (0, 2, 0)
Sigma_8     : (0, 0, 3)
Delta_i = sum_r b_i^(r) log(MG/Mr)/(2 pi).
```

Best point:

```text
MG = 1.386756e16 GeV
alpha_G^-1 = 25.091863
alpha_i^-1(MG) = (25.096168, 25.036442, 25.180897)
log(MG/M_HC) = +0.067609
log(MG/M_Sigma3) = -0.174110
log(MG/M_Sigma8) = +0.163935
residual_l2 = 6.404746e-15
max_abs_log = 0.174110
```

Fitted spectrum:

```text
M_HC      = 1.296098e16 GeV
M_Sigma3  = 1.650498e16 GeV
M_Sigma8  = 1.177074e16 GeV
M_X       = 1.386756e16 GeV
M_nuR1    = 2.599776e10 GeV
M_nuR2    = 9.144789e13 GeV
M_nuR3    = 3.105386e15 GeV
```

Proton constraints:

```text
M_X^min = 3.451519e15 GeV
rho_X = 1.000000
triplet_filter_required = 1.188726e-04
S_T = 1e-5 is safe
```

Interpretation:

The two-loop gauge-only fit preserves the item-5 MSSM-like branch.  All
non-singlet heavy masses lie within a factor `exp(0.174110) ~= 1.19` of `MG`,
so the threshold spectrum is natural.  The fitted gauge boson mass is well
above the dimension-6 proton lower bound, and the colored-Higgs dimension-5
constraint only requires a geometric triplet filter weaker than the item-4
target `S_T = 1e-5`.

### Next verification targets

1. Add top/bottom/tau and neutrino Yukawa terms to the two-loop gauge running,
   with a scan over `tan beta` and `MSUSY`.
2. Replace the linear heavy-threshold basis by a breaking-chain spectrum model:
   solve for masses from a minimal superpotential rather than treating
   `M_HC`, `M_Sigma3`, and `M_Sigma8` as free logarithms.
3. Propagate the fitted heavy spectrum into the dimension-5 proton operator
   calculation and rescan `S_T`, sfermion mass, and flavor leakage together.
4. Add uncertainty bands for `alpha_s(MZ)`, `sin^2 theta_W`, and the proton
   lifetime bound to turn the present benchmark into a paper-level allowed
   region.

## Yukawa Two-Loop and Breaking-Chain Spectrum Fit - 2026-05-05

### Implemented files

The next refinement is now implemented in

```text
code/scan_yukawa_superpotential_rge.py
output/yukawa_superpotential_rge/yukawa_superpotential_rge_report.md
output/yukawa_superpotential_rge/yukawa_superpotential_rge_summary.json
output/yukawa_superpotential_rge/yukawa_superpotential_rge_scan.csv
```

The paper draft was updated:

```text
paper/gut_framework.tex
paper/gut_framework.pdf
```

### Mathematical refinement

The MSSM two-loop gauge equation now includes the top, bottom, tau, and Dirac
neutrino Yukawa terms:

```text
d alpha_i/dt = b_i alpha_i^2/(2 pi)
             + alpha_i^2/(8 pi^2) [sum_j B_ij alpha_j
               - c_i^t Tr Yu^dag Yu
               - c_i^b Tr Yd^dag Yd
               - c_i^tau Tr Ye^dag Ye
               - c_i^nu Tr Ynu^dag Ynu].
```

The MSSM coefficient vectors are

```text
c^t   = (26/5, 6, 4)
c^b   = (14/5, 6, 4)
c^tau = (18/5, 2, 0)
c^nu  = (6/5, 2, 0)
```

The right-handed-neutrino Yukawa contribution is thresholded at the seesaw
masses already reconstructed in item 3.

### Breaking-chain superpotential spectrum

The heavy threshold logs are no longer treated only as independent free
parameters.  They are mapped into a constrained effective breaking-chain
superpotential:

```text
W_mass = MG lambda_T T Tbar
       + MG lambda_S [(1+2 chi) Tr Sigma_3^2
                      +(1-3 chi) Tr Sigma_8^2]/2 + ...
```

so

```text
M_HC     = lambda_T MG
M_Sigma3 = lambda_S (1+2 chi) MG
M_Sigma8 = lambda_S (1-3 chi) MG
```

Given exact threshold logs `ell_r = log(MG/M_r)`, the analytic map is

```text
kappa_3 = exp(-ell_3)
kappa_8 = exp(-ell_8)
chi = (kappa_3/kappa_8 - 1)/(2 + 3 kappa_3/kappa_8)
lambda_S = kappa_3/(1 + 2 chi)
lambda_T = exp(-ell_T)
```

This makes the threshold fit falsifiable as a superpotential spectrum: a point
can be exact but still rejected or marked tuned if the resulting couplings,
splittings, or cancellations are unacceptable.

### Numerical scan

The scan used

```text
tan beta in {2, 3, 5, 10, 20, 35, 50}
MSUSY in {1e3, 3e3, 1e4, 3e4, 1e5} GeV
MG grid from 10^15.85 to 10^16.75
```

Best proton-safe and dimension-5-safe benchmark:

```text
tan beta = 10
MSUSY = 1.000000e5 GeV
MG = 7.079458e15 GeV
alphaG^-1 = 28.967531
alpha_i^-1(MG) = (28.936255, 29.784595, 28.942088)
yt,yb,ytau,ynu at MG = (0.825810, 0.091706, 0.078759, 0.583294)
lambda_T = 1.634409
lambda_S = 0.404229
chi = -0.405036
log(MG/M_HC) = -0.491282
log(MG/M_Sigma3) = +2.566882
log(MG/M_Sigma8) = +0.110474
residual_l2 = 8.140290e-15
```

Fitted spectrum:

```text
M_HC     = 1.157073e16 GeV
M_Sigma3 = 5.435223e14 GeV
M_Sigma8 = 6.339015e15 GeV
M_X      = 7.079458e15 GeV
M_X^min  = 3.212336e15 GeV
```

Proton checks:

```text
rho_X = 1
S_T_required = 2.017847e-5
tau_dim6 = 2.358936e35 yr
tau_dim5(S_T=1e-5) = 4.071708e34 yr
```

### Interpretation

This is not a fully single-scale natural spectrum.  Across `4445` scanned RGE
points:

```text
proton-safe + dimension-5-safe + perturbative points = 89
safe points with all non-singlet masses within factor 2 of MG = 0
```

The viable point requires an intermediate adjoint-triplet threshold

```text
M_Sigma3/MG = exp(-2.566882) ~= 0.0768,
```

generated by

```text
1 + 2 chi ~= 0.1899.
```

Therefore the updated conditional claim is:

The Yukawa-refined two-loop framework remains viable under the existing proton
constraints only if the breaking-chain superpotential produces a controlled
intermediate `Sigma_3` threshold.  If the theory insists on all non-singlet
heavy states being within a factor `2` of `MG`, this scan gives a no-go under
the current assumptions.

### Next verification targets

1. Derive the `Sigma_3` intermediate threshold from an explicit Spin(10) or
   Pati-Salam breaking superpotential, rather than the effective
   `lambda_S, chi` parameterization.
2. Run an uncertainty scan over `alpha_s(MZ)`, `sin^2 theta_W`, and the proton
   lifetime benchmark to test whether the factor-2 no-go is robust.
3. Replace fixed one-loop Yukawa running by matrix-valued Yukawa RGEs using the
   actual CP1 O(2) textures, including flavor rotations in the dimension-5
   proton operator.
4. Compute whether the intermediate `Sigma_3` threshold has a direct effect on
   neutrino-sector matching or leptogenesis-scale consistency.

## Sigma3 Intermediate Threshold from an Explicit PS Filter - 2026-05-05

### Implemented files

The intermediate adjoint-triplet threshold has now been derived from an explicit
Pati-Salam-stage quadratic superpotential and verified numerically:

```text
code/derive_sigma3_threshold_superpotential.py
output/sigma3_superpotential/sigma3_superpotential_report.md
output/sigma3_superpotential/sigma3_superpotential_summary.json
```

The paper draft was updated with a new derivation:

```text
paper/gut_framework.tex
paper/gut_framework.pdf
```

### Minimal no-go

A pure Spin(10)-singlet quadratic mass

```text
W_univ = (m/2) Tr 45_Sigma^2
```

cannot split the Pati-Salam fragments `(1,3,1)` and `(15,1,1)`.  Its Hessian is
proportional to the identity on the full `45`, so by Schur's lemma it acts as
the same scalar on all Pati-Salam fragments.  Therefore the required

```text
M_Sigma3/M_Sigma8 ~= 0.0857424
```

cannot come from a universal GUT mass.  A non-singlet breaking spurion is
required.

### Explicit Pati-Salam filter superpotential

Use the Spin(10) decompositions

```text
45_Sigma -> (15,1,1) + (1,3,1) + (1,1,3) + (6,2,2)
10_H     -> (6,1,1) + (1,2,2)
```

with

```text
Sigma_L in (1,3,1)  -> Sigma3 = (1,3,0)
Sigma_C in (15,1,1) -> Sigma8 = (8,1,0) + ...
T + Tbar in 10_H    -> H_C + Hbar_C
```

The explicit quadratic superpotential is

```text
W_PS = MG lambda_T T Tbar
     + MG lambda_S/2 [
         Tr Sigma_L^2 + Tr Sigma_C^2
       + chi (2 Tr Sigma_L^2 - 3 Tr Sigma_C^2)
       ].
```

Equivalently, in a Spin(10) completion, this can descend from a schematic
operator

```text
45_Sigma 45_Sigma Theta / M_*
```

where the SM-singlet vev of `Theta` lies in a 54/210-like filter direction and
has Clebsch eigenvalues `+2` on `(1,3,1)` and `-3` on `(15,1,1)`.

The holomorphic mass Hessian in the basis `(H_C, Sigma3, Sigma8)` is

```text
M_Hessian/MG = diag(
  lambda_T,
  lambda_S (1 + 2 chi),
  lambda_S (1 - 3 chi)
).
```

### Solved parameters and numerical verification

Solving against the Yukawa-refined two-loop spectrum gives

```text
lambda_T = 1.634409492
lambda_S = 0.404228616
chi = -0.405035703
1 + 2 chi = 0.189928593
1 - 3 chi = 2.215107110
```

Then

```text
MG = 7.079458e15 GeV
M_HC     = 1.157073e16 GeV
M_Sigma3 = 5.435223e14 GeV
M_Sigma8 = 6.339015e15 GeV
max relative mass error = 4.733e-16
```

The same logs reproduce the two-loop threshold matching:

```text
alphaG^-1 = 28.967530959
threshold residual_l2 = 8.140e-15
tau_dim6 = 2.358936e35 yr
tau_dim5(S_T=1e-5) = 4.071708e34 yr
```

### Nontrivial elements

1. **Clebsch filter.**  The split is controlled by fixed group-theoretic
   eigenvalues `(+2,-3)`, not by an arbitrary independent threshold mass.
2. **Critical adjoint.**  The intermediate `Sigma3` is the near-critical mode
   of the factor `1 + 2 chi`; the exact critical limit gives a massless chiral
   adjoint and an enhanced massless-sector symmetry.
3. **Proton-friendly split.**  The filter lowers only `Sigma3`; the colored
   Higgs remains above `MG`, so the dimension-5 proton constraint remains safe
   for `S_T = 1e-5`.
4. **Falsifiable Spin(10) requirement.**  A future full 54/210 Clebsch
   calculation must reproduce the `(+2,-3)` effective filter or an equivalent
   projection.  Otherwise the current single-spurion explanation fails, and the
   factor-2 single-scale no-go from the previous scan becomes the operative
   conclusion.

### Next verification targets

1. Write the full Spin(10) invariant tensor contraction for
   `45_Sigma 45_Sigma Theta`, choosing explicitly between `54_H` and `210_H`,
   and compute the Clebsch eigenvalues rather than parameterizing them.
2. Check whether the same filter spurion introduces unwanted masses or light
   states in `(1,1,3)` or `(6,2,2)`.
3. Include the intermediate `Sigma3` explicitly in piecewise RGE running rather
   than treating it only as a threshold log at `MG`.
4. Test whether the near-critical `1 + 2 chi` condition is stable under
   plausible Planck-suppressed operators and `E_d` modulus corrections.

## Direct 45-45-54 Clebsch Tensor Test - 2026-05-05

Status: completed as a direct Spin(10)/SO(10)-index calculation and promoted
to a no-go constraint for a lone `54_H`.

### Invariant and first-principles Clebsch calculation

Take the adjoint `45` as an antisymmetric tensor `A_ij=-A_ji` and the `54` as
a symmetric traceless tensor `S_ij=S_ji`, `Tr S=0`.  The unique quadratic
invariant used for the direct test is

```text
W_54 = (eta/2) S_ij A_ik A_jk.
```

For the Pati-Salam preserving direction

```text
S = diag(-2,-2,-2,-2,-2,-2, 3,3,3,3),
```

the Hessian eigenvalue on a plane generator `A_ab` is exactly `s_a+s_b`.
Therefore the decomposition under `SO(6)xSO(4) ~= SU(4)_C x SU(2)_L x SU(2)_R`
gives

```text
(15,1,1):             multiplicity 15, raw Clebsch -4, normalized -4/3
(6,2,2):              multiplicity 24, raw Clebsch +1, normalized +1/3
(1,3,1)+(1,1,3):      multiplicity  6, raw Clebsch +6, normalized +2
```

This proves that a single `54_H` cannot reproduce the previous effective
`(+2,-3)` filter and cannot split `Sigma_L=(1,3,1)` from
`Sigma_R=(1,1,3)`.

### Numerical threshold check

Fitting only the target `Sigma3/Sigma8` masses with the direct `54_H`
Clebsches gives

```text
lambda_54 = 0.567955638
chi_54    = -0.432411471
M_SigmaR  = 5.435223e14 GeV
M_(6,2,2) = 3.441269e15 GeV
```

The target `Sigma3` and `Sigma8` masses are matched, but the literal single-54
Hessian also leaves `Sigma_R` degenerate with `Sigma_L` and leaves a moderately
light `(6,2,2)` fragment.  Keeping these fragments in the one-loop threshold
matching changes the residual from

```text
base residual_l2             = 8.140e-15
literal 54 extra residual_l2 = 4.493821e-01
```

so the lone `54_H` completion is rejected.

### Artifacts

```text
code/compute_54_clebsch.py
output/clebsch_54/clebsch_54_report.md
output/clebsch_54/clebsch_54_summary.json
paper/gut_framework.tex
paper/gut_framework.pdf
```

### Next verification target

Move to a direct `210_H` four-form contraction, or to a controlled `54_H+210_H`
linear combination/lifting sector.  The next test must compute the exact
Clebsch eigenvalues on `(1,3,1)`, `(1,1,3)`, `(15,1,1)`, and `(6,2,2)` and then
rerun the threshold/proton-decay scan with all non-decoupled fragments included.

## Direct 45-45-210 Clebsch and Projector-Lift Test - 2026-05-06

Status: completed as a direct SO(10) four-form contraction.  The result fixes
the `Sigma_L/Sigma_R` chirality problem, but exact matching still requires a
controlled lifting/projector sector for `(6,2,2)`.

### Direct 210_H invariant

Represent `210_H` by an antisymmetric four-form `Phi_ijkl`.  The invariant is

```text
W_210 = (zeta/8) Phi_ijkl A_ij A_kl.
```

For the Pati-Salam preserving D-parity direction

```text
Phi_{7,8,9,10} = +1
```

on the weak SO(4) block, using one-based SO(10) labels, the induced operator
on adjoint two-forms is the SO(4) Hodge star.  The full 45-by-45 matrix has
eigenvalue multiplicities

```text
-1: 3
 0: 39
+1: 3
```

Thus, after orientation choice,

```text
D_210(Sigma_L=(1,3,1)) = +1
D_210(Sigma_R=(1,1,3)) = -1
D_210(Sigma8)          =  0
D_210(X=(6,2,2))       =  0
```

This is the missing nontrivial element: unlike a lone `54_H`, the `210_H`
four-form distinguishes the two weak adjoints while preserving
Pati-Salam gauge symmetry.

### 54_H + 210_H spectrum

Use the normalized linear mass operator

```text
kappa_r = mu + a54 F_54(r) + b210 D_210(r)
F_54 = (2, 2, -4/3, 1/3)
D_210 = (+1, -1, 0, 0)
```

on `(Sigma_L, Sigma_R, Sigma8, X_622)`.  Fixing the verified
`Sigma_L/Sigma8` masses and placing `Sigma_R` at `MG` gives

```text
mu   = 0.752600723
a54  = -0.107106719
b210 = -0.461612714

kappa_Sigma3 = 0.076774572
kappa_Sigma8 = 0.895409681
kappa_SigmaR = 1.000000000
kappa_X_622  = 0.716898484
```

The near-critical triplet is preserved by cancellation
`mu + 2 a54 + b210 = 0.076774572`.

### Spectral-projector lift

The remaining light `(6,2,2)` fragment is selected by the polynomial projector

```text
P_X = -(9/25)(F_54 - 2)(F_54 + 4/3)
```

which equals one on `F_54=1/3` and zero on `F_54=2,-4/3`.  Adding

```text
Delta W_X = MG delta_X A P_X A
delta_X = 0.283101516
```

raises `(6,2,2)` to `MG` without changing `Sigma_L`, `Sigma_R`, or `Sigma8`.
The companion projector

```text
P_R = (D_210^2 - D_210)/2
```

is available if a nearby branch needs a direct `Sigma_R` lift.

### Numerical verification

After the projector lift:

```text
MG        = 7.079458e15 GeV
M_Sigma3  = 5.435223e14 GeV
M_Sigma8  = 6.339015e15 GeV
M_SigmaR  = 7.079458e15 GeV
M_X_622   = 7.079458e15 GeV

extra residual after projector lift = 0.000e+00
base threshold residual             = 8.140e-15
tau_dim6                            = 2.358936e35 yr
tau_dim5(S_T=1e-5)                  = 4.071708e34 yr
```

For comparison, the best linear `54_H+210_H` point without the projector lift
still leaves extra-threshold residual `6.281028e-02`.  Therefore the
projector/lifting sector is required for exact matching.

### Artifacts

```text
code/compute_210_lifting.py
output/clebsch_210/clebsch_210_lifting_report.md
output/clebsch_210/clebsch_210_lifting_summary.json
paper/gut_framework.tex
paper/gut_framework.pdf
```

### Next verification target

Realize the spectral projectors through a renormalizable Spin(10) Higgs
superpotential, for example by introducing explicit heavy mediator multiplets
whose tree-level elimination generates the `P_X` and optional `P_R` operators.
Then rerun the two-loop RGE/proton scan with the resulting physical spectrum
instead of the effective projector masses.

## Renormalizable 45-Mediator Projector Realization - 2026-05-06

Status: completed as an explicit tree-level UV realization of the `P_X`
projector using only mass terms and cubic Spin(10)-invariant couplings.  The
remaining issue is not the existence of the projector, but the small heavy
mediator threshold it induces when `M_med` is finite.

### Superpotential

Introduce two heavy adjoint chiral multiplets `B_45` and `C_45` and write

```text
W/MG = 1/2 A K0 A
     + R B C
     + eta A (F54 - 2) B
     + eta A (F54 + 4/3) C

K0 = mu + a54 F54 + b210 D210
```

where `A=45_Sigma` and `R=M_med/MG`.  The shifted factors are ordinary
bilinear masses plus renormalizable `45-45-54` cubic terms after the `54_H`
vev is inserted.

Solving the mediator F-terms gives the Schur complement

```text
K_eff = K0 - (2 eta^2/R)(F54 - 2)(F54 + 4/3)
      = K0 + [50 eta^2/(9R)] P_X.
```

Therefore the effective `(6,2,2)` projector is generated by a renormalizable
Spin(10) mediator sector rather than assumed by hand.

### Finite mediator benchmark

The full physical mass matrix in a Clebsch sector `(f,d)` is

```text
M/MG = [[mu + a54 f + b210 d, eta(f-2), eta(f+4/3)],
        [eta(f-2),             0,        R],
        [eta(f+4/3),           R,        0]]
```

Solving the exact 3-by-3 eigenvalues at `R=50` gives

```text
mu   = 0.761049382
a54  = -0.108308983
b210 = -0.466795262
eta  = 1.589022391
Schur delta_X = 0.280554684
light fit residual_l2 = 3.980e-14
```

Light eigenvalues:

```text
Sigma_L      kappa = 0.076774572  M = 5.435223e14 GeV
Sigma_R      kappa = 1.000000000  M = 7.079458e15 GeV
Sigma8_block kappa = 0.895409681  M = 6.339015e15 GeV
X_622        kappa = 1.000000000  M = 7.079458e15 GeV
```

The heavy mediator eigenvalues are clustered near `50 MG ~= 3.54e17 GeV`.
Using complete `45` block beta vectors for these two heavy eigenstates gives

```text
projected heavy-threshold residual_l2 = 1.287043e-03
projected vector = [1.1998788e-04, 8.4413082e-04, -9.6411870e-04]
```

Decoupling scan:

```text
R=5    eta=0.474805  residual=1.367372e-02
R=10   eta=0.695423  residual=6.568905e-03
R=20   eta=0.997528  residual=3.238114e-03
R=50   eta=1.589022  residual=1.287043e-03
R=100  eta=2.252401  residual=6.424120e-04
```

This is a controlled UV completion: increasing `R` suppresses the
non-universal heavy threshold, while the couplings remain perturbative through
the displayed range.

### Artifacts

```text
code/construct_uv_projector_mediator.py
output/uv_projector_mediator/uv_projector_mediator_report.md
output/uv_projector_mediator/uv_projector_mediator_summary.json
paper/gut_framework.tex
paper/gut_framework.pdf
```

### Next verification target

Rerun the two-loop gauge/Yukawa/proton fit with the finite mediator threshold
vector included.  In parallel, replace the current simplified `Sigma8_block`
treatment by a complete Goldstone/lifting assignment for the full `(15,1,1)`
block so that the light octet threshold is no longer standing in for a whole
Pati-Salam multiplet.

## Finite Mediator Threshold RGE and `(15,1,1)` Assignment - 2026-05-06

Status: completed for the fixed `R=50` mediator benchmark.  The finite
45-mediator threshold vector has been inserted into the cached two-loop
gauge/Yukawa/proton scan, and the simplified `Sigma8_block` has been replaced
by an explicit `(15,1,1)` Goldstone/lifting assignment.

### Matching theorem now used

The heavy matching equation is

```text
alpha_i^-1(MG) = alpha_G^-1 + Delta_med_i
               + sum_r b_i^r log(MG/M_r)/(2 pi),
r = H_C, Sigma3, Sigma8_octet.
```

Only the traceless projection changes the fitted mass logs:

```text
P (alpha^-1(MG) - Delta_med) = P B ell / (2 pi).
```

For the `R=50` UV mediator completion,

```text
Delta_med = (-9.971399911, -9.970675768, -9.972484018)
P Delta_med = (+1.199878759e-04, +8.441308213e-04, -9.641186972e-04)
||P Delta_med||_2 = 1.287043e-03
```

The large finite threshold is mostly a universal shift of `alphaG_inv`; the
non-universal part is small but has now been included explicitly.

### Historical best post-mediator scan point before the corrected component card

The numbers in this subsection are retained only as provenance for the older
finite-mediator scan.  The current corrected component-Hessian card is the
R=200 result recorded below under
`verify_spin10_component_hessian.py`.

```text
tan beta = 10.00
MSUSY = 1.000000e+05 GeV
MG = 7.079458e+15 GeV
alphaG^-1 = 38.938877
lambda_T = 1.633034289
lambda_S = 0.403573619
chi = -0.404680988
logs = (-0.490439811, +2.564775172, +0.112576116)
residual_l2_after_mediator = 6.153e-15
```

Physical comparison:

```text
M_HC:       1.157073e16 -> 1.156100e16 GeV
M_Sigma3:   5.435223e14 -> 5.446685e14 GeV
M_Sigma8:   6.339015e15 -> 6.325703e15 GeV
tau_dim6:   2.358936e35 -> 4.262457e35 yr
tau_dim5:   4.071708e34 -> 4.064859e34 yr  (S_T=1e-5)
```

Scan count:

```text
Total cached two-loop/Yukawa points = 4445
Proton-safe + dimension-5-safe + perturbative points = 89
Safe single-scale factor-2 points = 0
```

Conclusion: the viable branch survives the finite mediator threshold, but it is
still an intermediate-`Sigma3` branch rather than a single-scale branch.

### Complete `(15,1,1)` assignment

```text
(15,1,1) -> (8,1,0) + (3,1,2/3) + (bar3,1,-2/3) + (1,1,0)
```

Assignments:

```text
(8,1,0):
  physical light octet Sigma8
  b = (0,0,3)
  log(MG/M) = 0.599340563 in the current R=200 component card

(3,1,2/3) + (bar3,1,-2/3):
  SU(4)_C-breaking Goldstone pair, eaten or lifted at MG
  b = (8/5,0,1)
  log(MG/M) = 0

(1,1,0):
  radial singlet at M_Sigma8/2 in the current component card
  b = (0,0,0)
  log(MG/M) = 1.292488, but one-loop SM gauge threshold is zero
```

If the colored triplet pair is incorrectly left at `M_Sigma8`, it contributes
a projected threshold norm `1.090376e-01` in the current R=200 component card, far larger than the finite mediator
non-universal residual.  Therefore the Goldstone/lifting assignment is a
consistency condition, not just notation.

### Artifacts

```text
code/scan_mediator_threshold_rge.py
output/mediator_threshold_rge/mediator_threshold_rge_report.md
output/mediator_threshold_rge/mediator_threshold_rge_summary.json
output/mediator_threshold_rge/mediator_threshold_rge_scan.csv
paper/gut_framework.tex
paper/gut_framework.pdf
```

### Next verification target

Promote the fixed `R=50` benchmark into a full superpotential-spectrum fit:
scan `R`, the Goldstone-sector masses, and the dimension-five dressing/filter
parameters simultaneously.  The next numerical target is to preserve the
post-mediator two-loop fit while minimizing the required `Sigma3` criticality
and keeping the colored Goldstone pair at `MG`.

### Heartbeat continuation - 2026-05-06 01:44 CST

Task status: incomplete.  The fixed `R=50` mediator benchmark is verified, but
the paper-level theory still needs a genuine spectrum fit in which `R`,
Goldstone/lifting masses, and dimension-five dressing parameters are varied
together rather than held fixed.

Current obstacle:

```text
The UV projector sector has been shown to exist at one benchmark point.
It has not yet been converted into a continuous, constrained superpotential
fit with proton-decay and threshold constraints imposed simultaneously.
```

Next nontrivial idea:

```text
Schur-fixed mediator decoupling theorem.

Hold delta_X = 50 eta^2/(9 R) fixed so that integrating out the two 45
mediators preserves the light projector eigenvalue.  Then eta scales as
sqrt(R), the light spectrum is stationary to leading Schur order, and the
non-universal heavy threshold should decay approximately as 1/R because the
leading heavy states form almost-complete 45 blocks whose universal threshold
is absorbed into alpha_G^-1.
```

Numerical check from the existing UV mediator scan:

```text
R       eta          eta/sqrt(R)   ||P Delta_med||   R ||P Delta_med||
5       0.474805474  0.212339463   1.367372e-02     6.836860e-02
10      0.695422832  0.219912009   6.568905e-03     6.568905e-02
20      0.997527783  0.223053993   3.238114e-03     6.476228e-02
50      1.589022391  0.224721702   1.287043e-03     6.435213e-02
100     2.252401149  0.225240115   6.424120e-04     6.424120e-02
```

Interpretation: `eta/sqrt(R)` approaches a constant and
`R ||P Delta_med||` approaches `6.4e-2`, giving a clean numerical signature of
the expected `1/R` decoupling.  This makes the finite mediator threshold a
controlled deformation rather than a new arbitrary threshold vector.

Verification plan for the next active step:

```text
1. Generalize code/scan_mediator_threshold_rge.py so Delta_med is generated
   for each R from the full 3-by-3 mediator mass matrices rather than read
   only from the R=50 JSON benchmark.
2. For each R, rerun the cached two-loop RGE/proton scan and record the best
   viable point, alpha_G shift, M_Sigma3 criticality, tau_dim6, and tau_dim5.
3. Add Goldstone-sector mass variables and require the colored
   (3,1,2/3)+(bar3,1,-2/3) pair to remain at MG within a chosen tolerance.
4. Only after the R-window survives these checks, promote the result into
   paper/gut_framework.tex as a proposition/table.
```

### Heartbeat continuation - 2026-05-06 02:17 CST

Status: partially completed.  The `R`-window part of the previous verification
plan has now been implemented as a dedicated scan, and the result has been
promoted into the TeX draft.  The broader theory is still incomplete because
Goldstone-sector masses and dimension-five dressing/filter parameters are not
yet scanned simultaneously.

New artifact:

```text
code/scan_mediator_r_window.py
output/mediator_r_window/mediator_r_window_report.md
output/mediator_r_window/mediator_r_window_summary.json
output/mediator_r_window/mediator_r_window_scan.csv
paper/gut_framework.tex
```

Mathematical statement tested:

```text
Schur-fixed mediator decoupling:
delta_X = 50 eta^2/(9R) fixed  =>  eta ~ sqrt(R),
and the non-universal heavy threshold obeys ||P Delta_med|| = O(1/R).
```

Numerical result:

```text
fit over R >= 20:
log ||P Delta_med|| = -2.727977 - 1.003607 log R
expected slope = -1

R      eta/sqrt(R)   ||P Delta_med||   R ||P Delta_med||   safe points
20     0.223053993   3.238114e-03     6.476228e-02        90
50     0.224721702   1.287043e-03     6.435213e-02        89
100    0.225240115   6.424120e-04     6.424120e-02        89
200    0.225492161   3.209536e-04     6.419072e-02        89
```

Best decoupled benchmark in the displayed window:

```text
R = 200
eta = 3.188940720
MG = 7.079458e15 GeV
alphaG^-1 = 42.461991
M_Sigma3 = 5.438076e14 GeV
M_Sigma8 = 6.335690e15 GeV
tau_dim6 = 5.068669e35 yr
tau_dim5(S_T=1e-5) = 4.069999e34 yr
safe cached two-loop points = 89
safe single-scale factor-2 points = 0
```

Interpretation: the finite mediator threshold is now shown to be a controlled
decoupling deformation, not an arbitrary threshold dial.  Increasing `R`
suppresses the non-universal threshold while leaving the intermediate-`Sigma3`
branch intact.

Remaining obstacle:

```text
The colored Goldstone/lifting sector is assigned consistently at MG, but its
renormalizable superpotential masses are not yet included as variables in the
same scan as R and the dimension-five proton-decay dressing/filter parameters.
```

Next attempted nontrivial idea:

```text
Goldstone-locking constrained scan.

Introduce a tolerance epsilon_G for the colored
(3,1,2/3)+(bar3,1,-2/3) pair:
|log(MG/M_Goldstone)| <= epsilon_G.
Then scan (R, epsilon_G, S_T) and require simultaneously:
  1. exact projected gauge matching,
  2. tau_dim6 and tau_dim5 above targets,
  3. ||P Delta_med|| below a chosen tolerance,
  4. no accidental colored-pair threshold larger than the mediator residual.
```

Next verification plan:

```text
1. Extend the R-window script with epsilon_G and S_T grids.
2. Add the colored-pair threshold vector (8/5,0,1) log(MG/M_Goldstone)/(2pi)
   before solving the H_C/Sigma3/Sigma8 logs.
3. Determine the largest allowed epsilon_G as a function of R and S_T.
4. Promote the result to TeX only if a nonempty allowed region remains.
```

### Heartbeat continuation - 2026-05-06 04:50 CST

Status: partially completed.  The Goldstone-locking and dimension-five filter
scan has now been implemented and promoted into the TeX draft.  The theory is
still incomplete because the locking relation is currently imposed as a
constraint; it has not yet been derived from an explicit renormalizable
Pati-Salam breaking superpotential.

New artifact:

```text
code/scan_goldstone_locking.py
output/goldstone_locking/goldstone_locking_report.md
output/goldstone_locking/goldstone_locking_summary.json
output/goldstone_locking/goldstone_locking_scan.csv
paper/gut_framework.tex
paper/gut_framework.pdf
```

Mathematical statement tested:

```text
Delta_G = (8/5,0,1) epsilon_G/(2 pi)
epsilon_G = log(MG/M_Goldstone)
locking condition: ||P Delta_G||_2 <= ||P Delta_med(R)||_2
```

The unit conversion is

```text
||P Delta_G||_2 = 1.819292536e-01 |epsilon_G|.
```

Numerical result at `S_T=1e-5`:

```text
R      max |epsilon_G|   safe points   tau_dim5 [yr]
20     1.779875e-02     91            4.038471e34
50     7.074413e-03     90            4.058474e34
100    3.531109e-03     90            4.065098e34
200    1.764167e-03     89            4.068404e34
```

Additional scan result:

```text
S_T = 1e-4 has no safe locked point on the tested grid.
S_T = 3e-5, 1e-5, 3e-6, and 1e-6 all admit locked points.
No safe single-scale factor-2 point appears.
```

Interpretation: stronger mediator decoupling forces stronger Goldstone
locking.  Since `||P Delta_med|| ~ 1/R`, the allowed Goldstone displacement
also scales approximately as `|epsilon_G|max ~ 1/R`.  At `R=200`, the colored
pair must remain within about `0.18%` of `MG`.

Remaining obstacle:

```text
The scan proves a quantitative Goldstone-locking requirement, but the
renormalizable superpotential that enforces
|log(MG/M_Goldstone)| <= epsilon_G,max has not been constructed.
```

Next attempted nontrivial idea:

```text
Goldstone-locking mass theorem.

Construct a Pati-Salam breaking sector with adjoint/singlet mediator fields
whose F-flatness equations make the colored (3,1,2/3)+(bar3,1,-2/3)
directions exact Goldstone modes at the gauge-breaking scale, while assigning
the octet a controlled non-Goldstone mass.  The target is to derive
M_Goldstone/MG = 1 + O(Delta_med) rather than impose it by hand.
```

Next verification plan:

```text
1. Write the minimal PS-breaking superpotential for SU(4)_C -> SU(3)_C x U(1).
2. Compute the Hessian in the (15,1,1) sector and identify exact eaten modes.
3. Add lifting fields for the radial singlet without shifting the colored
   Goldstone eigenvalue beyond epsilon_G,max.
4. Feed the derived masses back into code/scan_goldstone_locking.py and verify
   the locked region survives without imposing epsilon_G by hand.
```

## External Review Triage - 2026-05-06

Status: accepted as a major-revision roadmap update.  The external review is
mostly correct.  The manuscript should be repositioned as a conditional
Spin(10) EFT model-building note, not as an unconditional derivation of a
unique GUT from PSLT/Another Physics.

### P0: two-loop Yukawa normalization audit

The review's most serious technical objection is valid.  The paper currently
prints

```text
d alpha_i/dt = b_i alpha_i^2/(2 pi)
             + alpha_i^2/(8 pi^2)
               [sum_j B_ij alpha_j - c_i^a Tr(Y_a^dag Y_a)].
```

The code currently does the same in
`code/scan_yukawa_superpotential_rge.py`: `yukawa_drag` is built from ordinary
Yukawa squares such as `yt*yt`, not from `alpha_y = y^2/(4 pi)`.

If `Y` denotes ordinary Yukawa matrices, the alpha-form equation should be

```text
d alpha_i/dt = b_i alpha_i^2/(2 pi)
             + alpha_i^2/(8 pi^2)
               [sum_j B_ij alpha_j - c_i^a Tr(Y_a^dag Y_a)/(4 pi)].
```

Action items:

```text
1. Decide and document the convention: ordinary Yukawa y or alpha_y=y^2/(4pi).
2. Patch code/scan_yukawa_superpotential_rge.py and dependent mediator scans.
3. Rerun all two-loop/Yukawa/proton/mediator/Goldstone scans.
4. Update paper/gut_framework.tex tables and conclusions.
5. Treat current post-two-loop benchmark numbers as provisional until this is done.
```

Heartbeat audit result:

```text
artifact:
  code/audit_yukawa_4pi_normalization.py
  output/yukawa_4pi_audit/yukawa_4pi_audit_report.md
  output/yukawa_4pi_audit/yukawa_4pi_audit_summary.json
  output/yukawa_4pi_audit/yukawa_4pi_corrected_scan.csv

corrected convention:
  two-loop alpha_i equation uses Tr(Y^dag Y)/(4 pi)
```

The corrected scan does not kill the branch, but it moves the best spectrum:

```text
quantity                      original              4pi-corrected
MG                            7.079458e15 GeV       7.079458e15 GeV
alphaG^-1                     28.967531             27.867260
M_HC                          1.157073e16 GeV       9.445264e15 GeV
M_Sigma3                      5.435223e14 GeV       9.204404e14 GeV
M_Sigma8                      6.339015e15 GeV       3.891045e15 GeV
tau_dim6                      2.358936e35 yr        2.183141e35 yr
tau_dim5(S_T=1e-5)            4.071708e34 yr        2.913416e34 yr
safe points                   89                    146
safe factor-2 single-scale    0                     0
```

Conclusion: the intermediate-`Sigma3` qualitative branch survives this audit,
but every downstream table based on the old cached Yukawa scan is provisional.
The next concrete step is to regenerate finite mediator, R-window, and
Goldstone-locking scans from the corrected cache rather than from
`output/yukawa_superpotential_rge/yukawa_superpotential_rge_scan.csv`.

Heartbeat downstream replay result:

```text
artifact:
  code/scan_corrected_downstream.py
  output/corrected_downstream/corrected_downstream_report.md
  output/corrected_downstream/corrected_downstream_summary.json
  output/corrected_downstream/corrected_R_window_scan.csv
  output/corrected_downstream/corrected_goldstone_locking_scan.csv
```

Corrected fixed `R=50` mediator result:

```text
safe points = 146
safe factor-2 single-scale points = 0
alphaG^-1 = 37.838606
M_Sigma3 = 9.223815e14 GeV
M_Sigma8 = 3.882874e15 GeV
tau_dim6 = 4.024977e35 yr
tau_dim5(S_T=1e-5) = 2.908515e34 yr
```

Corrected `R`-window result:

```text
fit over R >= 20:
log ||P Delta_med|| = -2.727977 - 1.003607 log R

R      ||P Delta_med||   safe points   alphaG^-1   M_Sigma3 [GeV]   tau_dim6 [yr]
20     3.238114e-03     148           35.518694   9.253640e14      3.546559e35
50     1.287043e-03     146           37.838606   9.223815e14      4.024977e35
100    6.424120e-04     146           39.599014   9.214078e14      4.408206e35
200    3.209536e-04     146           41.361720   9.209235e14      4.809394e35
```

Corrected Goldstone-locking result at `S_T=1e-5`:

```text
R      max |epsilon_G|   safe points   tau_dim5 [yr]
20     1.779875e-02     151           2.889634e34
50     7.074413e-03     148           2.903946e34
100    3.531109e-03     148           2.908686e34
200    1.764167e-03     146           2.911052e34
```

Conclusion: the corrected-cache downstream replay keeps the intermediate
`Sigma3` branch alive and preserves the `1/R` mediator decoupling and
Goldstone-locking structure.  The old provisional downstream numbers should be
replaced by the corrected table above in the paper.  The next P0 item is now
the stronger proton-decay target/channel update and the explicit
PS-breaking superpotential derivation of Goldstone locking.

### P0: update proton-decay targets and channels

The local code and paper still use the benchmark `tau > 1e34 yr`.  The review
claims the modern `p -> e+ pi0` limit is `2.4e34 yr`, implying

```text
M_X_min(new) = (2.4)^(1/4) M_X_min(old) = 1.2457 M_X_min(old).
```

This external number must be verified with current experimental references
before finalizing, but the roadmap should adopt the stronger-bound workflow.

Heartbeat progress, 2026-05-06:

Added a no-web, channel-bound replay script:

```text
code/scan_proton_channel_bounds.py
output/proton_channel_bounds/proton_channel_bounds_report.md
output/proton_channel_bounds/proton_channel_bounds_summary.json
output/proton_channel_bounds/proton_channel_bound_replay.csv
output/proton_channel_bounds/proton_mx_bound_scaling.csv
```

Mathematical scaling used:

```text
Gamma_6 = K r_ch (g_G^2/M_X^2)^2,
M_X^min = [K r_ch g_G^4 tau_bound sec/yr / hbar]^(1/4).

tau_5(S_T) = tau_5(S0) (S0/S_T)^2 / r_ch,
S_T^max = S0 sqrt[tau_5(S0)/(r_ch tau_bound)].
```

For the review-supplied local input `tau(p -> e+ pi0) > 2.4e34 yr`,
the dimension-6 mass bound scales by

```text
(2.4)^(1/4) = 1.2446659546.
```

Numerically:

```text
alphaG^-1=24: M_X^min 3.529158e15 -> 4.392623e15 GeV
alphaG^-1=30: M_X^min 3.156575e15 -> 3.928881e15 GeV
alphaG^-1=40: M_X^min 2.733674e15 -> 3.402511e15 GeV
```

Corrected downstream benchmark checks:

```text
fixed R=50:
  tau_d6 = 4.024977e35 yr, margin over 2.4e34 = 16.771
  tau_d5(S_T=1e-5) = 2.908515e34 yr
  S_T^max for tau_5 > 1e34      = 1.705437e-5
  S_T^max for tau_5 > 2.4e34    = 1.100855e-5
  S_T^max for future tau_5>1e35 = 5.393065e-6

R=200:
  tau_d6 = 4.809394e35 yr, margin over 2.4e34 = 20.039
  tau_d5(S_T=1e-5) = 2.912193e34 yr
  S_T^max for tau_5 > 2.4e34 = 1.101551e-5
```

Interpretation: the corrected branch is comfortably dimension-6 safe under
the stronger `e+ pi0` local input.  The fragile constraint is dimension five:
`S_T=1e-5` barely passes a `2.4e34 yr` stress target, while a future
`1e35 yr` target would force a stronger triplet filter near `5.4e-6`.
The numerical workflow is now in place, but the actual channel limits
(`p -> mu+ pi0`, `p -> K+ nu_bar`, `p -> K0 mu+`) still need verified
experimental references before final-paper use.

Action items:

```text
1. Replace hard-coded TAU_TARGET_YEARS=1e34 in the older scans by the new
   channel-bound input table.
2. Verify and cite p -> e+ pi0, p -> mu+ pi0, p -> K+ nu_bar, p -> K0 mu+
   limits, then update the local channel-bound table.
3. Redo proton-safe cone, M_X lower bounds, and all threshold scans using the
   verified table rather than placeholder/stress targets.
4. Add hadronic matrix element and dressing uncertainties.
```

### P0: derive Goldstone locking from a superpotential

The review is correct that the current Goldstone-locking condition is imposed
as a scan constraint:

```text
||P Delta_G||_2 <= ||P Delta_med(R)||_2.
```

The scan is useful, but it is not yet a full Spin(10)/Pati-Salam model.

Heartbeat progress, 2026-05-06:

Constructed the SU(4)_C Pati-Salam-stage adjoint superpotential

```text
W_C = (m_C/2) Tr Sigma_C^2 + (lambda_C/3) Tr Sigma_C^3,
Sigma_0 = v diag(1,1,1,-3),  v = m_C/(2 lambda_C).
```

New artifacts:

```text
code/derive_ps_goldstone_locking.py
output/ps_goldstone_locking/ps_goldstone_locking_report.md
output/ps_goldstone_locking/ps_goldstone_locking_summary.json
```

The projected F-term on the traceless adjoint is

```text
F_C = m_C Sigma_C
    + lambda_C [Sigma_C^2 - (Tr Sigma_C^2)/4 I_4].
```

At the above vacuum, the F-flat equations reduce to
`m_C - 2 lambda_C v = 0`, so

```text
SU(4)_C -> SU(3)_C x U(1)_{B-L}.
```

Linearizing,

```text
delta F_C(X) = m_C X + lambda_C(
    Sigma_0 X + X Sigma_0 - 1/2 Tr(Sigma_0 X) I_4
).
```

Explicit matrix-basis Hessian check:

```text
sector             multiplicity    Hessian eigenvalue/m_C    residual
octet              8               2                         0
goldstone_3        3               0                         0
goldstone_3bar     3               0                         0
singlet            1              -1                         0
```

Thus the colored `(3,1,2/3)+(bar3,1,-2/3)` pair is an exact chiral Goldstone
multiplet for the broken SU(4)_C generators and is absorbed into the massive
vector multiplets.  It has no independent chiral threshold log:

```text
epsilon_G = log(MG/M_Goldstone) = 0,
Delta_G = 0.
```

Corrected-cache numerical lock:

```text
fixed R=50:
  M_octet = 3.882874e15 GeV
  M_singlet = 1.941437e15 GeV
  epsilon_G derived/max = 0 / 7.074413e-3

R=200:
  M_octet = 3.889004e15 GeV
  M_singlet = 1.944502e15 GeV
  epsilon_G derived/max = 0 / 1.764167e-3
```

Interpretation: the PS-stage SU(4)_C Goldstone lock is now derived rather than
imposed.  The remaining caveat is embedding the cubic PS effective sector into
the final full Spin(10) `54_H/210_H/16_H` breaking superpotential, or stating
explicitly that this is the renormalizable Pati-Salam EFT below the first
Spin(10)-breaking step.

Heartbeat progress, 2026-05-06, second pass:

Added a Spin(10) cubic embedding audit:

```text
code/audit_spin10_cubic_embedding.py
output/spin10_cubic_embedding/spin10_cubic_embedding_report.md
output/spin10_cubic_embedding/spin10_cubic_embedding_summary.json
```

Mathematical result:

```text
For a Spin(10) adjoint represented by a real antisymmetric matrix A,
A^T=-A implies

Tr A^3 = Tr[(A^3)^T] = Tr[(A^T)^3] = Tr[-A^3] = -Tr A^3,

so Tr A^3 = 0.
```

Equivalently, the primitive invariant degrees of `D5=so(10)` are

```text
2, 4, 5, 6, 8,
```

so there is no one-field symmetric cubic invariant for `45^3`.  The
antisymmetric `f_abc Phi^a Phi^b Phi^c` also vanishes for one commuting chiral
superfield.

Numerical audit:

```text
SO(10): 200 random antisymmetric 10x10 matrices
  max |Tr A^3| = 1.954e-14
  mean |Tr A^3| = 4.614e-15

SU(4)_C breaking direction H=diag(1,1,1,-3):
  Tr H = 0
  Tr H^2 = 12
  Tr H^3 = -24
  normalized Tr H^3 = -0.577350
```

Interpretation: the PS-stage Goldstone lock is valid, but the PS cubic is not
the restriction of a primitive one-field Spin(10) `45^3` invariant.  The next
full-Spin(10) target is now precise: compute an explicit `210_H^3` or
`210`-mediated contraction that matches onto the `(15,1,1)` SU(4)_C cubic, or
state the term as a renormalizable Pati-Salam EFT interaction after the first
Spin(10)-breaking step.

Follow-up result:

Implemented the explicit `210_H^3` matching calculation:

```text
code/compute_210_cubic_matching.py
output/210_cubic_matching/210_cubic_matching_report.md
output/210_cubic_matching/210_cubic_matching_summary.json
```

Represent the `210_H` as a four-form `Phi in Lambda^4 R^10` and let it act on
adjoint two-forms by

```text
(D_Phi)_[ij],[kl] = Phi_ijkl.
```

Then

```text
I3(Phi) = Tr_{Lambda^2 R^10}(D_Phi^3)
```

is a Spin(10)-invariant cubic contraction, i.e. a renormalizable `210_H^3`
superpotential term.

Restrict to the color-adjoint branch

```text
Lambda^4 R^6_C ~= Lambda^2 R^6_C ~= (15,1,1),
Phi = *_6 A.
```

For canonical

```text
A = a e12 + b e34 + c e56,
Pf(A) = a b c,
```

the direct contraction gives

```text
I3(*_6 A) = 6 Pf(A).
```

Checks:

```text
(a,b,c)=(1,1,1):       Pf=1,  I3=6,   I3/Pf=6
(a,b,c)=(2,-0.5,3):    Pf=-3, I3=-18, I3/Pf=6
(a,b,c)=(4,1,-2):      Pf=-8, I3=-48, I3/Pf=6

200 random color two-forms:
  mean I3/Pf = 6
  std  I3/Pf = 8.298e-15
```

Normalized local superpotential:

```text
W_loc = 1/2 ||A||^2 - I3(*_6 A)/6.
```

At `A0=e12+e34+e56`, numerical Hessian:

```text
gradient norm = 9.615e-13
eigenvalue clusters = (-1)^1, 0^6, 2^8
max deviation = 1.215e-8
```

Interpretation: the full Spin(10) tensor route exists at the cubic-invariant
level.  The previous PS EFT cubic can be obtained from `210_H^3` restricted to
the `(15,1,1)` branch.  The remaining hard problem is now full multi-field
vacuum alignment: combine this `210_H^3` branch with the existing
`54_H/210_H` projector, finite `45` mediators, Yukawa/flavor sector, and
threshold spectrum without reintroducing unwanted light fragments.

Action items:

```text
1. DONE at PS stage: build explicit SU(4)_C adjoint superpotential.
2. DONE at PS stage: compute the full 15 Hessian and identify 8+3+3bar+1.
3. DONE at PS stage: prove the colored pair is exactly eaten, so Delta_G=0.
4. DONE/no-go: a primitive one-field Spin(10) 45^3 source does not exist.
5. DONE: explicit 210_H^3 invariant matches to the PS cubic on (15,1,1).
6. PARTIAL/DONE at block-operator level: solve the self-consistent
   F54/D210/P_X/I3(210) vacuum-alignment mass matrix, including finite
   mediator thresholds and corrected two-loop/proton replay.  Remaining:
   promote this block-operator alignment to the full component-level
   54_H+210_H+mediator scalar/superpotential vacuum problem.
7. NEXT: decide whether the radial singlet mass M_1=M_Sigma8/2 needs a
   threshold uncertainty entry, even though it is SM neutral at one loop.
```

Follow-up result, 2026-05-06:

Implemented the requested block-operator vacuum-alignment solver:

```text
code/solve_spin10_vacuum_alignment.py
output/spin10_vacuum_alignment/spin10_vacuum_alignment_report.md
output/spin10_vacuum_alignment/spin10_vacuum_alignment_summary.json
output/spin10_vacuum_alignment/spin10_vacuum_alignment_replay.csv
output/spin10_vacuum_alignment/benchmark_R50.json
output/spin10_vacuum_alignment/benchmark_R200.json
```

Mathematical setup:

```text
P_X     = -(9/25)(F54-2)(F54+4/3),
P_color =  (9/50)(F54-2)(F54-1/3),
P_L     =  (D210^2+D210)/2,
P_R     =  (D210^2-D210)/2,
I3(210) = Tr_{Lambda^2}(D_Phi^3), with I3(*_6 A)=6 Pf(A).
```

For a sector with Clebsches `(f,d)=(F54,D210)`, the exact finite-mediator block
mass matrix is

```text
M_fd/MG = [[mu+a54 f+b210 d, eta(f-2), eta(f+4/3)],
          [eta(f-2), 0, R],
          [eta(f+4/3), R, 0]].
```

New element: the script solves a fixed point, not a one-way replay.  For each
`R`, it iterates

```text
(kappa_3,kappa_8) -> mediator mass matrix -> Delta_med
                   -> corrected two-loop/proton replay -> (kappa_3,kappa_8)
```

until convergence.  This removes the mismatch between the old mediator target
spectrum and the 4pi-corrected RGE/proton branch.

Self-consistent corrected-cache results:

```text
R=20:  ||P Delta_med||=5.082702e-03, safe=148,
       M_Sigma3=9.281797e14 GeV, M_Sigma8=3.859002e15 GeV,
       tau_d6=3.549234e35 yr.

R=50:  ||P Delta_med||=2.017822e-03, safe=148,
       M_Sigma3=9.234854e14 GeV, M_Sigma8=3.878242e15 GeV,
       tau_d6=4.026130e35 yr.

R=100: ||P Delta_med||=1.006044e-03, safe=146,
       M_Sigma3=9.219559e14 GeV, M_Sigma8=3.884653e15 GeV,
       tau_d6=4.408812e35 yr.

R=200: ||P Delta_med||=5.022739e-04, safe=146,
       M_Sigma3=9.211965e14 GeV, M_Sigma8=3.887852e15 GeV,
       tau_d6=4.809711e35 yr,
       tau_d5(S_T=1e-5)=2.911503e34 yr.
```

Recommended benchmark card:

```text
R=200,
mu=0.557987598,
a54=0.004787379,
b210=-0.436863941,
eta=3.991775659,
schur_delta_X=0.442618692.
```

The branch survives the self-consistent finite-mediator threshold.  It remains
an intermediate-Sigma3 branch, not a factor-two single-scale branch.

Goldstone/lifting verification:

```text
(15,1,1) -> (8,1,0) + (3,1,2/3) + (bar3,1,-2/3) + (1,1,0).
```

The benchmark keeps only `H_C`, `Sigma_3`, and the octet component of
`Sigma_8` active in the one-loop chiral threshold.  `Sigma_R` and `X_622` are at
`M_G`; the colored pair is eaten by the broken SU(4)_C vector multiplets; the
radial singlet has `M_1=M_Sigma8/2` but zero one-loop SM gauge beta vector.

At the R=200 fixed point, leaving the colored pair at `M_Sigma8` would add a
projected threshold norm

```text
||P Delta_colored_pair||_2 = 1.090376e-01,
```

far above the finite mediator non-universal threshold
`5.022739e-04`.  Thus the largest remaining risk is exactly the full
component-level vacuum alignment proving that the colored pair is eaten/lifted
and that `(6,2,2)` is not re-released.

Next verification task:

```text
1. Promote the block-operator card to an explicit component superpotential:
   W_54 + W_210 + W_med + W_PS-breaking.
2. Compute F-flatness/D-flatness for the combined vev ansatz.
3. Diagonalize the component Hessian at least on the coupled subspace
   {Sigma_L,Sigma_R,Sigma8,X_622,color Goldstones, radial singlet}.
4. Compare the component eigenvalues against benchmark_R200.json.
5. Only after this succeeds, decide whether the radial singlet uncertainty
   deserves a two-loop/gravity-sector note; at one-loop SM gauge matching it is
   currently harmless.
```

Follow-up result, 2026-05-06:

Implemented the first component-Hessian upgrade of `benchmark_R200.json`:

```text
code/verify_spin10_component_hessian.py
output/spin10_component_hessian/spin10_component_hessian_report.md
output/spin10_component_hessian/spin10_component_hessian_summary.json
output/spin10_component_hessian/spin10_component_hessian_blocks.csv
```

This is not yet a full 210-component vacuum solver.  It is the next explicit
component check on the relevant subspace.  The non-color components use the
finite mediator Hessian

```text
M_fd/MG = [[mu+a54 f+b210 d, eta(f-2), eta(f+4/3)],
          [eta(f-2), 0, R],
          [eta(f+4/3), R, 0]].
```

The color `(15,1,1)` component uses the verified `210_H^3` Hessian pattern

```text
radial singlet: -1,
colored Goldstone pair: 0^6,
color octet: +2^8.
```

Benchmark_R200 component eigenvalue verification:

```text
Sigma_L:              mult=3,  light kappa=0.130122468746, rel_err=1.09e-13
Sigma_R:              mult=3,  light kappa=1.000000000000, rel_err=4.13e-14
X_622:                mult=24, light kappa=1.000000000000, rel_err=0
Sigma_8 octet:        mult=8,  light kappa=0.549173662010, rel_err=2.65e-14
colored Goldstone:    mult=6,  light kappa=8.98e-17,       numerical zero/eaten
radial singlet:       mult=1,  light kappa=-0.274586837847,
                      |M|-M_Sigma8/2 relative error=2.49e-08
matching residual:    6.153e-15
```

Threshold audit:

```text
colored pair if unlocked at M_Sigma8: ||P Delta|| = 1.090376e-01
X_622 if unlifted at M_Sigma8:       ||P Delta|| = 1.357954e-01
radial singlet one-loop threshold:   0
```

Conclusion: the R=200 benchmark is reproduced by an explicit component Hessian
on the relevant subspace.  The two dangerous non-SM blocks are genuinely sharp:
`X_622` must remain at `M_G`, and the colored pair must remain an eaten
Goldstone.  The radial singlet is harmless for one-loop gauge matching.

Updated next task:

```text
1. Write the single combined superpotential
   W = W_54 + W_210 + W_med + W_PS + W_10/126
   whose second derivatives reproduce this component Hessian.
2. Compute F-flatness and D-flatness for the combined vev ansatz.
3. Include possible off-block mixings between the 210 color branch and the
   54/mediator sector; prove they vanish by projectors or quantify them.
4. If off-block mixing is nonzero, rerun the component Hessian and RGE/proton
   replay with the mixed eigenvalues.
```

Follow-up result, 2026-05-06:

Implemented the local combined-superpotential flatness/off-block check:

```text
code/verify_combined_superpotential_flatness.py
output/combined_superpotential_flatness/combined_superpotential_flatness_report.md
output/combined_superpotential_flatness/combined_superpotential_flatness_summary.json
```

The restricted local superpotential on the relevant Spin(10)/Pati-Salam
component subspace is

```text
W/MG = W54 + W210 + Wmed + WPS

W54+W210 = 1/2 <A, (1-P_C)(mu+a54 F54+b210 D210) A>
WPS      = m_C [1/2 ||A_C||^2 - I3(*_6 A_C)/6],
           expanded around A0=e12+e34+e56
Wmed     = R <B,C> + eta <A,(F54-2)B> + eta <A,(F54+4/3)C>

P_C = (9/50)(F54-2)(F54-1/3)
P_X = -(9/25)(F54-2)(F54+4/3)
```

Nontrivial new element:

```text
Use P_C to route the full (15,1,1) color branch to WPS, so that the
210_H^3/Pati-Salam cubic controls octet/Goldstone/radial splitting and the
linear 54/210 Clebsch mass controls only the P_C-orthogonal sectors.
```

This prevents double-counting the color mass and makes the off-block Hessian
block-diagonal by projector algebra.

Second nontrivial element:

```text
Schur-flat mediator counter-vev:
  B0/A0 = -eta(F54+4/3)/R,
  C0/A0 = -eta(F54-2)/R.
```

On the color branch `F54=-4/3`, so

```text
B0/A0 = 0,
C0/A0 = 0.066529594317.
```

This cancels the `Wmed` tadpole without changing the Hessian.  Because the
counter-vev is parallel to the color adjoint vacuum, it preserves D-flatness.

Numerical checks:

```text
PS 210H3 gradient norm = 9.615e-13
F_B residual / A0 = 0
F_C residual / A0 = 0
F_A residual / A0 = 0
combined dimensionless F norm = 2.652e-13

adjoint color D proxy = 0
54H diagonal D proxy = 0
210H weak-volume D proxy = 0
210H color-fourform D proxy = 0
max D proxy = 0

restricted Hessian dimension = 135
max abs off-block entry = 0
off-block Frobenius norm = 0
all pass flags = true
```

Current conclusion:

The combined local `W54+W210+Wmed+WPS` card is F-flat, D-flat, and exactly
off-block diagonal on the relevant component subspace, while reproducing the
R=200 component Hessian.  The remaining caveat is now sharply formulated:
this is a local/projector-aligned superpotential card.  A final full model
must show that the same projector orthogonality follows from an untruncated
renormalizable Spin(10) Higgs sector rather than being imposed as the local
alignment basis.

Updated next task:

```text
1. Build the untruncated invariant list for 54_H, 210_H, 45 mediator fields,
   and the PS-breaking color branch.
2. Identify which invariant contractions could mix P_C and 1-P_C sectors.
3. Prove such contractions vanish by representation selection rules, or add
   symmetry/driving fields that forbid them.
4. If any allowed off-block invariant remains, include its coefficient in the
   Hessian and scan the maximum allowed size before X_622 or the colored
   pair becomes dangerous.
```

Follow-up result, 2026-05-06:

Implemented the untruncated renormalizable invariant audit:

```text
code/audit_untruncated_spin10_invariants.py
output/untruncated_spin10_invariants/untruncated_spin10_invariant_audit_report.md
output/untruncated_spin10_invariants/untruncated_spin10_invariant_audit_summary.json
output/untruncated_spin10_invariants/untruncated_spin10_invariant_table.csv
```

Main representation-theory classification:

```text
Forbidden/zero for the present one-copy 54_H and 210_H sector:
  54_H^2 210_H,
  45_i 54_H^2,
  45_i 210_H^2,
  45_i 54_H 210_H,
  45_i^3 and 45_i^2 45_j.

Allowed Higgs vacuum terms:
  54_H^3,
  54_H 210_H^2,
  210_H^3.

Allowed mediator-sector terms that must be scanned unless a symmetry forbids
them:
  m_ij 45_i 45_j,
  sigma_ij 54_H 45_i 45_j,
  tau_ij 210_H 45_i 45_j,
  rho_ABC Tr A[B,C].
```

Numerical sanity checks with random explicit tensors:

```text
Allowed examples:
  Tr S^3              = -6.749921e+01
  S Phi Phi          =  1.409044e+02
  Phi^3 metric       =  4.052987e+02
  S X Y              =  8.792827e+00
  Phi X Y            =  2.094391e+01
  f X Y Z            = -1.486964e+00

Zero examples:
  Tr A^3             = -3.774758e-15
  f A A B            = -7.105427e-15
  A S S moment       = -1.332268e-14
  A Phi Phi moment   =  4.973799e-14
  S S Phi metric     =  9.880985e-15
  A S Phi attempt    =  7.105427e-15
```

Aligned broad-PS off-block audit:

```text
operator                broad off max    spectral norm
F54                     0                 2
D210 weak volume        0                 1
D210 color fourform     0                 2
ad_A0 from fABC         0                 2
```

Conclusion:

The aligned 54/210 Clebsch operators do not mix
`(15,1,1)`, `(6,2,2)`, `(1,3,1)`, `(1,1,3)` broad PS blocks.  The genuinely
dangerous term is not a forbidden off-block contraction, but the allowed
distinct-adjoint invariant

```text
rho_ABC Tr A[B,C].
```

For the aligned color vev it preserves broad PS blocks, but it is an O(1)
component-level deformation with `||ad_A0||=2`.  Using the finite mediator
threshold residual only as a scale marker,

```text
rho * ||ad_A0|| < ||P Delta_med|| = 5.022738709841473e-4
```

would require roughly

```text
rho < 2.511369e-4.
```

This is not a physical exclusion bound, but it shows that `rho_ABC` cannot be
ignored.  The next implementation step should be one of:

```text
Route A: full scan
  Extend the component Hessian by m_ij, sigma_ij, tau_ij, rho_ABC and rerun
  the RGE/proton scan.

Route B: symmetry route
  Add a mediator grading/R-symmetry or driving-field sector that forbids
  rho_ABC and the unwanted entries of m_ij, sigma_ij, tau_ij while preserving
  the projector-generating AA, BC, AB, AC terms.
```

Follow-up result, 2026-05-06:

Implemented Route A:

```text
code/scan_untruncated_invariant_deformations.py
output/untruncated_invariant_deformation_scan/untruncated_invariant_deformation_scan_report.md
output/untruncated_invariant_deformation_scan/untruncated_invariant_deformation_scan_summary.json
output/untruncated_invariant_deformation_scan/untruncated_invariant_deformation_scan.csv
```

The deformation model is

```text
delta W = 1/2 X_i (dm_ij + ds_ij F54 + dt_ij H210) X_j
        + rho Tr A[B,C],
        X_i=(A,B,C).
```

Here `dm,ds,dt` are real symmetric `3x3` matrices with Frobenius-normalized
random directions, and `H210` includes both the weak-volume 210 operator and
the color-fourform PS Hessian with eigenvalues `-1,0,2` on
radial/Goldstone/octet.

Safety definition:

```text
max |kappa_Goldstone| < 1e-6,
||P Delta_X622|| < 5.0227387e-4,
fine-representation off-block max < 1e-10,
and at least one cached corrected two-loop point has matching residual < 1e-3
with d=6 and d=5 proton bounds satisfied.
```

Baseline passes:

```text
kappa3_eff = 0.13012246874638864
kappa8_eff = 0.5491736600061554
Goldstone max |kappa| = 3.076071e-14
X622 projected l2 = 2.806861e-15
fine off-block max = 4.574119e-14
heavy threshold projected l2 = 5.022738709841473e-4
RGE best residual = 5.652822e-10
safe corrected points = 4
tau_d6 = 4.809711e35 yr
tau_d5(S_T=1e-5) = 2.911503e34 yr
```

Random ensemble result, largest amplitude with safe fraction at least `1/2`:

```text
all coefficients together: 1e-6
m_ij only:                 3e-6
sigma_ij only:             1e-6
tau_ij only:               1e-3
rho_ABC only:              >= 1
```

Interpretation:

```text
1. m_ij and sigma_ij are the most dangerous because they directly give the
   colored Goldstone pair a small mass.  The Goldstone criterion fails around
   1e-6--1e-5 unless these entries are correlated or forbidden.
2. tau_ij is much safer, with typical safety through 1e-3 and first median
   RGE failure near 3e-3.  This is because the 210 perturbation preserves the
   protected X622 and Goldstone structure more strongly in the aligned basis.
3. rho_ABC is surprisingly harmless in this aligned Hessian scan through
   O(1): it is an antisymmetric adjoint action inside nearly complete mediator
   subspaces, so it barely changes the protected light eigenvalues or the
   non-universal heavy threshold.  The earlier norm estimate rho<2.5e-4 was
   only a conservative scale marker, not a real bound.
```

Updated next task:

```text
Build Route B using the numerical lesson from Route A:
  impose a minimal mediator grading/R-symmetry that forbids generic m_ij and
  sigma_ij entries at the 1e-6 level, keeps the projector-generating AA, BC,
  AB, AC structure, allows or harmlessly tolerates rho_ABC, and optionally
  allows tau_ij up to about 1e-3.

Then rerun the component Hessian and RGE/proton scan with this symmetry-reduced
coefficient set.
```

Follow-up result, 2026-05-06:

Implemented Route B:

```text
code/verify_routeB_mediator_grading.py
output/routeB_mediator_grading/routeB_mediator_grading_report.md
output/routeB_mediator_grading/routeB_mediator_grading_summary.json
output/routeB_mediator_grading/routeB_reduced_scan.csv
```

First result: there is a field-charge no-go.  A brute-force search over
`Z_N`, `N <= 16`, found no abelian charge assignment that allows

```text
AA, AB, AC, BC, SAA, SAB, SAC
```

while forbidding

```text
BB, CC, SBB, SCC, SBC.
```

Analytic reason:

```text
AA, AB, AC, BC imply q_A=q_B=q_C in any additive abelian grading.
Then SAA, SAB, SAC imply that SBB, SBC, SCC are allowed too.
```

Therefore a single unlabelled `54_H` portal plus abelian charges cannot
protect the projector card.  This is a useful no-go: the model needs
endpoint-labeled mediator links or an equivalent driving-field sector.

Route-B selection rule:

```text
U(1)_M mediator-node grading:
  q(A_45)=0,
  q(B_45)=+1,
  q(C_45)=-1.

Endpoint-labeled portals:
  L_AA^(1,54,210): 0,
  L_AB^(1,54):    -1,
  L_AC^(1,54):    +1,
  L_BC^(1):        0,
  epsilon_tau:     small 210 breaking, |epsilon_tau| <= 1e-3.
```

Allowed projector terms:

```text
L_AA^(1) A A,
L_AA^(54) A A,
L_AA^(210) A A,
L_AB^(1) A B,
L_AB^(54) A B,
L_AC^(1) A C,
L_AC^(54) A C,
L_BC^(1) B C,
rho A[B,C].
```

Forbidden/spurion-suppressed:

```text
BB, CC,
generic BC 54 portal,
generic SBB, SBC, SCC,
generic m_ij and sigma_ij entries not in the link list.
```

Reduced Route-A replay:

```text
scenario              eps_m   eps_sigma  eps_tau  |rho|  safe_fraction
exact_link_grading    0       0          0        1      1.000
routeB_target         1e-6    1e-6       1e-3    1      0.677
routeB_conservative   3e-7    3e-7       1e-3    1      0.802
tau_conservative      1e-6    1e-6       3e-4    1      0.802
tau_stress            0       0          3e-3    1      0.365
```

Median diagnostics:

```text
exact link grading:
  Goldstone kappa = 3.36e-14,
  X622 projected l2 = 2.49e-6,
  RGE residual = 1.55e-5,
  tau_d6 = 4.81e35 yr,
  tau_d5 = 2.91e34 yr.

routeB target:
  Goldstone kappa = 4.93e-7,
  X622 projected l2 = 2.49e-6,
  RGE residual = 3.16e-4,
  tau_d6 = 4.81e35 yr,
  tau_d5 = 2.91e34 yr.
```

Conclusion:

The minimal viable protection is not a pure charge assignment on `A,B,C`, but
a link-graded mediator sector with aligned endpoint-labeled `54` portals.
The exact link-graded card is safe.  The practical benchmark should use either

```text
eps_m=eps_sigma=3e-7, eps_tau=1e-3, |rho|=1
```

or

```text
eps_m=eps_sigma=1e-6, eps_tau=3e-4, |rho|=1
```

depending on whether the manuscript wants stronger Goldstone safety or stronger
RGE margin.  The stress point `eps_tau=3e-3` fails often, confirming the Route-A
tolerance estimate.

Completed link-driving upgrade:

```text
script:
  code/verify_link_driving_superpotential.py
outputs:
  output/routeB_link_driving/routeB_link_driving_summary.json
  output/routeB_link_driving/routeB_link_driving_report.md

W_link:
  1/2 <A,(1-P_C)(l_AA^1 + l_AA^54 F54 + l_AA^210 D210)A>
  + <A,(l_AB^1 + l_AB^54 F54)B>
  + <A,(l_AC^1 + l_AC^54 F54)C>
  + l_BC^1 <B,C> + W_PS,color[A_C] + rho Tr A[B,C].

W_drive:
  X_AA^1(l_AA^1-mu) + X_AA^54(l_AA^54-a54)
  + X_AA^210(l_AA^210-b210)
  + X_AB^n(l_AB^54-eta) + X_AB^r(l_AB^1+2 l_AB^54)
  + X_AC^n(l_AC^54-eta) + X_AC^r(l_AC^1-(4/3)l_AC^54)
  + X_BC^1(l_BC^1-R)
  + perpendicular alignment drivers for the 54 and 210 directions.

fixed ratios:
  l_AB^1/l_AB^54 = -2,
  l_AC^1/l_AC^54 = 4/3.

numerical verification:
  F norm = 0.000e+00,
  D proxy max = 0.000e+00,
  max |H_link-H_routeB| = 0.000e+00,
  Goldstone kappa = 5.65e-14,
  X622 projected l2 = 2.49e-6,
  RGE residual = 1.55e-5,
  safe corrected points = 4,
  tau_d6 = 4.81e35 yr,
  tau_d5(S_T=1e-5) = 2.91e34 yr.
```

Updated next task:

```text
Promote the driving fields themselves into explicit Spin(10) representation
content and check whether their orthogonal alignment modes introduce additional
non-singlet thresholds.  The minimal next card should list the drive-sector
mass eigenvalues, show which drive fields are pure Lagrange multipliers, and
repeat the threshold/proton scan if any drive multiplet remains below M_G.
```

Completed drive-sector representation audit:

```text
script:
  code/audit_drive_sector_spectrum.py
outputs:
  output/drive_sector_spectrum/drive_sector_spectrum_summary.json
  output/drive_sector_spectrum/drive_sector_spectrum_report.md
  output/drive_sector_spectrum/drive_sector_threshold_replay.csv

representation lift:
  AA, AB, AC 54 links:
    L_e^54 + D_e^54 in full 54 + 54_D.
    54 -> (1,1,1) + (20',1,1) + (6,2,2) + (1,3,3).
    Orthogonal components per field: 53.
    Pair beta vector: (24,24,24).

  AA 210 link:
    L_AA^210 + D_AA^210 in full 210 + 210_D.
    210 -> (1,1,1) + (15,1,1) + (15,3,1) + (15,1,3)
           + (6,2,2) + (10,2,2) + (10bar,2,2).
    Orthogonal components per field: 209.
    Pair beta vector: (112,112,112).

  Ratio/norm drivers:
    Spin(10) singlets, no gauge threshold.

orthogonal Hessian:
  W_perp = kappa M_G <D_perp, delta L_perp>,
  M_perp/M_G = [[0,kappa],[kappa,0]],
  masses = |kappa| M_G.

threshold theorem:
  Delta_drive =
    [24 sum_e log(1/kappa_54,e) + 112 log(1/kappa_210)]/(2 pi) * (1,1,1).
  Therefore P Delta_drive = 0 exactly: no non-universal drive threshold enters
  the gauge-matching residual.

RGE/proton replay:
  canonical kappa54=kappa210=1:
    projected threshold = 0,
    safe points = 4,
    alphaG_inv = 41.3631,
    residual = 5.653e-10,
    tau_d6 = 4.810e35 yr,
    tau_d5 = 2.912e34 yr.

  common kappa=0.5:
    universal Delta = 20.2985,
    projected l2 = 6.15e-15,
    safe points = 4,
    alphaG_inv = 21.0646,
    tau_d6 = 1.247e35 yr.

  common kappa=0.3:
    universal Delta = 35.2578,
    projected l2 = 6.15e-15,
    alphaG_inv = 6.105,
    tau_d6 = 1.048e34 yr.

lower-bound estimate for common drive-pair mass:
  kappa > 0.289 for alphaG_inv > 5,
  kappa > 0.299 for tau_d6 > 1e34 yr,
  kappa > 0.334 for tau_d6 > 2.4e34 yr.
```

Updated next task:

```text
The drive-sector orthogonal modes are now safe if they remain complete
Spin(10) pairs near M_G.  The next hard step is to make the alignment source
fields S_54 and Omega_210 dynamical inside the same W_54+W_210+W_med+W_PS
superpotential, then check whether mixing between the original breaking fields
and the link/driver pairs keeps the complete-pair degeneracy or induces
non-complete splittings.
```

Completed dynamic source-mixing audit:

```text
script:
  code/audit_dynamic_source_mixing.py
outputs:
  output/dynamic_source_mixing/dynamic_source_mixing_summary.json
  output/dynamic_source_mixing/dynamic_source_mixing_report.md
  output/dynamic_source_mixing/dynamic_source_mixing_replay.csv

local source-link-driver block:
  W_R = 1/2 m_R S_R^2 + sum_e kappa_e D_e (L_e - ell_e S_R).

benchmark link coefficients:
  54:  ell = [a54, eta, eta]
       = [0.0047873793, 3.9917756590, 3.9917756590],
       fields = [S54, L_AA^54, L_AB^54, L_AC^54,
                 D_AA^54, D_AB^54, D_AC^54].

  210: ell = [b210] = [-0.4368639411],
       fields = [Omega210, L_AA^210, D_AA^210].

fragment beta checks:
  54 fragments:
    (1,1,1), (20',1,1), (6,2,2), (1,3,3)
    sum beta = (12,12,12), P sum = 0.

  210 fragments:
    (1,1,1), (15,1,1), (15,3,1), (15,1,3),
    (6,2,2), (10,2,2)+(10bar,2,2)
    sum beta = (56,56,56), P sum = 1.63e-14.

degenerate-source theorem:
  If m_54 and m_210 are Spin(10)-scalar masses, every PS fragment sees the
  same finite source-link-driver mass matrix.  Therefore every eigenvalue is
  a complete Spin(10) multiplet and the non-universal threshold vanishes.

numerical degenerate-source check:
  54 fragment eigenvalue spread  = 0.000e+00,
  210 fragment eigenvalue spread = 0.000e+00,
  projected threshold l2         = 1.366e-30,
  universal Delta                = 7.987e-15,
  safe points                    = 4,
  alphaG_inv                     = 41.3631,
  tau_d6                         = 4.810e35 yr.

fragment-split stress:
  eps54=eps210=1e-4:
    projected l2 = 4.288e-4,
    safe points = 4,
    residual = 2.789e-4.

  eps54=eps210=1e-3:
    projected l2 = 4.288e-3,
    safe points = 0,
    residual = 1.719e-3,
    d5 lifetime at picked point = 6.52e33 yr.

  eps54=1e-3, eps210=0:
    projected l2 = 7.928e-4,
    safe points = 4.

  eps54=0, eps210=1e-3:
    projected l2 = 3.721e-3,
    safe points = 0.
```

Interpretation:

```text
Making S_54 and Omega_210 dynamical does not by itself break complete-multiplet
degeneracy.  The dangerous object is a non-scalar PS-fragment source Hessian,
especially in the 210 sector.  A conservative model-building requirement is
that any 210 source-fragment splitting induced by W_54+W_210 be absent by
symmetry or suppressed to roughly <= 1e-4 before threshold/proton replay.
```

Updated next task:

```text
Build the source-stabilization sector explicitly.  The target is a
Spin(10)-scalar source Hessian for the non-Goldstone S_54 and Omega_210
orthogonal directions, or a symmetry/projector argument proving that the
dangerous 210 PS-fragment splittings vanish to <= 1e-4.  If this cannot be
done with renormalizable invariants alone, record the obstruction and test the
minimal extra singlet/R-symmetry completion.
```

Completed source-stabilization sector:

```text
script:
  code/construct_source_stabilization_sector.py
outputs:
  output/source_stabilization/source_stabilization_summary.json
  output/source_stabilization/source_stabilization_report.md
  output/source_stabilization/source_split_threshold_scan.csv

nontrivial construction:
  1. Source-field doubling:
     Omega_W is the weak-volume 210 source used by D210.
     Phi_C is a distinct color 210_C field carrying the allowed Phi_C^3
     interaction that produced the PS color cubic.

  2. R-sequestering plus source parity:
     W has R=2.
     S_54, Omega_W, L_54, L_210 have R=0 and P_src=-.
     D_54, D_210 have R=2 and P_src=-.
     X_a have R=2 and P_src=+.
     Phi_C has R=2/3 and P_src=+.
     Optional parity spurion zeta has P_src=-.

allowed:
  D_54,e (L_54,e - ell_e S_54),
  D_210 (L_210 - ell_210 Omega_W),
  X_a f_a(S_54, Omega_W),
  Phi_C^3.

forbidden at tree level:
  Omega_W^3,
  S_54 Omega_W^2,
  Omega_W Phi_C^2.

theorem:
  On the F-flat branch with all R=2 drivers zero, the only terms that would
  give Clebsch-dependent source Hessians are forbidden.  Therefore the
  non-Goldstone source-link-driver Hessian is repeated identically on every
  PS fragment of a full 54 or 210.  Its eigenvalues are complete Spin(10)
  multiplets, and P Delta_source = 0.

residual spurion scan:
  m_54(f)  = m_54  (1 + epsilon54 c_f),
  m_210(f) = m_210 (1 + epsilon210 c_f).

  grid points = 441,
  safe fraction = 0.429,
  max |epsilon210| safe on epsilon54=0 axis = 3.0e-4,
  max |epsilon54| safe on epsilon210=0 axis = 3.0e-3,
  all points safe inside |eps54|,|eps210| <= 1e-4: true,
  all points safe inside |eps54|,|eps210| <= 3e-4: true,
  first unsafe by radius:
    eps54=0, eps210=-5e-4,
    residual=1.154e-3,
    tau_d5=1.069e35 yr.

spurion order:
  lambda_src=0.1 requires dangerous 210 source operators to first appear at
  order >= 5 to ensure epsilon210 <= 1e-4.
  lambda_src=0.2 requires order >= 6.
```

Interpretation:

```text
The sequestered source sector solves the 210 source-splitting problem at tree
level.  If UV source parity leaks, the split is no longer a hidden assumption:
it is now an explicit threshold parameter epsilon210.  For the paper benchmark,
quote the conservative condition |epsilon210| <= 1e-4; the scan suggests some
sign-dependent margin up to about 3e-4 on the epsilon54=0 axis, but 1e-4 is
cleaner and robust.
```

Completed combined Route-B/source charge table:

```text
script:
  code/verify_combined_charge_table.py
outputs:
  output/combined_charge_table/combined_charge_table_summary.json
  output/combined_charge_table/combined_charge_table_report.md

final selection rule:
  G_sel = U(1)_R x U(1)_M x Z3_E,
  R(W)=2,
  e(A)=0, e(B)=e(C)=1 mod 3.

key compatibility repairs:
  1. The old source parity is only a source-sector bookkeeping device.
     Taken literally it would forbid W_link terms L_ij X_i X_j, so it is not
     kept as the combined symmetry.

  2. U(1)_M alone cannot distinguish the neutral AA and BC channels.
     Z3_E separates them:
       e(AA)=0, e(BC)=2,
     allowing L_AA AA and L_BC BC while forbidding L_AA BC and L_BC AA.

  3. A single common S_54 cannot couple to AA, AB and AC links while preserving
     U(1)_M.  The consistent completion uses endpoint source copies
     S_AA^54, S_AB^54, S_AC^54 with identical Spin(10) orbit constraints and
     charges q(S_e^54)=q(L_e^54).

  4. Endpoint source copies leave relative 54-orientation moduli unless one adds
     the allowed drivers Y_AB^54 and Y_AC^54:
       W_rel = <Y_AB, S_AB - v_AB S_AA> + <Y_AC, S_AC - v_AC S_AA>.

  5. The Yukawa/Majorana sector is neutral under U(1)_M x Z3_E, with
     R(16)=1 and R(10_H,120_H,overline126_H,overline16_H)=0.
     Therefore 16 16 10_H, 16 16 120_H, 16 16 overline126_H and
     16 16 overline16_H overline16_H / Lambda are all allowed.

verification:
  terms checked = 58,
  failures = 0,
  W_link = 8/8,
  rho_ABC A[B,C] = 1/1,
  W_drive = 14/14,
  W_src = 10/10,
  W_rel = 4/4,
  Yukawa/Majorana = 4/4,
  forbidden generic/wrong/source terms = 13/13,
  forbidden relative cross terms = 4/4.

forbidden examples:
  BB, CC, BC,
  L_AA BC, L_BC AA,
  S_AA BC, S_AB BB, S_AC CC,
  Omega_AA^3, S_AA Omega_AA^2, Omega_AA Phi_C^2.
```

Completed endpoint source-copy Hessian:

```text
script:
  code/check_endpoint_source_copy_hessian.py
outputs:
  output/endpoint_source_copies/endpoint_source_copy_hessian_summary.json
  output/endpoint_source_copies/endpoint_source_copy_hessian_report.md
  output/endpoint_source_copies/endpoint_source_misalignment_scan.csv

source-copy theorem:
  For each endpoint e=AA,AB,AC,
    W_e = 1/2 m_e ||S_e||^2 + kappa_e <D_e, L_e - ell_e S_e>.
  If m_e and kappa_e are Spin(10)-scalar, the 3x3 source-link-driver matrix is
  repeated on every component of a full 54.  Therefore its eigenvalues are
  complete 54 multiplets and the projected one-loop threshold vanishes.

numerical check:
  aligned F54 operator error = 0.000e+00,
  P beta_54 l2 = 0.000e+00,
  P Delta_source l2 = 2.733e-30,
  aligned endpoint offblock max = 4.574e-14,
  aligned safe points = 4,
  aligned RGE residual = 5.653e-10,
  tau_d6 = 4.810e35 yr,
  tau_d5(S_T=1e-5) = 2.912e34 yr.

relative-orientation result:
  The charge table aligns L_e to its own S_e but does not by itself align
  S_AB and S_AC to S_AA.  Writing
    S_AB = S0 + epsilon_AB T_AB,
    S_AC = S0 + epsilon_AC T_AC,
  generic off-block T changes AB/AC from F54 to F54+epsilon F_T.

  first tested structurally unsafe point:
    epsilon_AB = epsilon_AC = 1e-10,
    offblock max = 2.823e-10,
    RGE residual still = 5.653e-10,
    safe_without_relative_driver = false.

interpretation:
  The problem is structural rather than matching-size: nonzero off-block
  entries invalidate the PS fragment threshold basis even if the cached RGE
  residual stays small.  Therefore keep W_rel as a required part of the
  source-copy completion rather than scanning misalignment as a tolerated
  threshold dial.
```

Completed W_rel drive/source-sector spectrum audit:

```text
updated script:
  code/audit_drive_sector_spectrum.py
updated outputs:
  output/drive_sector_spectrum/drive_sector_spectrum_summary.json
  output/drive_sector_spectrum/drive_sector_spectrum_report.md
  output/drive_sector_spectrum/drive_source_relative_eigenvalues.csv
  output/drive_sector_spectrum/drive_source_relative_replay.csv

new representation content:
  Y_AB^54 and Y_AC^54 are full Spin(10) 54 drivers.  Together with
  S_AA,S_AB,S_AC,L_AA,L_AB,L_AC,D_AA,D_AB,D_AC they form an 11-field
  complete-54 source/link/driver block for each 54 component.

local basis:
  (S_AA, S_AB, S_AC, L_AA, L_AB, L_AC, D_AA, D_AB, D_AC, Y_AB, Y_AC).

superpotential:
  W_rel = <Y_AB, S_AB - v_AB S_AA> + <Y_AC, S_AC - v_AC S_AA>.

54 eigenvalues over MG:
  -3.8003, -3.7870, -1.0019, -0.9981, -0.2112,
   0.08450, 0.2641, 0.99999, 1.9673, 4.7342, 4.7486.

checks:
  min |lambda_54| = 8.450e-2,
  log sum 54 = -1.098612,
  log sum 210 source block = -5.55e-17,
  projected Delta_source+rel l2 = 3.846e-16,
  universal Delta_source+rel = -2.098195.

RGE/proton replay with this universal source block:
  safe points = 4,
  alphaG^-1 = 43.4613,
  residual = 5.653e-10,
  tau_d6 = 5.310e35 yr,
  tau_d5(S_T=1e-5) = 2.912e34 yr.

conclusion:
  The Y_AB,Y_AC non-singlet modes are lifted and repeat over complete 54
  multiplets.  They add no non-universal threshold.  The only effect in the
  canonical normalization is a harmless universal alpha_G shift.
```

Completed source self-coupling / kinetic-leakage audit after W_rel:

```text
new script:
  code/audit_source_leakage_after_wrel.py
new outputs:
  output/source_leakage_after_wrel/source_leakage_after_wrel_summary.json
  output/source_leakage_after_wrel/source_leakage_after_wrel_report.md
  output/source_leakage_after_wrel/source_self_leakage_scan.csv
  output/source_leakage_after_wrel/source_kinetic_leakage_scan.csv

selection-rule result:
  Scalar source masses and scalar source/link Kähler metrics only shift
  complete 54/210 multiplets.  Neutral weak-source self-couplings such as
  Omega_AA^3 and S_AA Omega_AA^2 are forbidden in the strict source sector;
  if an R=2 neutral leakage spurion is admitted, they must be counted as
  epsilon210 threshold deformations.  Phi_C^3 remains safe because Phi_C is
  sequestered from the weak-volume source.

mathematical check:
  For a fragment f,
    M_can(f) = Z_f^{-T/2} M_hol(f) Z_f^{-1/2},
  hence
    sum log |lambda_can(f)| = log |det M_hol(f)| - log det Z_f.
  Therefore a non-scalar Kähler metric regenerates PS-fragment thresholds even
  when W_rel has removed the relative-orientation modulus.

scalar W_rel-completed baseline:
  P Delta_source+rel l2 = 4.710e-16,
  universal Delta = -2.098195,
  log-sum spread 54 = 0,
  log-sum spread 210 = 0.

holomorphic source-Hessian leakage scan:
  points = 441,
  safe fraction = 0.429,
  max |epsilon54| safe at epsilon210=0 = 3.0e-3,
  max |epsilon210| safe at epsilon54=0 = 3.0e-4,
  all points safe inside |epsilon54|,|epsilon210| <= 3e-4,
  first unsafe by radius: epsilon54=0, epsilon210=-5e-4,
  residual = 1.154e-3.

kinetic leakage scan:
  points = 441,
  safe fraction = 0.571,
  max |zeta54| safe at zeta210=0 = 3.0e-3,
  max |zeta210| safe at zeta54=0 = 7.5e-4,
  all points safe inside |zeta54|,|zeta210| <= 3e-4,
  first unsafe by radius: zeta54=0, zeta210=-7.5e-4,
  tau_d5(S_T=1e-5) = 6.80e33 yr.

conclusion:
  W_rel itself does not regenerate non-scalar PS-fragment splitting.  The
  remaining source/Higgs-sector assumption is that source self-couplings and
  source/link kinetic terms are Spin(10)-scalar, or else their 210 leakage is
  suppressed to roughly 1e-4--1e-3.  If not, epsilon210/zeta210 must become
  explicit nuisance threshold parameters in the final fit.
```

Updated next task:

```text
Promote the source-sequestering assumption into a theorem-level symmetry or
spurion statement inside the full Higgs/Kähler sector.  Decide whether the
final paper treats epsilon210 and zeta210 as:
  (A) forbidden/suppressed by a UV selection rule, with the first dangerous
      operator appearing at order >=5 for lambda_src=0.1 or >=6 for
      lambda_src=0.2; or
  (B) explicit nuisance thresholds to be scanned together with the mediator,
      RGE, and proton-decay fit.
```

Heartbeat status 2026-05-06 22:34 Asia/Taipei:

```text
overall status:
  The first-principles GUT program is not complete.  The current manuscript is
  still a conditional Spin(10) EFT branch rather than an unconditional
  derivation from PSLT/Another Physics.  The latest source/Higgs-sector audit
  did, however, close one concrete loophole: W_rel itself is safe, while
  non-scalar source self-couplings or Kähler leakage must be suppressed or
  scanned.

current obstacle:
  The full Higgs/Kähler sector still lacks a theorem-level source-sequestering
  statement.  In present notation the dangerous directions are the non-scalar
  210 leakages epsilon210 and zeta210 generated by Omega_AA^3,
  S_AA Omega_AA^2, or fragment-dependent source/link kinetic metrics.

next nontrivial idea:
  Treat source sequestering as a spurion filtration theorem.  Assign every
  source-only or Kähler leakage operator a filtration degree n under the
  combined Route-B/source grading, and prove that the first non-scalar 210
  invariant occurs only at n >= 5 for lambda_src=0.1, or n >= 6 for
  lambda_src=0.2.  This turns the numerical condition
  |epsilon210|, |zeta210| roughly <= 1e-4 into an operator-order statement.

verification plan:
  1. Extend verify_combined_charge_table.py into a leakage-filtration enumerator
     for holomorphic W terms and Kähler terms up to degree 6.
  2. For every allowed leakage monomial, classify its Spin(10) tensor content:
     scalar complete-multiplet, non-scalar 54, non-scalar 210, or mixed.
  3. Feed the induced epsilon54/epsilon210/zeta54/zeta210 estimates into
     audit_source_leakage_after_wrel.py and confirm the RGE/proton-safe branch.
  4. If any degree <= 4 non-scalar 210 operator survives, abandon pure
     sequestering and promote epsilon210/zeta210 to explicit nuisance
     threshold parameters in the final global scan.
```

Heartbeat status 2026-05-06 23:10 Asia/Taipei:

```text
overall status:
  Still incomplete.  No new theorem-level derivation has closed the remaining
  source-sequestering loophole since the previous heartbeat, and the paper
  remains a conditional Spin(10) EFT rather than an unconditional
  PSLT/Another-Physics derivation.

current obstacle:
  The current bottleneck is unchanged: prove or scan away non-scalar 210
  leakage in the full Higgs/Kähler sector after W_rel.  The concrete danger
  variables remain epsilon210 from holomorphic source self-couplings and
  zeta210 from fragment-dependent source/link kinetic metrics.

next attempted nontrivial idea:
  Build a finite leakage-filtration enumerator.  Instead of merely assigning
  charges by hand, enumerate every holomorphic W monomial and Kähler bilinear
  up to filtration degree 6, then classify its induced Spin(10) tensor as
  scalar, 54-like, 210-like, or mixed.  The desired theorem is that all
  degree <=4 non-scalar 210 leakages are absent in Route-B/source grading.

verification plan:
  Implement code/enumerate_source_leakage_filtration.py using the verified
  charge table; compare the first allowed non-scalar 210 order against the
  numerical requirement from audit_source_leakage_after_wrel.py:
    lambda_src=0.1 requires order >=5,
    lambda_src=0.2 requires order >=6.
  If the enumerator finds a lower-order 210 leakage, update TeX to present the
  result as a nuisance-threshold scan rather than a sequestering theorem.
```

Heartbeat status 2026-05-06 23:41 Asia/Taipei:

```text
overall status:
  Still incomplete.  No new mathematical result has superseded the 23:10
  diagnosis, so no TeX theorem should be added yet.

current obstacle:
  The remaining gap is constructive: the source-sequestering claim must be
  checked by enumeration, not by prose.  The current charge table is verified
  term-by-term, but it has not yet been promoted into an exhaustive
  degree-bounded leakage theorem for W and Kähler terms.

next attempted nontrivial idea:
  Turn the charge table into a graded invariant search:
    monomial charge = sum field charges + spurion charges,
    filtration degree = number of source/leakage spurion insertions,
    dangerous class = monomials whose Hessian or kinetic metric carries a
      non-scalar 210 projector on PS fragments.

verification plan:
  Run a degree <=6 enumeration and require:
    no degree <=4 holomorphic non-scalar 210 source self-coupling,
    no degree <=4 Kähler non-scalar 210 source/link metric,
    all allowed low-degree terms either scalar complete multiplets or already
      included Route-B/projector terms.
  If the check passes, add a source-sequestering proposition to TeX.  If it
  fails, use audit_source_leakage_after_wrel.py to scan the surviving leakage
  coefficient as a nuisance threshold.
```

Referee-style review response recorded 2026-05-07:

```text
overall assessment:
  The review is largely correct.  The new draft is much stronger than the
  earlier one, especially on the corrected 4pi convention, 54/210 projector
  algebra, PS Goldstone locking, and source-stabilization audits.  It is still
  a major-revision working draft rather than a submission-ready paper.

confirmed issues:
  1. Numerical cache mixing:
     paper/gut_framework.tex still contained older Goldstone-locking tolerance
     values |epsilon_G| = 7.074413e-3 at R=50 and 1.764167e-3 at R=200,
     while the self-consistent block-operator cache gives 1.109124e-2 and
     2.760820e-3.  The TeX was patched to the self-consistent values.

  2. UV perturbativity / Landau pole:
     Added code/audit_uv_perturbativity_landau.py.
     For N=1 SUSY Spin(10),
       d alpha_G^{-1}/d log mu = -b10/(2 pi),
       b10 = sum_R T(R) - 24.
     The documented complete drive pairs have
       sum T = 6 T(54) + 2 T(210) = 184,
       b10 = 160.
     This gives
       R=50:  Lambda_LP/MG = 4.42, alpha^{-1}(R MG) = -61.775,
       R=200: Lambda_LP/MG = 5.07, alpha^{-1}(R MG) = -93.557.
     Therefore the high-R mediator/source completion cannot be interpreted as
     a fully propagating perturbative Spin(10) UV completion if those large
     multiplets are active already at MG.

  3. Proton/flavor/reproducibility:
     Existing channel-specific proton replay is useful but remains a toy
     Wilson-coefficient estimate; full p -> K+ nu needs flavor rotations,
     dressing functions, short/long-distance factors, and lattice matrix
     elements.  The seesaw and Yukawa sectors still require full matrices and
     a reproducible CKM/PMNS fit.

new outputs:
  output/uv_perturbativity_landau/uv_landau_audit_summary.json
  output/uv_perturbativity_landau/uv_landau_audit_report.md
  output/uv_perturbativity_landau/uv_landau_audit.csv

paper update:
  Added a UV Perturbativity Above MG subsection with the b10 formula and
  scenario table.  The conclusion is now explicit: complete multiplets are
  projected-threshold silent but not beta-function silent.
```

Updated next task after UV audit:

```text
Resolve the interpretation of the large source/link/driver sector:
  Route U1: declare source/link/driver fields constrained spurions/auxiliary
            fields and state the cutoff EFT range explicitly;
  Route U2: lower R to be below the few-MG Landau scale and redo mediator
            threshold/proton scan;
  Route U3: search for a smaller-representation projector/source realization
            with sum T small enough to reach R=50--200 perturbatively.

The most honest next verification is U3-vs-U1:
  enumerate possible lower-index mediator/projector completions using 45, 16,
  10, and singlet spurions, and compare whether they can reproduce the
  P_X lift without introducing (6,2,2) or colored Goldstone leakage.  If not,
  write the final paper as a cutoff EFT with non-propagating source spurions.
```

Heartbeat status 2026-05-07 00:48 Asia/Taipei:

```text
overall status:
  Still incomplete.  The latest UV Landau audit converted one referee concern
  into a hard theorem-level obstruction: the high-R source/driver completion is
  not a perturbative propagating Spin(10) sector if the large 54/210 multiplets
  are active already at MG.

current obstacle:
  Decide whether the model is a cutoff EFT with constrained/non-propagating
  source spurions, or whether a lower-index projector/source realization can
  replace the 54/210 drive/source completion while preserving the verified
  P_X lift, Sigma_3 threshold, X_622 lifting, and Goldstone lock.

next attempted nontrivial idea:
  Search for a minimal-index projector realization.  The key algebraic target
  is still a polynomial filter equivalent to
    P_X = -(9/25)(F54-2)(F54+4/3),
  but the implementation should try to generate the two roots using smaller
  propagating representations plus spurionic vev insertions, so that sum T is
  small enough to keep Lambda_LP > R MG for R=50--200.

verification plan:
  1. Enumerate candidate mediator/filter blocks built from 45, 16+16bar, 10,
     and singlet spurions, allowing non-propagating source vevs but counting
     only propagating chiral multiplets in b10.
  2. For each candidate, compute effective Clebsch eigenvalues on
     Sigma_L, Sigma_R, Sigma8, and X_622.
  3. Reject candidates that leave X_622 light, move Sigma_R intermediate,
     generate colored-Goldstone mass, or require sum T large enough to put
     Lambda_LP below the mediator scale.
  4. If no candidate passes, update the TeX framing to explicitly state that
     the present construction is a cutoff EFT/spurion completion rather than a
     perturbative Spin(10) UV completion.
```

Heartbeat status 2026-05-07 01:20 Asia/Taipei:

```text
overall status:
  Still incomplete.  The UV perturbativity obstruction remains the active hard
  blocker; no later result has restored a perturbative high-R Spin(10) UV
  interpretation.

current obstacle:
  The verified threshold construction uses large complete 54/210
  source/driver multiplets.  These are harmless for projected one-loop
  threshold differences, but if propagating above MG they drive b10 positive
  enough to Landau-pole below R=50--200.

next attempted nontrivial idea:
  Make the next calculation a falsifiable small-index search rather than a
  prose choice.  Define a candidate score
    score = mismatch(P_X target) + Goldstone leakage penalty
            + X_622 leakage penalty + Landau penalty,
  where the Landau penalty is infinite unless Lambda_LP > R MG for the
  displayed R target.

verification plan:
  Implement a small enumerator for 45-only, 45+singlet, 45+16+16bar, and
  45+10 spurion-assisted filters.  For each, compute the effective diagonal
  filter on {Sigma_L,Sigma_R,Sigma8,X_622}, count propagating Dynkin index,
  and reject any candidate with b10 causing Lambda_LP/MG < R.  If all
  candidates fail, the TeX should be tightened to the cutoff-EFT/spurion
  interpretation rather than leaving this as a maybe.
```

Heartbeat status 2026-05-07 01:55 Asia/Taipei:

```text
overall status:
  Still incomplete.  The current state is a conditional Spin(10) threshold EFT
  with strong local algebraic checks, not a completed first-principles GUT.

current obstacle:
  The UV Landau-pole audit remains decisive for the propagating high-R
  interpretation.  The verified large 54/210 source/driver completion can be
  kept only as a cutoff-EFT/spurion mechanism unless a lower-index realization
  is found.

next attempted nontrivial idea:
  Treat the small-index search as a no-go/proof attempt: test whether the
  required filter can be generated by low-index propagating 45 mediators plus
  non-propagating scalar spurion insertions.  The goal is not merely to fit the
  four target eigenvalues, but to preserve the already verified constraints:
  Sigma_3 intermediate, Sigma_R at MG, X_622 lifted, and colored Goldstone
  exactly locked.

verification plan:
  Build a candidate enumerator with basis functions on the four fragments
  {Sigma_L,Sigma_R,Sigma8,X_622}.  For each candidate:
    - solve least-squares/exact interpolation to the P_X target;
    - compute required propagating Dynkin index and Lambda_LP/MG;
    - reject if the candidate needs non-scalar 54/210 propagating fields;
    - replay the surviving threshold vector through the corrected RGE/proton
      scan.
  If no candidate survives, write the no-go as a proposition and explicitly
  choose the spurion/cutoff-EFT interpretation in the paper.
```

Heartbeat status 2026-05-07 02:26 Asia/Taipei:

```text
overall status:
  Still incomplete.  The active blocker is unchanged: the threshold/model
  algebra is locally strong, but the high-R propagating UV completion is
  obstructed by the one-loop Spin(10) Landau-pole audit.

current obstacle:
  We need a mathematically checked alternative to the large 54/210
  source/driver sector, or else the paper must explicitly state that the
  source/projector sector is a non-propagating spurion/cutoff-EFT completion.

next attempted nontrivial idea:
  Compress the projector into a low-index filter basis.  Instead of starting
  from full 54/210 dynamical tensors, use the already verified four-fragment
  eigenvalue data as the target vector and search over low-index mediator
  blocks whose propagating content is 45-only or 45 plus small reps, with
  source vevs treated as fixed spurions.

verification plan:
  Candidate filters must pass four tests simultaneously:
    1. reproduce P_X on Sigma_L, Sigma_R, Sigma8, X_622 to numerical tolerance;
    2. keep Sigma_R and X_622 lifted near MG while retaining intermediate
       Sigma_3;
    3. leave the colored Goldstone eigenvalue exactly zero/eaten;
    4. satisfy Lambda_LP/MG > R for the intended mediator scale.
  Failure of this enumerator should be recorded as a no-go for perturbative
  high-R propagation and trigger a TeX rewrite toward cutoff-EFT framing.
```

Heartbeat status 2026-05-07 03:00 Asia/Taipei:

```text
overall status:
  Still incomplete, but the UV blocker is now sharper.  A low-index algebraic
  escape exists for the projector filter, yet it requires treating the F54
  direction as a spurion/constrained background rather than using the full
  propagating 54/210 alignment sector.

completed in this heartbeat:
  Added code/enumerate_low_index_projector_filters.py.
  Outputs:
    output/low_index_projector_filters/low_index_projector_filters_summary.json
    output/low_index_projector_filters/low_index_projector_filters_report.md
    output/low_index_projector_filters/low_index_projector_filters.csv

mathematical result:
  On {Sigma_L,Sigma_R,Sigma8,X_622},
    F54 = (2,2,-4/3,1/3),
    P_X = (0,0,0,1).
  The exact polynomial is
    P_X = -(9/25)(F54-2)(F54+4/3)
        = 0.96 + 0.24 F54 - 0.36 F54^2.
  A quadratic F54 spurion filter reproduces the target with max error
  2.22e-16 and propagating sumT=24 (three 45 fields), so b10=0 and R=200
  passes the one-loop Landau audit.

negative result:
  Linear F54 cannot reproduce the target (max error 7.27e-1).
  Including a propagating 210 in the low-index FD basis gives sumT=92,
  b10=68 and fails R=50 and R=200.  The documented large alignment sector
  has sumT=208, b10=184 and fails high-R propagation.

paper update:
  Added a Low-Index Projector Escape subsection after the UV perturbativity
  audit.  The paper now states explicitly that the high-R branch is viable only
  in a constrained-spurion/source-background interpretation unless a genuine
  small-representation alignment dynamics is constructed.

next obstacle:
  The remaining first-principles gap is now the origin of the F54 spurion:
  derive it from a low-index dynamical alignment sector, or declare it a
  background modulus in a cutoff EFT.

verification plan:
  Search for low-index dynamics that fixes the F54 direction without adding
  large propagating 54/210 pairs.  If unavailable, revise the theorem language
  so the final model is explicitly a conditional cutoff EFT with spurionic
  source/projector backgrounds.
```

Heartbeat status 2026-05-07 06:43 Asia/Taipei:

```text
overall status:
  Still incomplete.  The low-index projector audit closed the algebraic
  question for P_X, but it did not derive the F54 background from PSLT/Another
  Physics or from a perturbative low-index Spin(10) alignment sector.

current obstacle:
  The remaining hard gap is the status of the F54 direction.  The model is
  UV-safe at high R if F54 is a fixed spurion/background and only the 45
  mediator triplet propagates, but the current manuscript still lacks a
  first-principles or low-index dynamical origin for that background.

next attempted nontrivial idea:
  Recast the F54 direction as a constrained order parameter rather than a
  propagating multiplet.  Mathematically, treat F54 as a point on the
  traceless-symmetric orbit
    S = diag(-2,-2,-2,-2,-2,-2,3,3,3,3),
  modulo Spin(10), and ask whether a low-index Lagrange-multiplier sector can
  fix only the orbit invariants Tr S^2 and Tr S^3 without introducing a full
  propagating 54 alignment tower.

verification plan:
  1. Write a finite-dimensional orbit-stabilizer check for the F54 background:
     compute stabilizer SO(6)xSO(4), number of Goldstone/orbit directions, and
     invariant constraints needed to fix eigenvalue ratio -2:3.
  2. Count the propagating Dynkin index under two interpretations:
       (A) F54 as background/constrained spurion: count only 45 mediators;
       (B) F54 as propagating 54: count one 54 plus 45 mediators.
  3. Verify both interpretations against the Landau audit and the existing
     low-index projector filter.
  4. If no low-index dynamical stabilizer exists, update TeX theorem language
     to say explicitly: conditional cutoff EFT with a fixed F54 order
     parameter, not a fully perturbative UV-complete Spin(10) GUT.
```

Heartbeat status 2026-05-07 07:15 Asia/Taipei:

```text
overall status:
  Still incomplete.  The current construction has a verified low-index
  projector filter and a verified Landau-pole diagnosis, but it has not yet
  derived the F54 order parameter from first principles.

current obstacle:
  The distinction between a fixed F54 background and a propagating 54_H field
  is now the central theoretical issue.  The former keeps the high-R branch
  UV-safe in the one-loop Spin(10) audit; the latter is only safe if the
  alignment sector is drastically smaller than the previous 54/210 tower.

next attempted nontrivial idea:
  Prove an orbit-stabilizer proposition for the F54 background.  The candidate
  order parameter
    S = diag(-2^6, 3^4)
  has stabilizer SO(6)xSO(4), and the Clebsch map on two-forms gives
    (15,1,1): -4,
    (1,3,1),(1,1,3): 6,
    (6,2,2): 1.
  Normalizing the weak-adjoint value to 2 gives exactly
    F54 = (-4/3, 2, 1/3),
  hence the low-index polynomial P_X follows without needing 210 dynamics.

verification plan:
  Implement an orbit-stabilizer audit script that:
    - computes the stabilizer dimension 15+6=21 and orbit dimension 45-21=24;
    - checks the two-form Clebsch eigenvalues and multiplicities;
    - confirms P_X=(0,0,0,1) on {Sigma_L,Sigma_R,Sigma8,X_622};
    - compares Landau counts for background F54 versus propagating F54.
  If it passes, add a TeX proposition framing F54 as a fixed constrained
  order parameter.  If it fails, collapse the claim to cutoff-EFT spurion
  input with no dynamical alignment claim.
```

Orbit-stabilizer audit completed 2026-05-07 Asia/Taipei:

```text
status:
  Completed the finite-dimensional F54 orbit-stabilizer audit and synchronized
  the TeX draft.

files:
  code/audit_f54_orbit_stabilizer.py
  output/f54_orbit_stabilizer/f54_orbit_stabilizer_summary.json
  output/f54_orbit_stabilizer/f54_orbit_stabilizer_report.md
  output/f54_orbit_stabilizer/f54_two_form_spectrum.csv
  output/f54_orbit_stabilizer/f54_order_parameter_landau.csv

mathematical result:
  For
    S0 = diag(-2,-2,-2,-2,-2,-2,3,3,3,3),
  the checks give
    Tr S0 = 0,
    Tr S0^2 = 60,
    Tr S0^3 = 60,
    S0^2 - S0 - 6 I = 0.
  The stabilizer in so(10) is so(6)+so(4), with dimension 15+6=21.
  Therefore the orbit dimension is 45-21=24.

Clebsch result:
  On adjoint two-forms, F54 is proportional to s_i+s_j.  The script finds
    color-color: multiplicity 15, raw -4, normalized -4/3;
    weak-weak:   multiplicity 6,  raw  6, normalized 2;
    mixed:       multiplicity 24, raw  1, normalized 1/3.
  Thus
    P_X = -(9/25)(F54-2)(F54+4/3)
  gives P_X=(0,0,0,1) on {Sigma_L,Sigma_R,Sigma8,X_622}, with max error
  1.11e-16.

new nontrivial element:
  The same orbit can be generated by a single renormalizable 54_H cubic
  superpotential:
    W54 = m/2 Tr S^2 + lambda/3 Tr S^3.
  The projected F-term is
    F_S = m S + lambda(S^2 - Tr S^2 I/10).
  Since S0^2 - 6 I = S0, S=vS0 is F-flat for v=-m/lambda.
  With m=lambda=1, the numerical F-term residual is exactly 0 in the script.
  D-flatness follows from [S0^dagger,S0]=0.

UV/Landau result:
  fixed F54 background + 3x45:
    sumT=24, b10=0, R=50/200 pass.
  one propagating 54 + 3x45:
    sumT=36, b10=12, R=50/200 pass; at R=200,
    alpha_G^{-1}(R M_G)=31.244.
  previous large 54/210 tower + 3x45:
    sumT=208, b10=184, R=50/200 fail; at R=200,
    alpha_G^{-1}(R M_G)=-113.796.

paper update:
  Added a "F54 Orbit-Stabilizer Audit" subsection after the low-index
  projector escape.  The paper now states that F54 is valid as a fixed
  constrained order parameter, or as one low-index 54_H order parameter, but
  not as the previously enlarged propagating 54/210 source/driver tower.

remaining caveat:
  This closes the internal representation-theory consistency check for F54,
  but it does not derive the S0 orbit uniquely from PSLT/Another Physics.
  The honest claim remains conditional EFT input unless a deeper selection
  principle for the 6+4 traceless-symmetric orbit is found.

next suggested task:
  Do a one-54_H mass-spectrum audit around W54 to see whether the physical
  non-Goldstone 54_H fragments are all at MG or whether their splittings must
  be added to the threshold/proton scan.
```

Single-54_H Hessian audit completed 2026-05-07 Asia/Taipei:

```text
status:
  Completed the full traceless-symmetric 54-dimensional Hessian audit around
  W54 and replayed the resulting threshold vector through the corrected
  two-loop/proton cache.

files:
  code/audit_single_54_hessian_spectrum.py
  output/single_54_hessian/single_54_hessian_summary.json
  output/single_54_hessian/single_54_hessian_report.md
  output/single_54_hessian/single_54_threshold_replay.csv

mathematical derivation:
  With
    W54 = m/2 Tr S^2 + lambda/3 Tr S^3,
    S = v S0 + phi,
    v = -m/lambda,
  and phi traceless symmetric, the Hessian is
    delta F = m phi
      + lambda [v(S0 phi + phi S0) - 2v Tr(S0 phi) I/10].
  The complete numerical 54x54 Hessian gives:
    (20',1,1): multiplicity 20, eigenvalue +5m;
    (1,3,3):  multiplicity 9,  eigenvalue -5m;
    (6,2,2):  multiplicity 24, eigenvalue 0;
    (1,1,1):  multiplicity 1,  eigenvalue -m.
  Matrix rank is 30, zero modes are 24, matching the Spin(10)/PS Goldstone
  orbit tangent.

nontrivial new element:
  The 24 zero modes are exactly eaten Goldstones, so the one-loop chiral
  threshold must be Goldstone-subtracted.  The active physical vector is
    b54_phys = b_(20',1,1) + b_(1,3,3)
             = (16/5,0,8) + (18/5,6,0)
             = (34/5,6,8).
  The eaten (6,2,2) would have b=(26/5,6,4), and
    (34/5,6,8)+(26/5,6,4)=(12,12,12),
  confirming that the full 54 is universal before Goldstone subtraction.

threshold convention:
  Define
    kappa54 = M[(20',1,1),(1,3,3)]/MG = 5|m|/MG.
  Then
    Delta54_i = b54_phys_i log(1/kappa54)/(2 pi),
  and
    ||P Delta54||_2 = 2.265746375e-1 |log kappa54|.
  The radial singlet has M_rad/MG = kappa54/5 and no SM one-loop threshold.

numerical verification:
  The clean benchmark kappa54=1 gives Delta54=0 and preserves the R=200 point:
    alphaG^{-1}=41.363082,
    M_Sigma3=9.211965e14 GeV,
    M_Sigma8=3.887852e15 GeV,
    tau_d6=4.809711e35 yr,
    safe points=146.
  Nonzero kappa54 replay remains viable in the cached scan but shifts the
  fitted thresholds:
    kappa54=0.5: ||P Delta54||=1.570496e-1, safe=129,
                 M_Sigma3=7.126228e14 GeV.
    kappa54=1.1: ||P Delta54||=2.159487e-2, safe=151,
                 M_Sigma3=9.542956e14 GeV.
    kappa54=2.0: ||P Delta54||=1.570496e-1, safe=169,
                 M_Sigma3=1.190817e15 GeV.
    kappa54=5.0: ||P Delta54||=3.646578e-1, safe=196,
                 M_Sigma3=1.671976e15 GeV.

paper update:
  Added a Single-54_H Hessian and Threshold Audit subsection after the
  F54 orbit-stabilizer audit.  The paper now states that the clean benchmark
  should set 5|m|=MG so all non-Goldstone non-singlet 54_H fragments sit at
  MG, while the radial singlet is gauge-neutral.

remaining caveat:
  If kappa54 is not fixed to 1 by the breaking sector, it must be included as
  an explicit heavy-threshold parameter in the global scan.  The next hard
  step is to connect the condition 5|m|=MG to the vector mass normalization
  and check whether it is natural under the PS-breaking/gauge sector.

next suggested task:
  Derive the vector multiplet mass M_V for the same S0 normalization and
  express kappa54=5|m|/M_V in terms of lambda/g.  Then decide whether
  kappa54=1 is a mild coupling relation or a new tuning.
```

Single-54_H vector-mass normalization audit completed 2026-05-07 Asia/Taipei:

```text
status:
  Completed the vector multiplet mass normalization audit for the same S0
  convention as the 54_H Hessian scan and synchronized the TeX draft.

files:
  code/audit_54_vector_mass_normalization.py
  output/single_54_vector_mass/single_54_vector_mass_summary.json
  output/single_54_vector_mass/single_54_vector_mass_report.md
  output/single_54_vector_mass/vector_generator_norms.csv
  output/single_54_vector_mass/vector_coupling_relation.csv
  output/single_54_vector_mass/kappa54_lambda_over_g_scan.csv

normalization:
  K = Tr(S^dagger S)
  Tr_10(T_a T_b)=delta_ab
  g^2 A^2 ||T<S>||^2 = (1/2) M_V^2 A^2
  This is the SUSY chiral normalization used by the superpotential/Hessian
  scripts.  In a purely real (1/2)Tr(DS DS) convention the sqrt(2) below would
  be absorbed.

mathematical result:
  For a mixed broken generator
    T_{i alpha}=(E_{i alpha}-E_{alpha i})/sqrt(2),
  with i in the 6-dimensional -2 eigenspace and alpha in the 4-dimensional
  +3 eigenspace,
    ||[T_{i alpha},S0]|| = 5.
  There are 6*4=24 such broken generators; the remaining 21 generators are the
  so(6)+so(4) stabilizer and have zero tangent norm.

vector mass:
  M_V^2 = 2 g^2 |v|^2 ||T S0||^2 = 50 g^2 |v|^2,
  hence
    M_V = 5 sqrt(2) g |v|.
  Since F-flatness gives |v|=|m|/|lambda| and the non-Goldstone 54_H mass is
    M_54_phys = 5 |m|,
  the clean-threshold ratio is
    kappa54 = M_54_phys/M_V = |lambda|/(sqrt(2) g).

coupling relation:
  kappa54=1 is equivalent to
    |lambda|/g = sqrt(2) = 1.414213562.
  At the R=200 benchmark:
    alphaG^{-1}=41.363082,
    g_G=0.551186391,
    lambda_required=0.779495270.
  This is O(1) and perturbative, not a small-number tuning.

threshold tolerance:
  From the single-54 threshold audit,
    ||P Delta54||_2 = 0.2265746375 |log kappa54|.
  Requiring ||P Delta54||<1e-2 allows
    0.956824 < kappa54 < 1.045124,
    1.353154 < lambda/g < 1.478029.
  Requiring ||P Delta54||<1e-3 tightens this to
    0.995596 < kappa54 < 1.004423,
    1.407986 < lambda/g < 1.420469.

interpretation:
  The kappa54=1 point is a mild gauge-Yukawa locking condition, not a severe
  tuning.  However, ordinary N=1 supersymmetry does not force lambda=sqrt(2)g.
  Therefore the paper has three honest options:
    1. Minimal EFT: keep kappa54 as an explicit heavy-threshold scan parameter.
    2. Boundary locking: impose lambda=sqrt(2)g at M_G as a clean benchmark.
    3. UV target: seek a fixed-line/extended-symmetry reason for lambda/g=sqrt(2).

paper update:
  Added a "Vector Multiplet Mass and lambda/g Locking" subsection.  The paper
  now explicitly states the convention, derives M_V, and frames kappa54=1 as
  a mild but not yet symmetry-protected boundary condition.

next suggested task:
  Choose one of the three interpretations above.  The most publication-honest
  route is to keep kappa54 in the benchmark card and scan, while presenting
  lambda=sqrt(2)g as the clean locked sub-branch.  If we want a stronger claim,
  the next hard problem is a gauge-Yukawa fixed-line or extended-symmetry
  derivation of lambda/g=sqrt(2).
```

Kappa54 global scan and ordinary fixed-line diagnostic completed 2026-05-07 Asia/Taipei:

```text
status:
  Completed the requested upgrade: kappa54 is now a formal benchmark-card and
  global-scan coordinate.  The locked sub-branch lambda=sqrt(2)g is retained
  explicitly, and the ordinary N=1 gauge-Yukawa fixed-line option was tested.

files:
  code/scan_kappa54_global_fixedline.py
  output/kappa54_global_scan/kappa54_global_scan.csv
  output/kappa54_global_scan/gauge_yukawa_fixedline.csv
  output/kappa54_global_scan/kappa54_benchmark_cards.json
  output/kappa54_global_scan/kappa54_global_scan_summary.json
  output/kappa54_global_scan/kappa54_global_fixedline_report.md

explicit scan axis:
  Delta54_i(kappa54)
    = (34/5, 6, 8)_i log(1/kappa54)/(2 pi),
  with
    kappa54 = |lambda|/(sqrt(2) g).
  The locked card is
    kappa54=1, lambda=sqrt(2)g, Delta54=0.

locked benchmark cards:
  R=50:
    lambda=0.814931814, safe points=148,
    M_Sigma3=9.234854e14 GeV,
    tau_d6=4.026130e35 yr.
  R=200:
    lambda=0.779495270, safe points=146,
    M_Sigma3=9.211965e14 GeV,
    tau_d6=4.809711e35 yr.

non-locked diagnostics:
  Score-only best safe grid point:
    R=50, kappa54=5.00, lambda/g=7.071068,
    ||P Delta54||=3.646578e-1, safe points=196.
    This is not a clean/natural branch; lambda is large.
  Perturbative-lambda grid point with lambda<sqrt(4pi):
    R=50, kappa54=3.00, lambda/g=4.242641,
    ||P Delta54||=2.489177e-1, safe points=181.
    This is viable as a broad EFT scan point, but not a clean threshold.
  Clean-threshold grid point with ||P Delta54||<1e-2:
    R=50, kappa54=1.01, lambda/g=1.428356,
    lambda=0.822965, ||P Delta54||=2.254493e-3,
    safe points=148.
    This confirms that clean scan points stay close to the locked branch.

one-loop cubic invariant:
  In an orthonormal 54 basis,
    d_apq d_bpq = (14/5) delta_ab.
  Therefore
    gamma_54 = [(28/5) lambda^2 - 20 g^2]/(16 pi^2),
    beta_lambda/lambda = [(84/5) lambda^2 - 60 g^2]/(16 pi^2).
  With beta_g/g = b10 g^2/(16 pi^2), a one-loop fixed ratio satisfies
    (lambda/g)_*^2 = (60+b10)/(84/5).

ordinary N=1 no-go:
  The target lambda/g=sqrt(2) requires
    b10 = -26.4.
  But ordinary N=1 Spin(10) has
    b10 = sum_R T(R) - 24 >= -24
  for nonnegative-index chiral multiplets.  Hence ordinary one-loop N=1
  gauge-Yukawa flow cannot explain the locked value.

fixed-line numerical audit:
  single 54 only:
    b10=-12, fixed lambda/g=1.690309, fixed kappa54=1.195229.
  54 plus three 45 mediators:
    b10=12, fixed lambda/g=2.070197, fixed kappa54=1.463850.
  54 plus minimal flavor Higgs:
    b10=58, fixed lambda/g=2.650247, fixed kappa54=1.874008.
  54 plus projector plus flavor Higgs:
    b10=82, fixed lambda/g=2.907298, fixed kappa54=2.055770.
  large 54/210 tower:
    b10=184, fixed lambda/g=3.811012, fixed kappa54=2.694792.

paper update:
  Added a "kappa54 Benchmark Cards and Fixed-Line Diagnostic" subsection.
  The paper now separates:
    1. minimal EFT route: scan kappa54 explicitly,
    2. locked-card route: impose lambda=sqrt(2)g as a clean boundary branch,
    3. UV route: derive sqrt(2) using extended symmetry or a nonordinary
       fixed-line mechanism.

next suggested task:
  Do not try to claim ordinary N=1 fixed-line protection.  The next hard
  theoretical task is to build and test one concrete UV locking mechanism that
  evades the b10>=-24 obstruction.  Three candidates to test:
    A. quasi-extended-supersymmetric Higgsing relation,
    B. constrained composite 54 order parameter,
    C. conformal threshold sector with extra anomalous dimensions.
  Each candidate must output a calculable lambda/g prediction and a threshold
  spectrum that can be fed back into the RGE/proton scan.
```

UV-locking mechanism audit completed 2026-05-07 Asia/Taipei:

```text
status:
  Tested three routes for evading the ordinary N=1 b10>=-24 obstruction:
    A. quasi-extended-supersymmetric/link Higgsing,
    B. constrained/composite 54 spectral orbit,
    C. conformal threshold fixed-line with extra anomalous dimensions.
  The recommended route is now B: constrained/composite 54 orbit.

files:
  code/audit_uv_locking_mechanisms.py
  output/uv_locking_mechanisms/uv_locking_mechanism_summary.json
  output/uv_locking_mechanisms/uv_locking_mechanism_report.md
  output/uv_locking_mechanisms/constrained_54_jacobian_spectrum.csv
  output/uv_locking_mechanisms/conformal_required_gamma.csv
  output/uv_locking_mechanisms/mechanism_scorecard.csv

route A: quasi-extended/link Higgsing:
  Idea:
    Put the 54 fragment inside a protected link multiplet so that an
    N=2-like gauge-Higgs relation gives M_link=M_V and hence kappa54=1.
  Group-theory check:
    10 x 10 = 1 + 45 + 54 under diagonal Spin(10),
    T(10 x 10)=20=8+12.
  Threshold check:
    If the whole 1+45+54 link is degenerate at MG, its nonuniversal one-loop
    threshold is zero.
  Status:
    Conditional.  It still needs an explicit Spin(10) link construction that
    proves the 54 fragment, not only adjoint fragments, inherits the extended
    mass locking.

route B: constrained/composite 54 spectral orbit:
  Define the order-parameter orbit by
    S=S^T, Tr S=0, S^2-S-6 I=0.
  The polynomial roots are -2 and 3.  Trace zero forces multiplicities
    (n_-,n_+)=(6,4),
  so every point is Spin(10)-conjugate to
    S0=diag(-2^6,3^4).
  The stabilizer is SO(6)xSO(4), so the orbit dimension is
    45-15-6=24.

  Linearized constraint:
    delta(S^2-S-6I)=S0 deltaS + deltaS S0 - deltaS.
  Block coefficients:
    color-color: -5,
    weak-weak: +5,
    color-weak: 0.
  Therefore all normal color-color and weak-weak symmetric fluctuations are
  removed, modulo the traceless relation:
    [6*7/2 + 4*5/2] - 1 = 30 removed directions.
  The remaining 6*4=24 directions are exactly the Spin(10)/PS orbit tangents
  and are eaten after gauging.

  Numerical verification:
    polynomial residual norm = 0,
    constraint Jacobian rank/nullity = 30/24,
    orbit tangent rank = 24,
    nonuniversal single-54 threshold = 0.
  Interpretation:
    This evades the lambda/g fixed-line obstruction because there is no
    elementary propagating non-Goldstone 54_H threshold to lock.  F54 becomes
    a constrained order parameter.  If the Lagrange multiplier/source sector
    is dynamical rather than auxiliary/composite, its complete multiplet
    spectrum must still be audited.

route C: conformal threshold fixed-line:
  Add an anomalous contribution
    beta_lambda/lambda =
      [(84/5)lambda^2 - 60g^2]/(16pi^2) + 3 gamma_CFT.
  At lambda^2=2g^2, the ordinary coefficient is -26.4, so
    3 gamma_CFT = (b10+26.4) g^2/(16pi^2).
  At R=200, g=0.551186391:
    b10=-12: gamma_CFT=9.234608e-3,
    b10=12:  gamma_CFT=2.462562e-2,
    b10=58:  gamma_CFT=5.412507e-2,
    b10=82:  gamma_CFT=6.951608e-2,
    b10=184: gamma_CFT=1.349279e-1.
  Status:
    Algebraically possible, but unbuilt.  The anomalous dimension must track
    g^2, and the charged conformal-sector thresholds must be fed back into the
    RGE/proton scan.

paper update:
  Added a "UV Locking Mechanism Audit" subsection.  It records the three
  routes and recommends the constrained/composite 54 orbit as the strongest
  current option.

next suggested task:
  Implement route B at action level:
    1. write W_orbit with explicit auxiliary/composite multipliers for
       S^2-S-6I=0 and Tr S=0,
    2. prove F-flatness and D-flatness on the constrained orbit,
    3. audit whether multiplier/source fields are auxiliary, complete
       degenerate multiplets, or new thresholds,
    4. feed any non-auxiliary source spectrum back into the RGE/proton scan.
```

Heartbeat progress check 2026-05-07 08:14 Asia/Taipei:

```text
completion status:
  The global task is not complete.  The PSLT/Another-Physics-to-GUT claim has
  been reduced to a conditional Spin(10) EFT branch, and the current hardest
  open point is now the action-level realization of the constrained/composite
  54 spectral orbit.

current obstacle:
  Route B has a strong algebraic orbit result, but it is not yet an explicit
  action-level sector.  We still must decide whether the multipliers enforcing
    S^2-S-6I=0, Tr S=0
  are auxiliary constraints, complete degenerate propagating multiplets, or
  a composite/source sector with its own threshold vector.

next attempted nontrivial idea:
  Build W_orbit as a Spin(10)-covariant constrained-order-parameter sector:
    W_orbit = <Xi, S^2-S-6I> + xi Tr S
  or its traceless-projected equivalent.  Then compute all F-terms, D-terms,
  and the local Hessian around S0=diag(-2^6,3^4).  The creative point is to
  treat F54 as a spectral projector/orbit variable rather than an elementary
  radial 54_H field, which removes the kappa54 threshold instead of tuning it.

verification plan:
  1. Symbolically derive F_Xi=0, F_xi=0, F_S=0 conditions and identify which
     fields must be auxiliary or source-like.
  2. Numerically construct the Hessian in the 54+multiplier component basis.
  3. Verify that the physical non-Goldstone 54 threshold remains absent, or
     else record the exact source-spectrum beta vector.
  4. Feed any nonzero threshold vector back into the corrected RGE/proton scan.
  5. Synchronize the TeX section and benchmark cards after the Hessian audit.
```

Heartbeat progress check 2026-05-07 08:45 Asia/Taipei:

```text
completion status:
  Still incomplete.  No new proof closes the full conditional Spin(10) model
  yet; the next required deliverable remains the action-level constrained
  orbit sector.

current obstacle:
  The algebraic constrained orbit proves that the normal 54 modes can be
  removed, but the paper has not yet shown an explicit W_orbit Hessian with
  multiplier/source fields classified as auxiliary, complete degenerate
  multiplets, or threshold-generating states.

next attempted nontrivial idea:
  Treat the orbit constraint as a holomorphic matrix equation but project the
  multiplier Xi onto the traceless-symmetric 54 dual, so F_S does not force an
  unwanted scalar identity component.  Compare this projected W_orbit with the
  unprojected <Xi,S^2-S-6I> form to see which version has the cleaner
  auxiliary spectrum.

verification plan:
  Construct the component Hessian for both projected and unprojected
  multiplier choices, count zero modes and massive pairs, then accept only a
  version whose non-Goldstone threshold vector is either zero or a complete
  Spin(10) multiplet contribution that can be fed into the existing
  RGE/proton scripts.
```

Orbit-superpotential Hessian audit completed 2026-05-07 09:16 Asia/Taipei:

```text
status:
  Made concrete progress on route B.  A component Hessian audit now compares
  unprojected, traceless-projected, and normal-bundle multiplier choices for
    W^(2)=<delta Xi, J(delta S)>,
    J(delta S)=S0 deltaS + deltaS S0 - deltaS.

files:
  code/audit_orbit_superpotential_hessian.py
  output/orbit_superpotential_hessian/orbit_superpotential_hessian_summary.json
  output/orbit_superpotential_hessian/orbit_superpotential_hessian_report.md
  output/orbit_superpotential_hessian/orbit_superpotential_hessian_cases.csv

results:
  unprojected symmetric Xi55:
    rank(J)=30, S-nullity=24, Xi-nullity=25,
    Hessian zero modes=49.
    Reject as a dynamical multiplier because it leaves 25 extra massless
    multiplier modes.  It is acceptable only as a purely auxiliary constraint.

  traceless projected Xi54:
    rank(J)=30, S-nullity=24, Xi-nullity=24,
    Hessian zero modes=48.
    Reject as a dynamical multiplier because it leaves 24 extra massless
    multiplier modes.  It is acceptable only if auxiliary or further
    gauge-fixed/quotiented.

  normal-bundle Xi30:
    rank(J)=30, S-nullity=24, Xi-nullity=0,
    Hessian dimension=84, Hessian rank=60, zero modes=24.
    All nonzero singular values are 5 to numerical precision.
    This is the best action-level candidate: it pairs all 30 normal S modes
    and leaves only the 24 Goldstone orbit tangents.

threshold consequence:
  If Xi30 is auxiliary/composite:
    Delta b_orbit = (0,0,0).
  If Xi30 is promoted to a propagating chiral sector:
    Delta b >= 2 b54_phys = (68/5, 12, 16),
  unless the sector is exactly at the matching scale or completed into a
  universal multiplet.  Therefore the clean route requires an auxiliary or
  composite normal-bundle constraint, not a generic dynamical Xi54/Xi55 field.

paper update:
  Added an "Orbit-Superpotential Hessian Audit" subsection to the TeX draft.

next obstacle:
  Formalize the normal-bundle multiplier globally enough to be Spin(10)
  covariant.  Locally it is the image of J at S0; globally it should be the
  conormal bundle to the spectral orbit, or an equivalent auxiliary/composite
  source.  Need prove that using this conormal-bundle constraint is compatible
  with supersymmetric F-flatness and gauge D-flatness.

next verification plan:
  1. Write the conormal-bundle version of W_orbit in invariant language.
  2. Show F_Xi imposes C(S)=0 only in normal directions while F_S is solved
     at Xi=0.
  3. Verify D^a=S^\dagger T^a S vanishes on the real symmetric orbit.
  4. If any conormal source is made propagating, feed its threshold vector
     into the existing RGE/proton scan.
```

Conormal F/D-flatness audit completed 2026-05-07 09:48 Asia/Taipei:

```text
status:
  Advanced route B from local Hessian counting to an explicit conormal-bundle
  F-flatness and D-flatness check over sampled Spin(10) orbit points.

files:
  code/verify_conormal_orbit_flatness.py
  output/conormal_orbit_flatness/conormal_orbit_flatness_summary.json
  output/conormal_orbit_flatness/conormal_orbit_flatness_report.md
  output/conormal_orbit_flatness/conormal_orbit_flatness_samples.csv

mathematical setup:
  C(S)=S^2-S-6I,
  J_S(deltaS)=S deltaS + deltaS S - deltaS.
  The conormal superpotential is locally
    W_conormal=<Xi_N,C(S)>,
    Xi_N in N^*_S O_54 ~= im J_S.
  F-terms:
    F_Xi=P_N C(S),
    F_S=J_S^dagger Xi_N.
  Hence on C(S)=0 with Xi_N=0:
    F_Xi=0, F_S=0.

D-flatness proof:
  The SO(10) action on S is S -> O S O^T, so T.S = TS-ST.
  For real symmetric S and antisymmetric T,
    D_T=<S,T.S>=Tr[S(TS-ST)]
       =Tr(TS^2)-Tr(S^2T)=0.
  Thus every real orbit point S=O S0 O^T is D-flat.

numerical verification:
  Samples: S0 plus five random SO(10)-conjugate points.
  All samples satisfy:
    ||C(S)|| <= 1.672e-14,
    ||D|| <= 1.682e-15,
    rank J_S = 30,
    dim ker J_S = 24,
    tangent rank = 24.

paper update:
  Added a "Conormal F- and D-Flatness Check" subsection to the TeX draft.

current obstacle:
  Flatness is now verified.  The remaining hard issue is UV/model-building:
  Xi_N must be auxiliary/composite, or if propagating it must form a complete
  degenerate threshold sector and be fed into the RGE/proton scan.

next attempted nontrivial idea:
  Construct a minimal auxiliary-source implementation of Xi_N as a conormal
  Lagrange multiplier rather than a chiral propagating 54/55.  If this cannot
  be made precise, define a fallback propagating normal-pair threshold vector
    Delta b >= (68/5,12,16)
  and scan whether the corrected branch survives.

verification plan:
  1. Write the auxiliary-source charge/representation assignment.
  2. Check whether Xi_N has a kinetic term in the effective action.
  3. If no kinetic term, record Delta b=0 and close the kappa54-locking issue.
  4. If kinetic, feed (68/5,12,16) with a mass scale into the threshold/proton
     scripts and determine whether the branch remains viable.
```

Propagating Xi_N threshold fallback scan completed 2026-05-07 10:21 Asia/Taipei:

```text
status:
  Tested the fallback case where Xi_N is not auxiliary/composite but propagates
  as the normal-pair chiral sector found by the Hessian audit.

files:
  code/scan_xin_propagating_threshold.py
  output/xin_propagating_threshold/xin_propagating_threshold_summary.json
  output/xin_propagating_threshold/xin_propagating_threshold_report.md
  output/xin_propagating_threshold/xin_propagating_threshold_scan.csv

threshold:
  b_XiN = 2 b54_phys = (68/5, 12, 16).
  For M_XiN=kappa_XiN MG:
    Delta_i^XiN = b_i^XiN log(1/kappa_XiN)/(2 pi).
  Projected size:
    ||P Delta_XiN||_2 = 0.453149275 |log kappa_XiN|.

clean threshold windows:
  ||P Delta_XiN||<1e-2:
    0.978174 < kappa_XiN < 1.022313.
  ||P Delta_XiN||<1e-3:
    0.997796 < kappa_XiN < 1.002209.

selected scan results:
  R=50:
    kappa=0.50: ||P Delta||=3.140991e-1, safe=107,
                M_Sigma3=5.526432e14 GeV, tau_d6=3.715899e35 yr.
    kappa=1.00: ||P Delta||=0, safe=148,
                M_Sigma3=9.234854e14 GeV, tau_d6=4.026130e35 yr.
    kappa=1.01: ||P Delta||=4.508985e-3, safe=149,
                M_Sigma3=9.303172e14 GeV, tau_d6=4.030674e35 yr.
    kappa=2.00: ||P Delta||=3.140991e-1, safe=192,
                M_Sigma3=1.543175e15 GeV, tau_d6=4.348797e35 yr.
  R=200:
    kappa=0.50: ||P Delta||=3.140991e-1, safe=107,
                M_Sigma3=5.512735e14 GeV, tau_d6=4.470054e35 yr.
    kappa=1.00: ||P Delta||=0, safe=146,
                M_Sigma3=9.211965e14 GeV, tau_d6=4.809711e35 yr.
    kappa=1.01: ||P Delta||=4.508985e-3, safe=148,
                M_Sigma3=9.280114e14 GeV, tau_d6=4.814677e35 yr.
    kappa=2.00: ||P Delta||=3.140991e-1, safe=190,
                M_Sigma3=1.539350e15 GeV, tau_d6=5.161804e35 yr.

interpretation:
  A propagating Xi_N normal pair does not immediately kill the branch; the
  corrected scan can absorb it.  But it becomes a new nonuniversal threshold
  parameter.  For a clean paper-level branch, Xi_N must be auxiliary/composite,
  locked within about 2.2% of MG, or completed into a universal degenerate
  threshold sector.

paper update:
  Added a "Propagating Xi_N Fallback Threshold" subsection.

current obstacle:
  Decide whether to commit to auxiliary/composite Xi_N as an assumption, or
  enlarge the benchmark card with kappa_XiN as a new threshold coordinate.

next verification plan:
  If auxiliary/composite is adopted, write the precise EFT assumption and close
  the kappa54-locking sector.  If not, merge kappa_XiN into the global
  benchmark cards and proton scan.
```

Heartbeat closure update 2026-05-07 10:53 Asia/Taipei:

```text
completion status:
  Full GUT task remains incomplete, but the kappa54-locking subproblem is now
  conditionally closed.

conditional closure statement:
  Under assumptions
    A1. S is a constrained spectral-orbit order parameter:
        S^2-S-6I=0, Tr S=0;
    A2. Xi_N is auxiliary/composite, not a propagating chiral multiplet;
    A3. the 24 orbit tangents are eaten Goldstone multiplets,
  the kappa54 sector contributes no nonuniversal threshold:
    Delta b_54_orbit = 0,
    Delta b_XiN_aux = 0.

locked cards retained:
  R=50:
    safe=148, M_Sigma3=9.234854e14 GeV, tau_d6=4.026130e35 yr.
  R=200:
    safe=146, M_Sigma3=9.211965e14 GeV, tau_d6=4.809711e35 yr.

fallback if A2 is rejected:
  Add kappa_XiN=M_XiN/MG as a new benchmark coordinate with
    b_XiN=(68/5,12,16).
  Clean threshold requires
    0.978174 < kappa_XiN < 1.022313
  for ||P Delta_XiN||<1e-2.

paper update:
  Added "Conditional Closure of the kappa54-Locking Sector" to the TeX draft.

current obstacle:
  The remaining hard blockers have shifted away from kappa54 locking.  The
  most important outstanding paper-level issues are now:
    1. make the CP1/O(2) Yukawa geometry action-level or explicitly downgrade
       it to a texture ansatz,
    2. provide a full reproducible flavor/seesaw benchmark,
    3. complete channel-specific dimension-five proton decay,
    4. decide whether kappa_XiN is an assumption (auxiliary/composite) or a
       benchmark-card threshold axis.

next attempted nontrivial idea:
  Move to the flavor/Yukawa geometry blocker: replace the non-covariant
  int psi_i psi_j h dmu expression by a bundle-covariant O(-4)-valued kernel
  or a Hermitian Toeplitz operator, then rerun singular-value hierarchy scans.

verification plan:
  1. Define the coordinate-invariant Yukawa functional.
  2. Regenerate Yukawa matrices and singular-value ratios.
  3. Check whether the previous seesaw/proton conclusions survive.
  4. Synchronize TeX, roadmap, and benchmark cards.
```

Heartbeat update 2026-05-07 11:25 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete, but the CP1/O(2) Yukawa covariance
  blocker has a concrete action-level resolution.

result:
  The legacy holomorphic texture
    Y_ij = int psi_i psi_j h_a dmu_FS
  is not coordinate-invariant if h_a is an ordinary scalar, because
    psi_i psi_j in H^0(CP1,O(4)).
  It is promoted to a covariant superpotential functional by declaring the
  Higgs functional to be an O(-4)-valued dual density:
    Y_ij = <H_a, psi_i psi_j>,
    H_a in Gamma_sm(O(-4)) tensor Omega^{1,1}.

numerical audit:
  O(2) Gram max error = 1.998e-15.
  O(4) Gram max error = 3.775e-15.
  Product-map reconstruction max error = 8.043e-15.
  Veronese identity psi_1^2=2 psi_0 psi_2 error = 9.930e-16.
  Legacy direct-dual reconstruction errors:
    up=1.319e-16, down=1.667e-16,
    charged_lepton=7.633e-17, neutrino_dirac=5.222e-18.

Toeplitz alternative:
  The Hermitian Toeplitz functional
    T_ij = int psi_i^* h_a psi_j dmu_FS
  is coordinate-invariant for scalar h_a and can generate hierarchies, but it
  naturally belongs to the Kahler/wavefunction sector unless an additional
  holomorphic projection is specified.  Minimal two-center Toeplitz scan:
    up: found (4.636e-4, 1.360e-2), target (1e-5, 7e-3);
    down: found (1.109e-3, 1.995e-2), target (1e-3, 2e-2);
    charged_lepton: found (4.828e-4, 2.956e-2), target (3e-4, 6e-2);
    neutrino_dirac: found (1.015e-2, 1.974e-1), target (1e-2, 2e-1).

paper update:
  Added "Covariant O(2) Yukawa functional audit" to paper/gut_framework.tex.

current obstacle:
  The action-level Yukawa map is now defined, but the benchmark cards still
  need to expose the O(-4) dual coefficients, full Yukawa matrices, basis
  convention, and the downstream seesaw reconstruction.

next attempted nontrivial idea:
  Convert the O(-4) dual-density coefficients into machine-readable benchmark
  cards and rerun the seesaw/flavor reproducibility audit using the exact
  matrices rather than singular-value ratios alone.

verification plan:
  1. Export exact O(-4) dual coefficients and Y_u,Y_d,Y_e,Y_nu matrices.
  2. Regenerate m_D, m_nu, M_R with explicit PMNS/Takagi conventions.
  3. Check whether the existing proton and RGE benchmarks are unchanged.
  4. Synchronize TeX appendix tables with the benchmark JSON/CSV files.
```

Heartbeat update 2026-05-07 12:03 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete, but the Yukawa/seesaw reproducibility
  blocker is substantially reduced.

new script:
  code/export_flavor_benchmark_card.py

new outputs:
  output/flavor_benchmark/flavor_benchmark_card.json
  output/flavor_benchmark/dual_density_coefficients.csv
  output/flavor_benchmark/flavor_benchmark_report.md

result:
  The O(-4) dual-density branch now exports:
    product Clebsch tensor C_ij^m,
    dual coefficients a_m^(a),
    normalized Y_u,Y_d,Y_e,Y_nu matrices,
    U_e, U_PMNS convention,
    m_D, m_nu, M_R,
    trace-lift Majorana fit.

numerical audit:
  O(2) Gram error = 1.998e-15.
  O(4) Gram error = 3.775e-15.
  product-map reconstruction = 8.043e-15.

  Direct-dual normalized reconstruction errors:
    up             = 1.888e-15
    down           = 1.111e-15
    charged_lepton = 1.554e-15
    neutrino_dirac = 1.225e-15

  Exact-card seesaw:
    M1,M2,M3 = 2.599776e10, 9.144789e13, 3.105386e15 GeV.
    theta_norm = 4.393070e-11.
    seesaw residual = 2.778764e-12.
    light-mass residual = 2.012888e-12.
    PMNS sin^2 = (0.304000, 0.022200, 0.573000).
    trace-lift residual = 2.907738e-16.

paper update:
  Added "Flavor benchmark-card reproducibility" to paper/gut_framework.tex.

current obstacle:
  The exact flavor card is now reproducible, but it is still not a full
  phenomenological flavor fit.  It does not yet fit quark masses, charged
  lepton masses, CKM, PMNS, and proton-decay flavor rotations simultaneously.

next attempted nontrivial idea:
  Promote the exact O(-4) Yukawa card from hierarchy benchmark to a small
  complex-coefficient flavor fit: allow controlled sector-dependent
  dual-density perturbations and fit CKM/PMNS while preserving the Veronese
  structure and seesaw trace-lift.

verification plan:
  1. Build a flavor objective using Y_u,Y_d,Y_e,Y_nu from the exported card.
  2. Add unitary rotations and extract CKM/PMNS observables.
  3. Fit or bound quark/lepton mass ratios and mixing angles.
  4. Feed the resulting flavor rotations into channel-specific d=5 proton
     decay, especially p -> K+ nu_bar.
```

Heartbeat update 2026-05-07 12:34 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The exact O(-4) flavor card now has
  a first full-observable audit, and it fails CKM as expected.

new script:
  code/audit_flavor_fit_observables.py

new outputs:
  output/flavor_fit/flavor_observable_audit.json
  output/flavor_fit/flavor_observable_audit_report.md
  output/flavor_fit/ckm_current_vs_target.csv

derivation:
  From exact matrices,
    H_u = Y_u Y_u^dagger = U_u D_u^2 U_u^dagger,
    H_d = Y_d Y_d^dagger = U_d D_d^2 U_d^dagger,
    V_CKM = U_u^dagger U_d.
  Keeping D_d fixed, a CKM-only down-sector target is
    H_d^target = V_CKM^target D_d^2 (V_CKM^target)^dagger
  in the up-mass basis.

numerical audit:
  Mass hierarchy log scores remain small:
    up=8.325e-3,
    down=1.558e-3,
    charged_lepton=9.588e-4,
    neutrino_dirac=1.537e-3.

  Current exact-card CKM:
    |V_us| = 6.702511e-1,
    |V_cb| = 5.175675e-1,
    |V_ub| = 3.726974e-1,
    J      = 3.140935e-2.

  Internal target used only for local audit:
    |V_us| = 2.249985e-1,
    |V_cb| = 4.099972e-2,
    |V_ub| = 3.700000e-3,
    J      = 3.097062e-5.

  CKM magnitude log-score = 5.449970.

  Minimal down-Hermitian deformation with down singular values fixed:
    ||Delta H_d||_F / ||H_d||_F = 8.964034e-1.
    ||Delta H_d||_2 / ||H_d||_2 = 6.339201e-1.
    ||offdiag Delta H_d||_F / y_b^2 = 7.412834e-1.
    max |offdiag Delta H_d| / y_b^2 = 3.950184e-1.

paper update:
  Added "Flavor observable audit" to paper/gut_framework.tex.

current obstacle:
  The O(-4) dual-density card is now a reproducible hierarchy/seesaw
  benchmark, but not a full flavor fit.  CKM is far too large, especially
  |V_ub|.  Proton d=5 cannot be made channel-specific until these flavor
  rotations are fitted.

next attempted nontrivial idea:
  Add a controlled left-misalignment sector.  The cleanest three candidates
  are:
    1. constrained 120_H antisymmetric contribution,
    2. Toeplitz/Kahler canonical-normalization metric,
    3. small O(-4) dual-density perturbations around the exported card.
  Fit CKM first while preserving the successful mass hierarchy and seesaw
  trace-lift, then feed the rotations into p -> K+ nu_bar.

verification plan:
  1. Build a small objective for mass ratios + CKM magnitudes + Jarlskog.
  2. Scan the three misalignment mechanisms separately.
  3. Reject mechanisms that require O(1) destruction of the hierarchy card.
  4. Export the fitted rotations and replay d=5 proton decay channel by channel.
```

Heartbeat update 2026-05-07 13:12 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The first candidate CKM repair
  mechanism, a down-sector effective 120_H antisymmetric perturbation, has
  been tested and rejected in its one-sector form.

new script:
  code/scan_120h_ckm_misalignment.py

new outputs:
  output/flavor_120h_scan/scan_120h_ckm_misalignment.json
  output/flavor_120h_scan/scan_120h_ckm_misalignment_report.md
  output/flavor_120h_scan/scan_120h_ckm_bounds.csv

derivation:
  Add a complex antisymmetric family matrix A to the exact down Yukawa card:
    Y_d -> Y_d + A,  A^T = -A.
  Keep Y_u fixed and compute
    V_CKM = U_u^dagger U_d
  from the left eigensystems of Y_u Y_u^dagger and
    (Y_d+A)(Y_d+A)^dagger.
  Optimize the six real parameters of A against CKM magnitudes, Jarlskog, and
  down mass ratios.

numerical audit:
  Component bounds scanned:
    0.02, 0.05, 0.10, 0.20, 0.50, 1.00.

  Best point:
    |V_us| = 2.936512e-1,
    |V_cb| = 4.390998e-1,
    |V_ub| = 2.746715e-1,
    |J|    = 3.097151e-5.

  Down hierarchy is preserved:
    y_d/y_b = 1.009625e-3,
    y_s/y_b = 2.295305e-2.

  Shift size:
    ||A||_F / ||Y_d||_F = 2.563590e-1,
    ||A||_2 / ||Y_d||_2 = 1.813057e-1.

  CKM magnitude log-score only improves from 5.449970 to 4.573016, so the
  one-sector 120_H correction fails mainly because |V_cb| and |V_ub| remain
  much too large.

paper update:
  Added "Effective 120_H down-sector audit" to paper/gut_framework.tex.

current obstacle:
  A one-sector antisymmetric perturbation can preserve hierarchy and tune J,
  but it cannot make CKM small.  The obstruction appears structural rather
  than a lack of scan range.

next attempted nontrivial idea:
  Do not enlarge the same one-sector scan.  Move to either:
    1. Spin(10) Clebsch-correlated 120_H contributions across u,d,e,nu, or
    2. Toeplitz/Kahler canonical-normalization metric acting on left-handed
       families.
  The second route may be more efficient because it directly rotates the
  shared left-handed Q and L multiplets without destroying holomorphic
  singular hierarchies.

verification plan:
  1. Build a Toeplitz/Kahler metric K_Q on the CP1 O(2) family space.
  2. Canonically normalize Y_u,Y_d via K_Q^{-1/2}.
  3. Scan whether CKM can be made small while preserving mass ratios and the
     exact seesaw card.
  4. If successful, export the rotations for d=5 proton decay; if not, return
     to a full Clebsch-correlated 120_H sector.
```

Heartbeat update 2026-05-07 14:04 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The second candidate CKM repair
  mechanism, an effective Toeplitz/Kahler left-handed Q metric, has been
  tested.  It improves the obstruction but is not sufficient as a Q-only
  solution.

new script:
  code/scan_toeplitz_kahler_ckm.py

new outputs:
  output/flavor_kahler_scan/scan_toeplitz_kahler_ckm.json
  output/flavor_kahler_scan/scan_toeplitz_kahler_ckm_report.md
  output/flavor_kahler_scan/scan_toeplitz_kahler_ckm.csv

derivation:
  In finite H^0(CP1,O(2)), a Hermitian endomorphism can be represented as a
  Berezin-Toeplitz operator with sufficiently general real symbol.  The scan
  uses
    K_Q = exp(G),  G=G^dagger, Tr G=0,
    Y_u,d -> K_Q^{-1/2} Y_u,d.
  CKM is recomputed from the left eigensystems of the canonical matrices.

numerical audit:
  Raw exact-card CKM score was 5.449970.
  Down-only 120_H best CKM score was 4.573016.
  Q-only Toeplitz/Kahler best mass-preserving CKM score is 3.370088.

  Best point:
    |V_us| = 5.778595e-1,
    |V_cb| = 3.501359e-2,
    |V_ub| = 2.271854e-1,
    |J|    = 3.054788e-5.

  Mass ratios:
    y_u/y_t = 7.185015e-6,
    y_c/y_t = 6.244757e-3,
    y_d/y_b = 6.850816e-4,
    y_s/y_b = 1.555073e-2.

  Metric size:
    cond(K_Q) = 3.145789e1,
    span(G)  = 3.448650.

verdict:
  The K_Q route is more promising than down-only 120_H because it suppresses
  |V_cb| to near the target scale, but it leaves |V_us| and |V_ub| much too
  large and requires a sizable metric condition number.  Therefore Q-only
  Kahler normalization is not a complete solution.

paper update:
  Added "Toeplitz/Kahler metric audit" to paper/gut_framework.tex.

current obstacle:
  CKM remains the main blocker before channel-specific d=5 proton decay can be
  meaningfully replayed.  Two simple one-sector mechanisms have now been
  rejected or found insufficient.

next attempted nontrivial idea:
  Move to a correlated flavor model:
    A. K_16 or Pati-Salam correlated Kahler metrics acting simultaneously on
       Q,L,u^c,d^c,e^c,nu^c with seesaw replay; or
    B. full Clebsch-correlated 10_H + overline{126}_H + 120_H Yukawa fit.
  Route A is numerically cheaper and directly tests whether wavefunction
  geometry can handle CKM without destroying PMNS/seesaw.

verification plan:
  1. Implement correlated K_16/K_PS canonical normalization.
  2. Recompute Y_u,Y_d,Y_e,Y_nu, CKM, PMNS, and M_R.
  3. Accept only if mass ratios, CKM, PMNS, and seesaw residual survive.
  4. Export fitted rotations for p -> K+ nu_bar d=5 proton decay.
```

Heartbeat update 2026-05-07 18:10 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The correlated K_16 / Pati-Salam
  Kahler flavor branch has now been tested.  It preserves the inverse-seesaw
  replay but still fails as a phenomenological CKM fit.

new script:
  code/scan_correlated_kahler_flavor.py

new outputs:
  output/flavor_correlated_kahler_scan/scan_correlated_kahler_flavor.json
  output/flavor_correlated_kahler_scan/scan_correlated_kahler_flavor_report.md
  output/flavor_correlated_kahler_scan/scan_correlated_kahler_flavor.csv

derivation:
  K_16 branch:
    K_16 = exp(G),  G=G^dagger, Tr G=0,
    A = exp(-G/2),
    Y_a -> A^T Y_a A for a=u,d,e,nu.

  Pati-Salam branch:
    K_L = exp(G_L), K_R = exp(G_R),
    A_L = exp(-G_L/2), A_R = exp(-G_R/2),
    Y_a -> A_L^T Y_a A_R.

  CKM is recomputed from
    Y_u Y_u^dagger = U_u D_u^2 U_u^dagger,
    Y_d Y_d^dagger = U_d D_d^2 U_d^dagger,
    V_CKM = U_u^dagger U_d.

  The seesaw replay uses the transformed Y_nu and Y_e with
    M_R = - m_D^T m_nu^{-1} m_D.

numerical audit:
  Best K_16 point:
    bound = 0.7,
    |V_us| = 7.8616e-1,
    |V_cb| = 4.6062e-1,
    |V_ub| = 3.2047e-1,
    CKM score = 5.153e0.

  Best Pati-Salam point:
    bound = 1.2,
    |V_us| = 5.600883e-1,
    |V_cb| = 2.336227e-1,
    |V_ub| = 9.250403e-2,
    |J|    = 3.166432e-5,
    CKM score = 2.682300e0,
    mass score = 8.131820e-2,
    max cond(K) = 4.3837e1.

  Seesaw replay at the best Pati-Salam point:
    theta_norm = 5.220052e-11,
    seesaw residual = 7.595655e-12,
    (M1,M2,M3) =
      (1.884656e10, 4.602145e13, 8.512023e15) GeV.

  Internal reconstruction checks pass, but phenomenology viability checks fail.
  In particular |V_ub| is still about twenty-five times too large.

paper update:
  Added "Correlated Kahler flavor audit" to paper/gut_framework.tex.

current obstacle:
  CKM/flavor is now the leading blocker.  One-sector 120_H, Q-only Kahler, and
  correlated K_16 / Pati-Salam Kahler repairs have all been tested and found
  insufficient as complete flavor fits, even though the exact seesaw card is
  stable under the correlated Kahler scan.

next attempted nontrivial idea:
  Stop treating CKM as a wavefunction-only repair.  Build the full
  Clebsch-correlated 10_H + overline{126}_H + 120_H Yukawa fit:
    Y_u = r_u^10 H + r_u^126 F + r_u^120 G,
    Y_d = r_d^10 H + r_d^126 F + r_d^120 G,
    Y_e = r_e^10 H + r_e^126 F + r_e^120 G,
    Y_nu = r_nu^10 H + r_nu^126 F + r_nu^120 G,
  with H,F symmetric and G antisymmetric, constrained by the CP1/O(-4)
  geometric basis and by the existing seesaw benchmark.

verification plan:
  1. Implement a reproducible Clebsch-correlated flavor objective.
  2. Fit quark ratios, charged-lepton ratios, CKM magnitudes, Jarlskog,
     neutrino angles, and inverse-seesaw stability simultaneously.
  3. Export U_u,U_d,U_e,U_nu and all Wilson flavor rotations.
  4. Only then replay channel-specific p -> K+ nu_bar dimension-five proton
     decay.
```

Heartbeat update 2026-05-07 19:10 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The first CP1/O(-4)-restricted
  Clebsch-correlated 10_H + overline{126}_H + 120_H flavor baseline has been
  implemented and scanned.  It is the first flavor branch that can make CKM
  small, but the best CKM point still fails the mass-hierarchy objective.

new script:
  code/scan_clebsch_flavor_fit.py

new outputs:
  output/flavor_clebsch_scan/scan_clebsch_flavor_fit.json
  output/flavor_clebsch_scan/scan_clebsch_flavor_fit_report.md
  output/flavor_clebsch_scan/scan_clebsch_flavor_fit.csv

derivation:
  The renormalizable Spin(10) Yukawa superpotential is modeled as
    W_Y = 16_i (H_ij 10_H + F_ij overline{126}_H + G_ij 120_H) 16_j.

  The CP1/O(-4) geometric restriction is:
    H,F in the five-complex-dimensional symmetric Veronese image,
    G in Lambda^2 C^3.

  The baseline doublet-mixing ansatz is
    Y_u  = H + r_u F + g_u G,
    Y_nu = H - 3 r_u F + g_nu G,
    Y_d  = r_d (H + F + g_d G),
    Y_e  = r_d (H - 3 F + g_e G),
  with complex coefficients.

numerical audit:
  Balanced bound=1.2:
    |V_us| = 2.2147e-1,
    |V_cb| = 1.1981e-1,
    |V_ub| = 3.0609e-2,
    CKM score = 1.059e0,
    mass score = 6.171e-1.

  Best CKM-heavy point, bound=2.4:
    |V_us| = 2.319941e-1,
    |V_cb| = 4.983639e-2,
    |V_ub| = 3.824997e-3,
    |J|    = 4.213567e-5,
    CKM score = 7.570255e-3,
    mass score = 1.306048e0.

  Mass ratios at the best CKM point:
    up:    (1.020173e-5, 4.710678e-2),
    down:  (8.490660e-4, 2.610979e-2),
    lepton:(1.507355e-3, 4.249504e-2),
    nu_D:  (1.961822e-2, 1.789473e-1).

  Seesaw replay at best CKM point:
    theta_norm = 1.113119e-11,
    seesaw residual = 6.071118e-13,
    (M1,M2,M3) =
      (2.624896e11, 1.594168e13, 4.742979e15) GeV.

  Internal reconstruction checks pass, but phenomenology viability checks fail
  because the mass score remains too large.  This is a Pareto tension rather
  than a no-go: the Clebsch branch has enough angular freedom for CKM, but the
  current finite baseline does not yet keep all four Dirac hierarchies.

paper update:
  Added "Clebsch-correlated flavor baseline" to paper/gut_framework.tex.

current obstacle:
  Full flavor fit remains the leading blocker.  The model cannot yet export
  trustworthy Wilson flavor rotations for p -> K+ nu_bar because the CKM-fit
  point does not simultaneously fit the quark/lepton hierarchy targets.

next attempted nontrivial idea:
  Run a Pareto/homotopy Clebsch scan:
    1. start from the CKM-heavy point,
    2. gradually raise the mass-hierarchy weights,
    3. keep CKM score below 0.05,
    4. monitor seesaw rank, theta_norm, heavy M_R, and coefficient naturalness.

verification plan:
  1. Export the best CKM-heavy x-vector as a seed card.
  2. Implement homotopy stages in mass-weight lambda.
  3. Produce a Pareto table CKM-score vs mass-score.
  4. If a viable point is found, export U_u,U_d,U_e,U_nu and begin
     channel-specific d=5 proton decay; if not, enlarge the ansatz only in a
     representation-controlled way.
```

Heartbeat update 2026-05-07 19:37 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The Pareto/homotopy Clebsch scan has
  been completed.  It confirms that the single-120_H Clebsch branch can keep
  CKM small while seesaw remains stable, but the mass score plateaus around
  0.8 and does not reach a joint full-flavor fit.

new script:
  code/scan_clebsch_flavor_homotopy.py

new outputs:
  output/flavor_clebsch_homotopy/scan_clebsch_flavor_homotopy.json
  output/flavor_clebsch_homotopy/scan_clebsch_flavor_homotopy_report.md
  output/flavor_clebsch_homotopy/scan_clebsch_flavor_homotopy.csv

homotopy derivation:
  Start from the CKM-heavy CP1/O(-4)-restricted Clebsch seed and optimize the
  same ansatz
    Y_u  = H + r_u F + g_u G,
    Y_nu = H - 3 r_u F + g_nu G,
    Y_d  = r_d (H + F + g_d G),
    Y_e  = r_d (H - 3 F + g_e G),
  while increasing the mass-hierarchy weight lambda_m.

numerical Pareto table:
  ckm_lock:
    |V_us|=2.1980e-1, |V_cb|=4.8160e-2, |V_ub|=3.7215e-3,
    CKM score=4.996e-3, mass score=9.520e-1.
  mass_1:
    |V_us|=2.1870e-1, |V_cb|=4.7361e-2, |V_ub|=3.7198e-3,
    CKM score=4.081e-3, mass score=8.961e-1.
  mass_2:
    |V_us|=2.1394e-1, |V_cb|=4.7188e-2, |V_ub|=3.7628e-3,
    CKM score=4.259e-3, mass score=8.747e-1.
  mass_4:
    |V_us|=2.0372e-1, |V_cb|=4.7147e-2, |V_ub|=3.8397e-3,
    CKM score=5.801e-3, mass score=8.360e-1.
  mass_8:
    |V_us|=1.982582e-1, |V_cb|=4.731688e-2, |V_ub|=3.848995e-3,
    |J|=3.297653e-5,
    CKM score=7.186513e-3, mass score=7.952350e-1.

best scalarized Pareto point:
  Stage mass_8.
  Mass ratios:
    up:     (1.011333e-5, 4.288794e-2),
    down:   (9.736393e-4, 2.499123e-2),
    lepton: (3.121904e-4, 3.824463e-2),
    nu_D:   (2.238098e-2, 1.699339e-1).

  Seesaw replay:
    theta_norm = 1.108766e-11,
    seesaw residual = 6.388765e-13,
    (M1,M2,M3) =
      (2.907569e11, 1.682372e13, 4.710668e15) GeV.

checks:
  any CKM score < 0.05: yes.
  any mass score < 0.20: no.
  any joint viable point: no.
  best seesaw residual < 1e-10: yes.
  best theta_norm < 1e-8: yes.

paper update:
  Added "Clebsch flavor homotopy obstruction" to paper/gut_framework.tex.

current obstacle:
  The flavor blocker is now localized.  The obstruction is not CKM angular
  freedom and not seesaw rank; it is the restricted single-120_H Clebsch /
  CP1-O(-4) symmetric tensor space.  Proton d=5 Wilson rotations remain
  premature until this joint flavor fit exists.

next attempted nontrivial idea:
  Representation-controlled enlargement:
    A. Add the second independent 120_H doublet Clebsch direction, so the 120_H
       contribution to u,d,e,nu is not forced into one antisymmetric direction.
    B. Alternatively, relax exactly one of H or F by adding a controlled
       orthogonal symmetric tensor outside the Veronese subspace and measure
       the minimal norm required.
  Route A is preferred because it is a genuine Spin(10) Clebsch/doublet-mixing
  extension rather than an ad hoc geometric leak.

verification plan:
  1. Implement a two-120-direction Clebsch scan.
  2. Keep the same targets and viability thresholds.
  3. Compare mass/CKM Pareto front against the single-120 homotopy.
  4. If still not viable, run the orthogonal-symmetric relaxation as a no-go
     diagnostic and quantify the required non-Veronese norm.
```

Heartbeat update 2026-05-07 20:05 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The two-120-direction Clebsch scan is
  complete.  It improves the single-120 Pareto front but still does not produce
  a joint viable full-flavor point, so d=5 proton decay remains premature.

new script:
  code/scan_clebsch_flavor_two120.py

new outputs:
  output/flavor_clebsch_two120/scan_clebsch_flavor_two120.json
  output/flavor_clebsch_two120/scan_clebsch_flavor_two120_report.md
  output/flavor_clebsch_two120/scan_clebsch_flavor_two120.csv

derivation:
  Keep H,F in the CP1/O(-4) Veronese symmetric subspace, but add two
  independent antisymmetric 120-like family directions:
    G_A,G_B in Lambda^2 C^3.

  The tested ansatz is
    Y_u  = H + r_u F + a_u G_A + b_u G_B,
    Y_nu = H - 3 r_u F + a_nu G_A + b_nu G_B,
    Y_d  = r_d (H + F + a_d G_A + b_d G_B),
    Y_e  = r_d (H - 3 F + a_e G_A + b_e G_B).

numerical audit:
  ckm_lock:
    |V_us|=2.2349e-1, |V_cb|=4.5450e-2, |V_ub|=3.7057e-3,
    CKM score=2.012e-3, mass score=7.891e-1.
  mass_2:
    |V_us|=2.2166e-1, |V_cb|=4.4979e-2, |V_ub|=3.7136e-3,
    CKM score=1.663e-3, mass score=7.686e-1.
  mass_4:
    |V_us|=2.2023e-1, |V_cb|=4.5057e-2, |V_ub|=3.7384e-3,
    CKM score=1.786e-3, mass score=7.314e-1.
  mass_8:
    |V_us|=2.1859e-1, |V_cb|=4.5552e-2, |V_ub|=3.8571e-3,
    CKM score=2.574e-3, mass score=6.879e-1.
  mass_12:
    |V_us|=2.161031e-1, |V_cb|=4.616207e-2, |V_ub|=4.059424e-3,
    |J|=3.101923e-5,
    CKM score=4.580687e-3, mass score=6.440132e-1.

best point:
  Stage mass_12.
  Mass ratios:
    up:     (1.011343e-5, 3.458864e-2),
    down:   (9.584436e-4, 2.247952e-2),
    lepton: (3.138696e-4, 3.132297e-2),
    nu_D:   (1.816302e-2, 1.547414e-1).

  Seesaw replay:
    theta_norm = 1.612216e-11,
    seesaw residual = 9.186935e-13,
    (M1,M2,M3) =
      (1.502918e11, 1.758506e13, 4.734118e15) GeV.

checks:
  any CKM score < 0.05: yes.
  any mass score < 0.20: no.
  any joint viable point: no.
  improves mass vs single-120 homotopy: yes, 0.795235 -> 0.644013.
  best seesaw residual < 1e-10: yes.
  best theta_norm < 1e-8: yes.

paper update:
  Added "Two-120_H direction audit" to paper/gut_framework.tex.

current obstacle:
  The flavor blocker survived the minimal antisymmetric enlargement.  The
  second 120-like direction helps but does not remove the hierarchy tension:
  y_c/y_t and y_mu/y_tau remain especially displaced.  The obstruction is now
  likely in the symmetric Veronese restriction or in the too-simple doublet
  mixing ansatz.

next attempted nontrivial idea:
  Orthogonal-symmetric relaxation diagnostic:
    add one symmetric tensor S_perp orthogonal to the five-dimensional Veronese
    image, first to F and then to H, and measure the minimal
    ||S_perp||/||H,F|| required to reach mass score < 0.20 while keeping CKM
    score < 0.05 and the seesaw stable.

verification plan:
  1. Build the 6-dimensional Sym^2(C^3) basis and its 5-dimensional Veronese
     image from product Clebsch C_ij^m.
  2. Construct the normalized orthogonal symmetric direction S_perp.
  3. Run F+epsilon S_perp and H+epsilon S_perp scans seeded by the two-120
     best point.
  4. If |epsilon| is small, interpret it as a controlled geometric correction;
     if large, record a sharper no-go for strict CP1/O(-4) family geometry.
```

### P1: expose Yukawa/flavor benchmark data

The review was correct that the previous holomorphic overlap

```text
Y_ij = int psi_i psi_j h_a dmu_FS
```

was not manifestly bundle-covariant because `psi_i psi_j` is a section of
`O(4)`.  The adopted branch now treats the Higgs functional as an
`O(-4)`-valued dual density.  The remaining issue is reproducibility: the
paper must expose the exact dual coefficients and matrices, not only the
singular-value ratios.

Action items:

```text
1. Export the O(-4) dual-density coefficients a_m^(a).
2. Add Y_u,Y_d,Y_e,Y_nu matrices and basis conventions to the paper or a
   machine-readable benchmark card.
3. Keep the Hermitian Toeplitz construction as an optional Kahler/wavefunction
   branch, not as the default holomorphic superpotential.
4. Rerun seesaw, flavor, and proton checks from the exact matrices.
```

### P1: make seesaw/flavor numerically reproducible

The review is correct that the TeX gives heavy Majorana masses but not enough
data to reproduce them from the paper alone.  The local JSON contains matrices
and phases, but the manuscript does not expose them.

Action items:

```text
1. Add m_D, m_nu, M_R, PMNS phases, basis convention, and Takagi convention.
2. Provide exact matrices in an appendix or machine-readable benchmark card.
3. Expand from singular-value ratios to a full flavor fit:
   quark masses, charged-lepton masses, CKM, neutrino angles, phases.
```

Note: the current TeX already uses `overline{126}_H` and
`overline{16}_H overline{16}_H`; the review's conjugation warning appears to
refer to an older/looser notation, but representation charges should still be
spelled out more explicitly.

### P1: action-level model definition and reproducibility package

The review is correct that the manuscript lacks a complete action/superpotential
and a reproducibility appendix.

Action items:

```text
1. Add W = W_Yukawa + W_Majorana + W_Higgs + W_mediator + W_PS-breaking.
2. State Kähler/gauge-kinetic assumptions or explicitly keep the EFT scope.
3. Add a regeneration appendix: scripts, input JSON/CSV, random seeds, grids,
   thresholds, beta coefficients, tolerances, and benchmark cards.
4. Add modern references for PDG inputs, NuFIT/neutrino data, proton decay,
   lattice matrix elements, SUSY d=5 dressing, and SO(10) model-building.
```

### P2: title and theorem-scope cleanup

The review is correct at the rhetoric level.  The title and theorem language
should avoid claiming a first-principles derivation of a unique microscopic
GUT.

Action items:

```text
1. Rename the paper around "Conditional Spin(10) Effective Framework".
2. Convert the current scope theorem into an assumptions/scope map.
3. Clearly separate PSLT/Another-Physics motivation from Spin(10) EFT inputs.
```

Heartbeat update 2026-05-07 20:19 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete, but the immediate flavor obstruction
  has advanced from a strict no-go to a controlled deformation target.

new script:
  code/scan_clebsch_flavor_symmetric_relaxation.py

new outputs:
  output/flavor_symmetric_relaxation/scan_clebsch_flavor_symmetric_relaxation.json
  output/flavor_symmetric_relaxation/scan_clebsch_flavor_symmetric_relaxation_report.md
  output/flavor_symmetric_relaxation/scan_clebsch_flavor_symmetric_relaxation.csv

derivation:
  Sym^2(C^3) has complex dimension 6, while the CP1/O(-4) Veronese product
  image has rank 5.  With Frobenius pairing <A,B>=Tr(A^dagger B), there is a
  unique unit symmetric direction S_perp orthogonal to the five Clebsch tensors
  C_m:

    <C_m,S_perp> = 0, ||S_perp||_F = 1, S_perp^T = S_perp.

  The scan adds only this one new direction:

    H -> H + epsilon_H S_perp, or F -> F + epsilon_F S_perp,

  while retaining the two independent antisymmetric 120-like directions.

numerical audit:
  Geometric checks:
    rank(Veronese) = 5,
    max_m |<C_m,S_perp>| = 3.403e-16,
    ||S_perp - S_perp^T||_F = 0.

  Representative viable points:
    F branch, eps budget 0.30, mass_40:
      |V_us|=0.164128, |V_cb|=0.045869, |V_ub|=0.004593,
      CKM score=2.995e-2, mass score=1.813e-1,
      |epsilon|=3.740e-4, relative leakage=1.237e-2.

    F branch, eps budget 1.00, mass_12:
      |V_us|=0.221820, |V_cb|=0.041507, |V_ub|=0.003721,
      CKM score=7.249e-5, mass score=1.614e-1,
      |epsilon|=4.288e-4, relative leakage=1.303e-2.

    H branch, eps budget 0.30, mass_40:
      |V_us|=0.178719, |V_cb|=0.044810, |V_ub|=0.004195,
      CKM score=1.447e-2, mass score=1.748e-1,
      |epsilon|=7.553e-4, relative leakage=7.443e-4.

  Best stored point:
    H branch, mass_40, eps budget 0.30.
    theta_norm = 4.340850e-11,
    seesaw residual = 9.305537e-12,
    (M1,M2,M3) =
      (2.446598e10, 2.840222e13, 4.599321e15) GeV.

checks:
  any CKM score < 0.05: yes.
  any mass score < 0.20: yes.
  any joint viable point: yes.
  best seesaw residual < 1e-10: yes.
  best theta_norm < 1e-8: yes.

paper update:
  Added "Orthogonal symmetric relaxation diagnostic" to paper/gut_framework.tex.

current obstacle:
  Strict CP1/O(-4) Veronese flavor geometry is too rigid, but only one
  orthogonal symmetric direction is enough to pass the finite flavor scan.
  This is now a conditional deformation, not yet a first-principles derivation.

next attempted nontrivial idea:
  Derive S_perp covariantly instead of inserting it by hand.  Candidate origins:
    1. curvature/contact correction in the O(-4)-valued dual density;
    2. a controlled higher-dimensional family operator projected onto
       Sym^2(C^3)/Veronese_5;
    3. a second CP1 patch/defect source whose residue is forced into the
       orthogonal complement by a selection rule.

verification plan:
  1. Build an explicit covariant O(-4) contact functional whose projection is
     S_perp and prove coordinate independence.
  2. Rerun the flavor scan with epsilon fixed by that microscopic parameter,
     not free.
  3. Export the viable Yukawa matrices and left/right rotations.
  4. Feed those rotations into p -> K+ nu_bar dimension-5 Wilson coefficients.
```

Heartbeat update 2026-05-07 22:01 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The immediate S_perp-origin blocker is
  partially resolved: the fitted orthogonal symmetric direction is exactly the
  CP1 O(2) second transvectant/contact invariant, up to phase.

new script:
  code/derive_sperp_transvectant.py

new outputs:
  output/flavor_sperp_transvectant/derive_sperp_transvectant.json
  output/flavor_sperp_transvectant/derive_sperp_transvectant_report.md

derivation:
  Use H^0(CP1,O(2)) ~= Sym^2(C^2) with normalized spin-one basis

    u0 = x^2, u1 = sqrt(2) x y, u2 = y^2.

  Then

    Sym^2(Sym^2 C^2) = Sym^4 C^2 + Sym^0 C^2.

  The ordinary O(-4) Veronese product probes the Sym^4 C^2 piece.  The missing
  one-dimensional orthogonal direction is the spin-zero second transvectant:

    K_tr = 1/sqrt(3) [[0,0,-1],[0,1,0],[-1,0,0]],
    T_2(s,s) = a1^2 - 2 a0 a2.

  Pointwise, this is exactly the binary quadratic identity

    u1^2 - 2 u0 u2 = 0,

  so it is invisible to the multiplication/O(-4)-density image but available
  as a contact/trace functional.

numerical audit:
  phase-aligned residual between fitted S_perp and analytic K_tr:
    3.699296e-16.

  max Veronese overlap:
    3.915193e-17.

  pointwise product kernel norm:
    0.

  sampled SU(2) covariance check:
    max_g ||D(g)^T K_tr D(g) - K_tr||_F = 1.097056e-15.

paper update:
  Added "Transvectant origin of S_perp" to paper/gut_framework.tex.

current obstacle:
  S_perp is now covariantly identified, but its small coefficient is still a
  free deformation parameter.  The theory still needs an action-level
  selection rule/source mechanism that generates epsilon_H ~ 7.6e-4 in the
  viable branch without spoiling threshold/proton safety.

next attempted nontrivial idea:
  Promote the transvectant into an explicit family-contact operator:

    W_Yukawa contains
      16_i 16_j H [lambda_4 M_ij[h_{-4}] + lambda_tr K_tr,ij].

  Then either:
    A. derive lambda_tr/lambda_4 from a localized contact/source sector on CP1;
    B. constrain it by a grading/R-symmetry as the leading allowed irrelevant
       family operator;
    C. fit only the scalar coefficient epsilon and export full Yukawa
       rotations for d=5 proton decay.

verification plan:
  1. Add a benchmark card for the viable H-branch transvectant point with
     exact Y_u,Y_d,Y_e,Y_nu and left/right rotations.
  2. Check whether the needed epsilon_H is stable under small changes in the
     CKM/mass weights.
  3. Feed the resulting rotations into the p -> K+ nu_bar dimension-5 Wilson
     coefficient scan.
```

Heartbeat update 2026-05-07 22:39 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The transvectant flavor branch now has
  exact mass-basis rotations and a first dimension-five proton-decay flavor
  leakage proxy, but not yet a full dressed p -> K+ nu_bar Wilson calculation.

new script:
  code/export_transvectant_flavor_rotations.py

new outputs:
  output/flavor_transvectant_rotations/transvectant_flavor_rotations.json
  output/flavor_transvectant_rotations/transvectant_flavor_rotations_report.md
  output/flavor_transvectant_rotations/dimension5_flavor_proxy.csv

derivation:
  For each fitted Yukawa matrix Y_a, compute biunitary rotations

    U_{a,L}^dagger Y_a U_{a,R} = diag(y_{a1},y_{a2},y_{a3})

  with ascending singular values.  Then replay

    V_CKM = U_{u,L}^dagger U_{d,L}

  and export the PMNS convention used by the local seesaw replay.

  For the first d=5 proxy, keep the local item-4 normalization:

    y_t = 0.60, y_b = 0.024,
    M_T = 1e16 GeV, m_wino = 1e3 GeV, m_sfermion = 1e5 GeV,
    alpha_2^{-1} = 25.

  Estimate the dressed coefficient only as

    C6^(5) ~= (alpha_2/4pi)(m_wino/m_sfermion^2)(S_T y_eff/M_T),

  where y_eff includes the fitted CKM leakage.  This is a proxy, not the final
  channel calculation.

numerical audit:
  rotation checks:
    max biunitary off-diagonal residual = 1.145062e-15,
    CKM replay residual = 3.102074e-13.

  d=5 proxy:
    first-generation raw:
      y_eff = 1.445e-10, S_T max for tau>1e34 yr = 9.14e3.
    second-generation raw:
      y_eff = 4.419e-6, S_T max = 2.99e-1.
    second-generation CKM-to-K proxy:
      leakage = 1.756e-1, y_eff = 7.762e-7, S_T max = 1.70.
    third-generation raw:
      y_eff = 1.440e-2, S_T max = 9.17e-5.
    third-generation CKM-to-K proxy:
      |V_td V_ts| = 2.048622e-4,
      y_eff = 2.950015e-6,
      S_T max for tau>1e34 yr = 4.476948e-1,
      S_T max for tau>2.4e34 yr = 2.889858e-1.
    third-generation single-Cabibbo stress:
      leakage = 1.787e-1,
      y_eff = 2.574e-3,
      S_T max for tau>1e34 yr = 5.132e-4.

paper update:
  Added "Transvectant flavor rotations and d=5 proxy" to paper/gut_framework.tex.

current obstacle:
  The old scalar S_T-only estimate is now superseded for the viable flavor
  point, but the real p -> K+ nu_bar Wilson tensor still needs triplet mixing,
  wino/higgsino dressing, and flavor rotations inserted consistently.

next attempted nontrivial idea:
  Build the full LLLL and RRRR dimension-five Wilson tensor in the exported
  mass basis:

    C_L^{abcd} ~ (Y_T^{QQ})_{ij}(Y_T^{QL})_{kl}
      U_Q^{ia} U_Q^{jb} U_Q^{kc} U_L^{ld} / M_T,

  with several triplet-Clebsch hypotheses:
    A. minimal SU(5)-like symmetric triplet,
    B. Spin(10) 10+126bar+120 Clebsch triplet aligned with the fitted doublets,
    C. transvectant-filtered triplet coupling.

verification plan:
  1. Generate C_L and C_R tensors in the mass basis for the three triplet
     hypotheses.
  2. Extract p -> K+ nu_bar and K0 mu+ proxy amplitudes before dressing.
  3. Add wino/higgsino dressing loop functions and compare S_T requirements.
  4. Feed the resulting S_T bound back to the threshold/proton-safe branch.
```

Heartbeat update 2026-05-08 00:18 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The transvectant flavor point now has
  a reproducible four-index mass-basis dimension-five Wilson-tensor ledger, but
  not yet the final channel-by-channel dressed p -> K+ nu_bar calculation with
  triplet mixing and chiral reduction.

new script:
  code/scan_dimension5_wilson_tensors.py

new outputs:
  output/dimension5_wilson_tensors/dimension5_wilson_tensors.json
  output/dimension5_wilson_tensors/dimension5_wilson_tensors_report.md
  output/dimension5_wilson_tensors/dimension5_wilson_proxy.csv

derivation:
  For each triplet-Clebsch hypothesis define

    C_L^{abcd}
      = (Y_QQ)_{ij}(Y_QL)_{kl}
        (U_1)_{ia}(U_2)_{jb}(U_3)_{kc}(U_L)_{ld},

  and audit both doublet assignments

    (U_1,U_2,U_3,U_L) = (U_u,U_u,U_d,U_nu),
    (U_d,U_d,U_u,U_nu).

  The right-handed proxy is

    C_R^{abcd}
      = (Y_UE)_{ij}(Y_UD)_{kl}
        (U_{u,R})_{ia}(U_{e,R})_{jd}
        (U_{u,R})_{kb}(U_{d,R})_{lc},

  stored as (u_a,u_b,d_c,e_d).  The audited triplet hypotheses are:
    minimal down-aligned, lepton-transposed, geometric average,
    antisymmetric up piece, and transvectant-contact QQ.

numerical audit:
  All rows use the local item-4 dressing proxy

    M_T = 1e16 GeV, m_wino = 1e3 GeV, m_sfermion = 1e5 GeV,
    alpha_2^{-1}=25,

  and physical normalization

    y_t=0.60, y_b=0.024, y_tau(proxy)=0.010.

  Most dangerous rows:
    transvectant-contact LLLL up-up-down Knu:
      |C_L| = 2.263424e-3,
      S_T max for tau>2.4e34 yr = 3.766472e-4.
    minimal down-aligned LLLL up-up-down Knu:
      |C_L| = 2.238681e-3,
      S_T max = 3.808101e-4.
    lepton-transposed LLLL Knu:
      |C_L| = 9.041641e-4,
      S_T max = 9.428736e-4.
    antisymmetric up-piece LLLL:
      |C_L| = 9.827458e-6,
      S_T max = 8.674800e-2.
    minimal down-aligned RRRR:
      |C_R| = 1.206154e-6,
      S_T max = 7.068025e-1.

paper update:
  Added "Mass-basis d=5 Wilson-tensor audit" to paper/gut_framework.tex.

current obstacle:
  The scalar S_T proxy is superseded.  Explicit tensor orientation can change
  the leading d=5 flavor entry by more than two orders of magnitude, so a
  publishable proton-safe claim must specify triplet Clebsch orientation,
  triplet mixing, wino/higgsino dressing functions, and chiral/hadronic
  reduction.

next attempted nontrivial idea:
  Replace the common scalar S_T by a small triplet-mixing matrix in the
  10_H + 126bar_H + 120_H + transvectant-contact basis, then scan whether a
  symmetry-compatible null vector can suppress only the LLLL Knu tensor while
  preserving the successful doublet Yukawa and seesaw fit.

verification plan:
  1. Build a triplet-mixing matrix T_AB and compute
       C_L = sum_AB Y_QQ^A (T^{-1})_{AB} Y_QL^B
     and similarly for C_R.
  2. Add wino and higgsino dressing loop functions separately.
  3. Extract p -> K+ nu_bar, K0 mu+, e+ pi0-compatible d=5 amplitudes.
  4. Replay the resulting S_T or T_AB bound through the corrected
     threshold/proton branch.
```

Heartbeat update 2026-05-08 01:14 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The scalar triplet filter has been
  upgraded to a finite inverse triplet-mixing matrix W_AB=(T^{-1})_AB, and the
  first nullspace audit is complete.  It gives a constructive near-null
  direction for LLLL Knu, but not a natural action-level derivation.

new script:
  code/scan_triplet_mixing_nullspace.py

new outputs:
  output/triplet_mixing_nullspace/triplet_mixing_nullspace_summary.json
  output/triplet_mixing_nullspace/triplet_mixing_nullspace_report.md
  output/triplet_mixing_nullspace/triplet_mixing_nullspace_scan.csv

derivation:
  Use the four local triplet-source shapes

    H10 ~ sym(Y_u),
    F126bar ~ sym(Y_d - Y_e^T) / (Y_d - Y_e^T),
    G120 ~ anti(Y_u) / anti(Y_d),
    Ktr ~ CP1 transvectant contact.

  For W_AB=(T^{-1})_AB,

    C_L^{abcd}(W)
      = sum_AB W_AB (Y_QQ^A)_{ij}(Y_QL^B)_{kl}
        (U_1)_{ia}(U_2)_{jb}(U_3)_{kc}(U_L)_{ld}.

  The Knu cancellation problem is a finite SVD problem:

    A_{r,(A,B)} = C_{L,r}^{AB},

  where r runs over all uus nu_i entries for both doublet assignments
  (U_u,U_u,U_d,U_nu) and (U_d,U_d,U_u,U_nu).

numerical audit:
  Diagonal representation mixing:
    rank(A_diag)=4,
    sigma_min(A_diag)=5.359441e-4,
    no exact Knu null.
    Identity max Knu amplitude = 3.296375e-3.
    Least-singular max Knu amplitude = 2.833496e-4.
    Identity overlap of least-singular direction = 4.864907e-2.

  Full 4x4 bipartite mixing:
    rank(A_full)=16,
    sigma_min(A_full)=1.537907e-7,
    no exact all-flavor Knu null, but a sharp near-null exists.
    Identity max Knu amplitude = 3.296375e-3.
    Near-null max Knu amplitude = 9.906694e-8.
    Suppression factor = 3.327422e4.
    Identity overlap = 4.794355e-1,
    angle from identity = 1.070785 rad.
    W rank = 3, so the near-null is a codimension-one triplet inverse-mass
      condition, not a generic perturbation.
    Leading post-null channel = RRRR_uusd_anycharged,
      amplitude = 2.831289e-4,
      S_T max for tau>2.4e34 yr = 3.011040e-3.

paper update:
  Added "Triplet-mixing near-null audit" to paper/gut_framework.tex.

current obstacle:
  The near-null line is mathematically real but not yet natural: it requires a
  rank-3 inverse triplet-mass matrix and shifts the leading obstruction to the
  RRRR proxy.  A real model must derive this rank condition from the
  triplet-sector superpotential or add an independent RRRR filter.

next attempted nontrivial idea:
  Construct an explicit missing-partner/rank-one-lift triplet superpotential

    W_T = T_A M_AB \bar T_B + X p_A T_A + \bar X q_B \bar T_B

  whose Schur complement enforces the near-null W_AB direction while keeping
  doublet Yukawa textures and the successful threshold branch unchanged.

verification plan:
  1. Fit a minimal low-rank mass matrix T_AB whose inverse projects onto the
     near-null W_AB up to controlled epsilon.
  2. Check F-flatness/D-flatness of the triplet-rank sector and whether the
     needed rank deficiency is symmetry protected.
  3. Recompute C_L and C_R with this explicit W_AB, then add separate wino and
     higgsino dressing loop functions.
  4. Feed the resulting d=5 bound back to the corrected RGE/proton scan.
```

Heartbeat update 2026-05-08 02:53 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The triplet near-null now has an
  explicit rank-one-lift superpotential interpretation, but the realization
  reveals a heavy-spectrum hierarchy obstruction and an unresolved RRRR
  proton-decay obstruction.

new script:
  code/construct_triplet_rank_lift.py

new outputs:
  output/triplet_rank_lift/triplet_rank_lift_summary.json
  output/triplet_rank_lift/triplet_rank_lift_report.md
  output/triplet_rank_lift/triplet_rank_lift_scan.csv

derivation:
  Let

    W_near = U diag(s1,s2,s3,0) V^dagger

  be the rank-three inverse triplet propagator from the near-null audit.  A
  finite rank-one lift is

    W_eps = U diag(s1,s2,s3,eps*s1) V^dagger,
    M_eps = V diag(1/s1,1/s2,1/s3,1/(eps*s1)) U^dagger,

  so M_eps^{-1}=W_eps.  This can be written at the action level as

    W_T = T_A (M_r3)_{AB} barT_B
          + M_* (v_4^dagger T)(u_4^dagger barT),

  or with a mediator pair

    W_T = T M_r3 barT + X p_A T_A + q_B barT_B barX + M_X X barX,

  whose Schur complement produces the rank-one update.  For eps>0, M_eps is
  full rank, so the zero-triplet vacuum satisfies F_T=M_eps barT=0 and
  F_barT=M_eps^T T=0 only at T=barT=0; D-terms vanish at the origin.

numerical audit:
  The near-null singular values are

    s = (9.999965e-1, 2.640176e-3, 2.738209e-4, 0),

  treating the fourth singular value as numerical zero.  The finite rank-three
  mass ratios are

    1, 3.787613e2, 3.652009e3,

  plus one infinite/lifted direction.  If M_light=1e16 GeV, the largest finite
  triplet is 3.652009e19 GeV, above the reduced-Planck benchmark used in the
  local audit.

  Representative channel/mass checks:
    rank-three limit:
      max Knu amplitude = 9.906694e-8,
      RRRR amplitude = 2.831289e-4,
      max mass ratio = 3.652009e3.
    eps=1e-4 lift:
      max Knu amplitude = 7.493234e-7,
      RRRR amplitude = 2.831736e-4,
      max mass ratio = 1e4.
    condition cap kappa=100:
      max Knu amplitude = 8.838074e-5,
      RRRR amplitude = 2.884973e-4,
      max mass = 1e18 GeV for M_light=1e16 GeV,
      leading S_T max for tau>2.4e34 yr = 2.955010e-3.

paper update:
  Added "Rank-one lift of the triplet near-null" to paper/gut_framework.tex.

current obstacle:
  The rank-one lift is a valid EFT implementation of the near-null, but not a
  natural UV solution by itself.  The exact near-null wants a triplet mass
  hierarchy above the Planck benchmark if M_light is 1e16 GeV, while the
  Planck-safe condition-capped branch still leaves RRRR as the leading d=5
  obstruction and needs a filter at the 3e-3 level unless the existing
  S_T=1e-5 triplet filter is retained.

next attempted nontrivial idea:
  Build a two-sided missing-partner/selection-rule sector that filters RRRR
  independently of LLLL:

    W_T = T_A M_AB barT_B + X_L p_A T_A + X_R r_A T_A
          + q_B barT_B barX_L + s_B barT_B barX_R

  with one rank condition aligned to the LLLL Knu near-null and a second
  grading that suppresses the u^c e^c u^c d^c source direction.

verification plan:
  1. Extract the dominant RRRR source vector from the rank-lift output.
  2. Solve a joint constrained SVD for W_AB minimizing both Knu and RRRR under
     condition-number caps kappa <= 30, 100, 300.
  3. Translate the resulting two-sided projection into a minimal charge table
     or missing-partner superpotential.
  4. Replay the corrected d=5 amplitudes through the threshold/proton scan.
```

Heartbeat update 2026-05-08 04:09 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  A two-sided triplet filter scan now
  suppresses LLLL Knu and RRRR simultaneously under finite condition-number
  caps, but the preferred direction is still found by SVD rather than derived
  from a symmetry or explicit superpotential grading.

new script:
  code/scan_two_sided_triplet_filter.py

new outputs:
  output/two_sided_triplet_filter/two_sided_triplet_filter_summary.json
  output/two_sided_triplet_filter/two_sided_triplet_filter_report.md
  output/two_sided_triplet_filter/two_sided_triplet_filter_scan.csv

derivation:
  Let A_K be the row matrix for all monitored uus nu_i entries in both doublet
  assignments, and A_R the row matrix for u^c u^c s^c e^c entries.  The scan
  solves

    min_{||W||_F=1} || ( Ahat_K ; omega_R Ahat_R ) vec(W) ||_2,

  where the hats denote Frobenius-normalized blocks.  Each candidate W is then
  regularized by singular-value flooring

    s_i(W) -> max(s_i(W), s_1(W)/kappa_max),

  so that the corresponding triplet hierarchy satisfies

    M_max/M_min <= kappa_max.

numerical audit:
  Block norms before normalization:
    ||A_Knu||_F = 3.725380e-2,
    ||A_RRRR||_F = 2.976942e-2,
    ||A_K0mu||_F = 1.357473e-2.

  Best Knu/RRRR weighted direction for kappa caps 30,100,300 is always
  omega_R = 0.1.

  kappa=30:
    max Knu = 2.481441e-4,
    K0mu = 1.598773e-4,
    RRRR = 2.940061e-4,
    worst(Knu,RRR) = 2.940061e-4,
    M_max = 3.0e17 GeV for M_min=1e16 GeV,
    leading S_T max for tau>2.4e34 yr = 2.899642e-3.

  kappa=100:
    max Knu = 7.455680e-5,
    K0mu = 4.815366e-5,
    RRRR = 7.709749e-5,
    worst(Knu,RRR) = 7.709749e-5,
    M_max = 1.0e18 GeV for M_min=1e16 GeV,
    leading S_T max for tau>2.4e34 yr = 1.105759e-2.

  kappa=300:
    max Knu = 2.410854e-5,
    K0mu = 1.530185e-5,
    RRRR = 2.347488e-5,
    worst(Knu,RRR) = 2.410854e-5,
    M_max = 3.0e18 GeV for M_min=1e16 GeV,
    leading S_T max for tau>2.4e34 yr = 3.536143e-2.

  All-block guard including K0mu:
    kappa=100 gives
      max Knu = 8.224554e-5,
      K0mu = 4.200167e-5,
      RRRR = 9.612328e-5,
      worst all = 9.612328e-5.
    Thus K0mu is not the new leading obstruction.

paper update:
  Added "Two-sided triplet filter" to paper/gut_framework.tex.

current obstacle:
  The two-sided filter works numerically as an EFT direction, especially at
  kappa=100, but it is still selected by an SVD weight omega_R=0.1.  The model
  needs an action-level reason for that weight/direction and a true
  wino/higgsino dressed calculation before claiming proton safety.

next attempted nontrivial idea:
  Translate the omega_R=0.1, kappa=100 filter into a minimal charge-table or
  missing-partner superpotential.  The target is to allow the H10/F126/Ktr
  pairs that dominate the good W_AB direction while forbidding or lifting the
  source combinations that regenerate the RRRR row.

verification plan:
  1. Extract the dominant W_AB entries for the kappa=100 optimum.
  2. Solve a small integer charge-assignment problem for T_A, barT_B, and
     mediator pairs so allowed bilinears reproduce that support pattern.
  3. Recompute W_AB from the allowed/lifted mass matrix and replay the
     two-sided d=5 amplitudes.
  4. Add explicit wino/higgsino dressing functions and feed the resulting
     proton bound back to the corrected RGE threshold scan.
```

Heartbeat update 2026-05-08 04:52 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The d=5 triplet filter has now been
  pushed one step beyond a continuous SVD direction: a minimal cyclic grading
  reproduces the preferred kappa=100, omega_R=0.1 support exactly.  However,
  the exact support is rank deficient, so the remaining task is to realize the
  needed kappa=100 floor from an explicit regulator superpotential rather than
  inserting it phenomenologically.

new script:
  code/derive_triplet_filter_charge_table.py

new outputs:
  output/triplet_filter_charge_table/triplet_filter_charge_table_summary.json
  output/triplet_filter_charge_table/triplet_filter_charge_table_report.md
  output/triplet_filter_charge_table/triplet_filter_charge_scan.csv
  output/triplet_filter_charge_table/triplet_filter_charge_table.csv
  output/triplet_filter_charge_table/triplet_filter_allowed_support.csv

derivation:
  Starting from the omega_R=0.1, kappa=100 two-sided filter, define dominant
  and suppressed entries by

    |W_AB| >= 4.0e-2,     |W_AB| <= 2.0e-2.

  The charge scan searches Z_N gradings, N=2,...,8, with q(H10)=0 gauge-fixed
  and a neutral mass/link spurion.  The best exact support match is a single
  Z_3 grading:

                H10   F126   G120   Ktr
    q(T_A)       0      0      1      0
    q(barT_B)    0      0      1      1

  with allowed entries satisfying

    q(T_A) + q(barT_B) = 0 mod 3.

  Therefore the allowed support is exactly

    (H10, F126, Ktr)_left x (H10, F126)_right,

  while G120-related entries and the right Ktr column are forbidden at the
  neutral-spurion level.

numerical audit:
  False negatives among dominant entries: 0.
  False positives among suppressed entries: 0.

  The support-only matrix is rank deficient.  Replaying the same missing-partner
  support with a kappa=100 universal singular floor gives

    max Knu amplitude = 8.098721968e-5,
    K0mu amplitude    = 6.626369280e-5,
    RRRR amplitude    = 1.066375671e-4,
    leading channel   = RRRR_uusd_anycharged,
    S_T max for tau>2.4e34 yr = 7.994484708e-3,
    final condition number = 100.0,
    M_max = 1.0e18 GeV for M_min=1.0e16 GeV.

paper update:
  Added "Triplet filter charge table" to paper/gut_framework.tex.

current obstacle:
  The Z_3 selection rule explains the sparse support pattern, but the exact
  support is singular.  The one-percent kappa=100 floor must be generated by
  a controlled heavy regulator or small symmetry-breaking spurion without
  regenerating the forbidden G120/right-Ktr entries at order larger than the
  proton-safe leakage budget.  A true wino/higgsino dressed proton-decay
  calculation is still pending.

next attempted nontrivial idea:
  Construct a Z_3-compatible missing-partner regulator superpotential using a
  neutral spurion S_0 for the allowed block plus minimal charged spurions or
  mediator pairs that lift only the null directions.  The desired action-level
  target is a finite mass matrix whose inverse reproduces the support above
  and whose smallest singular value is s_1/100, while all forbidden entries
  remain <= O(1e-2) of the allowed block.

verification plan:
  1. Build the explicit Z_3 regulator mass matrix with spurion charges.
  2. Check rank, singular spectrum, condition number, and leakage into G120 and
     right-Ktr columns.
  3. Replay the mass-basis d=5 Wilson tensors for Knu, K0mu, and RRRR.
  4. If the proxy survives, add wino/higgsino dressing functions and feed the
     resulting proton bound back into the corrected RGE/threshold scan.
```

Heartbeat update 2026-05-08 07:06 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The previous obstacle--the singular
  Z_3 triplet-filter support--has been sharpened into an explicit finite
  regulator candidate.  The kappa=100 floor can be interpreted as a compact
  two-spurion Z_3 missing-partner lift rather than a generic forbidden-entry
  leakage, but the spurion stabilization and radiative filling of the remaining
  charged entries are still open.

new script:
  code/construct_z3_triplet_regulator.py

new outputs:
  output/z3_triplet_regulator/z3_triplet_regulator_summary.json
  output/z3_triplet_regulator/z3_triplet_regulator_report.md
  output/z3_triplet_regulator/z3_triplet_regulator_scan.csv
  output/z3_triplet_regulator/z3_triplet_regulator_matrix_kappa100.csv

derivation:
  Use the charge table

                H10   F126   G120   Ktr
    q(T_A)       0      0      1      0
    q(barT_B)    0      0      1      1

  and decompose every effective triplet inverse-propagator entry by

    r_AB = q(T_A) + q(barT_B) mod 3.

  Neutral entries have r=0.  Entries with r=1 and r=2 require spurions of
  charge 2 and 1, respectively.  The regulator superpotential is

    W_T/M_T = T_A [ S0 N_AB + S2 R1_AB + S1 R2_AB ] barT_B,

  where N has only r=0 entries, R1 only r=1 entries, and R2 only r=2 entries.
  Algebraically, this is the condition-capped singular-value lift

    W_kappa = U diag(max(s_i, s_1/kappa)) V^dagger

  applied to the neutral-support matrix.

numerical audit:
  Neutral-support singular values:

    9.999988e-1, 1.552131e-3, 0, 0.

  For kappa=100 the finite regulator has singular values

    9.998500e-1, 9.998500e-3, 9.998500e-3, 9.998500e-3,

  so det(W_100) = 9.994003e-7 and condition number = 100.0.

  Nonzero charged entries above 1e-10:

    H10-barKtr   residue 1, spurion charge 2, |W|=5.910e-3,
    F126-barKtr  residue 1, spurion charge 2, |W|=5.128e-3,
    Ktr-barKtr   residue 1, spurion charge 2, |W|=6.224e-3,
    G120-barG120 residue 2, spurion charge 1, |W|=9.999e-3.

  Residue Frobenius norms at kappa=100:

    neutral r=0: 9.999000e-1,
    r=1:         9.998500e-3,
    r=2:         9.998500e-3.

  Charged/neutral max-entry ratio = 1.988252e-2.
  Charged/neutral Frobenius ratio = 1.414143e-2.

  d=5 replay at kappa=100:

    max Knu amplitude = 8.098721968e-5,
    K0mu amplitude    = 6.626369280e-5,
    RRRR amplitude    = 1.066375671e-4,
    leading channel   = RRRR_uusd_anycharged,
    S_T max for tau>2.4e34 yr = 7.994484708e-3.

  F/D-flatness at the triplet origin:
    Since det(W_100) != 0, F_T = W_100 barT = 0 and
    F_barT = W_100^T T = 0 force T=barT=0.  Triplet D-terms vanish at the
    origin.  Singlet-spurion stabilization remains separate.

paper update:
  Added "Z3-compatible triplet regulator" to paper/gut_framework.tex.

current obstacle:
  The regulator is now action-level at the effective triplet superpotential
  support level, but S1 and S2 have not yet been stabilized dynamically.
  Higher-dimensional operators or loops could fill the other residue-1 and
  residue-2 entries above the percent budget unless a driver/selection sector
  suppresses them.

next attempted nontrivial idea:
  Build an explicit spurion-stabilization sector for S1 and S2 with F-flat
  driving fields, then audit all Z_3-allowed higher operators up to the first
  dangerous order.  The target is to prove that the four required charged
  entries are generated at O(1e-2), while all other charged entries remain
  <= O(1e-4) in W_AB or are aligned away by a rank-one driver.

verification plan:
  1. Enumerate Z_3-allowed spurion monomials S1^a S2^b up to low order for all
     triplet entries.
  2. Construct a minimal driver superpotential fixing <S1>/Lambda and
     <S2>/Lambda near 1e-2 without creating triplet vevs.
  3. Add the induced higher-order leakage matrix to W_AB and replay Knu, K0mu,
     and RRRR amplitudes.
  4. If stable, propagate the finite triplet spectrum into the full
     threshold/proton scan.
```

Heartbeat update 2026-05-08 07:23 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The charged-spurion magnitudes can be
  stabilized by a standard F-flat singlet driver, but the Z_3 symmetry alone
  does not align the triplet regulator matrix.  A generic degree-one spurion
  sector refills unused charged entries, so a matrix-alignment driver or extra
  shaping symmetry is still needed for a paper-level derivation of the sparse
  support.

new script:
  code/audit_z3_spurion_leakage.py

new outputs:
  output/z3_spurion_leakage/z3_spurion_leakage_summary.json
  output/z3_spurion_leakage/z3_spurion_leakage_report.md
  output/z3_spurion_leakage/z3_spurion_leakage_bounds.csv
  output/z3_spurion_leakage/z3_spurion_monomials.csv
  output/z3_spurion_leakage/z3_triplet_entry_classification.csv

derivation:
  Use q(S1)=1 and q(S2)=2.  A term T_A barT_B S1^a S2^b is invariant when

    q(T_A)+q(barT_B)+a+2b = 0 mod 3.

  Thus degree-one monomials already generate every charged residue:

    S2 generates all r_AB=1 entries,
    S1 generates all r_AB=2 entries.

  A minimal singlet driving sector for the spurion magnitudes is

    W_drive =
      X1(S1^3-v1^3) + X2(S2^3-v2^3) + X12(S1 S2-v12^2),

  with R(Xi)=2 and <Xi>=0.  Then F_X=0 fixes

    S1^3=v1^3,  S2^3=v2^3,  S1 S2=v12^2,

  while F_S1=F_S2=0 at Xi=0.  Consistency requires

    v12^6 = v1^3 v2^3

  up to the chosen Z_3 branch.

dangerous entries:
  The regulator wants four charged entries.  Six additional entries can be
  generated by generic Z_3 spurions:

    H10-barG120, F126-barG120, G120-barH10, G120-barF126,
    Ktr-barG120, G120-barKtr.

numerical audit:
  If every dangerous charged entry obeys |delta W_AB| <= eta, the script uses
  the deterministic row-wise bound

    |C| <= |C0| + eta sum_{dangerous j} |a_j|

  for each monitored proton-decay row C=a.W.

  Bounds:

    eta=0:
      max Knu = 8.098721968e-5,
      K0mu    = 6.626369280e-5,
      RRRR    = 1.066375671e-4.

    eta=1e-4:
      max Knu = 8.286107e-5,
      K0mu    = 6.633639e-5,
      RRRR    = 1.074655e-4.

    eta=1e-3:
      max Knu = 9.972571e-5,
      K0mu    = 7.173965e-5,
      RRRR    = 1.149165e-4.

    eta=1e-2:
      max Knu = 2.710820e-4,
      K0mu    = 1.970695e-4,
      RRRR    = 2.162678e-4.

  Keeping the worst monitored amplitude below 2.0e-4 requires

    eta <= 6.270851e-3.

paper update:
  Added "Z3 spurion leakage audit" to paper/gut_framework.tex.

current obstacle:
  Z_3 plus singlet F-flatness stabilizes the spurion sizes but not the matrix
  direction.  Proton-amplitude safety only requires mild suppression of unused
  charged entries, but a clean model-building derivation of the sparse triplet
  regulator needs a stronger matrix-alignment mechanism.

next attempted nontrivial idea:
  Construct a rank-one/rank-three matrix-alignment driver for the charged
  residue sectors.  The target is:

    R1 support -> right-Ktr column projected onto (H10,F126,Ktr)_left,
    R2 support -> G120-barG120 only,

  while H/F/G/K leakage into the six unused charged entries is either forbidden
  by a second grading or suppressed below the desired structural purity target.

verification plan:
  1. Introduce alignment fields A1,A2 and driving fields Y1,Y2 with charges
     chosen to produce the desired R1 and R2 projectors.
  2. Prove F-flatness of the aligned matrices and count residual moduli.
  3. Add the aligned leakage matrix to W_AB and replay the deterministic
     d=5 bounds for eta=1e-4,1e-3,1e-2.
  4. If stable, feed the finite spectrum and regulator support into the full
     threshold/proton scan.
```

Heartbeat update 2026-05-08 07:36 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The triplet-regulator matrix-support
  alignment obstruction now has a minimal discrete solution: add a Z_2^G parity
  under which only the G120-type triplet source is odd.  This removes the six
  dangerous charged entries to all orders in S1,S2 spurion monomials, but the
  global compatibility of this parity with the full 120_H doublet/Yukawa sector
  still has to be audited.

new script:
  code/find_z3_z2_alignment_symmetry.py

new outputs:
  output/z3_z2_alignment/z3_z2_alignment_summary.json
  output/z3_z2_alignment/z3_z2_alignment_report.md
  output/z3_z2_alignment/z3_z2_alignment_scan.csv
  output/z3_z2_alignment/z3_z2_allowed_monomials.csv

derivation:
  Keep the Z_3 charges from the triplet regulator and add an extra Z_2^G:

                H10   F126   G120   Ktr
    p(T_A)       0      0      1      0
    p(barT_B)    0      0      1      0

  with

    p(S0)=p(S1)=p(S2)=0.

  Since every S1^a S2^b monomial is even under Z_2^G, any entry with exactly
  one G120 leg is forbidden to all orders in these spurions.  Combining this
  with the original Z_3 residue rule gives exactly:

    r=0: (H10,F126,Ktr)_left x (H10,F126)_right through S0,
    r=1: (H10,F126,Ktr)_left x Ktr_right through S2,
    r=2: G120_left x G120_right through S1.

  This is precisely the support of the finite kappa=100 regulator.

numerical/search audit:
  The extra-grading scan over small cyclic groups finds the minimal exact
  solution at Z_2:

    missed desired entries = 0,
    allowed dangerous entries at degree one = 0,
    dangerous entries generated by S1^a S2^b through degree 8 = 0.

  Proton replay is unchanged:

    max Knu amplitude = 8.098721968e-5,
    K0mu amplitude    = 6.626369280e-5,
    RRRR amplitude    = 1.066375671e-4,
    S_T max for tau>2.4e34 yr = 7.994484708e-3.

paper update:
  Added "Z3 x Z2^G triplet alignment" to paper/gut_framework.tex.

current obstacle:
  The triplet support is now symmetry-protected, but Z_2^G must be reconciled
  with the full Spin(10)/Pati-Salam Higgs sector.  If G120 is needed in the
  doublet Yukawa texture, a naive parity on the entire 120_H multiplet may
  remove desired flavor operators.  The parity may need to act only on the
  triplet mediator copy, or the model must split the 120-like triplet filter
  from the physical 120_H Yukawa channel.

next attempted nontrivial idea:
  Perform a compatibility audit of Z_2^G with the Yukawa/Majorana sector:
  list which operators 16_i16_j10_H, 16_i16_j\bar126_H, 16_i16_j120_H,
  triplet-filter links, and Higgs doublet mixings remain allowed under possible
  charge assignments.  Search for the minimal assignment that preserves the
  previously fitted O(2) Yukawa texture while keeping the triplet regulator
  protected.

verification plan:
  1. Build an operator ledger with Z_3 x Z_2^G charges for Yukawa, Majorana,
     triplet-filter, and doublet-mixing terms.
  2. Scan whether a separate mediator-only G120_tr copy is required.
  3. If a consistent charge table exists, replay the Yukawa singular-value
     texture and d=5 proton amplitudes with the protected regulator.
  4. Feed the resulting finite triplet spectrum into the threshold/proton scan.
```

Heartbeat update 2026-05-08 07:46 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The new G120-parity is compatible
  with flavor only if it acts on a mediator-only G_tr copy or is interpreted as
  a post-Spin(10) triplet-sector parity.  It cannot act on the full physical
  120_H multiplet while retaining the Clebsch flavor branch.

new script:
  code/audit_gparity_yukawa_compatibility.py

new outputs:
  output/gparity_yukawa_compatibility/gparity_yukawa_compatibility_summary.json
  output/gparity_yukawa_compatibility/gparity_yukawa_compatibility_report.md
  output/gparity_yukawa_compatibility/gparity_family_parity_scan.csv
  output/gparity_yukawa_compatibility/gparity_operator_ledger.csv
  output/gparity_yukawa_compatibility/gparity_flavor_branch_metrics.csv

mathematical no-go:
  Suppose q(120_H)=1 under the new Z_2^G and all three antisymmetric family
  entries of 16_i 16_j 120_H are required.  Then

    q_i + q_j = 1 mod 2

  for pairs 12,13,23.  Adding these equations gives

    2(q_1+q_2+q_3) = 3 = 1 mod 2,

  which is impossible.  Therefore no Z_2 family-parity assignment can make a
  full physical 120_H odd while retaining the full antisymmetric 120 Yukawa
  tensor.

scan audit:
  The script scans all 128 assignments of

    q(16_i), q(10_H), q(126bar_H), q(120_H), q(16bar_H)

  and checks whether all symmetric 10/126 entries, all three antisymmetric
  120 entries, and all Majorana entries are allowed.

  Results:

    full-flavor assignments with q(120_H)=1: 0,
    full-flavor assignments with q(120_H)=0: 4.

flavor numerical context:
  Existing local flavor audits give:

    no-120 exact O(-4) card:
      |Vus|=0.670251, |Vcb|=0.517568, |Vub|=0.372697,
      CKM score=5.449970, mass score=1.237957e-2.

    single-120 Clebsch:
      |Vus|=0.224273, |Vcb|=0.040579, |Vub|=0.003728,
      CKM score=3.267497e-5, mass score=1.312006.

    two-120 Clebsch:
      |Vus|=0.216103, |Vcb|=0.046162, |Vub|=0.004059,
      CKM score=4.580687e-3, mass score=0.644013.

    two-120 plus S_perp symmetric relaxation:
      |Vus|=0.178719, |Vcb|=0.044810, |Vub|=0.004195,
      CKM score=1.446573e-2, mass score=0.174824,
      phenomenology_viable=True in the stored local criterion.

operator conclusion:
  The viable branch keeps physical 120_H even and introduces a distinct
  mediator-only G_tr copy that is odd under Z_2^G.  Then 16_i16_j120_H remains
  allowed, the triplet regulator is protected, and physical 120_H--G_tr mixing
  is forbidden unless an explicit odd bridge spurion is introduced.

paper update:
  Added "Z2^G compatibility with 120_H Yukawa" to paper/gut_framework.tex.

current obstacle:
  The mediator-only G_tr branch is now the clean symmetry option, but it adds
  extra triplet-sector degrees of freedom whose complete multiplet status and
  threshold contribution must be audited.  If G_tr is not a complete heavy
  Spin(10) multiplet, it may introduce new non-universal thresholds; if it is
  a complete 120-like multiplet, UV perturbativity and doublet partners must be
  revisited.

next attempted nontrivial idea:
  Build a mediator-only G_tr spectrum card: list whether G_tr is a full
  120'_H-like multiplet, a Pati-Salam triplet-only EFT field, or a paired
  vectorlike remnant.  For each option compute threshold vectors, allowed
  mixing terms, and whether the Z_2^G parity remains exact after Spin(10)
  breaking.

verification plan:
  1. Enumerate the SU(5)/Pati-Salam fragments of the mediator-only G_tr option.
  2. Compute its one-loop beta-vector contribution and decide whether it is
     universal or a new threshold parameter.
  3. Replay the corrected RGE/proton scan with this finite regulator spectrum.
  4. If the branch remains safe, update the benchmark card and d=5 proton
     scan to use the mediator-only protected triplet matrix.
```

Heartbeat update 2026-05-08 07:56 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The G-parity branch has now been
  refined: physical 120_H must remain even, while the protected G_tr source is
  mediator-only.  The remaining issue is what representation content this
  mediator-only G_tr actually has.

new script:
  code/audit_gtr_mediator_spectrum.py

new outputs:
  output/gtr_mediator_spectrum/gtr_mediator_spectrum_summary.json
  output/gtr_mediator_spectrum/gtr_mediator_spectrum_report.md
  output/gtr_mediator_spectrum/gtr_threshold_replay.csv
  output/gtr_mediator_spectrum/gtr_lock_windows.csv

mathematical audit:
  For a chiral multiplet (R3,R2)_Y,

    b1 = (3/5) Y^2 dim(R3) dim(R2),
    b2 = T2(R2) dim(R3),
    b3 = T3(R3) dim(R2).

  Therefore a vectorlike triplet pair

    D + Dbar = (3,1,-1/3) + (bar3,1,+1/3)

  has

    b_D = (2/5, 0, 1),
    ||P b_D||_2 = 0.7118052168.

  The inert doublet pair has b_L=(3/5,1,0), so a common 5+5bar pair gives

    b_5 = b_D + b_L = (1,1,1),

  and is exactly projected-threshold silent.  A full 120'_H gives

    b_120 = (28,28,28),

  also projected-threshold silent if degenerate, but it adds T(120)=28 to the
  Spin(10) UV beta function.

numerical threshold windows:
  A triplet-only remnant with mass kappa M_G contributes

    Delta_i = b_i log(1/kappa)/(2 pi),
    ||P Delta_D||_2 = 0.7118052168 |log kappa|/(2 pi).

  Thus the mass-lock windows are:

    ||P Delta|| < 1e-3:
      0.991212 < M_D/M_G < 1.008866.

    ||P Delta|| < 1e-2:
      0.915513 < M_D/M_G < 1.092284.

    ||P Delta|| < 5.4e-2:
      0.620851 < M_D/M_G < 1.610692.

RGE/proton replay:
  The corrected-cache replay does not immediately kill a triplet-only remnant,
  but it makes G_tr a new non-universal threshold parameter.  For the
  triplet-only branch:

    M_D/M_G = 0.1:
      ||P Delta||=0.260854, safe points=114,
      best M_Sigma3=6.009e14 GeV.

    M_D/M_G = 1:
      ||P Delta||=0, safe points=146,
      best M_Sigma3=9.204e14 GeV.

    M_D/M_G = 10:
      ||P Delta||=0.260854, safe points=184,
      best M_Sigma3=1.410e15 GeV.

new nontrivial idea:
  Replace the default "full 120'_H mediator copy" by a sterile Spin(10)
  10'_G completion.  Its 5+5bar contains the needed color triplet pair plus an
  inert doublet partner, so P Delta_Gtr=0 when degenerate.  It raises the UV
  Dynkin index by only T(10)=1 rather than T(120)=28.  The label G_tr then
  denotes the protected triplet source in the regulator matrix, not the
  physical antisymmetric 120_H Yukawa multiplet.

paper update:
  Added "Mediator-only G_tr spectrum audit" to paper/gut_framework.tex.

current obstacle:
  The sterile 10'_G option is now the preferred action-level completion, but
  it requires an explicit projector/selection rule showing that only its
  triplet component enters the d=5 regulator while the doublet partner remains
  inert and degenerate.  Without that rule, the 10'_G doublet may mix with MSSM
  Higgs doublets or create a new mu/doublet-threshold problem.

next attempted nontrivial idea:
  Build a 10'_G missing-partner/projector superpotential.  Use the existing
  F_54 and/or PS adjoint direction to couple the triplet component into the
  regulator matrix while forbidding or lifting doublet mixing.  The target is
  a degenerate 5+5bar threshold for gauge matching plus a triplet-only
  effective d=5 coupling.

verification plan:
  1. Write the 10'_G component mass matrix for D_G, Dbar_G, L_G, Lbar_G.
  2. Check which F_54/PS projectors split D and L and quantify the induced
     non-universal threshold if the split is nonzero.
  3. Add Higgs-doublet mixing operators to the charge ledger and prove they
     are forbidden, or include them in a mu-sector scan.
  4. Replay RGE/proton thresholds with the final 10'_G card.
```

Heartbeat update 2026-05-08 08:04 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The sterile 10'_G branch now has an
  explicit triplet/doublet projector audit and a candidate threshold-safe
  bridge mechanism.  The new blocker is to promote the determinant-locking
  relation to a genuine F-flat superpotential rather than an imposed algebraic
  condition.

new script:
  code/audit_10g_projector_superpotential.py

new outputs:
  output/ten_g_projector/ten_g_projector_summary.json
  output/ten_g_projector/ten_g_projector_report.md
  output/ten_g_projector/ten_g_mass_split_scan.csv
  output/ten_g_projector/ten_g_bridge_scan.csv
  output/ten_g_projector/ten_g_threshold_tolerances.csv

mathematical projector:
  In the Spin(10) vector 10,

    S_54 = diag(-2,-2,-2,-2,-2,-2,3,3,3,3).

  Therefore

    P_D = (3I - S_54)/5,
    P_L = (S_54 + 2I)/5

  are exact projectors:

    ||P_D^2-P_D|| = 0,
    ||P_L^2-P_L|| = 0,
    ||P_D P_L|| = 0,
    rank(P_D)=6,
    rank(P_L)=4.

  Thus singlet+54 insertions can couple only the (6,1,1) color-triplet
  component of 10'_G while leaving the (1,2,2) doublet inert.

mass-splitting warning:
  A generic 54 mass term

    W contains M X Xbar + xi M X S_54 Xbar

  gives

    M_D/M = 1 - 2 xi,
    M_L/M = 1 + 3 xi.

  The threshold scan gives

    |xi| < 1.763854e-3 for ||P Delta|| < 1e-3,
    |xi| < 1.748850e-2 for ||P Delta|| < 1e-2,
    |xi| < 8.938605e-2 for ||P Delta|| < 5.4e-2.

  Therefore the 10'_G mass must be protected as a universal mass; the 54_H
  insertion should be used as a projector in bridge couplings, not as a free
  mass-splitting coefficient.

bridge audit:
  For the physical triplet source A and sterile source G, write

    M_D = [[1, epsilon_R],
           [epsilon_L, m_G]].

  Three cases were checked:

    1. triangular_one_sided:
       epsilon_L=0, m_G=1.
       det M_D=1 and P Delta=0, but (M_D^{-1})_AA=1, so it does not repair
       the physical 120 inverse propagator by itself.

    2. two_sided_equal:
       epsilon_L=epsilon_R=epsilon, m_G=1.
       At epsilon=0.3:
         det M_D=0.91,
         (M_D^{-1})_AA=1.098901,
         ||P Delta||=1.068420e-2,
         safe points=147.

    3. determinant_locked_equal:
       epsilon_L=epsilon_R=epsilon, m_G=1+epsilon^2.
       At epsilon=0.3:
         det M_D=1,
         (M_D^{-1})_AA=1.09,
         ||P Delta||=0,
         safe points=146.

new nontrivial idea:
  Use determinant locking as the 10'_G bridge principle:

    m_G = 1 + epsilon_L epsilon_R.

  Then the bridge modifies the physical inverse propagator,

    (M_D^{-1})_AA = 1 + epsilon_L epsilon_R,

  and generates off-diagonal inverse entries, but keeps the holomorphic
  triplet determinant equal to the complete-pair value.  This protects the
  one-loop gauge threshold while allowing the d=5 Wilson tensor to move.

paper update:
  Added "10'_G triplet projector and determinant locking" to
  paper/gut_framework.tex.

current obstacle:
  Determinant locking is currently an algebraic relation.  To make the model
  action-level, introduce a driving field X_lock or equivalent constrained
  sector enforcing

    m_G - 1 - epsilon_L epsilon_R = 0

  through F-flatness.  The same charge table must forbid 10'_G doublet mixing
  with MSSM Higgs doublets.

next attempted nontrivial idea:
  Construct W_lock + W_bridge explicitly with singlet bridge spurions E_L,E_R
  and mass spurion M_G^D, assign Z3 x Z2^G x R charges, and check:

    F_Xlock = 0 gives determinant locking,
    projected triplet bridge terms are allowed,
    doublet bridge and MSSM mu-mixing terms are forbidden,
    no new non-universal threshold appears.

verification plan:
  1. Enumerate charge assignments for E_L,E_R,M_G^D,X_lock.
  2. Prove the allowed terms generate the determinant-locked 2x2 triplet
     matrix and leave the doublet mass universal.
  3. Scan leakage terms through low operator degree.
  4. Replay d=5 Wilson tensors using the determinant-locked inverse block.
```

Heartbeat update 2026-05-08 08:16 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The image hint has been converted
  into a precise Schur-complement/path-sum determinant-locking theorem.  This
  gives a nontrivial route to move dimension-five Wilson tensors without
  moving one-loop gauge thresholds.

new script:
  code/audit_pathsum_determinant_locking.py

new outputs:
  output/pathsum_determinant_locking/pathsum_determinant_locking_summary.json
  output/pathsum_determinant_locking/pathsum_determinant_locking_report.md
  output/pathsum_determinant_locking/pathsum_determinant_locking_scan.csv

mathematical theorem:
  For a block triplet mass matrix

    M = [[A, U],
         [V, G0 + V A^{-1} U]],

  the Schur complement of A is exactly G0, hence

    det M = det A det G0.

  But the open physical propagator block is shifted:

    (M^{-1})_AA = A^{-1} + A^{-1} U G0^{-1} V A^{-1}.

  Therefore closed-path gauge-threshold data can remain fixed while open-path
  proton-decay Wilson data move.

numerical audit:
  The script tests 1+1, 2+1, and 3+2 block systems for epsilon in
  {0.05,0.10,0.20,0.30,0.50}.

  Across the grid:

    max ||P Delta_locked||_2 = 2.515e-17,
    max inverse-identity error = 2.483e-16,
    max absolute Wilson-proxy relative shift = 0.25.

  In the 3+2 benchmark at epsilon=0.30:

    locked determinant ratio = 1.0000000000000002,
    naive determinant ratio = 0.9450877330,
    locked ||P Delta|| = 2.515e-17,
    naive ||P Delta|| = 6.398e-3,
    locked Wilson-proxy shift = 7.252e-2.

new nontrivial idea:
  Reinterpret the 10'_G determinant lock as a path-sum condition rather than
  an isolated 2x2 trick.  The diagrammatic content is:

    closed loops determine log det M and gauge thresholds,
    open paths determine M^{-1} and proton decay.

  The goal is a determinant-silent open-path deformation of the triplet
  inverse propagator.

paper update:
  Added "Path-sum determinant locking" to paper/gut_framework.tex.

current obstacle:
  The path-sum condition is still an algebraic construction.  A real
  action-level model must promote

    G - G0 - V A^{-1} U = 0

  or its polynomial equivalent to F-flatness.  Since A^{-1} is non-polynomial,
  the actual superpotential must introduce auxiliary mediator fields whose
  F-equations generate the same Schur complement without writing inverse
  matrices by hand.

next attempted nontrivial idea:
  Build a polynomial Schur-locking superpotential with auxiliary fields:

    W_aux = X_A(A Abar - I) + X_G(G - G0 - V Abar U)

  or a finite mediator chain whose integrated-out equations implement
  Abar=A^{-1}.  Then audit whether all fields come in complete multiplets or
  determinant-locked pairs.

verification plan:
  1. Construct the smallest polynomial auxiliary realization of the Schur
     complement identity.
  2. Verify F-flatness gives det M = det A det G0 without non-polynomial
     assumptions.
  3. Feed the resulting shifted inverse block into the existing d=5 Wilson
     tensor scan.
  4. Check whether auxiliary fields add complete multiplet thresholds or
     require their own determinant locks.
```

Heartbeat update 2026-05-08 08:24 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete.  The Schur-complement/path-sum
  determinant lock is no longer just a non-polynomial algebraic condition:
  it now has a polynomial F-flat realization with auxiliary matrices.

new script:
  code/audit_polynomial_schur_locking.py

new outputs:
  output/polynomial_schur_locking/polynomial_schur_locking_summary.json
  output/polynomial_schur_locking/polynomial_schur_locking_report.md
  output/polynomial_schur_locking/polynomial_schur_locking_scan.csv

polynomial superpotential:
  Introduce auxiliary singlet matrices B,C and driver matrices X,Z,Y:

    W_lock = Tr X(A B - I)
           + Tr Z(C - B U)
           + Tr Y(G - G0 - V C).

  The driver F-terms are:

    F_X = A B - I = 0,
    F_Z = C - B U = 0,
    F_Y = G - G0 - V C = 0.

  Therefore, on the invertible-A branch:

    B = A^{-1},
    C = A^{-1} U,
    G = G0 + V A^{-1} U.

  Setting X=Y=Z=0 makes all non-driver F-terms vanish.  The construction uses
  only degree <= 3 interaction terms:

    X A B,  Z B U,  Y V C.

numerical audit:
  The script checks 1+1, 2+1, and 3+2 block examples at epsilon=0.10,0.30,0.50.

  Across the scan:

    max driver F residual = 9.440e-17,
    max non-driver F residual = 0,
    max inverse identity error = 2.483e-16,
    max |log(det M/(det A det G0))| = 2.220e-16.

  For the 3+2, epsilon=0.30 benchmark:

    |log(det M/(det A det G0))| = 2.220e-16,
    Wilson proxy shift = 7.252e-2,
    min singular value of full matrix = 0.8605.

paper update:
  Added "Polynomial Schur-locking superpotential" to paper/gut_framework.tex.

current obstacle:
  The algebraic/F-flat mechanism works.  The remaining blocker is
  representation and grading compatibility: assign Spin(10),
  Z3 x Z2^G, and R charges to A,U,V,G,B,C,X,Y,Z so that:

    1. W_lock is allowed,
    2. doublet bridge and MSSM-Higgs mixing terms are forbidden,
    3. the auxiliary fields are gauge singlets or complete multiplets,
    4. no incomplete threshold is introduced.

next attempted nontrivial idea:
  Build a combined charge ledger for the Schur-locking auxiliaries.  Treat
  A,G as triplet-source mass blocks, U,V as projected triplet bridges, B,C as
  singlet inverse/path auxiliaries, and X,Y,Z as R-charge-2 drivers.  Scan
  finite Z_N x Z2^G x U(1)_R assignments for allowed W_lock terms and forbidden
  dangerous doublet/mu terms.

verification plan:
  1. Enumerate the operator list for W_lock plus dangerous doublet/Higgs
     mixings.
  2. Search small Z_N charge assignments that allow the lock and forbid the
     dangerous terms.
  3. Confirm the allowed bridge terms reproduce the determinant-locked inverse
     block used in the path-sum audit.
  4. If no assignment exists, demote the path-sum lock to a post-Spin(10) EFT
     condition and mark the UV completion as open.
```

Heartbeat update 2026-05-08 08:34 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete, but the polynomial Schur-locking
  auxiliary sector now has a verified finite charge ledger.  The path-sum
  determinant lock is therefore no longer merely an allowed algebraic/F-flat
  pattern; its representative dangerous lower-path and doublet-bridge
  operators can be forbidden by a small grading.

new script:
  code/audit_schur_locking_charge_ledger.py

new outputs:
  output/schur_locking_charge_ledger/charge_table.csv
  output/schur_locking_charge_ledger/term_ledger.csv
  output/schur_locking_charge_ledger/summary.json
  output/schur_locking_charge_ledger/report.md

finite charge ledger:
  The scan finds a minimal solution:

    Z_2^inv x Z_2^path x U(1)_R,    R(W)=2.

  Nonzero charges:

    Z_2^inv:
      A,B,G,G0,U_D,V_D,Y are odd.

    Z_2^path:
      C,U_D,V_D,U_L,V_L,Z are odd.

    U(1)_R:
      X,Y,Z have R=2; the test mass spurion M_mix has R=2;
      lock variables have R=0.

allowed terms:
    XAB, XI_A, ZC, ZBU_D, YG, YG0, YV_D C.

forbidden representative leakage terms:
    XA, XB, ZU_D, ZBU_L, YV_L C, YV_D, YC,
    M_mix H120 U_D, M_mix H120 V_D, M_mix H120 G,
    M_mix H_u U_L, M_mix H_d V_L,
    M_mix U_D U_L, M_mix V_D V_L.

numerical/logic audit:
  required_allowed = True
  forbidden_rejected = True

  The key nontrivial point is the inverse-block grading of A,B.  If B is
  neutral under all finite charges, the desired ZBU_D term is
  charge-indistinguishable from the lower-path term ZU_D.  The minimal
  Z_2^inv grading solves exactly this problem.

paper update:
  Added "Schur-locking charge ledger" to paper/gut_framework.tex.

current obstacle:
  The charge sector is now consistent at the abstract block level.  The next
  hard problem is representation completeness: the 54/210 source, driver, and
  Schur-locking fields must be embedded into explicit Spin(10) multiplets and
  audited component by component.  If non-singlet auxiliary modes are not
  complete multiplets, determinant-locked pairs, or sufficiently heavy, they
  generate new non-universal thresholds and must be included in the
  RGE/proton scan.

next attempted nontrivial idea:
  Build a component spectrum audit for the Schur-locking source/driver sector.
  Treat the charge ledger as fixed, then enumerate the Spin(10) representation
  content of A,B,C,G,U_D,V_D,U_L,V_L,X,Y,Z.  For each PS/SM fragment, classify
  it as:

    1. gauge singlet auxiliary,
    2. complete lifted Spin(10) or SU(5) multiplet,
    3. determinant-locked pair with zero projected threshold,
    4. incomplete threshold requiring RGE/proton replay.

verification plan:
  1. Extend the component Hessian card with the Schur-locking auxiliary fields.
  2. Compute fragment multiplicities and beta-vector contributions.
  3. Verify whether the charge-protected lock adds zero projected threshold.
  4. If not, feed the finite auxiliary threshold vector into the existing
     two-loop RGE and dimension-five proton-decay scans.
```

Heartbeat update 2026-05-08 08:49 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete, but the Schur-locking auxiliary
  component-spectrum audit is now done.  The lock itself no longer appears to
  be the threshold problem.

new script:
  code/audit_schur_auxiliary_component_spectrum.py

new outputs:
  output/schur_auxiliary_component_spectrum/component_classification.csv
  output/schur_auxiliary_component_spectrum/branch_threshold_scan.csv
  output/schur_auxiliary_component_spectrum/clean_windows.csv
  output/schur_auxiliary_component_spectrum/uv_perturbativity_rows.csv
  output/schur_auxiliary_component_spectrum/summary.json
  output/schur_auxiliary_component_spectrum/report.md

minimal Schur completion:
  Treat B,C,X,Y,Z,I_A as SM/Spin(10) singlet auxiliary matrices.
  Embed G,G0,U_D,V_D together with inert U_L,V_L in a degenerate sterile
  10'_G pair.

  Then:

    b_singlet = (0,0,0),
    b_D+Dbar = (2/5,0,1),
    b_L+Lbar = (3/5,1,0),
    b_5+5bar = (1,1,1),
    P b_5+5bar = 0.

  Therefore the minimal Schur-locking auxiliary sector adds zero projected
  one-loop threshold.

numerical audit:
  minimal_projected_threshold_l2 = 0.000e+00
  new SO(10) Dynkin index increment = T(10) = 1
  baseline_plus_10G Landau ratio Lambda_LP/MG = 2.52e+02

fallback triplet-only branch:
  If only the triplet bridge survives as a post-Spin(10) remnant,

    ||P b_D+Dbar||_2 = 0.7118052168.

  Clean-threshold windows:

    ||P Delta|| < 1e-2:
      0.915513 < M_D/M_G < 1.092284

    ||P Delta|| < 1e-3:
      0.991212 < M_D/M_G < 1.008866

UV obstruction sharpened:
  The Schur lock itself can be threshold-safe and UV-mild.  The large
  54/210 source/driver alignment sector is still the hard problem:

    documented complete drive pairs:
      sum T = 184, b10 = 160, Lambda_LP/MG = 5.07

    W_rel source blocks:
      sum T = 300, b10 = 276, Lambda_LP/MG = 2.56

  These do not reach R=50 or R=200 if treated as propagating chiral fields
  at M_G.

paper update:
  Added "Schur auxiliary component spectrum" to paper/gut_framework.tex.

current obstacle:
  The determinant/path Schur lock can now be made charge-consistent,
  F-flat, projected-threshold silent, and UV-mild on the minimal singlet plus
  sterile-10'_G branch.  The remaining obstruction is the large 54/210
  alignment/source sector: it must be interpreted as constrained/composite, or
  replaced by a smaller UV locking mechanism, otherwise the SO(10) coupling
  hits a Landau pole only a few times above M_G.

next attempted nontrivial idea:
  Construct a reduced UV locking mechanism that preserves the verified
  projector data but avoids propagating full 54/210 driver towers.  The most
  concrete route is a constrained/composite F54/210 source sector with only
  orbit-coordinate singlets propagating, while the non-singlet directions are
  nondynamical constraints or confined composites above M_G.

verification plan:
  1. Write a reduced constrained-source effective action with F54 and 210 as
     fixed orbit coordinates plus singlet radial modes.
  2. Compute its local Hessian: only singlet modes may remain propagating.
  3. Recompute SO(10) b10 and require Lambda_LP/MG > 200.
  4. Confirm that the low-energy Clebsch/projector spectrum and the
     Schur-locking charge ledger are unchanged.
```

Heartbeat update 2026-05-08 09:02 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete, but the reduced constrained/composite
  54/210 source-sector branch is now explicitly audited.  This gives a
  concrete way to evade the large 54/210 Landau-pole obstruction, at the price
  of interpreting the projector sources as constrained/composite order
  parameters rather than elementary propagating Higgs towers.

new script:
  code/audit_constrained_54_210_source_sector.py

new outputs:
  output/constrained_54_210_source_sector/summary.json
  output/constrained_54_210_source_sector/report.md
  output/constrained_54_210_source_sector/projector_values.csv
  output/constrained_54_210_source_sector/uv_rows.csv

mathematical audit:
  54 source:
    S0 = diag(-2^6,3^4), S0^2 - S0 - 6I = 0.
    Linearized spectral-constraint rank = 30 on the 54.
    Fixed orbit nullity = 24 = dim SO(10)/(SO(6)xSO(4)).
    If one radial singlet is retained, removed normal modes = 54 - 25 = 29.

  210 source:
    Omega0 = e7 wedge e8 wedge e9 wedge e10.
    SO(10)-orbit rank = 24, same stabilizer SO(6)xSO(4).
    If one radial singlet is retained, removed normal modes = 210 - 25 = 185.
    D210 eigenvalue counts on two-forms = (-1)^3, 0^39, (+1)^3.

projector preservation:
  max projector error = 1.110e-16.

UV audit:
  constrained_54_210_sources_plus_10G:
    sum T = 71, b10 = 47, Lambda_LP/MG = 2.52e2,
    reaches R=50 and R=200.

  elementary_54_210_plus_10G:
    sum T = 139, b10 = 115, Lambda_LP/MG = 9.58,
    fails R=50 and R=200.

paper update:
  Added "Constrained 54/210 source sector" to paper/gut_framework.tex.

current obstacle:
  The model now has a mathematically consistent conditional UV-mild branch:
  constrained/composite F54 and Omega210 sources plus the minimal Schur
  sterile-10G completion.  What remains incomplete is deriving such a
  constrained/composite source sector from a microscopic first-principles
  dynamics, rather than imposing orbit constraints as EFT data.

next attempted nontrivial idea:
  Build a microscopic origin test for the constrained-source branch.  The
  cleanest local target is a Lagrange-multiplier/conormal action whose
  F-terms impose:

    S^2 - S - 6I = 0,
    Omega decomposable and normalized,
    shared SO(10)/(SO(6)xSO(4)) orientation between S and Omega.

  Then audit whether the Lagrange multipliers themselves can be kept
  auxiliary/constrained without reintroducing propagating 54/210 normal modes.

verification plan:
  1. Write explicit conormal F-term constraints for S and Omega.
  2. Compute the combined Jacobian rank and relative-orientation zero modes.
  3. Confirm only one shared orbit plus radial singlets survive.
  4. If multiplier normal modes propagate, reuse the Xi_N threshold fallback
     scan; otherwise keep the constrained branch as the preferred UV-mild EFT.
```

Heartbeat update 2026-05-08 09:12 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete, but the aligned conormal
  Lagrange-multiplier action for the constrained 54/210 source sector is now
  explicitly tested.  The relative orientation problem is solved at the
  linearized F-term level.

new script:
  code/audit_combined_conormal_54_210.py

new outputs:
  output/combined_conormal_54_210/summary.json
  output/combined_conormal_54_210/report.md
  output/combined_conormal_54_210/rank_summary.csv

conormal F-term system:
  Variables:
    S in 54,
    Omega in Lambda^4 R^10.

  Constraints:
    C54(S) = S^2 - S - 6 I = 0,
    A(S,Omega) = (K_S - 12 I) Omega = 0,
    N(Omega) = <Omega,Omega> - 1 = 0.

  Here K_S is the induced action of S on four-forms.  At
  S0=diag(-2^6,3^4), the eigenvalue-12 subspace of K_S is the single
  weak-volume line e7^e8^e9^e10, so A(S,Omega)=0 aligns Omega to the same
  weak four-plane selected by S.

rank audit:
  variables dimension = 54 + 210 = 264
  unprojected constraint rows = 55 + 210 + 1 = 266
  Jacobian rank/nullity = 240 / 24
  shared orbit tangent rank = 24
  relative orientation modes removed = 24

multiplier Hessian audit:
  Full unprojected multipliers:
    zero modes = 264 + 266 - 2*240 = 50.
    This includes 26 extra multiplier/radial modes and is rejected as a
    propagating tower.

  Normal-bundle multipliers:
    multiplier dimension = 240,
    zero modes = 264 + 240 - 2*240 = 24.
    These are exactly the shared SO(10)/(SO(6)xSO(4)) orbit modes.

  If two radial source singlets are deliberately retained:
    physical zero modes = 26.

210 Clebsch check:
  D210 eigenvalue counts on two-forms = (-1)^3, 0^39, (+1)^3.

paper update:
  Added "Aligned conormal action for 54/210 sources" to paper/gut_framework.tex.

current obstacle:
  The constrained 54/210 source sector is now mathematically coherent as a
  conormal EFT: it preserves the projector data, removes relative orientation
  moduli, and avoids the large elementary tower.  The remaining gap is
  microscopic: explain why the conormal multipliers are auxiliary/composite
  normal-bundle objects rather than propagating unprojected chiral fields.

next attempted nontrivial idea:
  Audit the fallback in which the normal-bundle multipliers propagate with a
  finite mass.  Use the existing Xi_N threshold logic, but now with the
  combined 54/210 normal-bundle rank.  If even a modest propagating multiplier
  mass creates unacceptable non-universal threshold or UV cost, then the paper
  must state the constrained branch as an EFT/composite assumption rather than
  a perturbative elementary completion.

verification plan:
  1. Construct the normal-bundle multiplier threshold card for the combined
     rank-240 conormal sector.
  2. Bound its allowed mass window from ||P Delta|| < 1e-2 and 1e-3.
  3. Reuse the corrected RGE/proton scan for representative kappa values.
  4. Decide whether "auxiliary/composite only" should be promoted to an
     explicit assumption in the theorem map.
```

Heartbeat update 2026-05-08 09:22 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete, but the propagating conormal
  multiplier fallback has now been quantified.  The result is strong enough
  to promote "auxiliary/composite normal-bundle multipliers" to an explicit
  preferred-branch assumption.

new script:
  code/scan_combined_conormal_multiplier_threshold.py

new outputs:
  output/combined_conormal_multiplier_threshold/summary.json
  output/combined_conormal_multiplier_threshold/report.md
  output/combined_conormal_multiplier_threshold/combined_conormal_multiplier_threshold_scan.csv

beta-vector derivation:
  The shared orbit removed from both 54 and 210 is (6,2,2), with

    b_622 = (26/5, 6, 4).

  Therefore:

    b_54_normal  = (12,12,12) - b_622
                 = (34/5, 6, 8),

    b_210_normal = (56,56,56) - b_622
                 = (254/5, 50, 52).

  A propagating normal field plus conormal multiplier gives:

    b_Xi,combined = 2 (b_54_normal + b_210_normal)
                  = (576/5, 112, 120).

threshold window:
  coefficient ||P b_Xi/(2 pi)|| = 0.906298550.

  For ||P Delta_Xi|| < 1e-2:
    0.989027 < kappa_Xi < 1.011095.

  For ||P Delta_Xi|| < 1e-3:
    0.998897 < kappa_Xi < 1.001104.

RGE/proton replay:
  At R=200, kappa_Xi=1.01:

    ||P Delta_Xi|| = 9.017970e-03,
    safe points = 150,
    alphaG^-1 = 41.545142,
    M_Sigma3 = 9.348767e14 GeV,
    tau_d6 = 4.852144e35 yr.

paper update:
  Added "Propagating conormal multiplier fallback" to paper/gut_framework.tex.

current obstacle:
  The conormal multiplier fallback is possible only as a tuned threshold
  parameter near M_G.  The clean branch must assume the conormal multipliers
  are auxiliary/composite normal-bundle objects rather than propagating
  incomplete chiral fields.

next attempted nontrivial idea:
  Update the theorem/assumption map of the paper so the conditional branch is
  honest and non-circular:

    1. PSLT/Another Physics does not unconditionally derive a GUT.
    2. The viable branch is a conditional Spin(10) EFT.
    3. Its UV-mild projector sector assumes constrained/composite F54 and
       Omega210 sources with auxiliary/composite conormal multipliers.
    4. If conormal multipliers propagate, the Xi threshold must be scanned and
       mass-locked at the percent/per-mille level.

verification plan:
  1. Patch the introductory theorem/assumption map in TeX.
  2. Add a compact table of preferred branch vs fallback branch.
  3. Ensure no theorem claims elementary renormalizable 54_H+210_H completion.
  4. Recompile and check references/warnings.
```

Heartbeat update 2026-05-08 09:30 Asia/Taipei:

```text
completion status:
  The full GUT task remains incomplete, but the paper's front theorem map is
  now synchronized with the latest technical audits.  The preferred branch is
  explicitly identified as a constrained-source Spin(10) EFT, not an
  unconditional elementary renormalizable 54_H+210_H completion.

paper update:
  Added "Verified conditional branch map" near the start of
  paper/gut_framework.tex.

preferred branch assumptions now explicit:
  A1 Spin(10) EFT with complete 16_i matter multiplets.
  A2 H^0(CP^1,O(2)) protected three-family space.
  A3 Type-I seesaw with trace-lifted Majorana channel.
  A4 Proton bounds and two-loop threshold matching.
  A5 F54 and Omega210 are constrained/composite source order parameters,
     not elementary propagating 54_H+210_H towers.
  A6 Conormal multipliers are auxiliary/composite normal-bundle fields.
  A7 Schur lock uses singlet auxiliaries plus a degenerate sterile 10'_G.

fallback windows listed in the main assumption map:
  propagating conormal multiplier:
    0.989027 < kappa_Xi < 1.011095 for ||P Delta|| < 1e-2.

  triplet-only Schur bridge:
    0.915513 < kappa_D < 1.092284 for ||P Delta|| < 1e-2.

current obstacle:
  The mathematical EFT branch is now internally coherent, but not a completed
  first-principles UV derivation.  The remaining scientific gap is a true
  microscopic origin for the constrained/composite 54/210 source sector and
  auxiliary conormal multipliers.

next attempted nontrivial idea:
  Shift from adding more threshold machinery to writing the final "conditional
  theorem vs no-go theorem" structure:

    1. No-go: PSLT/Another Physics alone do not determine a unique GUT.
    2. Conditional theorem: given A1-A7, the branch is anomaly-safe,
       hypercharge-correct, threshold/proton-safe in the verified scans, and
       UV-mild up to R=200.
    3. Open UV problem: derive A5-A6 from a microscopic composite dynamics.

verification plan:
  1. Add a concise final theorem/summary section.
  2. Ensure every strong claim points to a script/output table.
  3. Mark A5-A6 as assumptions, not derived facts.
  4. Recompile and run warning scan.
```

Heartbeat update 2026-05-08 09:45 Asia/Taipei:

```text
completion status:
  The full first-principles GUT task remains incomplete.  However, the
  conditional theorem/no-go closure step is now complete and synchronized
  between code outputs and the TeX draft.

new verification ledger:
  Added code/audit_conditional_theorem_ledger.py.

  Generated:
    output/conditional_theorem_ledger/claim_ledger.csv
    output/conditional_theorem_ledger/summary.json
    output/conditional_theorem_ledger/report.md

ledger counts:
  FAIL: 1
  NO_GO: 1
  OPEN: 3
  PASS: 3
  PASS_AS_KINEMATICS: 1
  PASS_CONDITIONAL: 4
  TUNED_FALLBACK: 2

main numerical closure benchmark:
  R = 200, kappa_Xi = 1:
    safe points = 146
    M_Sigma3 = 9.211965e14 GeV
    M_Sigma8 = 3.887852e15 GeV
    alphaG^-1 = 41.363082
    tau_d6 = 4.809711e35 yr
    ||P Delta||_2 = 5.022739e-4

paper update:
  Replaced the old "Current Verdict" section in paper/gut_framework.tex with:
    1. No-go theorem for unconditional PSLT/Another Physics -> unique GUT.
    2. Verified conditional Spin(10) branch theorem under A1-A7.
    3. Corollary listing open blockers and tuned fallback windows.

verification:
  python script ran successfully.
  py_compile passed using a sandbox-local PYTHONPYCACHEPREFIX.
  pdflatex compiled twice.
  warning scan found no LaTeX Warning, Error, Undefined, or Overfull entries.

current obstacle:
  The branch is now paper-honest as a conditional EFT, but not a completed
  first-principles UV derivation.  The only remaining blockers are:
    O1 full joint CKM/PMNS/flavor fit,
    O2 channel-specific dressed d=5 proton decay,
    O3 microscopic origin for A5-A6 constrained/composite source and conormal
       multiplier assumptions.

next attempted nontrivial idea:
  Start O3 by testing a microscopic composite constrained-source model:
    - construct a confining or nonlinear-sigma source sector whose moduli are
      exactly the SO(10)/(SO(6)xSO(4)) orbit plus radial singlets;
    - prove that normal-bundle multipliers are auxiliary/composite rather than
      propagating incomplete fields;
    - check anomaly matching, holomorphic constraints, and beta-function cost.

verification plan:
  1. Build a small symbolic model for candidate composite-source constraints.
  2. Compute moduli dimension and stabilizer/orbit tangent rank.
  3. Audit whether any incomplete charged normal modes propagate.
  4. Feed any unavoidable modes into the conditional theorem ledger and
     RGE/proton threshold scan.
```

Heartbeat update 2026-05-08 00:49 UTC / 08:49 Asia/Taipei:

```text
completion status:
  The full first-principles GUT task remains incomplete.  This heartbeat
  converted the user's layer/spiral/dense-volume sketches into a grounded
  A5-A6 research-route audit, not a claimed proof.

new audit:
  Added code/audit_boundary_time_source_hint.py.

  Generated:
    output/boundary_time_source_hint/summary.json
    output/boundary_time_source_hint/report.md
    output/boundary_time_source_hint/rindler_lapse_scan.csv
    output/boundary_time_source_hint/rotating_boundary_stability.csv

mathematical checks:
  Rindler layer:
    N(n)=tanh(n/ell)=n/ell-(n/ell)^3/3+O(n^5).
    Max relative error for n/ell <= 1e-2 is 3.333200e-5.

  constrained source orbits:
    54 source ambient dimension = 54.
    orbit rank = 24.
    radial singlets retained = 1.
    normal modes removed = 29.

    210 source ambient dimension = 210.
    orbit rank = 24.
    radial singlets retained = 1.
    normal modes removed = 185.

  rotating boundary:
    E_co = omega - m Omega.
    For Sigma3, omega/MG = 0.1300156678 at the corrected benchmark.
    The scan brackets the m=1 critical value between stable Omega/MG=0.13
    and unstable Omega/MG=0.15.
    At Omega/MG=0.12, X622 and conormal m=1 margins are both 0.88, so the
    toy boundary rotation can stress Sigma3 without releasing the heavy modes.

paper update:
  Added "Boundary-Time Hint for the A5-A6 Source Sector" to
  paper/gut_framework.tex.  The proposition explicitly states this is a
  candidate mechanism, not a microscopic proof.

verification:
  py_compile passed with sandbox-local PYTHONPYCACHEPREFIX.
  The audit script ran successfully and all six pass flags are true.
  pdflatex compiled twice.
  warning scan found no LaTeX Warning, Error, Undefined, or Overfull entries.

current obstacle:
  A5-A6 are now better motivated by a boundary-time constrained-source ansatz,
  but still not derived from a microscopic action.  The remaining gap is to
  produce a real source-sector dynamics whose low-energy moduli are exactly:
    SO(10)/(SO(6)xSO(4)) orbit tangents + radial singlets,
  with no propagating incomplete normal-bundle modes.

next attempted nontrivial idea:
  Build a nonlinear-sigma/composite boundary source action:
    W_src = Lambda_a C_a(S,Omega) + W_radial + W_boundary,
  where the boundary lapse N(n) explains why normal deformations are
  nondynamical and the rotating interface provides a controlled near-critical
  Sigma3 scale.

verification plan:
  1. Write an explicit constrained-source action with kinetic metric and
     Lagrange/composite fields.
  2. Compute Hessian rank and check that only orbit tangents plus radial
     singlets remain.
  3. Check whether boundary rotation shifts Sigma3 without making X622 or
     conormal modes tachyonic/superradiant.
  4. If new incomplete fields propagate, add them to the threshold/proton scan;
     if not, update the conditional theorem ledger with this as a stronger
     A5-A6 candidate.
```

Heartbeat update 2026-05-08 00:53 UTC / 08:53 Asia/Taipei:

```text
completion status:
  The first-principles GUT task remains incomplete, but A5-A6 have been
  upgraded from a boundary-time hint to a local action-level constrained-source
  ansatz with a verified Hessian.  This is still not a UV microscopic proof.

new audit:
  Added code/audit_boundary_source_action.py.

  Generated:
    output/boundary_source_action/summary.json
    output/boundary_source_action/report.md
    output/boundary_source_action/local_hessian_spectrum.csv

local action:
  W_loc =
    Lambda54.N54^T s
    + Lambda210.N210^T omega
    + Pi.(T54^T s - T210^T omega)
    + mu54/2 (r54.s)^2
    + mu210/2 (r210.omega)^2.

Hessian verification:
  variables = 54 + 210 + 29 + 185 + 24 = 502.
  rank = 478.
  nullity = 24.
  max expected diagonal-orbit zero residual = 0.
  max null normal component = 1.034222e-15.
  max null radial component = 1.199024e-16.
  positive singular values are in [1.0, 1.5] in local units.

boundary/rotation checks:
  At n/ell=1e-2, N^2=tanh^2(1e-2)=9.999333e-5.
  At Omega/MG=0.12:
    Sigma3 margin = 1.001567e-2.
    X622 margin = 0.88.
    conormal margin = 0.88.

paper update:
  Added "Local Boundary Source Action" to paper/gut_framework.tex, including
  the explicit W_src^loc and the Hessian rank/nullity proof.

conditional theorem ledger update:
  Updated code/audit_conditional_theorem_ledger.py and regenerated
  output/conditional_theorem_ledger/*.

  New counts:
    FAIL: 1
    NO_GO: 1
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 5
    TUNED_FALLBACK: 2

  Added ledger row:
    "Local A5-A6 boundary source action leaves only shared orbit modes"
    with rank=478, nullity=24, Nnormal=1.03e-15.

verification:
  py_compile passed for both new/updated scripts with sandbox-local cache.
  audit_boundary_source_action.py ran successfully; all seven pass flags true.
  audit_conditional_theorem_ledger.py regenerated the ledger successfully.
  pdflatex compiled twice.
  warning scan found no LaTeX Warning, Error, Undefined, or Overfull entries.

current obstacle:
  The local A5-A6 action now removes normal modes and relative orientation modes
  correctly.  The remaining hard issue is UV origin: explain why
  Lambda54, Lambda210, and Pi are auxiliary/composite boundary fields rather
  than propagating incomplete charged multiplets.

next attempted nontrivial idea:
  Promote the local boundary action to a microscopic composite/NLSM model:
    - identify preon or sigma-model variables whose gauge-invariant composites
      are S and Omega;
    - derive the constraints C_a(S,Omega)=0 as F-terms or quantum-modified
      moduli constraints;
    - prove anomaly matching and absence of propagating incomplete normal
      multiplets.

verification plan:
  1. Write candidate composite field content and global/gauge charges.
  2. Compute moduli dimension and constraint rank.
  3. Check 't Hooft anomaly matching for any proposed global symmetry.
  4. Compute the induced SO(10) beta-function cost below and above the
     compositeness scale.
  5. If a propagating incomplete sector remains, feed its beta vector into the
     RGE/proton scan and mark the branch as tuned fallback.
```

Heartbeat update 2026-05-08 01:02 UTC / 09:02 Asia/Taipei:

```text
completion status:
  The full first-principles GUT task remains incomplete.  A5-A6 have now been
  strengthened from a local Hessian ansatz to a cutoff NLSM/composite source
  candidate.  This still does not prove the UV microscopic dynamics above the
  compositeness scale.

new audit:
  Added code/audit_nlsm_composite_source_origin.py.

  Generated:
    output/nlsm_composite_source_origin/summary.json
    output/nlsm_composite_source_origin/report.md
    output/nlsm_composite_source_origin/jacobian_singular_values.csv
    output/nlsm_composite_source_origin/anomaly_proxy.csv

candidate parameterization:
  U in SO(10)/(SO(6)xSO(4)).

  S(U,rho54) = rho54 U S0 U^T.
  Omega(U,rho210) = rho210 (U e7) wedge (U e8) wedge (U e9) wedge (U e10).

  The important selection is shared U for both S and Omega.

constraint checks:
  orthogonality error = 6.251720e-16.
  Tr S = 4.884981e-15.
  ||S^2 - rho54 S - 6 rho54^2 I|| = 1.800431e-14.
  ||Omega|| = 0.700000 for rho210=0.7.
  max Plucker residual = 2.602085e-18.

Jacobian/moduli result:
  ambient source dimension = 54 + 210 = 264.
  shared-U source rank = 26.
  independent-U source rank = 50.
  relative-orientation modes removed by shared U = 24.
  shared-U constraint rank = 238.

anomaly/beta proxy:
  coset tangent representation is (6,2,2), real under Pati-Salam.
  radial modes are singlets.
  new chiral anomaly proxy = 0.
  below the compositeness scale there is no elementary 54+210 tower, so the
  preferred EFT Dynkin-index increment from this source sector is 0.
  above the compositeness scale remains unknown and is the next UV problem.

paper update:
  Added "NLSM/Composite Source Candidate" to paper/gut_framework.tex with a
  proposition proving the shared-U rank and constraint count.

conditional theorem ledger update:
  Updated code/audit_conditional_theorem_ledger.py and regenerated
  output/conditional_theorem_ledger/*.

  New counts:
    FAIL: 1
    NO_GO: 1
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 6
    TUNED_FALLBACK: 2

  Added ledger row:
    "Shared-U NLSM source removes relative 54/210 orientation modes"
    with rank=26, constraints=238, Plucker=2.60e-18.

verification:
  py_compile passed for new/updated scripts with sandbox-local cache.
  audit_nlsm_composite_source_origin.py ran successfully; all eight pass flags
  true.
  audit_conditional_theorem_ledger.py regenerated successfully.
  pdflatex compiled twice.
  warning scan found no LaTeX Warning, Error, Undefined, or Overfull entries.

current obstacle:
  The source manifold is now locally and NLSM-consistently constructed, but
  the model still needs a UV microscopic origin for the shared-U sigma model.
  In particular, one must explain what dynamics produces the composite order
  parameters S and Omega, why only a shared U appears, and why no charged
  preon sector creates new anomalies or a Landau pole below the intended
  cutoff.

next attempted nontrivial idea:
  Test a minimal UV completion/no-go ledger for the NLSM source:
    A. purely elementary 54+210: already fails Landau reach;
    B. confining preon composites: check anomaly matching and Dynkin cost;
    C. deconstructed/link-field NLSM: check whether link fields form complete
       multiplets and whether shared-U locking is natural;
    D. accept cutoff NLSM as final conditional EFT and move to O1/O2 flavor
       and d=5 proton decay.

verification plan:
  1. Build a scorecard for A-D with explicit field content, moduli dimension,
     anomaly proxy, and beta-function cost.
  2. Reject candidates that reintroduce incomplete propagating thresholds.
  3. If no UV candidate passes, record a no-go: A5-A6 are conditional NLSM EFT
     assumptions, not first-principles consequences.
  4. If one passes, feed its spectrum into the RGE/proton ledger.
```

Heartbeat update 2026-05-08 01:07 UTC / 09:07 Asia/Taipei:

status:
  The full first-principles GUT task remains incomplete.  The A5-A6 source
  sector is now sharply classified: a shared-U NLSM/constrained-source branch
  passes as a conditional cutoff EFT, but the minimal microscopic routes do
  not close the UV origin problem at the displayed high mediator scales.

new audit:
  Added code/audit_nlsm_uv_completion_scorecard.py.

  Outputs:
    output/nlsm_uv_completion_scorecard/summary.json
    output/nlsm_uv_completion_scorecard/scorecard.csv
    output/nlsm_uv_completion_scorecard/landau_rows.csv
    output/nlsm_uv_completion_scorecard/report.md

  One-loop formula:
    b10 = sum_R T(R) - 24,
    alpha_G^{-1}(R M_G) = alpha_G^{-1}(M_G) - b10 log R/(2 pi).

  R=200 card results:
    A_elementary_54_210:
      sum_T = 139, b10 = 115, Lambda_LP/MG = 9.58,
      alpha_G^{-1}(200 MG) = -55.611, status = FAIL_HIGH_R.
    B_minimal_vector_preon_composite:
      sum_T = 75, b10 = 51, Lambda_LP/MG = 163,
      alpha_G^{-1}(200 MG) = -1.643,
      status = OPEN_FAILS_R200_AS_PERTURBATIVE_PREON.
    C_deconstructed_10x10_link:
      sum_T = 91, b10 = 67, Lambda_LP/MG = 48.4,
      alpha_G^{-1}(200 MG) = -15.135, status = FAIL_HIGH_R.
    D_cutoff_shared_U_NLSM:
      sum_T = 71, b10 = 47, Lambda_LP/MG = 252,
      alpha_G^{-1}(200 MG) = 1.730, status = PASS_CONDITIONAL.

paper update:
  Added "NLSM UV Completion/No-Go Scorecard" to paper/gut_framework.tex.
  Updated the No-Go and Conditional Closure ledger text from 17 to 18 claims.

conditional theorem ledger update:
  Updated code/audit_conditional_theorem_ledger.py to include the new row:
    "Minimal A-D routes give a microscopic high-R origin for A5-A6"
  with status NO_GO.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 6
    TUNED_FALLBACK: 2

current obstacle:
  No tested minimal microscopic route is both first-principles enough and
  perturbative through R=50,200.  The only route that preserves the branch is
  the cutoff shared-U NLSM, so A5-A6 remain conditional assumptions rather
  than derived facts.

next attempted nontrivial idea:
  Stop trying to force A5-A6 into a weakly coupled high-R source sector unless
  a genuinely new mechanism appears.  The next high-impact tasks should return
  to the remaining phenomenological blockers:
    O1. build the full joint CKM/PMNS/flavor fit using the covariant CP1 O(2)
        Yukawa functional and stored benchmark cards;
    O2. compute channel-specific dressed d=5 proton decay, especially
        p -> K+ anti-nu, with the current triplet-filter Wilson tensors;
    O3. keep A5-A6 explicitly labelled as cutoff NLSM/constrained-source
        assumptions in the theorem statement.

verification plan:
  1. Compile the TeX after the new scorecard insertion.
  2. Regenerate the conditional ledger and confirm the 18-claim count.
  3. If the next heartbeat continues, start O2 first because proton decay is
     the most likely branch-killer; then run O1 flavor fit if O2 survives.

verification completed:
  py_compile passed for:
    code/audit_nlsm_uv_completion_scorecard.py
    code/audit_conditional_theorem_ledger.py
  audit_nlsm_uv_completion_scorecard.py regenerated output/nlsm_uv_completion_scorecard/*.
  audit_conditional_theorem_ledger.py regenerated the 18-claim ledger.
  pdflatex compiled paper/gut_framework.tex twice after replacing the one
  remaining \over instance with \frac.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries.

Heartbeat update 2026-05-08 01:48 UTC / 09:48 Asia/Taipei:

status:
  The full first-principles GUT task remains incomplete.  O2 is now partially
  advanced: the dimension-five proton calculation has been upgraded from a
  common scalar lifetime estimate to a channel-specific dressed proxy for
  the monitored K nu, K0 mu, and RRRR rows.  It is still not the final
  paper-level calculation because the true SUSY spectrum, wino/higgsino
  dressing matrices, and channel-specific hadronic reduction are not yet
  derived.

new audit:
  Added code/audit_dressed_dimension5_channels.py.

  Outputs:
    output/dressed_dimension5_channels/summary.json
    output/dressed_dimension5_channels/channel_dressing_rows.csv
    output/dressed_dimension5_channels/report.md

  Formula:
    C5_ch = S_T A_ch / M_T,
    C6_ch = C5_ch (alpha2/4pi) m_wino/m_sfermion^2 d_ch,
    Gamma_ch = K_ch |C6_ch|^2.

  Inputs:
    M_T = M_HC(R=200) = 9.442163e15 GeV,
    S_T(display) = 1e-5,
    baseline dressing = m_sfermion 100 TeV, m_wino 1 TeV, alpha2^{-1}=25.

baseline kappa=100 result:
  For omega_R=0.1, kappa_max=100, the monitored baseline dressed channels all
  pass at S_T=1e-5.

  Worst baseline row:
    channel = RRRR_uusd_anycharged proxy,
    amplitude = 7.709749e-5,
    S_T_max = 1.0440755e-2,
    tau(S_T=1e-5) = 2.616225e40 yr,
    margin over 2.4e34 yr = 1.090094e6.

  All-block kappa=100 worst row:
    channel = RRRR_uusd_anycharged proxy,
    amplitude = 9.612328e-5,
    S_T_max = 8.374205e-3,
    tau(S_T=1e-5) = 1.683055e40 yr,
    margin over 2.4e34 yr = 7.012731e5.

stress result:
  The same kappa=100 branch fails an extreme simultaneous stress with
  m_sfermion = 10 TeV and relative dressing enhancement = 100:
    S_T_max = 1.0440755e-6,
    tau(S_T=1e-5) = 2.616225e32 yr,
    margin = 1.09e-2.

paper update:
  Added "Channel-specific dressed d=5 proxy" to paper/gut_framework.tex.
  Updated the final ledger text from 18 to 19 claims.

conditional theorem ledger update:
  Updated code/audit_conditional_theorem_ledger.py with a new row:
    "Monitored dressed d=5 channels pass at S_T=1e-5 in the baseline spectrum"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 7
    TUNED_FALLBACK: 2

current obstacle:
  O2 is not fully closed.  The dressed channel proxy supports the heavy
  100 TeV baseline branch, but the branch is sensitive to light-sfermion and
  enhanced-dressing stresses.  A true publication-level proton-decay result
  still needs explicit wino/higgsino dressing functions from the SUSY spectrum
  and channel-specific hadronic/chiral factors.

next attempted nontrivial idea:
  Build a spectrum-aware dressing audit:
    1. parameterize wino and higgsino dressing matrices by m_sfermion,
       m_wino, mu_H, tan beta, and flavor-rotation insertions;
    2. use the existing two-sided W_AB triplet matrix to compute C_L and C_R
       channel coefficients separately;
    3. scan the dressing-enhancement plane to draw the true proton-safe
       region in (S_T, m_sfermion, tan beta, mu_H);
    4. if the allowed region requires S_T << 1e-5, feed that stronger bound
       back into the RGE/threshold branch.

verification plan:
  1. Compile the TeX after the new d=5 proxy insertion.
  2. Regenerate the conditional theorem ledger and verify 19 claims.
  3. In the next heartbeat, either start the spectrum-aware dressing scan or,
     if O2 is accepted as a proxy, move to O1 full CKM/PMNS/flavor fit.

verification completed:
  py_compile passed for:
    code/audit_dressed_dimension5_channels.py
    code/audit_conditional_theorem_ledger.py
  audit_dressed_dimension5_channels.py regenerated output/dressed_dimension5_channels/*.
  audit_conditional_theorem_ledger.py regenerated the 19-claim ledger.
  Initial TeX compile exposed two notation issues introduced in the new
  section: one \over use and two undefined \TeV macros.  These were replaced
  by \frac and {\rm TeV}.
  pdflatex then compiled paper/gut_framework.tex successfully twice.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 01:56 UTC / 09:56 Asia/Taipei:

status:
  The full first-principles GUT task remains incomplete.  O2 is now further
  advanced but not fully closed: the dressed dimension-five proton proxy has
  been upgraded from a fixed relative-dressing stress to a spectrum-aware
  wino/higgsino scan with an explicit coherent RRRR stress parameter xi_H.
  This sharpens the proton-decay risk map, but still does not replace the
  final mass-insertion Wilson-tensor calculation.

new audit:
  Added code/audit_spectrum_aware_d5_dressing.py.

  Outputs:
    output/spectrum_aware_d5_dressing/summary.json
    output/spectrum_aware_d5_dressing/spectrum_scan.csv
    output/spectrum_aware_d5_dressing/channel_scan.csv
    output/spectrum_aware_d5_dressing/report.md

  Formula:
    F(x) = (1 - x + x log x)/(1 - x)^2 with F(1)=1/2,
    D_W = (alpha2/4pi) m_wino/m_sfermion^2 F(m_wino^2/m_sfermion^2),
    D_H = (1/16pi^2) mu_H/m_sfermion^2 y_t y_b (tan beta/10)
          F(mu_H^2/m_sfermion^2),
    D_L = D_W,
    D_R = D_W + xi_H D_H.

  Grid:
    m_sfermion = 10,20,50,100,200,500 TeV,
    m_wino = 0.5,1,3 TeV,
    mu_H = 0.5,1,3,10 TeV,
    tan beta = 5,10,30,50,
    xi_H = 1,3,10,30,100.

key result:
  Preferred filter omega_R=0.1, kappa_max=100:
    total stressed safe points = 1313/1440,
    unstressed xi_H=1 safe points = 288/288,
    baseline point = m_sfermion 100 TeV, m_wino 1 TeV, mu_H 1 TeV,
                     tan beta 10, xi_H 1,
    baseline worst channel = RRRR proxy,
    baseline S_T_max = 9.122911e-3,
    baseline margin tau(S_T=1e-5)/tau_bound = 8.322751e5.

  Coherent-higgsino stress table for the preferred filter:
    xi_H=1:   288/288 safe, worst safe margin 2.885
    xi_H=3:   285/288 safe, worst safe margin 1.330, nearest unsafe 0.839
    xi_H=10:  273/288 safe, worst safe margin 1.139, nearest unsafe 0.832
    xi_H=30:  249/288 safe, worst safe margin 1.120, nearest unsafe 0.860
    xi_H=100: 218/288 safe, worst safe margin 1.002, nearest unsafe 0.921

  Most marginal preferred-filter safe point:
    (m_sfermion, m_wino, mu_H, tan beta, xi_H) = (20 TeV, 1 TeV, 3 TeV, 10, 100),
    S_T_max = 1.001203e-5,
    margin = 1.002408.

  Nearest unsafe preferred-filter point:
    (20 TeV, 3 TeV, 3 TeV, 10, 100),
    S_T_max = 9.594875e-6,
    margin = 0.920616.

paper update:
  Added "Spectrum-aware dressed d=5 proxy" to paper/gut_framework.tex.
  Updated final ledger text from 19 to 20 claims.

conditional theorem ledger update:
  Updated code/audit_conditional_theorem_ledger.py with a new row:
    "Spectrum-aware d=5 dressing scan preserves the unstressed branch"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 8
    TUNED_FALLBACK: 2

current obstacle:
  Exact O2 remains open.  The new scan shows that xi_H=1 is safe across the
  scanned spectrum and that failures require coherent RRRR higgsino stress,
  but the physical xi_H must be derived from actual SUSY flavor rotations,
  squark/slepton mass matrices, wino/higgsino dressing loop functions, and
  channel-specific chiral/lattice hadronic factors.

next attempted nontrivial idea:
  Replace xi_H by explicit mass-insertion tensors:
    1. introduce minimal soft-spectrum cards for squark/slepton mass matrices,
       A-terms, mu_H, and gaugino masses;
    2. construct the wino and higgsino dressing kernels for LLLL and RRRR
       operators as matrices rather than scalar stress factors;
    3. contract those kernels with the two-sided W_AB triplet-filter tensor
       and CKM/PMNS-like rotations;
    4. regenerate channel Wilson coefficients for K+ nu, K0 mu, and e pi;
    5. if the derived effective xi_H exceeds the safe envelope, feed the
       stronger S_T bound back into the threshold/global scan.

verification completed:
  py_compile passed for:
    code/audit_spectrum_aware_d5_dressing.py
    code/audit_conditional_theorem_ledger.py
  audit_spectrum_aware_d5_dressing.py regenerated output/spectrum_aware_d5_dressing/*.
  audit_conditional_theorem_ledger.py regenerated the 20-claim ledger.
  pdflatex compiled paper/gut_framework.tex successfully twice.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 02:05 UTC / 10:05 Asia/Taipei:

status:
  The full first-principles GUT task remains incomplete.  O2 advanced again:
  the scalar xi_H stress has now been replaced by an explicit mass-insertion
  Wilson-tensor proxy.  This is a real improvement, but it is still not a
  final d=5 proton-decay calculation because the actual sfermion
  diagonalization, chargino/neutralino dressing, and chiral/lattice reduction
  remain to be derived.

new audit:
  Added code/audit_mass_insertion_d5_dressing.py.

  Outputs:
    output/mass_insertion_d5_dressing/summary.json
    output/mass_insertion_d5_dressing/mass_insertion_scan.csv
    output/mass_insertion_d5_dressing/channel_scan.csv
    output/mass_insertion_d5_dressing/report.md

  Formula:
    C'_{abcd}=R_1{}_{aa'}R_2{}_{bb'}R_3{}_{cc'}R_4{}_{dd'}C_{a'b'c'd'},
    with R_i=1+epsilon Delta_i.

  Insertions:
    zero, up_aligned_LL_MFV, down_aligned_LL_MFV, commutator_LL,
    right_third_split, combined_LL_RR, democratic_RR_stress,
    democratic_all_stress.

  Grid:
    epsilon = 0, 0.01, 0.03, 0.10, 0.30, 1.00;
    spectra = baseline_100TeV, marginal_safe_20TeV, near_unsafe_20TeV.

key result:
  Preferred filter omega_R=0.1, kappa_max=100:
    safe points = 144/144,
    baseline margin = 8.322751e5,
    max xi_eff = 46.316078.

  Worst preferred-filter point:
    scenario = democratic_RR_stress,
    epsilon = 1,
    spectrum = near_unsafe_20TeV,
    S_T_max = 1.927814e-5,
    margin = 3.716466,
    RRRR amplitude ratio = 6.752365.

  All-block filter:
    safe points = 144/144,
    max xi_eff = 43.396436,
    worst margin = 2.676615.

paper update:
  Added "Mass-insertion dressed d=5 proxy" to paper/gut_framework.tex.
  Updated final ledger text from 20 to 21 claims.

conditional theorem ledger update:
  Added row:
    "Explicit mass-insertion d=5 proxy stays within the proton-safe envelope"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 9
    TUNED_FALLBACK: 2

current obstacle:
  Exact O2 remains open.  The mass-insertion proxy is no longer a scalar
  xi_H assumption, but it is still not an actual SUSY spectrum calculation.
  The next missing ingredient is the eigenstate-level sfermion and
  chargino/neutralino dressing map.

next attempted nontrivial idea:
  Build a minimal soft-spectrum card and diagonalize the sfermion/chargino
  blocks:
    1. define soft masses from MFV plus a possible transvectant spurion;
    2. diagonalize squark and slepton mass matrices;
    3. compute loop functions with eigenstate sums;
    4. contract the result with W_AB triplet-filter tensors;
    5. feed the resulting Wilson coefficients into the p -> K nu, K0 mu,
       and e pi lifetime table.

verification completed:
  py_compile passed for:
    code/audit_mass_insertion_d5_dressing.py
    code/audit_conditional_theorem_ledger.py
  audit_mass_insertion_d5_dressing.py regenerated output/mass_insertion_d5_dressing/*.
  audit_conditional_theorem_ledger.py regenerated the 21-claim ledger.
  pdflatex compiled paper/gut_framework.tex successfully twice.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 02:13 UTC / 10:13 Asia/Taipei:

status:
  The full first-principles GUT task remains incomplete.  O2 advanced one
  layer beyond mass insertions: the d=5 dressing audit now diagonalizes
  positive soft mass matrices and applies pairwise eigenstate loop kernels to
  the four-index Wilson tensors.  This is still a controlled proxy rather
  than a final chargino/neutralino and chiral/lattice proton-decay calculation.

new audit:
  Added code/audit_eigenstate_d5_dressing.py.

  Outputs:
    output/eigenstate_d5_dressing/summary.json
    output/eigenstate_d5_dressing/eigenstate_scan.csv
    output/eigenstate_d5_dressing/channel_scan.csv
    output/eigenstate_d5_dressing/report.md

  Formula:
    M_f^2 = m0^2 (1 + epsilon Delta_f),
    U_f^\dagger M_f^2 U_f = m0^2 diag(lambda_f).
    For each dressed slot pair p,q:
      K_ab,a'b' = sum_rs U^p_ar U^{p*}_{a'r} U^q_bs U^{q*}_{b's}
                  D_chi(lambda_pr, lambda_qs).
    All six pairings are audited and the most dangerous pairing is retained.

  Grid:
    epsilon = 0, 0.01, 0.03, 0.10, 0.30, 0.60, 0.90;
    spectra = baseline_100TeV, marginal_safe_20TeV, near_unsafe_20TeV;
    soft ansaetze = zero, up_aligned_LL_MFV, down_aligned_LL_MFV,
      commutator_LL, right_third_split, combined_LL_RR,
      democratic_RR_stress, democratic_all_stress.

key result:
  Preferred filter omega_R=0.1, kappa_max=100:
    aligned safe = 126/126,
    positive-grid safe = 168/168,
    invalid positive-definiteness points = 0,
    max amplification versus degenerate soft spectrum = 10.274057.

  Most marginal preferred-filter row:
    scenario = democratic_all_stress,
    epsilon = 0.9,
    spectrum = near_unsafe_20TeV,
    min soft eigenvalue = 0.1,
    worst channel = LLLL_upupdown_Knu,
    worst pair = 23,
    S_T_max = 2.186675e-5,
    margin = 4.781546.

  All-block filter:
    positive-grid safe = 168/168,
    max amplification = 19.735894,
    worst margin = 1.760275.

paper update:
  Added "Soft-eigenstate dressed d=5 proxy" to paper/gut_framework.tex.
  Updated final ledger text from 21 to 22 claims.

conditional theorem ledger update:
  Added row:
    "Positive soft-eigenstate d=5 proxy stays within the proton-safe envelope"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 10
    TUNED_FALLBACK: 2

current obstacle:
  Exact O2 remains open.  The eigenstate proxy respects positive soft spectra
  and pairwise loop enhancement, but it still omits the real chargino and
  neutralino mixing matrices, interference between diagrams, chiral
  reduction, and lattice hadronic matrix elements.

next attempted nontrivial idea:
  Replace pairwise scalar loop kernels by actual MSSM chargino/neutralino
  dressing blocks:
    1. build chargino and neutralino mass matrices from M2, M1, mu_H, tan beta;
    2. diagonalize them and compute eigenstate couplings to sfermions;
    3. sum the dressed Wilson coefficients with diagram signs for LLLL/RRRR;
    4. introduce a minimal chiral reduction matrix for p -> K nu, K0 mu, e pi;
    5. compare the exact-dressing result against the eigenstate proxy envelope.

verification completed:
  py_compile passed for:
    code/audit_eigenstate_d5_dressing.py
    code/audit_conditional_theorem_ledger.py
  audit_eigenstate_d5_dressing.py regenerated output/eigenstate_d5_dressing/*.
  audit_conditional_theorem_ledger.py regenerated the 22-claim ledger.
  pdflatex compiled paper/gut_framework.tex successfully twice.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 02:19 UTC / 10:19 Asia/Taipei:

status:
  The full first-principles GUT task remains incomplete.  O2 advanced from
  positive soft-eigenstate dressing to an explicit chargino/neutralino mixing
  proxy.  The preferred omega_R=0.1 triplet filter still survives, while the
  all-block fallback is now visibly less robust.

new audit:
  Added code/audit_mssm_mixing_d5_dressing.py.

  Outputs:
    output/mssm_mixing_d5_dressing/summary.json
    output/mssm_mixing_d5_dressing/mssm_mixing_scan.csv
    output/mssm_mixing_d5_dressing/channel_scan.csv
    output/mssm_mixing_d5_dressing/report.md

  Formula:
    Chargino matrix:
      X_C = [[M2, sqrt(2) mW sin beta],
             [sqrt(2) mW cos beta, mu_H]].
    Neutralino matrix in (B,W0,Hd0,Hu0), with
      M1 = (5/3) tan^2(theta_W) M2.
    The pairwise soft eigenstate kernel coherently sums absolute chargino and
    neutralino contributions.  This is deliberately conservative and does not
    use phase cancellations.

key result:
  Preferred filter omega_R=0.1, kappa_max=100:
    aligned safe = 126/126,
    positive-grid safe = 168/168,
    max amplification versus soft-eigenstate proxy = 2.015148.

  Most marginal preferred-filter row:
    scenario = democratic_all_stress,
    epsilon = 0.9,
    spectrum = near_unsafe_20TeV,
    M1 = 1.503811 TeV,
    m_chargino1 = 2.938222 TeV,
    m_neutralino1 = 1.503212 TeV,
    worst channel = LLLL_upupdown_Knu,
    worst pair = 23,
    S_T_max = 1.085193e-5,
    margin = 1.177643.

  All-block fallback:
    positive-grid safe = 167/168,
    failing row = democratic_all_stress, epsilon=0.9, near_unsafe_20TeV,
    S_T_max = 6.617190e-6,
    margin = 0.437872.
    Interpretation: all-block is no longer equally trustworthy under
    coherent electroweakino mixing; use the omega_R=0.1 preferred branch.

paper update:
  Added "Chargino/neutralino-mixing dressed d=5 proxy" to
  paper/gut_framework.tex.
  Updated final ledger text from 22 to 23 claims.

conditional theorem ledger update:
  Added row:
    "MSSM chargino/neutralino mixing d=5 proxy preserves the preferred filter"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 11
    TUNED_FALLBACK: 2

current obstacle:
  Exact O2 remains open.  The chargino/neutralino eigencontent is now included
  in a coherent-absolute proxy, but the final result still needs signed
  interference-aware Wilson coefficients, channel-specific chiral reduction,
  and lattice/hadronic normalization.

next attempted nontrivial idea:
  Build an interference ledger for the d=5 amplitudes:
    1. keep the complex Wilson tensor entries instead of absolute coherent sums;
    2. assign diagram signs for chargino, neutralino, and higgsino dressing;
    3. define a minimal chiral channel map for K+ nu, K0 mu, and e pi;
    4. scan CP phases in the triplet filter and electroweakino sectors;
    5. classify whether the preferred branch is safe without relying on
       accidental destructive interference.

verification completed:
  py_compile passed for:
    code/audit_mssm_mixing_d5_dressing.py
    code/audit_conditional_theorem_ledger.py
  audit_mssm_mixing_d5_dressing.py regenerated output/mssm_mixing_d5_dressing/*.
  audit_conditional_theorem_ledger.py regenerated the 23-claim ledger.
  pdflatex compiled paper/gut_framework.tex successfully twice.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 02:24 UTC / 10:24 Asia/Taipei:

status:
  The full first-principles GUT task remains incomplete.  O2 advanced from
  coherent-absolute MSSM mixing to a signed complex phase-grid interference
  proxy.  The preferred omega_R=0.1 branch remains safe, but now only
  narrowly at the worst constructive phase.

new audit:
  Added code/audit_signed_interference_d5.py.

  Outputs:
    output/signed_interference_d5/summary.json
    output/signed_interference_d5/signed_interference_scan.csv
    output/signed_interference_d5/channel_scan.csv
    output/signed_interference_d5/report.md

  Formula:
    Complex component tensors are retained:
      C = C_chargino + exp(i phi_N) C_neutralino + exp(i phi_H) C_higgsino.
    Proxy relative signs:
      LLLL: C_chargino - exp(i phi_N) C_neutralino.
      RRRR: exp(i phi_N) C_neutralino - exp(i phi_H) C_higgsino.
    Triplet-filter CP deformation:
      W(phi_T)=P(phi_T) W P(phi_T)^dagger,
      P=diag(1,1,exp(i phi_T),exp(2 i phi_T)).
    The scan uses phi_T=0,2pi/3,4pi/3 and
      phi_N, phi_H = 0, pi/2, pi, 3pi/2.
    Minimal e-pi proxies LLLL_uude and RRRR_uude were added.

key result:
  Preferred filter omega_R=0.1, kappa_max=100:
    aligned safe = 126/126,
    positive-grid safe = 168/168,
    max phase spread = 4.794590e2.

  Most marginal preferred-filter row:
    scenario = democratic_all_stress,
    epsilon = 0.9,
    spectrum = near_unsafe_20TeV,
    worst triplet phase = 4pi/3,
    worst channel = LLLL_upupdown_Knu,
    worst pair = 13,
    S_T_max = 1.007201e-5,
    margin = 1.014453.

  All-block fallback:
    positive-grid safe = 167/168,
    failing row remains democratic_all_stress, epsilon=0.9, near_unsafe_20TeV,
    S_T_max = 6.617190e-6,
    margin = 0.437872.

paper update:
  Added "Signed-interference d=5 phase-grid proxy" to
  paper/gut_framework.tex.
  Updated final ledger text from 23 to 24 claims.

conditional theorem ledger update:
  Added row:
    "Signed CP-phase d=5 interference proxy preserves the preferred filter"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 12
    TUNED_FALLBACK: 2

current obstacle:
  Exact O2 remains open.  The preferred branch no longer appears to rely on
  accidental destructive interference in the audited phase grid, but the
  margin is thin.  The remaining missing physics is channel-specific chiral
  reduction and lattice/hadronic normalization for K+ nu, K0 mu, and e pi.

next attempted nontrivial idea:
  Build a chiral/lattice normalization ledger:
    1. separate short-distance Wilson coefficients from hadronic matrix
       elements;
    2. introduce symbolic beta_H, D, F, and channel kinematic factors;
    3. propagate a conservative uncertainty band rather than one scalar
       prefactor;
    4. replay signed-interference worst rows against K+ nu, K0 mu, e pi;
    5. decide whether S_T=1e-5 remains viable or must be tightened.

verification completed:
  py_compile passed for:
    code/audit_signed_interference_d5.py
    code/audit_conditional_theorem_ledger.py
  audit_signed_interference_d5.py regenerated output/signed_interference_d5/*.
  audit_conditional_theorem_ledger.py regenerated the 24-claim ledger.
  pdflatex compiled paper/gut_framework.tex successfully twice.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 02:30 UTC / 10:30 Asia/Taipei
==========================================================

status:
  Full first-principles GUT task remains incomplete.  The O2 d=5 proton
  decay audit advanced from a single toy hadronic prefactor to a
  channel-specific chiral/lattice normalization replay.  The central replay
  passes, but the conservative maximum-width envelope fails the previous
  S_T=1e-5 target.  Therefore the d=5 branch is now a tuned fallback unless
  the triplet filter is tightened.

new audit:
  Added code/audit_chiral_lattice_d5_normalization.py.

  Outputs:
    output/chiral_lattice_d5/summary.json
    output/chiral_lattice_d5/chiral_replay.csv
    output/chiral_lattice_d5/report.md

  Formula:
    K_ch = m_p/(64 pi f_pi^2) beta_H^2 A_R^2 C_ch^2 Phi_2.

    C(e pi) = |1 + D + F|.
    C(K nu) = sqrt((1 + (D + 3F)/3)^2 + (2D/3)^2).
    C(K0 mu) = sqrt((1 - D + F)^2 + (2D/3)^2).

  Uncertainty box:
    beta_H = 0.008, 0.012, 0.018 GeV^3.
    A_R = 1.8, 2.4, 3.2.
    D = 0.60, 0.80, 1.00.
    F = 0.35, 0.47, 0.55.

key result:
  Preferred omega_R=0.1, kappa=100 filter:
    central global S_T_max = 1.728394e-5,
    central worst margin = 2.987346,
    central unsafe rows = 0.

    min-width global S_T_max = 3.950075e-5,
    min-width worst margin = 15.603089,
    min-width unsafe rows = 0.

    max-width global S_T_max = 7.693048e-6,
    max-width worst margin = 0.591830,
    max-width unsafe rows = 8.

  Thus S_T=1e-5 is not robust under the conservative hadronic envelope.
  A robust target is:
    S_T <= 7.693048e-6.

  Nearest max-width unsafe preferred-filter row:
    channel = LLLL_downdownup_Knu,
    scenario = democratic_all_stress,
    epsilon = 0.9,
    spectrum = near_unsafe_20TeV,
    triplet_phase = 2pi/3,
    pair = 12,
    S_T_max = 9.752546e-6,
    margin = 0.951122.

  All-block fallback:
    central S_T_max = 1.143347e-5,
    max-width S_T_max = 5.198437e-6,
    max-width worst margin = 0.270238,
    max-width unsafe rows = 8.

paper update:
  Added the "Chiral/lattice normalization replay" proposition to
  paper/gut_framework.tex.
  Updated final ledger text from 24 to 25 claims and tuned fallbacks from
  2 to 3.

conditional theorem ledger update:
  Added row:
    "The d=5 filter target is robust under the conservative chiral/lattice
    envelope"
  with status TUNED_FALLBACK.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 12
    TUNED_FALLBACK: 3

current obstacle:
  Exact O2 remains open.  The d=5 channel proof now requires propagating the
  tighter S_T target through the triplet filter / missing-partner regulator
  and checking whether the threshold/RGE branch survives.

next attempted nontrivial idea:
  Tightened-filter replay:
    1. set S_T target to 7.5e-6, or use the exact 7.693048e-6 bound;
    2. rerun the signed-interference and chiral worst rows;
    3. replay the triplet-filter charge/regulator floor and the
       threshold/proton scan;
    4. check whether the R=200 preferred branch and missing-partner
       kappa=100 can naturally supply the tighter filter;
    5. if not, derive an extra suppression source or declare d=5 proton
       safety tuned.

verification completed:
  py_compile passed for:
    code/audit_chiral_lattice_d5_normalization.py
    code/audit_conditional_theorem_ledger.py
  audit_chiral_lattice_d5_normalization.py regenerated
  output/chiral_lattice_d5/*.
  audit_conditional_theorem_ledger.py regenerated the 25-claim ledger.
  pdflatex compiled paper/gut_framework.tex twice.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 02:35 UTC / 10:35 Asia/Taipei
==========================================================

status:
  Full first-principles GUT task remains incomplete.  The immediate O2
  tightened-filter replay has been completed: the conservative chiral/lattice
  envelope can be closed for the preferred omega_R=0.1,kappa=100 triplet
  filter by replacing the display target S_T=1e-5 with S_T=7.5e-6.  This is a
  filter-specific conditional closure, not a generic d=5 proton-decay proof.

new audit:
  Added code/audit_tightened_triplet_filter_replay.py.

  Outputs:
    output/tightened_triplet_filter/summary.json
    output/tightened_triplet_filter/tightened_replay.csv
    output/tightened_triplet_filter/report.md

  Mathematical replay:
    tau(S_T) / tau_bound = margin(S0) (S0/S_T)^2, with S0=1e-5.
    Equivalently, a row passes iff S_T^target <= S_T,max(row).

  Targets:
    display_1e-5 = 1.0e-5.
    exact_max_width_preferred = 7.693047923553811e-6.
    rounded_7p5e-6 = 7.5e-6.

key result:
  Conservative max-width hadronic envelope:
    preferred omega_R=0.1,kappa=100 at S_T=1e-5:
      worst margin = 0.591830, unsafe rows = 8.
    preferred omega_R=0.1,kappa=100 at exact 7.693047923553811e-6:
      worst margin = 1.000000, unsafe rows = 0.
    preferred omega_R=0.1,kappa=100 at rounded 7.5e-6:
      worst margin = 1.052142, unsafe rows = 0.
    all-block kappa=100 fallback at rounded 7.5e-6:
      worst margin = 0.480422, unsafe rows = 5.

  Interpretation:
    The preferred filter closes the conservative d=5 proxy after tightening,
    but the all-block fallback still fails.  Therefore downstream proton tables
    must use S_T=7.5e-6 for the preferred branch, and cannot claim a generic
    all-block d=5 proof.

paper update:
  Added the "Tightened triplet-filter replay" proposition to
  paper/gut_framework.tex.
  Corrected the C(K nu) chiral-factor formula to include the missing plus sign
  between the direct and indirect squared terms.
  Updated the final ledger text from 25 to 26 claims and passing/conditional
  checks from 16 to 17.
  Updated O2 wording to "full field-basis d=5 proton decay with physical flavor
  and lattice inputs".

conditional theorem ledger update:
  Added row:
    "Tightened triplet filter closes the conservative d=5 chiral/lattice
    envelope"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 13
    TUNED_FALLBACK: 3

current obstacle:
  Exact O2 remains open at the publication level.  The proxy now has a
  tightened preferred-filter closure, but it still lacks a full field-basis
  Wilson coefficient calculation with physical flavor rotations, lattice
  matrix elements, and dressed p -> K+ nu / K0 mu / e pi amplitudes.

next attempted nontrivial idea:
  Physical channel Wilson replay:
    1. propagate S_T=7.5e-6 into the RGE/proton benchmark cards;
    2. build a field-basis d=5 Wilson module with explicit CKM/PMNS rotations
       and LLLL/RRRR flavor tensors;
    3. separate short-distance running, dressing matrices, and hadronic matrix
       elements as independent uncertainty knobs;
    4. compare the tightened proxy against physical p -> K+ nu, K0 mu, and
       e+ pi0 amplitudes;
    5. if the physical replay needs S_T below 7.5e-6, either derive a stronger
       triplet-filter symmetry or downgrade d=5 safety to tuned.

verification completed:
  py_compile passed for:
    code/audit_tightened_triplet_filter_replay.py
    code/audit_conditional_theorem_ledger.py
  audit_tightened_triplet_filter_replay.py generated
  output/tightened_triplet_filter/*.
  audit_conditional_theorem_ledger.py regenerated the 26-claim ledger.
  pdflatex compiled paper/gut_framework.tex successfully.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 02:46 UTC / 10:46 Asia/Taipei
==========================================================

status:
  Full first-principles GUT task remains incomplete.  The tightened
  S_T=7.5e-6 filter has now been propagated into the corrected downstream
  RGE/proton benchmark cards.  The preferred R=200 branch remains alive for
  the current 2.4e34 yr d=5 stress target, but not for a future 1e35 yr
  stress target.

new audit:
  Added code/audit_tightened_downstream_proton.py.

  Outputs:
    output/tightened_downstream_proton/summary.json
    output/tightened_downstream_proton/benchmark_replay.csv
    output/tightened_downstream_proton/report.md

  Mathematical replay:
    tau_d5(S_T) = tau_d5(1e-5) (1e-5/S_T)^2.
    For S_T=7.5e-6, the lifetime scaling factor is 1.777778.

key result:
  Corrected downstream cards at S_T=7.5e-6:
    corrected_base:
      tau_d5 = 5.179406e34 yr,
      margin over 2.4e34 = 2.158086,
      margin over 1e35 = 0.517941,
      triplet_filter_required/S_T = 2.275831.
    fixed_R50:
      tau_d5 = 5.170694e34 yr,
      margin over 2.4e34 = 2.154456,
      margin over 1e35 = 0.517069,
      triplet_filter_required/S_T = 2.273916.
    R_window_R200:
      tau_d5 = 5.177232e34 yr,
      margin over 2.4e34 = 2.157180,
      margin over 1e35 = 0.517723,
      triplet_filter_required/S_T = 2.275353.
    goldstone_locked_R200:
      tau_d5 = 5.175203e34 yr,
      margin over 2.4e34 = 2.156335,
      margin over 1e35 = 0.517520,
      triplet_filter_required/S_T = 2.274907.

  Interpretation:
    The corrected RGE/proton cards remain alive after replacing the display
    S_T=1e-5 by S_T=7.5e-6.  The R=200 branch exceeds the current 2.4e34 yr
    stress target by a factor about 2.16, but would need another suppression
    mechanism to pass a 1e35 yr future stress target.

paper update:
  Added the "Tightened downstream proton replay" proposition to
  paper/gut_framework.tex.
  Updated final ledger text from 26 to 27 claims and passing/conditional
  checks from 17 to 18.

conditional theorem ledger update:
  Added row:
    "Tightened triplet filter remains compatible with downstream RGE/proton
    benchmark cards"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 14
    TUNED_FALLBACK: 3

current obstacle:
  Exact O2 remains open.  The tightened proxy is now consistent with the
  threshold/RGE card, but the physical p -> K+ nu / K0 mu / e pi amplitudes
  still need a field-basis Wilson calculation with CKM/PMNS rotations,
  dressing matrices, short-distance running, and lattice/chiral inputs.

next attempted nontrivial idea:
  Physical d=5 Wilson module:
    1. build explicit LLLL and RRRR Wilson tensors in the mass basis;
    2. separate triplet filter, CKM/PMNS rotations, and sfermion/chargino
       dressing into independent matrices;
    3. attach channel-specific hadronic matrix elements as symbolic or scanned
       constants;
    4. reproduce the tightened proxy in the diagonal limit;
    5. then test whether realistic physical mixing demands S_T below 7.5e-6
       or remains within the present R=200 margin.

verification completed:
  py_compile passed for:
    code/audit_tightened_downstream_proton.py
    code/audit_conditional_theorem_ledger.py
  audit_tightened_downstream_proton.py generated
  output/tightened_downstream_proton/*.
  audit_conditional_theorem_ledger.py regenerated the 27-claim ledger.
  pdflatex compiled paper/gut_framework.tex twice.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 02:56 UTC / 10:56 Asia/Taipei
==========================================================

status:
  Full first-principles GUT task remains incomplete.  The next d=5 proton
  step has now moved from scalar proxy margins to a first physical-field-basis
  Wilson replay.  At common 100 TeV dressing, CKM/PMNS flavor rotations do
  not destroy the tightened S_T=7.5e-6 proton-safe margin.

new audit:
  Added code/audit_physical_d5_wilson_replay.py.

  Outputs:
    output/physical_d5_wilson_replay/summary.json
    output/physical_d5_wilson_replay/physical_d5_wilson_replay.csv
    output/physical_d5_wilson_replay/report.md

  Mathematical replay:
    S_T,max^ch = S_T,max^old sqrt(K_old/K_ch).
    tau/tau_bound = (S_T,max^ch / 7.5e-6)^2.
    The replay uses the triplet-mixing Wilson-tensor rows, channel-dependent
    chiral/lattice width prefactors, and the tightened filter target.

key result:
  Conservative max-width chiral/lattice envelope:
    diagonal_rep_mixing_identity:
      worst margin = 2.471619e2,
      extra amplitude headroom = 1.572138e1,
      worst channel = RRRR_uusd_anycharged.
    diagonal_rep_mixing_knu_null:
      worst margin = 9.931894e4,
      extra amplitude headroom = 3.151491e2,
      worst channel = LLLL_upupdown_Knu.
    full_bipartite_mixing_identity:
      worst margin = 2.471619e2,
      extra amplitude headroom = 1.572138e1,
      worst channel = RRRR_uusd_anycharged.
    full_bipartite_mixing_knu_null:
      worst margin = 9.947384e4,
      extra amplitude headroom = 3.153947e2,
      worst channel = RRRR_uusd_anycharged.

  All replay rows have zero unsafe channels at S_T=7.5e-6.

interpretation:
  The bare field-basis CKM/PMNS Wilson rotation is not the limiting d=5
  obstruction.  The identity triplet-mixing branch already has O(10)
  amplitude headroom under the conservative width envelope.  The near-null
  Knu branches have much larger headroom but are rank deficient, so they are
  diagnostics rather than a standalone UV mechanism.

paper update:
  Added the "Field-basis Wilson replay" proposition to paper/gut_framework.tex.
  Updated final ledger text from 27 to 28 claims and passing/conditional
  checks from 18 to 19.

conditional theorem ledger update:
  Added row:
    "Field-basis CKM/PMNS d=5 Wilson replay passes the tightened filter at
    common dressing"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 15
    TUNED_FALLBACK: 3

current obstacle:
  Exact O2 remains open.  The physical-field Wilson replay is still tied to a
  common 100 TeV dressing normalization.  A publication-level proof still
  needs full soft-spectrum dressing: chargino/neutralino eigenstates,
  sfermion flavor/eigenstate rotations, short-distance running, lattice/chiral
  hadronic inputs, and an action-level UV origin for the S_T=7.5e-6 filter.

next attempted nontrivial idea:
  Build a full soft-spectrum d=5 Wilson audit:
    1. take the mass-basis LLLL/RRRR Wilson tensors from the physical replay;
    2. replace the common dressing factor by explicit chargino/neutralino and
       higgsino dressing matrices;
    3. diagonalize positive sfermion mass matrices and attach flavor rotations;
    4. keep the chiral/lattice max-width envelope as the conservative
       hadronic stress;
    5. check whether the corrected R=200 branch still passes at
       S_T=7.5e-6, and record the minimum additional suppression needed for a
       future 1e35 yr stress target.

verification completed:
  py_compile passed for:
    code/audit_physical_d5_wilson_replay.py
    code/audit_conditional_theorem_ledger.py
  audit_physical_d5_wilson_replay.py generated
  output/physical_d5_wilson_replay/*.
  audit_conditional_theorem_ledger.py regenerated the 28-claim ledger.
  pdflatex compiled paper/gut_framework.tex twice.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 03:25 UTC / 11:25 Asia/Taipei
==========================================================

status:
  Full first-principles GUT task remains incomplete.  The d=5 proton sector
  has moved one step deeper: the tightened S_T=7.5e-6 filter has now been
  replayed through the existing chargino/neutralino and positive-sfermion
  eigenstate dressing proxy, with the conservative chiral/lattice max-width
  envelope included.

new audit:
  Added code/audit_soft_spectrum_d5_replay.py.

  Outputs:
    output/soft_spectrum_d5_replay/summary.json
    output/soft_spectrum_d5_replay/channel_replay.csv
    output/soft_spectrum_d5_replay/point_replay.csv
    output/soft_spectrum_d5_replay/report.md

  Mathematical replay:
    margin_new = margin_old * (S_T_old/S_T_new)^2 * (K_old/K_channel).
    Here S_T_old=1e-5, S_T_new=7.5e-6, and K_channel is the
    channel-dependent chiral/lattice central, max-width, or min-width
    prefactor.  Equivalently,
    S_T,max^new = S_T,max^old sqrt(K_old/K_channel).

key result:
  Conservative max-width envelope:
    preferred omegaR=0.1,kappa=100 filter:
      current stress safe points = 168/168 positive soft points,
      worst current margin = 1.292080,
      worst current channel = LLLL_upupdown_Knu,
      worst soft point = democratic_all_stress, epsilon=0.9,
      spectrum = near_unsafe_20TeV,
      replayed S_T,max = 8.525229e-6.
    all-block fallback:
      current stress safe points = 167/168 positive soft points,
      worst current margin = 0.480422,
      so the all-block fallback remains unsafe.

  Uniform future 1e35 yr stress:
    preferred filter:
      safe points = 167/168,
      worst future margin = 0.310099,
      extra amplitude suppression needed = 1.795765.
    all-block fallback:
      safe points = 166/168,
      worst future margin = 0.115301,
      extra amplitude suppression needed = 2.944983.

interpretation:
  The preferred branch survives explicit electroweakino and positive-sfermion
  eigenstate dressing at the current stress target, but the surviving margin
  is thin: only a factor 1.292 in lifetime at the worst audited point.  This
  is enough for the current conditional EFT claim, but not enough for a robust
  future-proof proton-decay claim.

paper update:
  Added the "Soft-spectrum d=5 replay" proposition to paper/gut_framework.tex.
  Updated final ledger text from 28 to 29 claims and passing/conditional
  checks from 19 to 20.

conditional theorem ledger update:
  Added row:
    "Soft-spectrum d=5 Wilson replay passes the tightened filter on the
    audited positive grid"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 16
    TUNED_FALLBACK: 3

current obstacle:
  Exact O2 remains open.  The most urgent proton-side gap is no longer a
  scalar filter replay but a publication-level d=5 calculation: short-distance
  operator running from M_G to SUSY thresholds, full sfermion flavor matrices,
  chargino/neutralino/higgsino signed amplitudes, and lattice/chiral hadronic
  matrix elements must be combined in one Wilson-coefficient pipeline.
  Separately, the UV/action-level origin of the required S_T=7.5e-6 filter is
  still not first-principles-derived.

next attempted nontrivial idea:
  Build an interference-aware physical d=5 pipeline:
    1. use the soft-spectrum replay rows as the grid;
    2. replace coherent absolute sums by complex signed chargino, neutralino,
       and higgsino amplitudes with CKM/PMNS field-basis tensors;
    3. propagate short-distance running factors per operator class;
    4. attach channel-specific chiral/lattice matrix elements;
    5. scan phases and soft flavor textures to find whether the worst
       margin 1.292 can be made structurally stable, or whether the theory
       requires a stronger symmetry deriving S_T <= 8.5e-6.

verification completed:
  py_compile passed for:
    code/audit_soft_spectrum_d5_replay.py
    code/audit_conditional_theorem_ledger.py
  audit_soft_spectrum_d5_replay.py generated
  output/soft_spectrum_d5_replay/*.
  audit_conditional_theorem_ledger.py regenerated the 29-claim ledger.
  pdflatex compiled paper/gut_framework.tex twice.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 03:37 UTC / 11:37 Asia/Taipei
==========================================================

status:
  Full first-principles GUT task remains incomplete.  The d=5 proton sector
  now has a tightened worst-phase signed-interference replay.  The preferred
  triplet filter still passes the current stress target without relying on
  destructive CP-phase interference, but the margin is now extremely thin.

new audit:
  Added code/audit_interference_tightened_d5_replay.py.

  Outputs:
    output/interference_tightened_d5_replay/summary.json
    output/interference_tightened_d5_replay/channel_replay.csv
    output/interference_tightened_d5_replay/point_replay.csv
    output/interference_tightened_d5_replay/report.md

  Mathematical replay:
    margin_new = margin_old * (S_T_old/S_T_new)^2 * (K_old/K_channel).
    The input rows are already worst over the scanned neutralino and higgsino
    phases, so the replay is a worst-phase pass/fail test, not an optimistic
    destructive-interference test.

key result:
  Conservative max-width envelope:
    preferred omegaR=0.1,kappa=100 filter:
      current stress safe points = 168/168 positive soft points,
      worst current margin = 1.052142,
      worst channel = LLLL_uude_epi,
      worst soft point = democratic_all_stress, epsilon=0.9,
      spectrum = near_unsafe_20TeV,
      worst triplet phase = 2*pi/3,
      replayed S_T,max = 7.693047923553811e-6,
      max phase spread in audited rows = 4.794590e2.
    all-block fallback:
      current stress safe points = 167/168 positive soft points,
      worst current margin = 0.480422,
      so the all-block fallback remains unsafe.

  Uniform future 1e35 yr stress:
    preferred filter:
      safe points = 167/168,
      worst future margin = 0.252514,
      extra amplitude suppression needed = 1.990019.
    all-block fallback:
      safe points = 165/168,
      worst future margin = 0.115301,
      extra amplitude suppression needed = 2.944983.

interpretation:
  This is the sharpest proton-side audit so far.  The branch is still
  conditionally alive for the current stress target because 1.052142 > 1, and
  the pass uses worst scanned phases rather than phase cancellation.  But the
  adopted S_T=7.5e-6 is only about 2.57 percent below the replayed worst-case
  allowance 7.6930479e-6.  A robust publication-level d=5 claim needs either
  a stronger dynamically derived filter, a better channel treatment that
  raises this margin, or a principled reason why the worst epi monitor is too
  conservative.

paper update:
  Added the "Tightened signed-interference replay" proposition to
  paper/gut_framework.tex.
  Updated final ledger text from 29 to 30 claims and passing/conditional
  checks from 20 to 21.

conditional theorem ledger update:
  Added row:
    "Worst-phase signed d=5 replay passes the tightened filter on the audited
    positive grid"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 17
    TUNED_FALLBACK: 3

current obstacle:
  Exact O2 remains open.  On the proton side, the bottleneck is now the
  LLLL_uude_epi monitor under the conservative hadronic max-width envelope.
  The surviving margin is too thin to be called robust.  The UV/action-level
  origin of S_T <= 7.5e-6 also remains unproven.

next attempted nontrivial idea:
  Resolve the epi monitor and filter origin together:
    1. replace the minimal epi monitor by a channel-specific p -> e+ pi0
       Wilson contraction with SU(2) and color Clebsch factors;
    2. include short-distance operator running and lattice/chiral matrix
       elements separately for epi, Knu, and K0mu;
    3. test whether the worst epi margin 1.052 is an artifact of the minimal
       monitor or a real proton-decay bound;
    4. in parallel, derive an action-level or charge-symmetry origin for
       S_T <= 7.5e-6, preferably with enough margin for a 1e35 yr stress.

verification completed:
  py_compile passed for:
    code/audit_interference_tightened_d5_replay.py
    code/audit_conditional_theorem_ledger.py
  audit_interference_tightened_d5_replay.py generated
  output/interference_tightened_d5_replay/*.
  audit_conditional_theorem_ledger.py regenerated the 30-claim ledger.
  pdflatex compiled paper/gut_framework.tex twice.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 04:01 UTC / 12:01 Asia/Taipei
==========================================================

status:
  Full first-principles GUT task remains incomplete.  The proton-side
  bottleneck has been sharpened again: the minimal e-pi monitor from the
  worst-phase signed replay is likely an over-conservative proxy once the
  neutral-pion and identical-up projection factors are included.  The current
  preferred branch survives a little more comfortably, but the future
  1e35 yr d=5 stress still fails.

new audit:
  Added code/audit_epi_clebsch_replay.py.

  Outputs:
    output/epi_clebsch_replay/summary.json
    output/epi_clebsch_replay/channel_replay.csv
    output/epi_clebsch_replay/point_replay.csv
    output/epi_clebsch_replay/report.md

  Mathematical replay:
    Only e_pi rows are rescaled.  Knu and K0mu rows are left unchanged.
    For an e_pi amplitude projection a, widths scale as a^2, lifetime margins
    scale as 1/a^2, and S_T,max scales as 1/a.

    The tested representation-level profiles are:
      raw_monitor: a = 1;
      pi0_isospin: a = 1/sqrt(2);
      identical_up_norm: a = 1/sqrt(2);
      pi0_times_identical_up: a = 1/2.

key result:
  Preferred omegaR=0.1,kappa=100 filter under the conservative max-width
  envelope:
    raw monitor:
      current margin = 1.052142,
      bottleneck = LLLL_uude_epi,
      future 1e35 margin = 0.252514,
      future amplitude suppression needed = 1.990019.
    pi0, identical-up, or combined projection:
      current margin = 1.113033,
      bottleneck = LLLL_upupdown_Knu,
      projected S_T,max = 7.912527e-6,
      future 1e35 margin = 0.267128,
      future amplitude suppression needed = 1.934819.

interpretation:
  The raw e-pi monitor is not a stable physical bottleneck unless a full
  channel-specific contraction restores the missing Clebsch strength.  With
  the natural projection sensitivity included, the limiting current channel
  returns to Knu.  This improves the current conditional claim but does not
  close the d=5 sector: the surviving margin remains thin, and the future
  1e35 yr stress still needs about a factor 1.93 in additional amplitude
  suppression.

paper update:
  Added the "e pi Clebsch sensitivity" proposition to paper/gut_framework.tex.
  Replaced raw TeX \over fractions in the new proposition by \frac to keep the
  LaTeX warning scan clean.
  Updated final ledger text from 30 to 31 claims and passing/conditional
  checks from 21 to 22.

conditional theorem ledger update:
  Added row:
    "Neutral-pion and identical-up projection removes the minimal e-pi
    monitor as the current d=5 bottleneck"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 18
    TUNED_FALLBACK: 3

current obstacle:
  Exact O2 remains open.  On the proton side, Knu is now the more robust
  bottleneck after the e-pi projection sensitivity replay.  Two things are
  still missing before a publication-level d=5 claim is honest:
    1. a full channel-specific p -> e+ pi0 contraction, to decide whether the
       e-pi projection factor is truly physical in the present operator basis;
    2. a Knu-focused dressed Wilson calculation and/or a stronger dynamical
       origin for S_T <= 7.5e-6 with enough headroom for a 1e35 yr stress.

next attempted nontrivial idea:
  Build a Knu-centered channel-specific audit:
    1. separate the LLLL uud Knu and RRRR Knu Wilson structures by flavor
       rotation, short-distance running, and chiral/lattice matrix elements;
    2. keep the e-pi Clebsch replay as a side sensitivity, not a final
       theorem;
    3. scan whether the existing Z3/missing-partner triplet filter can be
       strengthened from S_T=7.5e-6 to roughly S_T <= 3.9e-6, which would
       meet the 1e35 yr stress if no further channel suppression appears;
    4. synchronize the result with the action-level triplet-filter origin,
       because a purely numerical filter without a symmetry/source mechanism
       remains a conditional EFT assumption.

verification completed:
  py_compile passed for:
    code/audit_epi_clebsch_replay.py
    code/audit_conditional_theorem_ledger.py
  audit_epi_clebsch_replay.py generated output/epi_clebsch_replay/*.
  audit_conditional_theorem_ledger.py regenerated the 31-claim ledger.
  pdflatex compiled paper/gut_framework.tex twice after the final TeX edit.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Heartbeat update 2026-05-08 04:27 UTC / 12:27 Asia/Taipei
==========================================================

status:
  Full first-principles GUT task remains incomplete.  The current turn
  converted the newly identified Knu bottleneck into a numerical target map:
  the preferred branch survives the current proton stress, but future-proof
  1e35 yr d=5 safety needs a quantitatively stronger suppression.

new audit:
  Added code/audit_knu_target_map.py.

  Outputs:
    output/knu_target_map/summary.json
    output/knu_target_map/channel_targets.csv
    output/knu_target_map/report.md

  Mathematical replay:
    The input is output/epi_clebsch_replay/channel_replay.csv with the
    pi0_times_identical_up profile, omegaR=0.1,kappa=100 preferred filter, and
    conservative max-width hadronic envelope.

    For each channel A:
      current amplitude headroom = sqrt(tau_A/tau_now);
      future amplitude suppression needed =
        max((tau_A/1e35 yr)^(-1/2), 1);
      S_T,max for future stress =
        S_T,target * sqrt(tau_A/1e35 yr).

key result:
  The robust preferred-filter bottleneck is:
    channel = LLLL_upupdown_Knu,
    class = Knu,
    current margin = 1.113033,
    future 1e35 margin = 0.267128,
    current amplitude headroom = 1.055004,
    future amplitude suppression needed = 1.934819,
    future-safe S_T target = 3.876331e-6.

  Nearby channels:
    LLLL_downdownup_Knu:
      current margin = 1.339617,
      future margin = 0.321508,
      future amplitude suppression needed = 1.763616.
    LLLL_upupdown_K0mu:
      future margin = 2.075664, already safe under 1e35 yr.
    LLLL_uude_epi after e-pi projection:
      future margin = 1.010056, just future-safe.
    RRRR_uusd_anycharged:
      future margin = 2.948778, safe.

interpretation:
  This audit makes the proton-side design target precise.  The next d=5 proof
  does not need a vague "more suppression" statement: it must either derive
  S_T <= 3.876331e-6 from the triplet-filter/missing-partner sector, or derive
  an equivalent common Knu amplitude scale <= 0.516844.  The latter could come
  from a channel-specific flavor alignment, a dressing zero, or a principled
  chiral/lattice contraction that reduces LLLL_uud,Knu.

paper update:
  Added the "Knu target map" proposition to paper/gut_framework.tex.
  Updated final ledger text from 31 to 32 claims and passing/conditional
  checks from 22 to 23.

conditional theorem ledger update:
  Added row:
    "Knu target map localizes the remaining d=5 future-stress requirement"
  with status PASS_CONDITIONAL.

  New counts:
    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 19
    TUNED_FALLBACK: 3

current obstacle:
  Exact O2 remains open.  For a publication-level conditional EFT paper, the
  active technical bottlenecks remain:
    1. full CKM/PMNS/flavor fit;
    2. full channel-specific d=5 proton decay, now sharply led by
       LLLL_upupdown_Knu;
    3. supplemental reproducibility.
  For a first-principles claim, the additional hard blocker remains the
  microscopic origin of A5-A6 constrained/composite source dynamics.

next attempted nontrivial idea:
  Start the true Knu-centered d=5 calculation:
    1. build explicit LLLL uud Knu Wilson tensors in the mass basis using the
       same flavor matrices that will enter the full flavor fit;
    2. separate short-distance RGE, chargino/neutralino dressing, and
       chiral/lattice matrix elements instead of collapsing them into one
       conservative width factor;
    3. test whether physical neutrino-flavor summation or CKM/PMNS alignment
       gives the required amplitude scale <= 0.516844;
    4. if not, push the triplet-filter sector toward S_T <= 3.876331e-6 and
       check whether the RGE/proton benchmark still survives.

verification completed:
  py_compile passed for:
    code/audit_knu_target_map.py
    code/audit_conditional_theorem_ledger.py
  audit_knu_target_map.py generated output/knu_target_map/*.
  audit_conditional_theorem_ledger.py regenerated the 32-claim ledger.
  pdflatex compiled paper/gut_framework.tex twice after the final TeX edit.
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries after the final compile.

Roadmap note 2026-05-08: mock modular / shadow route
====================================================

decision:
  Worth adding to the roadmap, but only as a secondary exploratory mechanism,
  not as a replacement for the current publication blockers.  It should be
  framed as a possible mathematical origin for PSLT layer counting and for the
  recurring contact/shadow completions, not as a direct proof of Spin(10),
  hypercharge, seesaw, threshold matching, or proton safety.

reason:
  The current paper already contains a CP1 O(2) transvectant/contact sector,
  constrained/composite 54/210 source sectors, and several "visible piece plus
  completion" patterns.  A mock modular or mock Jacobi structure could unify
  these at the PSLT layer-counting level:

    visible holomorphic layer  -> finite-N layer coefficients;
    shadow/completion sector   -> hidden/contact/source compensation;
    wall-crossing sensitivity  -> layer leakage or finite-N correction.

  This is mathematically more disciplined than an arbitrary Cardy or Gaussian
  degeneracy ansatz, provided the polar data and shadow are fixed rather than
  fitted freely.

not allowed to do:
  Do not use mock modularity to modify:
    G_GUT = Spin(10),
    Y = T3R + (B-L)/2,
    anomaly cancellation,
    type-I seesaw algebra,
    the explicit d=5 Wilson/dressing calculation.

  It may motivate a hidden/completion sector, but the action-level GUT checks
  still have to pass independently.

candidate mathematical object:
  Define a vector-valued mock Jacobi layer function

    Zhat_lay(tau,z;E_d) = Z_lay^+(tau,z;E_d) + Z_lay^-(tau,z;E_d),

    Z_lay^+ = sum_{N,l} c^+_{N,l}(E_d) q^{N-Delta} y^l,
    c^+_{N,l}(E_d) in C^3,

  with modular completion

    Zhat_lay |_{k,m} gamma = rho(gamma) Zhat_lay,
    xi_{k,m}(Zhat_lay) = Theta_shadow.

  Then define a PSLT-visible finite-N degeneracy estimator

    g_N^mock(E_d) = sum_l || c^+_{N,l}(E_d) ||_W

  and insert it only into the already existing occupancy functional

    P_N =
      B_N g_N^mock (1-exp(-Gamma_N t))
      / sum_K B_K g_K^mock (1-exp(-Gamma_K t)).

acceptance tests:
  1. finite-N layer stability:
       Compare Cardy, phase-space, and mock g_N choices.  The first three
       visible layers should remain concentrated without inverse-Yukawa or
       manually boosted weights.

  2. parameter discipline:
       The mock object must be fixed by a small amount of polar data plus a
       specified shadow.  If every coefficient is fitted, the route fails.

  3. index versus degeneracy:
       If c_N is a signed index, keep it distinct from a positive degeneracy.
       Do not silently set g_N = |c_N| without a physical estimator argument.

  4. contact-sector check:
       Test whether the shadow/contact interpretation naturally reproduces
       the already derived CP1 transvectant S_perp rather than inventing a new
       unrelated flavor deformation.

  5. proton neutrality:
       The mock route must not be used to claim proton safety until the full
       Knu-centered d=5 calculation is done.  At most it can suggest a
       symmetry/completion origin for a stronger triplet filter.

priority:
  Keep this behind the active hard blockers:
    A. full CKM/PMNS/flavor fit;
    B. full channel-specific d=5 proton decay, led by LLLL_upupdown_Knu;
    C. supplemental reproducibility;
    D. microscopic origin of A5-A6 if claiming first-principles completion.

next attempted use:
  After the Knu-centered d=5 audit has an explicit flavor basis, run a small
  PSLT-only mock-layer experiment:
    code/audit_mock_layer_degeneracy.py
  comparing g_N^Cardy, g_N^phase, and a fixed toy vector-valued mock/Jacobi
  coefficient model.  The output should report R3 = P1+P2+P3 stability and
  whether the mock/shadow route reduces finite-N arbitrariness without adding
  new tunable freedom.

Heartbeat update 2026-05-08 04:44 UTC / 12:44 Asia/Taipei
==========================================================

status:
  The full first-principles GUT task is still incomplete.  The new local result
  is narrower and useful: the Knu target-map bound and the older mass-basis
  d=5 Wilson tensor table have now been compared on a common normalization
  axis.  This shows that the bare flavor/Wilson tensor rotation is not the
  present limiting obstruction by itself.  The remaining d=5 obstruction is
  the bridge from the same Wilson tensor into a full channel-specific
  chargino/neutralino dressing, soft-spectrum, short-distance running, and
  chiral/lattice width calculation.

new audit:
  Added:
    code/audit_knu_wilson_normalization_gap.py

  Generated:
    output/knu_wilson_normalization_gap/summary.json
    output/knu_wilson_normalization_gap/knu_wilson_normalization_gap.csv
    output/knu_wilson_normalization_gap/report.md

mathematical replay:
  Let S_T,A^max be the maximum triplet filter allowed by the older
  mass-basis Wilson tensor audit under its common 100 TeV dressing
  normalization.  Compare it with:

    S_T^current = 7.5e-6,
    S_T^target(10^35 yr) = 3.876330873e-6.

  Define

    H_A^common = S_T,A^max / S_T^current,
    G_A = S_T,A^max / S_T^target(10^35 yr).

  The worst common-dressing row is:

    hypothesis = transvectant_contact_QQ,
    channel = LLLL_upupdown_Knu,
    S_T,A^max = 1.845187e-4,
    H_A^common = 24.60249,
    lifetime headroom = (H_A^common)^2 = 605.2826,
    G_A = 47.60138.

interpretation:
  The old mass-basis Wilson tensor table is optimistic relative to the
  conservative Knu target-map replay by an amplitude factor about 47.6 in its
  worst row.  Therefore the next calculation must not merely rescan bare
  flavor rotations.  It must use one Wilson tensor and carry it through the
  complete d=5 pipeline before deciding whether S_T = 7.5e-6, or the stronger
  S_T <= 3.876331e-6 future target, is really required.

paper and ledger sync:
  Added a "Knu Wilson normalization gap" proposition to paper/gut_framework.tex.
  Updated the conditional theorem ledger from 32 to 33 claims.  The new ledger
  counts are:

    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 20
    TUNED_FALLBACK: 3

current obstacle:
  The active hard blockers remain:
    A. full CKM/PMNS/flavor fit;
    B. full channel-specific d=5 proton decay, especially LLLL_upupdown_Knu;
    C. supplemental reproducibility package;
    D. microscopic first-principles origin of A5-A6 if the paper claims more
       than a conditional EFT branch.

next attempted nontrivial idea:
  Build a unified Knu-centered d=5 pipeline:

    code/audit_full_knu_channel_pipeline.py

  Required inputs:
    1. the same transvectant/contact mass-basis Wilson tensors used in
       output/dimension5_wilson_tensors;
    2. soft-spectrum eigenstates and chargino/neutralino dressing factors;
    3. short-distance and long-distance running factors;
    4. chiral/lattice hadronic matrix element envelope;
    5. neutrino-flavor summation and CKM/PMNS rotations in the same basis as
       the full flavor fit.

  Acceptance tests:
    1. reproduce the older common-dressing Wilson-table lifetime in the
       degenerate-soft, single-K-factor limit;
    2. reproduce the conservative Knu target-map amplitude requirement when
       collapsed to its envelope approximation;
    3. report the physical required suppression as either
         S_T <= 3.876331e-6
       or
         additional Knu amplitude scale <= 0.516844,
       with the bottleneck channel explicitly identified.

verification completed:
  py_compile passed for:
    code/audit_knu_wilson_normalization_gap.py
    code/audit_conditional_theorem_ledger.py

  audit_knu_wilson_normalization_gap.py generated its JSON/CSV/Markdown
  outputs.  audit_conditional_theorem_ledger.py regenerated the 33-claim
  ledger.  paper/gut_framework.tex compiled twice after the final TeX edit,
  and the final warning scan found no LaTeX Warning, Package Warning, Error,
  Undefined, or Overfull entries.

Heartbeat update 2026-05-08 04:50 UTC / 12:50 Asia/Taipei
==========================================================

status:
  The task is still incomplete, but the d=5 bottleneck is now more sharply
  localized.  I added a one-axis Knu pipeline bridge audit that places the
  existing mass-basis Wilson, field-basis Wilson, soft-spectrum dressing, and
  final Knu target-map replays on the same uniform 1e35 yr stress axis.

new audit:
  Added:
    code/audit_full_knu_channel_pipeline.py

  Generated:
    output/full_knu_channel_pipeline/summary.json
    output/full_knu_channel_pipeline/pipeline_bridge.csv
    output/full_knu_channel_pipeline/report.md

mathematical replay:
  Define the future-stress margin

    M_1e35 = M_current * (2.4e34 / 1.0e35) = 0.24 M_current

  for Knu-type rows whose local current bound is normalized at 2.4e34 yr, and
  define amplitude headroom

    h = sqrt(M_1e35).

  The audited headroom ladder is:

    mass_basis_common_wilson:
      channel = LLLL_upupdown_Knu
      M_1e35 = 6.052826e2
      h = 24.60249

    field_basis_common_dressing_max_width:
      channel = RRRR_uusd_anycharged
      M_1e35 = 5.931887e1
      h = 7.701874
      loss from previous = 3.194351

    soft_spectrum_preferred_max_width:
      channel = LLLL_upupdown_Knu
      M_1e35 = 3.100993e-1
      h = 0.5568656
      loss from previous = 13.83076

    epi_projected_knu_target:
      channel = LLLL_upupdown_Knu
      M_1e35 = 2.671278e-1
      h = 0.5168441
      loss from previous = 1.077434

key conclusion:
  The total future-headroom loss from common Wilson normalization to the final
  projected Knu target map is 47.60138, matching the previous normalization-gap
  factor.  The largest single contraction is not the final projection step; it
  is the move from common field-basis dressing to the explicit preferred soft
  spectrum:

    7.701874 / 0.5568656 = 13.83076.

  Therefore the next proton-side work should focus on the soft-spectrum
  dressing kernel and its normalization to short-distance/chiral/lattice width,
  not on another bare flavor tensor rescan.

paper and ledger sync:
  Added a "Knu pipeline headroom ladder" proposition to paper/gut_framework.tex.
  Added a corresponding conditional ledger row:

    Full Knu pipeline bridge localizes the d=5 headroom loss.

  The conditional theorem ledger now has 34 claims:

    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 21
    TUNED_FALLBACK: 3

current obstacle:
  Full channel-specific d=5 proton decay is still open.  The next missing
  object is a single calculation that starts from the same Wilson tensor and
  computes the physical LLLL_upupdown_Knu width with chargino/neutralino
  dressing matrices, soft eigenstates, short-distance running, neutrino-flavor
  summation, and chiral/lattice matrix elements without changing
  normalization conventions midstream.

next attempted nontrivial idea:
  Build the first true physical Knu-width module, not just a bridge:

    code/audit_full_knu_width.py

  It should satisfy these replay checks before being trusted:
    1. in the degenerate 100 TeV dressing limit, reproduce the common Wilson
       table's Knu row;
    2. with the audited soft-spectrum point, reproduce the soft-spectrum
       preferred max-width margin 0.3100993 at 1e35 yr;
    3. with the e-pi/identical-up projection profile, reproduce the final Knu
       target margin 0.2671278 and amplitude headroom 0.5168441;
    4. report whether a structural suppression can replace the fallback
       requirement S_T <= 3.876331e-6.

verification completed:
  py_compile passed for:
    code/audit_full_knu_channel_pipeline.py
    code/audit_conditional_theorem_ledger.py

  audit_full_knu_channel_pipeline.py generated its JSON/CSV/Markdown outputs.
  audit_conditional_theorem_ledger.py regenerated the 34-claim ledger.  The
  TeX draft compiled twice after adding the new proposition and ledger count,
  and the final warning scan found no LaTeX Warning, Package Warning, Error,
  Undefined, or Overfull entries.

Heartbeat update 2026-05-08 04:56 UTC / 12:56 Asia/Taipei
==========================================================

status:
  The task is still incomplete, but one important d=5 ambiguity has been
  removed.  I built the first calibrated Knu-width audit and verified that the
  preferred soft-spectrum bottleneck and the final projected Knu target row
  use the same effective width normalization.

new audit:
  Added:
    code/audit_full_knu_width.py

  Generated:
    output/full_knu_width/summary.json
    output/full_knu_width/knu_width_calibration.csv
    output/full_knu_width/report.md

mathematical replay:
  The audited width formula is

    Gamma(Knu) = K_dyn K_had (S_T |A_dress|)^2.

  For the preferred max-width Knu bottleneck:

    soft_spectrum_width:
      pair = 23
      |A_dress| = 2.361106e-11
      M_1e35 = 3.100993e-1
      K_dyn = 5.377683e-1 yr^-1
      S_T^max(1e35 yr) = 4.176492e-6

    projected_worst_phase_width:
      pair = 13
      triplet_phase = 4.188790
      |A_dress| = 2.543937e-11
      M_1e35 = 2.671278e-1
      K_dyn = 5.377683e-1 yr^-1
      S_T^max(1e35 yr) = 3.876331e-6

  Cross-check:

    M_projected / M_soft = 0.8614268,
    (A_soft / A_projected)^2 = 0.8614268,
    mismatch = 1.110223e-16,
    max relative K_dyn spread = 0.

key conclusion:
  The remaining d=5 Knu future-stress gap is not a hidden normalization
  mismatch between local scripts.  It is a physical requirement inside a
  single calibrated width formula: either an extra Knu amplitude suppression
  of 1.934819 or a stronger triplet filter

    S_T <= 3.876331e-6.

  The hard next task is therefore no longer "align the replay conventions";
  it is "derive a structural amplitude suppression in the same calibrated
  width formula" or accept the stronger triplet filter as a tuned fallback.

paper and ledger sync:
  Added a "Calibrated Knu width formula" proposition to
  paper/gut_framework.tex.

  Added a corresponding conditional ledger row:

    Calibrated Knu width formula aligns soft and projected target rows.

  The conditional theorem ledger now has 35 claims:

    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 22
    TUNED_FALLBACK: 3

current obstacle:
  The d=5 obstruction is now a true model-building obstruction: find a
  symmetry, triplet-mixing near-null, phase structure, or soft-spectrum
  alignment that gives a real Knu amplitude factor <= 0.516844 inside the
  calibrated width formula.  If no such structural suppression exists, the
  branch must use S_T <= 3.876331e-6 for a 1e35 yr future stress and then
  rerun threshold/RGE/proton consistency.

next attempted nontrivial idea:
  Convert the triplet-mixing near-null direction into the calibrated width
  formula rather than treating it as a separate Wilson proxy.  Proposed script:

    code/audit_knu_nearnull_width.py

  It should:
    1. read the near-null W_AB direction from the existing triplet-mixing
       nullspace audit;
    2. compute A_dress for LLLL_upupdown_Knu after the same soft-spectrum
       dressing used above;
    3. insert it into Gamma = K_dyn K_had (S_T |A_dress|)^2;
    4. test whether the required amplitude scale 0.516844 is achieved without
       rank-deficient or proton-dangerous side effects in K0mu and RRRR.

verification completed:
  py_compile passed for:
    code/audit_full_knu_width.py
    code/audit_conditional_theorem_ledger.py

  audit_full_knu_width.py generated JSON/CSV/Markdown outputs.  The conditional
  theorem ledger regenerated with 35 claims.  The TeX draft compiled twice
  after the new proposition and ledger update, and the final warning scan found
  no LaTeX Warning, Package Warning, Error, Undefined, or Overfull entries.

Heartbeat update 2026-05-08 05:04 UTC / 13:04 Asia/Taipei
==========================================================

status:
  The task is still incomplete, but the calibrated Knu bottleneck now has a
  concrete candidate solution mechanism.  I inserted the triplet-mixing
  near-null direction into the calibrated Knu width formula by a channel-wise
  Wilson-ratio transfer.

new audit:
  Added:
    code/audit_knu_nearnull_width.py

  Generated:
    output/knu_nearnull_width/summary.json
    output/knu_nearnull_width/knu_nearnull_width.csv
    output/knu_nearnull_width/report.md

mathematical replay:
  Use the transfer rule

    A_near_dress(c) =
      A_identity_dress(c) |C_near(c)| / |C_identity(c)|,

  then insert into the already calibrated formula

    Gamma(c) = K_dyn K_had(c) (S_T |A_near_dress(c)|)^2.

  For S_T = 7.5e-6 and the conservative max-width envelope:

    LLLL_upupdown_Knu:
      |C_near|/|C_id| = 3.182422e-5
      |A_near_dress| = 8.095881e-16
      M_1e35 = 2.637567e8
      S_T^max(1e35 yr) = 1.218044e-1

    LLLL_downdownup_Knu:
      |C_near|/|C_id| = 2.786993e-5
      |A_near_dress| = 6.462579e-16
      M_1e35 = 4.139234e8
      S_T^max(1e35 yr) = 1.525883e-1

    LLLL_upupdown_K0mu:
      |C_near|/|C_id| = 1.391926e-5
      |A_near_dress| = 2.764838e-16
      M_1e35 = 1.071334e10
      S_T^max(1e35 yr) = 7.762894e-1

    RRRR_uusd_anycharged:
      |C_near|/|C_id| = 4.984669e-2
      |A_near_dress| = 3.349118e-13
      M_1e35 = 1.541243e3
      S_T^max(1e35 yr) = 2.944400e-4

key conclusion:
  The near-null direction easily beats the required calibrated target

    h_required = 0.5168441.

  The worst future channel becomes RRRR_uusd_anycharged with margin
  1.541243e3, so the previous Knu amplitude suppression requirement 1.934819
  is solved at the proxy level.  However, the same audit shows:

    rank(W) = 3,
    condition(W) = infinity,
    |<W,W_id>| = 0.479435.

  Therefore this is not a final proton-decay proof.  It is a strong conditional
  branch: proton safety follows if an action-level triplet sector can generate
  this codimension-one inverse propagator, or a finite-rank lift that preserves
  the displayed suppression.

paper and ledger sync:
  Added a "Near-null inserted into the calibrated width" proposition to
  paper/gut_framework.tex.

  Added a corresponding conditional ledger row:

    Triplet near-null solves the calibrated Knu width target as a conditional branch.

  The conditional theorem ledger now has 36 claims:

    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 23
    TUNED_FALLBACK: 3

current obstacle:
  The d=5 obstruction has moved from "find an O(1) Knu suppression" to
  "derive the near-null triplet inverse propagator from a consistent
  action-level mechanism."  The most direct obstruction is that the audited
  near-null has rank 3 and infinite condition number.

next attempted nontrivial idea:
  Return to the rank-one lift / triplet-sector superpotential and test whether
  a finite epsilon lift preserves the calibrated width margins without
  generating super-Planckian triplet eigenvalues or dangerous threshold
  splittings.  Proposed script:

    code/audit_nearnull_finite_lift_width.py

  It should scan epsilon in W_epsilon, compute:
    1. min singular value and triplet mass eigenvalue range;
    2. calibrated width margins for LLLL_upupdown_Knu, LLLL_downdownup_Knu,
       K0mu, and RRRR;
    3. threshold beta-vector leakage from the lifted triplet sector;
    4. whether there is an epsilon window with
         M_triplet < M_Pl,
         M_1e35 > 1 for all channels,
         and projected threshold residual below the existing R=200 tolerance.

verification completed:
  py_compile passed for:
    code/audit_knu_nearnull_width.py
    code/audit_conditional_theorem_ledger.py

  audit_knu_nearnull_width.py generated JSON/CSV/Markdown outputs.  The
  conditional theorem ledger regenerated with 36 claims.  The TeX draft
  compiled twice after the new proposition and ledger update, and the final
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries.

Heartbeat update 2026-05-08 05:41 UTC / 13:41 Asia/Taipei
==========================================================

status:
  The task is still incomplete.  The finite-lift audit now shows that the
  rank-deficient near-null can be regularized into Planck-safe, proton-safe
  finite cards, but only if the triplet-lift sector is also threshold-locked.
  Without such locking, the mass spread gives an unacceptably large
  conservative threshold proxy.

new audit:
  Added:
    code/audit_nearnull_finite_lift_width.py

  Generated:
    output/nearnull_finite_lift_width/summary.json
    output/nearnull_finite_lift_width/lift_summary.csv
    output/nearnull_finite_lift_width/channel_widths.csv
    output/nearnull_finite_lift_width/report.md

mathematical replay:
  For every finite-lift card, use the same calibrated transfer rule as the
  near-null audit:

    A_lift_dress(c) =
      A_identity_dress(c) |C_lift(c)| / |C_identity(c)|,

    Gamma(c) = K_dyn K_had(c) (S_T |A_lift_dress(c)|)^2.

  The finite-lift card is then checked against:

    M_1e35(c) = tau(c) / 1e35 yr > 1,
    M_max < Mbar_Pl = 2.435e18 GeV,
    Delta_split_proxy = log(M_max/M_min)/(2*pi)
      < ||P Delta||_R200 = 5.022739e-4.

  The threshold proxy is deliberately conservative: it assumes a single
  uncancelled unit beta-vector.  A complete-multiplet or locked-triplet lift
  can cancel it, but an arbitrary split triplet sector cannot.

numerical result:
  For S_T = 7.5e-6 and M_min = 1e16 GeV:

    condition_cap_10:
      Mmax/Mmin = 10
      Mmax = 1.0e17 GeV
      worst future margin = 3.222499
      Planck safe = yes
      Delta_split_proxy = 3.664678e-1

    condition_cap_30:
      Mmax/Mmin = 30
      Mmax = 3.0e17 GeV
      worst future margin = 2.918314e1
      Planck safe = yes
      Delta_split_proxy = 5.413174e-1

    condition_cap_100:
      Mmax/Mmin = 100
      Mmax = 1.0e18 GeV
      worst future margin = 3.313948e2
      Planck safe = yes
      Delta_split_proxy = 7.329356e-1

    condition_cap_300:
      Mmax/Mmin = 300
      Mmax = 3.0e18 GeV
      worst future margin = 1.608078e3
      Planck safe = no
      Delta_split_proxy = 9.077852e-1

key conclusion:
  Three audited finite-lift cards are both proton-safe at the 1e35 yr stress
  target and below the reduced-Planck benchmark:

    condition_cap_10, condition_cap_30, condition_cap_100.

  The best Planck/proton row is:

    condition_cap_100:
      worst future margin = 3.313948e2,
      Mmax = 1.0e18 GeV.

  The lowest-hierarchy Planck/proton row is:

    condition_cap_10:
      worst future margin = 3.222499,
      Mmax/Mmin = 10.

  However, no Planck/proton-safe row passes the naive uncancelled threshold
  proxy.  Therefore the next real obstruction is not the width formula; it is
  the action-level construction of a threshold-degenerate complete-multiplet or
  Goldstone/projector-locked triplet lift.

paper and ledger sync:
  Added "Finite near-null lift in the calibrated width formula" to
  paper/gut_framework.tex.

  Added a corresponding conditional ledger row:

    Finite triplet near-null lifts can be proton-safe and Planck-safe only with
    threshold locking.

  The conditional theorem ledger now has 37 claims:

    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 24
    TUNED_FALLBACK: 3

current obstacle:
  The finite near-null lift removes the rank-deficiency objection at the proxy
  level, but a generic split triplet mass spectrum produces a projected
  threshold proxy much larger than the R=200 tolerance.  The lift must be
  generated without leaving an uncancelled non-universal heavy threshold.

next attempted nontrivial idea:
  Build a threshold-locked Schur/clockwork triplet-lift sector in which the
  effective inverse propagator is near-null, but the propagating eigenstates
  remain in complete or pairwise-degenerate multiplets.  The creative route is:

    1. introduce degenerate mediator pairs whose Schur complement generates the
       condition-capped inverse propagator;
    2. keep the physical mediator spectrum complete-multiplet degenerate so the
       non-universal beta-vector cancels;
    3. allow the near-null to live in the effective inverse propagator rather
       than in large physical mass splittings.

  Proposed next script:

    code/construct_threshold_locked_triplet_lift.py

verification plan:
  The next audit should compute:

    1. full component Hessian eigenvalues of the locked triplet/mediator sector;
    2. effective inverse propagator W_eff and its distance to condition_cap_10,
       condition_cap_30, and condition_cap_100;
    3. exact projected threshold vector using the real fragment spectrum;
    4. calibrated d=5 width margins for Knu, K0mu, and RRRR;
    5. whether at least one row satisfies
         Mmax < 2.435e18 GeV,
         min M_1e35 > 1,
         ||P Delta||_2 < 5.022739e-4.

secondary roadmap note:
  The mock modular / mock Jacobi idea is worth keeping, but as a secondary
  PSLT-layer item rather than the current hard blocker.  It may organize the
  layer-counting function g_N and explain shadow/contact sectors, but it does
  not replace the action-level flavor fit or the locked d=5 proton-decay
  calculation.  Add it later as a controlled "mock-completed layer degeneracy"
  audit only after the triplet-lift threshold issue is resolved.

verification completed:
  py_compile passed for:
    code/audit_nearnull_finite_lift_width.py
    code/audit_conditional_theorem_ledger.py

  audit_nearnull_finite_lift_width.py generated JSON/CSV/Markdown outputs.  The
  conditional theorem ledger regenerated with 37 claims.  The TeX draft
  compiled twice after the new proposition and ledger update, and the final
  warning scan found no LaTeX Warning, Package Warning, Error, Undefined, or
  Overfull entries.

Heartbeat update 2026-05-08 11:39 UTC / 19:39 Asia/Taipei
==========================================================

status:
  The task is still incomplete, but the previous threshold-locking bottleneck
  has a concrete algebraic solution.  A Julia/Sz.-Nagy unitary dilation can
  realize the near-null inverse triplet propagator as the visible subblock of
  the inverse of a larger exactly degenerate heavy mass matrix.

new audit:
  Added:
    code/construct_threshold_locked_triplet_lift.py

  Generated:
    output/threshold_locked_triplet_lift/summary.json
    output/threshold_locked_triplet_lift/locked_lift_summary.csv
    output/threshold_locked_triplet_lift/report.md

mathematical construction:
  For any target inverse propagator W with ||W||_2 <= 1, define

    D_L = (I - W W^\dagger)^{1/2},
    D_R = (I - W^\dagger W)^{1/2},

  and the Julia/Sz.-Nagy dilation

    U(W) = [[W, D_L],
            [D_R, -W^\dagger]].

  Then U(W) is unitary.  If

    M_full = M_lock U(W)^\dagger,

  then all physical singular values of M_full are exactly M_lock, while

    P M_full^{-1} P = W / M_lock.

  Thus the near-null can be an interference subblock of a larger inverse mass
  matrix, rather than a literal split physical spectrum.

numerical result:
  The audit used

    M_lock = M_Sigma8 = 3.887852e15 GeV

  from the current R=200 benchmark.  It checked the exact rank-three near-null
  and the condition-capped rows:

    rank3_limit:
      ||W||_2 = 9.999965e-1
      ||U^\dagger U - I||_2 = 3.346e-14
      full singular spread / M_lock = 3.364e-14
      worst future margin = 1.541243e3
      projected threshold = 0

    condition_cap_10:
      ||U^\dagger U - I||_2 = 5.303e-15
      full singular spread / M_lock = 3.331e-16
      worst future margin = 3.222499
      projected threshold = 0

    condition_cap_30:
      ||U^\dagger U - I||_2 = 3.710e-14
      full singular spread / M_lock = 3.697e-14
      worst future margin = 2.918314e1
      projected threshold = 0

    condition_cap_100:
      ||U^\dagger U - I||_2 = 5.762e-14
      full singular spread / M_lock = 5.729e-14
      worst future margin = 3.313948e2
      projected threshold = 0

key conclusion:
  All four rows pass the conditional algebraic checks:

    1. calibrated d=5 future margin > 1,
    2. M_lock below the reduced Planck benchmark,
    3. exact degenerate physical singular spectrum,
    4. projected threshold zero under complete-degenerate multiplet embedding.

  This removes the rank-deficiency and split-threshold obstruction at the
  algebraic EFT level.  The exact rank-three near-null is now viable as a
  visible inverse-propagator subblock of an 8x8 degenerate triplet/mediator mass
  matrix.

paper and ledger sync:
  Added "Threshold-locked unitary dilation of the triplet lift" to
  paper/gut_framework.tex.

  Added a corresponding conditional ledger row:

    Threshold-locked unitary dilation removes the triplet rank and
    split-threshold obstruction algebraically.

  The conditional theorem ledger now has 38 claims:

    FAIL: 1
    NO_GO: 2
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 25
    TUNED_FALLBACK: 3

current obstacle:
  The near-null triplet sector now has an algebraic threshold-locked EFT
  realization, but it is not yet derived from a Spin(10) representation table,
  charge grading, or driving-sector superpotential.  The construction requires
  four mediator pairs and a unitary 8x8 block; the next hard problem is to show
  that this block can be enforced by allowed Spin(10)-invariant renormalizable
  couplings or by a controlled constrained/composite sector.

next attempted nontrivial idea:
  Build a "unitary-link" mediator sector that enforces the Julia dilation by
  F-term orthonormality constraints.  The proposed creative route is:

    1. introduce four visible triplet sources T_A and four mediator copies X_A;
    2. promote the 8x8 unitary matrix U to a constrained link field L;
    3. use driving fields to impose L^\dagger L = I and fix the visible
       subblock P L P = W_target;
    4. embed the T/X fields into complete degenerate Spin(10) multiplets so
       the threshold vector remains zero;
    5. check whether the required constraints can be written as renormalizable
       singlet/adjoint/54/210 contractions or must remain a constrained
       sigma-model ansatz.

  Proposed next script:

    code/audit_unitary_link_spin10_embedding.py

verification plan:
  The next audit should compute:

    1. representation content and multiplicity of the visible and mediator
       triplet copies;
    2. all allowed quadratic and cubic Spin(10)-invariant couplings involving
       the proposed unitary link/drivers;
    3. F-term residuals for L^\dagger L = I and P L P = W_target;
    4. non-singlet driver/source spectrum and whether it forms complete
       degenerate multiplets;
    5. exact projected threshold vector and calibrated d=5 width margins after
       including the link/driver spectrum.

remaining global blockers:
  The first-principles GUT is still not complete.  The open blockers remain:

    O1. full joint CKM/PMNS/flavor fit;
    O2. complete field-basis d=5 proton decay calculation with physical soft
        spectrum, flavor rotations, and lattice/chiral inputs;
    O3. microscopic first-principles origin of the constrained source/link
        sectors.

verification completed:
  py_compile passed for:
    code/construct_threshold_locked_triplet_lift.py
    code/audit_conditional_theorem_ledger.py

  construct_threshold_locked_triplet_lift.py generated JSON/CSV/Markdown
  outputs.  The conditional theorem ledger regenerated with 38 claims.  The
  TeX draft compiled twice after the new proposition and ledger update, and
  the final warning scan found no LaTeX Warning, Package Warning, Error,
  Undefined, or Overfull entries.

Heartbeat update 2026-05-08 11:45 UTC / 19:45 Asia/Taipei
==========================================================

status:
  The task is still incomplete.  The unitary dilation is a valid
  threshold-locked EFT block, but the newest audit shows that it is not yet an
  ordinary perturbative elementary Spin(10) completion.

new audit:
  Added:
    code/audit_unitary_link_spin10_embedding.py

  Generated:
    output/unitary_link_spin10_embedding/summary.json
    output/unitary_link_spin10_embedding/matrix_obstructions.csv
    output/unitary_link_spin10_embedding/scenario_scorecard.csv
    output/unitary_link_spin10_embedding/report.md

mathematical checks:
  A single species of real Spin(10) 10-plets has a superpotential mass

    W = 10_a M_ab 10_b,

  so the copy-space mass matrix must be symmetric.  The audited unitary
  dilation blocks fail this:

    rank3_limit:
      ||U - U^T||_F / ||U||_F = 3.007790e-1
      ||U^T U - I||_2 = 8.149241e-1

    condition_cap_10:
      ||U - U^T||_F / ||U||_F = 3.298594e-1
      ||U^T U - I||_2 = 8.204971e-1

    condition_cap_30:
      ||U - U^T||_F / ||U||_F = 3.043147e-1
      ||U^T U - I||_2 = 8.146548e-1

    condition_cap_100:
      ||U - U^T||_F / ||U||_F = 3.011472e-1
      ||U^T U - I||_2 = 8.146781e-1

  Therefore:

    1. single-species complete 10 mass matrices cannot realize the audited U;
    2. holomorphic F-term orthogonality L^T L = I is also not the same as
       unitarity L^\dagger L = I;
    3. exact unitarity must be a Kahler/D-term/constrained-link datum, or a
       composite/NLSM condition.

representation scorecard:
  Using the current R=200 benchmark and baseline constrained-source branch:

    single_species_8_complete_10s:
      extra Dynkin T = 8
      alpha_G^-1(200 M_G) = -5.015855
      projected threshold = 0
      status = FAIL_MATRIX_AND_R200

    two_species_16_complete_10s:
      extra Dynkin T = 16
      alpha_G^-1(200 M_G) = -11.761882
      projected threshold = 0
      status = FAIL_R200

    post_spin10_8_su5_complete_5pairs:
      extra Spin(10) T = 0 in the post-breaking EFT bookkeeping
      alpha_G^-1(200 M_G) = 1.730172
      projected threshold = 1.922963e-16
      status = PASS_CONDITIONAL_POST_GUT_EFT

    constrained_composite_unitary_link:
      extra Spin(10) T = 0 below the compositeness scale
      alpha_G^-1(200 M_G) = 1.730172
      projected threshold = 0
      status = PASS_CONDITIONAL_CONSTRAINED

    triplet_only_8_pairs:
      alpha_G^-1(200 M_G) = 1.730172
      projected threshold = 5.431815e-1
      status = FAIL_THRESHOLD

key conclusion:
  The naive elementary Spin(10) 10-copy completion is ruled out for the current
  R=200 branch:

    single complete-10 species fails the symmetric mass requirement;
    two complete-10 species allow arbitrary U but destroy perturbative reach;
    triplet-only remnants fail the threshold bound.

  The surviving interpretations are explicitly conditional:

    A. post-Spin(10) SU(5)-complete EFT link;
    B. constrained/composite unitary-link sector.

paper and ledger sync:
  Added "Unitary-link Spin(10) embedding scorecard" to paper/gut_framework.tex.

  Added a corresponding no-go ledger row:

    Perturbative elementary Spin(10) 10-copy unitary link closes the triplet
    sector.

  The conditional theorem ledger now has 39 claims:

    FAIL: 1
    NO_GO: 3
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 25
    TUNED_FALLBACK: 3

current obstacle:
  The triplet near-null can be made threshold-locked algebraically, but not by
  the simplest elementary perturbative Spin(10) 10-copy sector.  The next hard
  problem is to choose between a post-Spin(10) SU(5)-complete EFT link and a
  constrained/composite unitary-link origin, then propagate that choice into
  the paper's assumptions A5-A7.

next attempted nontrivial idea:
  Build a constrained/composite unitary-link action analogous to the existing
  shared-U source NLSM.  The idea is to treat the 8x8 unitary link as a
  Stiefel/unitary sigma-model coordinate with:

    L^\dagger L = I,
    P L P = W_target,

  and to couple it to complete post-GUT SU(5) or constrained Spin(10)
  multiplet sources.  This would make the unitary condition a geometric
  constraint, not a holomorphic F-term.

  Proposed next script:

    code/audit_unitary_link_nlsm_action.py

verification plan:
  The next audit should compute:

    1. dimension of U(8), the fixed-subblock constraint rank, and residual
       moduli;
    2. whether the constrained manifold is nonempty for rank3_limit and
       condition_cap_10/30/100;
    3. tangent/normal decomposition and whether normal multipliers are gauge
       singlets or complete multiplets;
    4. threshold vector and UV perturbativity in the constrained bookkeeping;
    5. calibrated d=5 width margins after enforcing the exact constrained
       unitary link.

verification completed:
  py_compile passed for:
    code/audit_unitary_link_spin10_embedding.py
    code/audit_conditional_theorem_ledger.py

  audit_unitary_link_spin10_embedding.py generated JSON/CSV/Markdown outputs.
  The conditional theorem ledger regenerated with 39 claims.  The TeX draft
  compiled twice after the new no-go proposition and ledger update, and the
  final warning scan found no LaTeX Warning, Package Warning, Error, Undefined,
  or Overfull entries.

## 2026-05-08 21:01 Asia/Taipei heartbeat -- constrained unitary-link NLSM audit

status:
  The first-principles GUT derivation remains incomplete.  The present update
  closes the immediate "can the threshold-locked unitary link be a controlled
  constrained EFT target?" check, but it does not yet derive that target from
  microscopic Spin(10) dynamics.

new audit:
  Added:

    code/audit_unitary_link_nlsm_action.py

  Outputs:

    output/unitary_link_nlsm_action/summary.json
    output/unitary_link_nlsm_action/target_geometry.csv
    output/unitary_link_nlsm_action/scenario_scorecard.csv
    output/unitary_link_nlsm_action/report.md

mathematical construction:
  Treat the locked triplet link as a constrained unitary target rather than an
  elementary holomorphic mass matrix:

    L in U(8),        P L P = W_target.

  The tangent space is:

    T_L U(8) = { L K : K^\dagger = -K }.

  The fixed 4x4 block condition gives a real linear map:

    K -> (L K)_{4x4},

  from 64 real anti-Hermitian directions to 32 real block constraints.

numerical results:
  For all audited near-null targets:

    all_targets_nonempty = true
    all_fixed_block_constraints_full_rank = true
    fixed-block rank = 32
    residual real moduli = 32
    min contraction defect = 7.045509e-06

  The calibrated future d=5 proton-safety margins are:

    rank3_limit:        1.541243e+03
    condition_cap_10:   3.222499e+00
    condition_cap_30:   2.918314e+01
    condition_cap_100:  3.313948e+02

  Scenario scorecard:

    constrained_unitary_link:
      projected threshold = 0
      alpha_G^-1(200 M_G) = 1.730172
      min future margin = 3.222499
      status = PASS_CONDITIONAL

    post_spin10_su5_complete_8_fivepairs:
      projected threshold = 1.922963e-16
      alpha_G^-1(200 M_G) = 1.730172
      min future margin = 3.222499
      status = PASS_CONDITIONAL

interpretation:
  The constrained NLSM route is nonempty, full-rank, and threshold-silent in
  the preferred bookkeeping.  It provides a controlled conditional EFT origin
  for the unitary link, but it is not an unconditional microscopic Spin(10)
  derivation.  In particular, unitarity is being imposed as a Kahler/D-term or
  composite sigma-model datum, not as a holomorphic F-term consequence.

paper and ledger sync:
  Added "Constrained unitary-link NLSM action" to paper/gut_framework.tex.

  Added one corresponding ledger row:

    Constrained unitary-link NLSM gives a nonempty threshold-silent triplet-link
    origin.

  The conditional theorem ledger now has 40 claims:

    FAIL: 1
    NO_GO: 3
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 26
    TUNED_FALLBACK: 3

current obstacle:
  The A5-A6 unitary-link sector now has a mathematically controlled conditional
  EFT realization, but three publication-level blockers remain:

    O1. full joint CKM/PMNS/flavor fit;
    O2. full field-basis d=5 proton decay with physical flavor rotations and
        channel-specific hadronic inputs;
    O3. a microscopic first-principles Spin(10) origin for the constrained
        unitary-link/source sector.

next attempted nontrivial idea:
  Freeze the constrained unitary-link branch as the current conditional A5-A7
  completion and move the next numerical audit to the coupled flavor/proton
  bottleneck.  The useful next script should build a reproducible locked-link
  benchmark card that contains explicit Yukawa matrices, PMNS/CKM conventions,
  triplet couplings, soft dressing choices, and the channel-by-channel d=5
  Wilson tensors:

    code/audit_locked_link_full_flavor_d5_card.py

verification plan:
  The next audit should check:

    1. exact input matrices Y_u, Y_d, Y_e, Y_nu and M_R in one convention;
    2. quark/lepton masses, CKM, PMNS, and light-neutrino observables from the
       same matrices;
    3. C_{5L}^{ijkl}, C_{5R}^{ijkl} before and after flavor rotations;
    4. wino/higgsino dressing for p -> K^+ nu_bar, e^+ pi^0, mu^+ pi^0, and
       K^0 mu^+ channels;
    5. whether the constrained unitary link keeps the d=5 safety margin after
       the full flavor basis is used.

verification completed:
  py_compile passed for:

    code/audit_unitary_link_nlsm_action.py
    code/audit_conditional_theorem_ledger.py

  using a local PYTHONPYCACHEPREFIX to avoid writing outside the workspace.
  The TeX draft compiled twice after the new proposition and closure update.
  The final warning scan found no LaTeX Warning, Package Warning, Error,
  Undefined, or Overfull entries.

## 2026-05-08 21:17 Asia/Taipei heartbeat -- locked-link full flavor/d5 card

status:
  The first-principles GUT derivation remains incomplete.  This update turns
  the current full flavor + d=5 proton bottleneck into one reproducibility
  card, but it does not close the CKM fit or final Knu proton-stability proof.

new audit:
  Added:

    code/audit_locked_link_full_flavor_d5_card.py

  Outputs:

    output/locked_link_full_flavor_d5_card/locked_link_full_flavor_d5_card.json
    output/locked_link_full_flavor_d5_card/summary.json
    output/locked_link_full_flavor_d5_card/component_status.csv
    output/locked_link_full_flavor_d5_card/input_manifest.csv
    output/locked_link_full_flavor_d5_card/report.md

mathematical content:
  The card records the exact local matrices and the d=5 conventions on one
  axis.  The operator definitions are:

    C_5L^{abcd}
      = sum_AB (Y_QQ^A)_{ij} W_AB (Y_QL^B)_{kl}
        U_Q^{ia} U_Q^{jb} U_Q^{kc} U_L^{ld},

    C_5R^{abcd}
      = sum_AB (Y_UE^A)_{ij} W_AB (Y_UD^B)_{kl}
        U_u^{ia} U_e^{jd} U_u^{kb} U_d^{lc}.

  The Knu width normalization is:

    Gamma = K_dyn K_had (S_T |A_dress|)^2.

numerical results:
  Component status:

    exact_CP1_O2_yukawa_and_seesaw_card: PASS
    joint_CKM_PMNS_flavor_fit: OPEN
    locked_unitary_link_threshold: PASS_CONDITIONAL
    mass_and_field_basis_d5_replay: PASS_CONDITIONAL
    calibrated_Knu_width_formula: PASS_CONDITIONAL
    future_stress_d5_proton_safety: OPEN

  Key numbers:

    exact inputs available = true
    PMNS reconstructed = true
    CKM fit completed = false
    locked link threshold silent = true
    d5 current bound passes = true
    d5 future 1e35 yr stress passes = false
    future Knu amplitude suppression needed = 1.934819

  The card also writes SHA256 hashes and file sizes for all source JSON/CSV
  inputs, so later runs can tell whether a benchmark changed.

paper and ledger sync:
  Added "Locked-link flavor and d=5 reproducibility card" to
  paper/gut_framework.tex.

  Added one corresponding ledger row:

    Locked-link flavor and d=5 reproducibility card localizes the remaining
    bottleneck.

  The conditional theorem ledger now has 41 claims:

    FAIL: 1
    NO_GO: 3
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 27
    TUNED_FALLBACK: 3

current obstacle:
  The reproducibility layer is now much cleaner, but the two physics bottlenecks
  are unchanged:

    O1. CKM/full flavor is not fit by the current exact CP1 O(2) matrices.
    O2. The conservative Knu future-stress proton target needs an extra
        amplitude suppression factor 1.934819, or equivalently a stronger
        triplet filter S_T <= 3.876330873e-6.

  O3 also remains: the constrained unitary-link/source sector is conditional,
  not yet derived from microscopic first-principles Spin(10) dynamics.

next attempted nontrivial idea:
  Start a joint correction scan that attacks O1 and O2 together instead of
  separately.  The most promising next move is a constrained shadow/contact
  deformation:

    Y_a -> Y_a + epsilon_a S_perp + delta_a Delta_mock

  where S_perp is the already derived transvectant singlet/contact direction
  and Delta_mock is a small mock/shadow-compatible finite-N correction to the
  visible holomorphic Yukawa sector.  The scan should penalize CKM error and
  the Knu dressed amplitude simultaneously, while keeping mass ratios, PMNS,
  seesaw perturbativity, and locked-link threshold silence.

proposed next script:

    code/scan_shadow_contact_flavor_d5_joint.py

verification plan:
  The joint scan should output:

    1. deformed Y_u, Y_d, Y_e, Y_nu matrices and exact CKM/PMNS observables;
    2. seesaw replay and heavy M_R eigenvalues;
    3. updated C_5L, C_5R tensors in the same field basis;
    4. Knu future margin and required S_T after the deformation;
    5. a Pareto table showing whether any point improves both CKM score and
       Knu suppression without spoiling masses or threshold locking.

## 2026-05-08 21:23 Asia/Taipei heartbeat -- shadow/contact joint flavor-Knu scan

status:
  The first-principles GUT derivation remains incomplete.  This update tests
  whether the same transvectant/contact direction can jointly improve the CKM
  flavor obstruction and the Knu d=5 proton bottleneck.

new audit:
  Added:

    code/scan_shadow_contact_flavor_d5_joint.py

  Outputs:

    output/shadow_contact_flavor_d5_joint/summary.json
    output/shadow_contact_flavor_d5_joint/report.md
    output/shadow_contact_flavor_d5_joint/shadow_contact_joint_summary_rows.csv
    output/shadow_contact_flavor_d5_joint/shadow_contact_joint_scan_top_ckm.csv

mathematical construction:
  Starting from the current transvectant flavor point, scan:

    Y_a -> Y_a + epsilon_a K,

  with the CP1 O(2) second transvectant/contact matrix:

    K = (1/sqrt(3)) [[0,0,-1],[0,1,0],[-1,0,0]].

  For each sample the audit recomputes:

    1. CKM magnitudes Vus, Vcb, Vub and J proxy;
    2. mass-ratio scores for up, down, charged-lepton, and neutrino-Dirac
       sectors;
    3. a seesaw replay through the existing convention;
    4. mass-basis Knu Wilson proxy amplitude;
    5. inferred future 1e35 yr margin by rescaling the calibrated Knu target
       margin from output/knu_target_map.

numerical results:
  Samples:

    total = 50005
    modes = down_only, up_down, down_lepton_tied, all_independent
    budgets = 0, 0.015, 0.03, 0.06, 0.10, 0.16

  Representative rows:

    baseline:
      CKM score = 1.446573e-2
      mass score = 1.748238e-1
      Knu amplitude ratio = 1
      inferred future margin = 2.671278e-1

    best_ckm:
      mode = up_down
      CKM score = 4.362117e-4
      mass score = 5.754102
      Knu amplitude ratio = 6.220927e-1
      inferred future margin = 6.902541e-1

    best_knu:
      mode = all_independent
      CKM score = 1.192497
      mass score = 6.746977
      Knu amplitude ratio = 1.747133e-2
      inferred future margin = 8.751189e2

    best_balanced:
      mode = down_only
      CKM score = 5.436502e-3
      mass score = 1.858465e-1
      Knu amplitude ratio = 9.780730e-1
      inferred future margin = 2.792393e-1

  Counts:

    joint_improver_count = 205
    future_safe_count = 1217
    future_safe_with_CKM_gain_count = 0

interpretation:
  The contact/shadow direction is a real Pareto direction: there are 205 points
  that improve both CKM magnitude and the Knu proxy while keeping the mass
  score within 25 percent of the transvectant baseline.  However, no sampled
  point is simultaneously future-safe and CKM-improved.  Therefore a single
  K-line shadow/contact deformation is useful but insufficient.

paper and ledger sync:
  Added "Shadow/contact flavor-Knu Pareto direction" to paper/gut_framework.tex.

  Added one corresponding ledger row:

    Shadow/contact deformation has a joint CKM-Knu Pareto direction.

  The conditional theorem ledger now has 42 claims:

    FAIL: 1
    NO_GO: 3
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 28
    TUNED_FALLBACK: 3

current obstacle:
  A single spin-zero contact/transvectant direction is too small a deformation
  space.  It shows a joint gradient but does not hit the simultaneous target:

    CKM gain + mass tolerance + Knu future 1e35 yr safety.

next attempted nontrivial idea:
  Enlarge the shadow sector from one K-line to the smallest mathematically
  controlled two-direction completion:

    span{K, D_K},

  where D_K should be a covariant finite-N/mock-shadow partner constrained to
  preserve the O(2) mass hierarchy and seesaw replay.  Operationally, test
  two candidates:

    A. K plus a Veronese-image finite-N correction with fixed modular/shadow
       phase relation;
    B. K plus a triplet-only alignment deformation W_AB in the locked-link
       kernel, leaving doublet Yukawas almost unchanged.

proposed next script:

    code/scan_two_direction_shadow_triplet_joint.py

verification plan:
  The next scan should require:

    1. CKM magnitude score below 1e-3 and J score monitored;
    2. mass score no worse than 25 percent above baseline, or a separate
       Pareto front if this is impossible;
    3. inferred Knu future margin above 1;
    4. explicit updated C_5L/C_5R tensor row for the bottleneck channel;
    5. no change to the locked-link threshold vector.

## 2026-05-08 21:31 Asia/Taipei heartbeat -- two-direction shadow/triplet audit

status:
  The first-principles GUT derivation remains incomplete.  This heartbeat
  tests the roadmap's proposed two-direction completion after the one-line
  shadow/contact scan.

new audit:
  Added:

    code/scan_two_direction_shadow_triplet_joint.py

  Outputs:

    output/two_direction_shadow_triplet_joint/summary.json
    output/two_direction_shadow_triplet_joint/report.md
    output/two_direction_shadow_triplet_joint/two_direction_summary_rows.csv
    output/two_direction_shadow_triplet_joint/two_direction_scan_top.csv

mathematical construction:
  The scan separates the doublet flavor shadow deformation from a
  triplet-only colored-Higgs deformation:

    Y_a -> Y_a + epsilon_a K,
    Y_QL^T -> Y_QL^T + delta_T.

  Here K is again the CP1 O(2) spin-zero transvectant:

    K = (1/sqrt(3)) [[0,0,-1],[0,1,0],[-1,0,0]].

  Two triplet-only directions were tested:

    1. contact_K:
       delta_T proportional to K, scaled to the down-type triplet size.

    2. linear_cancel:
       for a selected dangerous Knu entry,

         A_abcd = sum_kl (Y_QL)_kl L_kl^abcd,

       use the Frobenius-minimal diagnostic direction

         D_abcd = conjugate(L^abcd)/||L^abcd||_F,
         zeta_abcd = -A_abcd/||L^abcd||_F.

       This proves whether a triplet-only functional direction exists, but it
       is not a natural mechanism unless later derived from a symmetry or
       mediator Hessian.

numerical results:
  Scan size:

    flavor_samples = 36005
    kept_flavor_cards = 483
    triplet_rows = 38640

  Closure target:

    CKM score < 1e-3
    mass score <= 1.25 * baseline mass score
    inferred Knu future 1e35 yr margin > 1

  Counts:

    local_closure_count = 0
    natural_local_closure_count = 0
    contact_closure_count = 0
    linear_cancel_closure_count = 0
    ckm_future_rows_count = 0

  Representative rows:

    baseline:
      CKM score = 1.446573e-2
      mass score = 1.748238e-1
      Knu amplitude ratio = 1
      inferred future margin = 2.671278e-1

    best_ckm:
      flavor mode = up_down
      triplet mode = contact_K
      CKM score = 8.344852e-4
      mass score = 4.422271
      Knu amplitude ratio = 7.854299e-1
      inferred future margin = 4.330163e-1

    best_knu:
      flavor mode = all_independent
      triplet mode = linear_cancel
      CKM score = 5.137168e-3
      mass score = 6.896499
      Knu amplitude ratio = 4.170101e-1
      inferred future margin = 1.536123
      triplet_delta_over_down_norm = 4.150564e-1

interpretation:
  The minimal two-direction completion is a useful negative result.  It shows
  that triplet-only linear cancellation can make Knu future-safe in isolation,
  and that K contact can improve CKM, but the two goals still do not coincide
  with acceptable mass ratios.  This route should now be recorded as a local
  no-go, not repeated as the next main path.

paper and ledger sync:
  Added the two-direction negative result to paper/gut_framework.tex.

  Added one corresponding no-go ledger row:

    Minimal two-direction K plus triplet-only shadow scan closes flavor and
    d=5 together.

  The conditional theorem ledger now has 43 claims:

    FAIL: 1
    NO_GO: 4
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 28
    TUNED_FALLBACK: 3

current obstacle:
  The bottleneck is no longer just "find a proton filter."  The obstruction is
  joint alignment: directions that improve CKM/masses are not the same
  directions that suppress the physical Knu tensor.

next attempted nontrivial idea:
  Stop scanning ad hoc matrix directions and derive the next deformation from
  an operator-level flavor ansatz.  The most promising route is a full
  CP1-covariant two-kernel Yukawa sector:

    Y_a = lambda_a V[h_a] + rho_a T[h_a],

  where V is the O(-4) Veronese functional and T is the transvectant/contact
  shadow functional.  The triplet couplings must be derived from the same
  operator with explicit doublet-triplet Clebsch phases rather than assigned
  by a posteriori delta_T.

proposed next script:

    code/fit_two_kernel_flavor_then_d5.py

verification plan:
  1. Fit Y_u, Y_d, Y_e, Y_nu from a shared two-kernel operator basis, not
     independent matrix perturbations.
  2. Require CKM, J, charged-lepton/down/up mass ratios, PMNS replay, and
     seesaw perturbativity simultaneously.
  3. Derive the colored-triplet Wilson tensors from the same fitted operator
     coefficients and Clebsch phases.
  4. Only after the flavor fit passes, replay Knu future margin and threshold
     silence.

## 2026-05-08 21:39 Asia/Taipei heartbeat -- operator-level two-kernel flavor and d5 audit

status:
  The first-principles GUT derivation remains incomplete.  This heartbeat
  implements the previous roadmap instruction: stop scanning ad hoc matrix
  perturbations and derive both doublet flavor and colored-triplet tensors
  from one CP1 two-kernel operator ansatz.

new audit:
  Added:

    code/fit_two_kernel_flavor_then_d5.py

  Outputs:

    output/two_kernel_flavor_then_d5/summary.json
    output/two_kernel_flavor_then_d5/report.md
    output/two_kernel_flavor_then_d5/two_kernel_summary_rows.csv

mathematical construction:
  The symmetric flavor tensors are:

    H = V[h_H] + epsilon_H K,
    F = V[h_F] + epsilon_F K,

  where V is the CP1 O(-4) Veronese dual-density product map and

    K = (1/sqrt(3)) [[0,0,-1],[0,1,0],[-1,0,0]]

  is the spin-zero second transvectant/contact functional.  The doublet
  Yukawas are generated by the same Spin(10)-Clebsch ansatz as the existing
  transvectant flavor point, with two antisymmetric 120-like tensors G_A,G_B.

  For d=5 proton decay, no arbitrary triplet matrix delta_T is allowed.  The
  QQ and QL triplet tensors are finite Clebsch-phase reuses of the same
  H,F,G_A,G_B and doublet-mixing coefficients.  The scanned finite profiles
  include:

    doublet_like
    ql_F_minus
    both_F_minus
    anti_flip_ql
    F_quarter_phase

  A convention bug was caught and fixed during this audit: the old numerical
  S_perp differs from the analytic K by a global phase.  The seed epsilon must
  be multiplied by <K,S_perp> to reproduce the previous transvectant point.

numerical results:
  Rows:

    total = 7
    strict_closure_count = 0
    loose_closure_count = 0

  Closure definitions:

    strict:
      CKM score < 1e-3,
      mass score <= 1.25 * seed mass score,
      Knu future 1e35 yr margin > 1.

    loose:
      CKM score < 5e-2,
      mass score <= 0.2,
      Knu future margin > 1.

  Representative rows:

    seed:
      CKM score = 1.446573e-2
      mass score = 1.748238e-1
      Knu future margin = 2.856121e-1
      best finite triplet profile = F_quarter_phase

    best_ckm:
      profile_hint = anti_flip_ql
      best finite triplet profile = F_quarter_phase
      CKM score = 1.041311e-3
      mass score = 1.614449e-1
      Knu future margin = 2.986321e-1

    best_knu:
      profile_hint = both_F_minus
      best finite triplet profile = F_quarter_phase
      CKM score = 1.453203e-3
      mass score = 1.602662e-1
      Knu future margin = 3.200720e-1

interpretation:
  This is the sharpest negative result so far.  The CP1 two-kernel ansatz
  almost reaches the strict CKM target and keeps mass ratios acceptable, but
  the derived finite-Clebsch triplet tensors still fall short of the required
  Knu future margin by roughly a factor sqrt(1/0.320072) in amplitude.  The
  problem is no longer arbitrary matrix fitting; it is a missing operator-level
  triplet suppression mechanism.

paper and ledger sync:
  Added the two-kernel operator-level negative result to paper/gut_framework.tex.

  Added one corresponding no-go ledger row:

    Operator-level two-kernel finite-Clebsch ansatz closes flavor and d=5 together.

  The conditional theorem ledger now has 44 claims:

    FAIL: 1
    NO_GO: 5
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 28
    TUNED_FALLBACK: 3

current obstacle:
  A CP1-covariant two-kernel flavor geometry can nearly repair CKM and masses,
  but the same operator data does not naturally suppress the dangerous
  Knu triplet tensor enough.  Therefore the remaining bottleneck is a genuine
  doublet-triplet operator splitting, not just a family-geometry fit.

next attempted nontrivial idea:
  Derive a doublet-triplet selective zero from representation theory instead
  of finite phase scans.  Concretely, build the SU(5)/Pati-Salam component
  contractions for the 10_H, overline{126}_H, and 120_H triplet couplings and
  search for a Clebsch null in the Knu channel that leaves the doublet Yukawa
  fit intact.

proposed next script:

    code/audit_triplet_clebsch_nullspace_from_components.py

verification plan:
  1. Enumerate QQT and QLT component Clebsch coefficients for 10, 126bar, and
     120 channels in the current field basis.
  2. Build the linear map from operator coefficients to the Knu Wilson tensor.
  3. Compute its nullspace under the constraint that the doublet Yukawa
     matrices remain fixed to the two-kernel fit.
  4. If a nontrivial null exists, replay CKM/mass/seesaw/Knu margin; if not,
     record a stronger no-go for this minimal Higgs flavor sector.

## 2026-05-08 21:54 Asia/Taipei heartbeat -- triplet Clebsch component nullspace

status:
  The first-principles GUT derivation remains incomplete.  This heartbeat
  executes the previous roadmap item: keep the successful CP1 two-kernel
  doublet data fixed and ask whether the triplet Clebsch/component space has
  a genuine Knu null rather than another finite phase scan.

new audit:
  Added:

    code/audit_triplet_clebsch_nullspace_from_components.py

  Outputs:

    output/triplet_clebsch_nullspace/summary.json
    output/triplet_clebsch_nullspace/report.md
    output/triplet_clebsch_nullspace/component_nullspace_rows.csv

mathematical construction:
  With the two-kernel flavor fit fixed, expand the triplet couplings as

    Y_QQ^T = sum_I p_I B_Q^I,    B_Q = (H, r_u F, a_u G_A, b_u G_B),
    Y_QL^T = sum_J q_J B_L^J,    B_L = r_d (H, F, a_d G_A, b_d G_B).

  For the nine monitored Knu entries, the bilinear Wilson map is

    C_a = sum_{I,J} p_I M_a^{IJ} q_J,

  where a runs over the three (u,u,s) permutations times three neutrino
  flavors.  The audit computes fixed-side nullspaces and an explicit
  rank-one finite-norm null in p_I q_J.

numerical results:
  Linear algebra:

    fixed QQ nullity in QL coefficients = 0
    fixed QL nullity in QQ coefficients = 2
    unrestricted p tensor q nullity = 10
    rank-one null residual = 0
    rank-one null is antisymmetric QQ only = True

  Representative rows:

    natural_doublet_like:
      future Knu margin = 2.671278e-1
      amplitude ratio = 1.0

    fixed_QQ_smallest_QL_singular:
      future Knu margin = 3.979722e-1
      amplitude ratio = 8.192816e-1
      QL deformation ratio = 1.611938

    fixed_QL_smallest_QQ_singular:
      future Knu margin = 2.671278e29
      amplitude ratio = 0
      QQ deformation ratio = 1.0

    rank_one_bilinear_null_search:
      future Knu margin = 2.671278e29
      residual = 0

interpretation:
  The new nontrivial element is not another tuned scalar filter.  The null is

    p = (0, 0, 2, 0),    q = (1, 1, 1, 1).

  Thus QQT is pure antisymmetric 120-like, while QLT remains natural.  The
  monitored LLLL Knu operator depends on sym(Y_QQ^T), so this component-level
  choice kills the dangerous tensor exactly in the audited map.  This gives a
  concrete action-level target: derive a triplet mass-matrix / Clebsch sector
  that sends QQT into the antisymmetric 120-like direction while preserving
  the doublet flavor fit and a natural QLT side.

important caveat:
  This is not yet a full d=5 proton decay proof.  The audit closes the
  monitored LLLL Knu tensor at component level.  It still has to be checked
  against RRRR operators, complete 120_H component matching, color-triplet
  mass mixing, and the full dressed proton width pipeline.

paper and ledger sync:
  Added the component nullspace result to paper/gut_framework.tex.

  Added one corresponding conditional ledger row:

    Component triplet Clebsch nullspace contains an antisymmetric QQ Knu null.

  The conditional theorem ledger now has 45 claims:

    FAIL: 1
    NO_GO: 5
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 29
    TUNED_FALLBACK: 3

  paper/gut_framework.tex compiled twice after the new paragraph/operator
  definitions, and the final log scan found no LaTeX warnings, package
  warnings, overfull boxes, undefined references, or errors.

current obstacle:
  The remaining bottleneck is no longer whether a component-level Knu null
  exists; it does.  The bottleneck is whether a realistic Spin(10)/PS Higgs
  triplet sector can realize that null without breaking the successful
  doublet flavor fit, without regenerating RRRR proton decay, and without
  introducing nonuniversal threshold damage.

next attempted nontrivial idea:
  Build the explicit 120_H triplet consistency audit.  The key question is
  whether the SO(10)/Pati-Salam component contractions and triplet mass matrix
  can make QQT purely antisymmetric while keeping QLT natural and keeping
  doublets fixed.

proposed next script:

    code/audit_120_triplet_rrrr_and_mass_matrix.py

verification plan:
  1. Derive the 120_H triplet component couplings to QQ, QL, u^c e^c, and
     u^c d^c in the current field basis.
  2. Check whether the pure antisymmetric QQT LLLL null is compatible with
     the same SO(10) Clebsch assignments that generate the doublet Yukawas.
  3. Add the RRRR Wilson tensors and replay all monitored channels.
  4. Insert the resulting color-triplet mass eigenvalues into the threshold
     and proton scans; if the null requires split incomplete multiplets,
     record it as a tuned fallback rather than a natural closure.

## 2026-05-08 22:36 Asia/Taipei heartbeat -- 120-like RRRR and finite mass-matrix audit

status:
  The first-principles GUT derivation remains incomplete, but the d=5
  proton-side obstruction moved again.  The previous LLLL Knu null was tested
  against RRRR operators and a finite triplet mass-matrix lift.

new audit:
  Added:

    code/audit_120_triplet_rrrr_and_mass_matrix.py

  Outputs:

    output/triplet_120_rrrr_mass_matrix/summary.json
    output/triplet_120_rrrr_mass_matrix/report.md
    output/triplet_120_rrrr_mass_matrix/triplet_120_rows.csv

mathematical construction:
  Use the locked component bookkeeping:

    Y_QQ^T and Y_UE^T use the same p_I B_10^I,
    Y_QL^T and Y_UD^T use the same q_J B_5^J.

  The LLLL and RRRR maps are

    C_L^a = sum_{I,J} p_I q_J M_{L,a}^{IJ},
    C_R^b = sum_{I,J} p_I q_J M_{R,b}^{IJ}.

  LLLL uses sym(B_10^I) on QQ.  RRRR uses the full B_10^I on the UE side in
  this component proxy.  The finite mass-matrix lift is

    W_kappa = U diag(1, 1/kappa, 1/kappa, 1/kappa) V^\dagger,

  where U,V complete the exact rank-one p,q directions to unitary bases.

numerical results:
  Linear algebra:

    fixed antisymmetric p RRRR q-nullity = 2
    fixed antisymmetric p RRRR residual = 1.019781e-25
    joint W rank = 10
    joint W nullity = 6
    joint rank-one LLLL+RRRR residual = 1.019781e-25
    exact joint rank-one null = True

  Physical p,q rows under the common ST=7.5e-6 item-4 width proxy:

    natural_locked:
      LLLL amplitude = 2.173374e-3
      RRRR amplitude = 1.934137e-6
      worst 1e35 margin = 6.564794e2

    antisymmetric_120_QQT_locked_natural_QLT:
      LLLL amplitude = 0
      RRRR amplitude = 4.122672e-4
      worst 1e35 margin = 1.824452e4

    antisymmetric_120_QQT_with_best_RRRR_q:
      LLLL amplitude = 0
      RRRR amplitude = 6.564897e-19
      worst 1e35 margin = 7.195058e33
      q deformation ratio = 1.190939

  The exact joint null is

    p = (0,0,2,0),
    q ~= (0,0,0,1.62686 + 1.16332 i),

  with only ~1e-5 leakage in the first three q entries.  In words: use the
  G_A antisymmetric source for the 10-10 triplet coupling and the orthogonal
  G_B-like source for the 10-5bar triplet coupling.

finite mass-matrix leakage:
  Equal orthogonal singular-value lifts reintroduce leakage at O(1/kappa).
  For kappa=100:

    LLLL leakage ratio = 5.951391e-5
    RRRR leakage ratio = 1.522444e-2

  For kappa=1000:

    LLLL leakage ratio = 5.951391e-6
    RRRR leakage ratio = 1.522502e-3

interpretation:
  This is the strongest proton-side structural clue so far.  The component
  algebra admits a simultaneous LLLL Knu and RRRR uusd null, but only as a
  crossed two-120 triplet projector: 10-10 selects G_A and 10-5bar selects a
  G_B-like orthogonal antisymmetric source.  The finite mass-matrix lift is
  not free: unless the orthogonal triplet directions are symmetry/projector
  suppressed, they leak back into RRRR at the percent level for kappa=100.

paper and ledger sync:
  Added the crossed 120A/120B result to paper/gut_framework.tex.

  Added one corresponding conditional ledger row:

    Crossed 120A/120B triplet projector has a component-level LLLL+RRRR null.

  The conditional theorem ledger now has 46 claims:

    FAIL: 1
    NO_GO: 5
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 30
    TUNED_FALLBACK: 3

  paper/gut_framework.tex compiled twice after the crossed-120 update, and
  the final log scan found no LaTeX warnings, package warnings, overfull
  boxes, undefined references, or errors.

current obstacle:
  The bottleneck is now action-level origin, not component-level existence.
  We need a renormalizable or constrained Spin(10)/Pati-Salam triplet
  superpotential that realizes the crossed G_A/G_B projector, keeps doublet
  flavor unchanged, and makes the finite-lift leakage threshold-safe.

next attempted nontrivial idea:
  Build a crossed-two-120 triplet projector sector.  The natural candidate is
  a 2x2 120_A/120_B color-triplet mass matrix plus a grading that allows
  10-10 to couple only to 120_A and 10-5bar only to 120_B in the dangerous
  triplet channel, while the light doublet Yukawa fit still sees the original
  two-120 combination.

proposed next script:

    code/construct_crossed_120_triplet_projector.py

verification plan:
  1. Write the minimal 120_A,120_B triplet source/mass matrix W_AB that
     realizes p=(0,0,2,0), q~G_B as an inverse-propagator subblock.
  2. Enumerate the required charge/grading selection rules for triplet and
     doublet components separately.
  3. Feed the finite W_kappa leakage ratios into the threshold and dressed
     proton scans for kappa=30,100,300,1000.
  4. If the selection rules force incomplete light multiplets, record the
     mechanism as a tuned EFT fallback; if they are complete/constrained,
     promote it to a conditional closure candidate.

## 2026-05-09 00:12 Asia/Taipei heartbeat -- crossed 120 projector construction audit

status:
  The first-principles GUT derivation remains incomplete.  The component
  crossed-120 proton null is now promoted into an explicit projector audit.
  The result is mixed but useful: it is a strong post-breaking
  PS/constrained EFT mechanism, and simultaneously a no-go for a field-only
  unbroken Spin(10) grading origin.

new audit:
  Added:

    code/construct_crossed_120_triplet_projector.py

  Outputs:

    output/crossed_120_triplet_projector/summary.json
    output/crossed_120_triplet_projector/report.md
    output/crossed_120_triplet_projector/finite_leakage_replay.csv
    output/crossed_120_triplet_projector/dilation_rows.csv

mathematical construction:
  The target visible inverse triplet block is

    W_vis = |120_A><120_B|.

  This realizes the previous component null:

    10-10 triplet source = G_A,
    10-5bar triplet source = G_B-like.

  The algebraic threshold-locked realization uses the Julia-Sz.-Nagy
  dilation:

    U(W) = [[W, sqrt(I-W W^\dagger)],
            [sqrt(I-W^\dagger W), -W^\dagger]],

    P (M_lock U^\dagger)^(-1) P = W / M_lock.

field-only Spin(10) no-go:
  If both Yukawa terms

    16 16 120_A,    16 16 120_B

  are invariant under a field-only abelian grading, then

    q_A = q_B = -2 q_16.

  Therefore

    q_A+q_A = q_A+q_B = q_B+q_A = q_B+q_B.

  Any field-only symmetry that allows one 120_i 120_j mass entry allows all
  four.  The brute-force search over Z_N, N<=24, found zero crossed-only
  witnesses.  This means the crossed projector cannot be honestly advertised
  as an unbroken Spin(10) field-charge consequence.

conditional PS/constrained result:
  As a post-Spin(10)-breaking Pati-Salam/constrained triplet projector, the
  construction is viable:

    field_only_unbroken_spin10_projector_possible = False
    ps_eft_or_constrained_projector_possible = True
    all_finite_leakage_rows_future_safe = True
    all_unitary_dilations_clean = True

  The common locked mass is

    M_lock = 3.887852e15 GeV.

  The dilated complete-multiplet construction has projected threshold l2 = 0
  for all audited kappas.

finite leakage replay:
  Replaying the finite W_kappa leakage against the 1e35 yr stress target:

    kappa=30:
      LLLL margin = 1.668117e10
      RRRR margin = 3.218681e11

    kappa=100:
      LLLL margin = 1.853464e11
      RRRR margin = 3.576291e12

    kappa=300:
      LLLL margin = 1.668117e12
      RRRR margin = 3.218608e13

  Direct split realizations are below the reduced Planck benchmark for
  kappa=30,100,300, but not for 1000 or 10000.  The unitary-dilated complete
  realization remains degenerate and threshold silent for all audited kappas.

paper and ledger sync:
  Added the crossed-projector construction and field-only Spin(10) no-go to
  paper/gut_framework.tex.

  Recompiled paper/gut_framework.tex twice with pdflatex after the insertion.
  The refreshed paper/gut_framework.pdf is 100 pages, and the log scan for
  LaTeX warnings, package warnings, overfull boxes, undefined references, and
  errors is clean.

  Added two ledger rows:

    Field-only unbroken Spin(10) grading enforces the crossed 120 triplet projector.
    Post-breaking constrained crossed-120 projector is threshold-silent and d=5 safe in the replay.

  The conditional theorem ledger now has 48 claims:

    FAIL: 1
    NO_GO: 6
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 31
    TUNED_FALLBACK: 3

current obstacle:
  The crossed 120 mechanism is not blocked by proton algebra anymore.  The
  bottleneck is now deriving a post-breaking/constrained projector from an
  explicit Higgs/source action without damaging doublet flavor or introducing
  incomplete nonuniversal thresholds.

next attempted nontrivial idea:
  Build the PS-level source action that realizes the crossed projector after
  Spin(10) breaking.  It should use PS projectors to distinguish triplets from
  doublets, enforce W_vis=|120_A><120_B| in the triplet block, leave the
  doublet Yukawa combination unchanged, and place all mediator/source
  remnants into complete or constrained threshold-silent multiplets.

proposed next script:

    code/construct_ps_crossed_120_source_action.py

verification plan:
  1. Define PS fragment labels of 120_A and 120_B relevant to color triplets
     and electroweak doublets.
  2. Write a constrained source/action that projects only the triplet inverse
     block to |A><B| while leaving the doublet Yukawa fit untouched.
  3. Compute F-flatness at zero triplet vev and the mass eigenvalues of
     triplet, doublet, and mediator fragments.
  4. Feed any non-complete finite fragments into the threshold and proton
     scans; if the projected threshold is nonzero, classify the mechanism as a
     tuned PS EFT fallback rather than a conditional closure candidate.

## 2026-05-09 00:29 Asia/Taipei heartbeat -- PS crossed 120 source action

status:
  The first-principles GUT derivation remains incomplete, but the crossed
  120A/120B branch now has a concrete post-breaking Pati-Salam component
  source action.  The new result sharply separates the viable constrained
  source interpretation from the nonviable literal triplet-only mediator
  interpretation.

new audit:
  Added:

    code/construct_ps_crossed_120_source_action.py

  Outputs:

    output/ps_crossed_120_source_action/summary.json
    output/ps_crossed_120_source_action/report.md
    output/ps_crossed_120_source_action/offblock_mixing_scan.csv
    output/ps_crossed_120_source_action/threshold_interpretation_scan.csv

mathematical construction:
  Use the Pati-Salam decomposition

    120 -> (1,2,2) + (15,2,2) + (6,1,1) + (10,1,1) + (10bar,1,1).

  The doublet fragments are in (1,2,2)+(15,2,2).  The color-triplet
  fragments sit inside the remaining PS pieces.  The component source
  ansatz is

    W_src =
      M_lock bar(Phi_T)^T U_T(W_kappa)^dagger Phi_T
      + M_lock bar(D)^T D
      + rho M_lock bar(Phi_T)^T C D,

  where the rho term is only a deterministic off-block leakage probe.  For
  kappa=100,

    W_kappa = [[0,1],[1e-2,0]].

numerical validation:
  At rho=0:

    F_norm_at_zero = 0
    triplet_inverse_subblock_residual_fro = 0
    triplet_unitary_residual_2norm = 6.245109e-19
    triplet_mass_singular_spread_over_Mlock = 3.330669e-16

  The doublet block is exactly diagonal.  In the off-block leakage scan:

    rho=1e-3:
      triplet inverse residual = 7.071068e-9
      doublet inverse residual = 5.000250e-7
      proxy worst 1e35 yr margin = 1.853023e11

    rho=1e-2:
      proton proxy remains safe, but doublet residual = 5.000250e-5,
      so it fails the 1e-6 doublet-preservation criterion.

threshold interpretation:
  With M_lock=3.887852e15 GeV and M_G=7.079458e15 GeV:

    constrained_nonpropagating_source:
      projected_l2 = 0
      within R=200 budget = True

    two_complete_5_plus_5bar_mediator_pairs:
      projected_l2 = 4.807407e-17
      within R=200 budget = True

    two_literal_triplet_mediator_pairs:
      projected_l2 = 1.357954e-1
      budget ratio = 270.36
      within R=200 budget = False

  Therefore the PS component source action is conditionally viable only as a
  constrained/auxiliary source or as a completed inert 5+5bar mediator
  package.  A literal triplet-only propagating PS mediator completion is a
  threshold no-go.

paper and ledger sync:
  Added the PS source-action audit to paper/gut_framework.tex.

  Recompiled paper/gut_framework.tex twice after the insertion.  The refreshed
  paper/gut_framework.pdf is 101 pages, and the log scan for LaTeX warnings,
  package warnings, overfull boxes, undefined references, and errors is clean.

  Added two ledger rows:

    Post-breaking PS crossed-120 source action realizes the projector without doublet mixing.
    Literal triplet-only crossed-120 mediator completion is threshold silent.

  The conditional theorem ledger now has 50 claims:

    FAIL: 1
    NO_GO: 7
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 32
    TUNED_FALLBACK: 3

current obstacle:
  The crossed 120 source action is now a valid PS-level constrained closure
  candidate, but it is still not a first-principles microscopic origin.  The
  remaining hard issue is deriving the constrained/auxiliary source, or the
  inert completed 5+5bar partner package, from a holomorphic UV action without
  reintroducing Landau-pole or doublet-flavor problems.

next attempted nontrivial idea:
  Build the completed inert-doublet partner action and compare it to a
  genuinely constrained auxiliary-source action.  The useful distinction is:
  a completed 5+5bar mediator is threshold silent but may affect UV
  perturbativity and doublet flavor; a constrained source is threshold silent
  but still needs a microscopic origin.

proposed next script:

    code/construct_completed_120_partner_action.py

verification plan:
  1. Add inert doublet partners for the two Julia defect triplet pairs and
     enforce a common M_lock.
  2. Check F-flatness, doublet off-block mixing, and whether the inert
     doublets can be symmetry-decoupled from physical Yukawa operators.
  3. Compute UV beta contribution of the completed package and Landau-pole
     ratio above M_G.
  4. Re-run the threshold and proton replay with any residual noncomplete
     splitting; if UV perturbativity fails, keep only the constrained-source
     branch as the conditional theorem path.

## 2026-05-09 00:39 Asia/Taipei heartbeat -- completed inert 5+5bar partner audit

status:
  The first-principles GUT derivation remains incomplete.  The literal
  triplet-only crossed-120 mediator no-go now has a minimal propagating repair:
  add inert doublet partners to make two mass-locked 5+5bar packages.  This
  repairs the one-loop nonuniversal threshold, but introduces a per-mille
  mass-locking condition and still does not derive the crossed projector.

new audit:
  Added:

    code/construct_completed_120_partner_action.py

  Outputs:

    output/completed_120_partner_action/summary.json
    output/completed_120_partner_action/report.md
    output/completed_120_partner_action/split_threshold_scan.csv
    output/completed_120_partner_action/uv_beta_scan.csv

mathematical construction:
  The completion is

    W_comp = W_T[crossed source] + M_L sum_a L_a Lbar_a,

  with two inert doublet pairs completing the two triplet mediator pairs.
  Exact threshold cancellation requires

    M_L = M_T = M_lock.

  At exact locking the two 5+5bar pairs give the universal threshold

    2 (b_T+b_D) log(M_G/M_lock)/(2 pi)
      = (0.190776, 0.190776, 0.190776),

  hence projected_l2 = 4.807407e-17.

mass-locking validation:
  Let xi = M_D/M_T.  The nonuniversal residual is

    ||P Delta(xi)||_2 = |log xi| ||P(2 b_D)||_2/(2 pi).

  For the R=200 budget 5.022739e-4:

    max |log xi| = 2.216814e-3
    xi window = [0.997785641, 1.002219273]
    percent window = 0.221927%

  Scan result:

    xi=0.998,0.999,1.000,1.001,1.002 pass.
    xi=0.995 and xi=1.005 fail.

inert grading:
  A post-GUT Z2_inert can decouple the added doublet partners:

    L_inert Lbar_inert: allowed
    16_i 16_j L_inert: forbidden
    H_phys_doublet Lbar_inert: forbidden
    Phi_T crossed-source mass block: allowed

  This protects the physical doublet Yukawa fit from inert partner pollution.

UV beta audit:
  If embedded as two 10_G copies:

    two_10G package alone: b10 = -22, no one-loop Landau pole.
    minimal Yukawa sector + two 10_G: b10 = 48,
      Lambda_LP/M_G = 224.621 > 200.

  The completed package is therefore UV-benign for the R=200 target in this
  restricted audit, unlike the previous large 54/210 drive-sector problem.

paper and ledger sync:
  Added the completed partner audit to paper/gut_framework.tex.

  Recompiled paper/gut_framework.tex twice after the insertion.  The refreshed
  paper/gut_framework.pdf is 101 pages, and the log scan for LaTeX warnings,
  package warnings, overfull boxes, undefined references, and errors is clean.

  Added two ledger rows:

    Inert completed 5+5bar partner package repairs the crossed-120 threshold.
    Inert completed 5+5bar partners can be freely split from the triplet mass.

  The conditional theorem ledger now has 52 claims:

    FAIL: 1
    NO_GO: 8
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 33
    TUNED_FALLBACK: 3

current obstacle:
  The threshold issue for a propagating crossed-120 completion can be repaired
  by mass-locked inert 5+5bar partners.  The remaining bottleneck is now
  microscopic: derive the crossed triplet source block and the inert partner
  mass-locking from a holomorphic post-GUT or Spin(10)-descended action,
  rather than imposing them as component-level constraints.

next attempted nontrivial idea:
  Search for a single holomorphic post-GUT link action that simultaneously
  generates the crossed triplet Julia block and locks the inert doublet partner
  masses.  The key creative element should be a common spurion or Lagrange
  multiplier enforcing both W_T and M_L=M_T, so the per-mille mass locking is
  no longer an independent tuning.

proposed next script:

    code/derive_crossed_120_link_locking_action.py

verification plan:
  1. Write a holomorphic link/driver superpotential with a common singlet
     spurion S_lock coupling to triplet Julia fields and inert doublet
     partners.
  2. Solve F-flatness to check whether W_T=|A><B|+epsilon|B><A| and M_L=M_T
     follow from the same equations.
  3. Compute Hessian eigenvalues and off-block doublet mixing.
  4. Recompute split_threshold_scan under small allowed deformations of the
     lock equations; if the F-term lock only fixes masses to O(1%), classify
     the completed partner branch as tuned fallback.

## 2026-05-09 00:48 Asia/Taipei heartbeat -- crossed 120 link-locking action

status:
  The first-principles GUT derivation remains incomplete.  The common-spurion
  link action can derive the crossed inverse block and a shared mass scale, but
  pure holomorphic F-term constraints are not enough to guarantee the unitary
  mass lock needed for threshold safety.  A D-term/Kahler/NLSM or composite
  unitary constraint is still required.

new audit:
  Added:

    code/derive_crossed_120_link_locking_action.py

  Outputs:

    output/crossed_120_link_locking_action/summary.json
    output/crossed_120_link_locking_action/report.md
    output/crossed_120_link_locking_action/holomorphic_moduli_deformation_scan.csv

link action:
  The tested holomorphic action is

    W =
      Tr X(AB-I) + Tr Y(PBP-W_kappa) + Z(S_lock-M_lock)
      + S_lock [bar(Phi_T)^T A Phi_T + L_inert Lbar_inert].

  The constraints AB=I and PBP=W_kappa derive the crossed inverse triplet
  block.  The common S_lock ties the triplet-link and inert-doublet mass
  scales.

reference-point validation:
  At A0=U(W_kappa)^dagger and B0=U(W_kappa):

    constraint_residual = 8.831917e-19
    unitarity_residual_2norm = 6.245109e-19
    zero_field_matter_F_norm = 0

  With driver fields X=Y=Z=0, all nonconstraint F-terms vanish at the
  zero-field point.

constraint geometry:
  The linearized holomorphic constraint system has

    real variables = 64
    real equations = 40
    real rank = 40
    real nullity = 24

  This proves the holomorphic constraints fix the inverse block but leave
  residual moduli.

moduli deformation scan:
  Exact deformations with AB=I and PBP=W_kappa preserved at ~1e-16 give:

    amplitude=1e-3:
      max |log singular| = 4.764397e-4
      inside mass-lock window = True

    amplitude=3e-3:
      max |log singular| = 1.429323e-3
      inside mass-lock window = True

    amplitude=1e-2:
      max |log singular| = 4.764439e-3
      inside mass-lock window = False

  Since the completed partner branch allows only

    max |log xi| = 2.216814e-3,

  generic holomorphic moduli can break threshold-safe mass locking.

paper and ledger sync:
  Added the link-locking audit to paper/gut_framework.tex.

  Recompiled paper/gut_framework.tex twice after the insertion.  The refreshed
  paper/gut_framework.pdf is 101 pages, and the log scan for LaTeX warnings,
  package warnings, overfull boxes, undefined references, and errors is clean.

  Added two ledger rows:

    Common-spurion crossed-120 link action derives the inverse block and shared mass scale.
    Pure holomorphic crossed-120 link F-terms are sufficient for threshold-safe mass locking.

  The conditional theorem ledger now has 54 claims:

    FAIL: 1
    NO_GO: 9
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 34
    TUNED_FALLBACK: 3

current obstacle:
  The current crossed-120 completion has a precise conditional form:
  holomorphic link constraints plus a common S_lock plus inert completed
  5+5bar partners.  The remaining obstacle is deriving the unitary constraint
  on the link from a microscopic D-term/Kahler/composite mechanism rather than
  imposing it as an NLSM constraint.

next attempted nontrivial idea:
  Build a D-term/Kahler quotient or composite meson model whose moduli space
  contains a unitary link variable with PBP=W_kappa.  The goal is to replace
  the imposed NLSM unitarity condition by an orbit-stabilizer or strong-sector
  quotient that leaves only unitary link moduli and keeps the inert 5+5bar
  mass lock.

proposed next script:

    code/construct_unitary_link_dterm_quotient.py

verification plan:
  1. Define a toy U(4)_L x U(4)_R link field with D-flat constraint
     L^\dagger L = I up to gauge quotient.
  2. Add holomorphic drivers for P L P = W_kappa and common S_lock.
  3. Compute tangent rank after quotienting gauge/orbit directions and verify
     that nonunitary holomorphic deformations are removed.
  4. Re-run mass-lock and threshold scans under the remaining quotient moduli.
     If any residual physical modulus violates max |log xi|<2.216814e-3,
     classify the branch as an NLSM assumption rather than a derived action.

## 2026-05-09 00:52 Asia/Taipei heartbeat -- unitary link D-term quotient audit

status:
  The first-principles GUT derivation remains incomplete, but the previous
  "pure F-term is insufficient" obstruction has a local resolution.  A
  D-term/Kahler quotient imposing B^\dagger B=I removes the dangerous
  nonunitary holomorphic moduli and leaves only unitary completion moduli,
  which do not split the singular values or violate the completed-partner
  mass-locking window.

new audit:
  Added:

    code/construct_unitary_link_dterm_quotient.py

  Outputs:

    output/unitary_link_dterm_quotient/summary.json
    output/unitary_link_dterm_quotient/report.md
    output/unitary_link_dterm_quotient/finite_unitary_completion_scan.csv

D-term/Kahler quotient:
  Impose the moment-map constraint

    mu = B^\dagger B - I = 0

  and then the holomorphic fixed-block driver

    P B P = W_kappa.

  On the 32 real components of B:

    D-term real equations = 16
    D-term linear rank = 16
    D-flat tangent real dimension = 16

  On this D-flat tangent space:

    fixed-block real equations = 8
    fixed-block rank = 7
    residual unitary moduli = 9

  The rank is 7 rather than 8 because W_kappa lies on the contraction
  boundary ||W_kappa||_2=1.

finite unitary completion validation:
  Random finite defect-space unitary completions with angles from 1e-6 to 1
  obey:

    fixed_block_residual_fro = 0
    max unitarity_residual_2norm = 1.784572e-15
    max |log singular| <= 6.661338e-16

  Therefore all sampled completions remain inside the completed-partner
  mass-lock window

    max |log xi| = 2.216814e-3.

paper and ledger sync:
  Added the D-term/Kahler quotient audit to paper/gut_framework.tex.

  Recompiled paper/gut_framework.tex twice after the insertion.  The refreshed
  paper/gut_framework.pdf is 102 pages, and the log scan for LaTeX warnings,
  package warnings, overfull boxes, undefined references, and errors is clean.

  Added one ledger row:

    D-term/Kahler quotient removes dangerous crossed-120 link moduli.

  The conditional theorem ledger now has 55 claims:

    FAIL: 1
    NO_GO: 9
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 35
    TUNED_FALLBACK: 3

current obstacle:
  The unitary link is now locally derived as a D-term/Kahler quotient ansatz,
  but not yet as a microscopic first-principles sector.  The remaining
  obstacle is to realize this quotient from a concrete strong/composite sector
  or an explicit gauged linear sigma model with controlled UV beta function.

next attempted nontrivial idea:
  Promote the quotient to a microscopic GLSM/composite model: introduce
  bifundamental fields Q,\tilde Q under a hidden U(4) gauge group whose
  meson B=Q\tilde Q/f^2 becomes the unitary link after D-flatness and
  quotienting.  Then check whether the hidden gauge coupling and extra matter
  can remain perturbative or safely confined below the GUT cutoff.

proposed next script:

    code/construct_composite_unitary_link_glsm.py

verification plan:
  1. Define hidden-gauge charges for Q,\tilde Q and the visible source fields.
  2. Derive the D-flat quotient and identify the meson coordinate B.
  3. Check that PBP=W_kappa can be imposed by holomorphic drivers without
     reintroducing nonunitary moduli.
  4. Compute hidden-sector beta functions and any SM/GUT threshold
     contribution.  If the hidden sector must be strongly coupled below M_G,
     classify it as a composite EFT assumption rather than an elementary UV
     completion.

## 2026-05-09 01:03 Asia/Taipei heartbeat -- composite unitary-link hidden GLSM audit

status:
  The first-principles GUT derivation remains incomplete, but the unitary-link
  origin is now sharper.  The D-term/Kahler quotient has a concrete hidden
  U(4)_H composite/GLSM caricature whose meson reproduces the locked unitary
  link with zero visible threshold.  This removes the immediate visible
  threshold and UV-Landau obstruction for the link variable, but it does not
  yet prove the full nonperturbative hidden dynamics.

new audit:
  Added:

    code/construct_composite_unitary_link_glsm.py

  Outputs:

    output/composite_unitary_link_glsm/summary.json
    output/composite_unitary_link_glsm/report.md
    output/composite_unitary_link_glsm/finite_meson_samples.csv
    output/composite_unitary_link_glsm/hidden_beta_scan.csv

mathematical construction:
  Introduce a visible-singlet hidden U(4)_H sector with Q and Qtilde and define
  the link meson

    B = Qtilde Q / f^2.

  On the locked-radial branch

    Q = f I_4,
    Qtilde = f B,
    B in U(4),

  the hidden moment maps vanish:

    Q Q^dagger - Qtilde^dagger Qtilde = 0,
    Q^dagger Q - Qtilde Qtilde^dagger = 0.

  The same holomorphic driver then imposes

    P B P = W_kappa.

  Dimension bookkeeping:

    raw Q,Qtilde real components = 64
    hidden D-term rank = 16
    hidden gauge orbit rank = 16
    radial-lock rank = 16
    unitary-link real dimension = 16
    fixed-block rank on unitary tangent = 7
    residual unitary moduli = 9

numerical verification:
  Finite meson samples using the audited unitary completions give:

    all_finite_meson_samples_dflat_and_locked = True
    max D residual = 1.778812e-15
    max unitarity residual = 1.778803e-15
    max |log singular| = 8.881784e-16
    completed-partner lock window = 2.216814e-3
    visible threshold vector = (0,0,0)

hidden beta audit:
  With convention

    d alpha_H^{-1}/d log mu = - b_H/(2 pi),
    b_H = N_f - 3 N_c,  N_c=4,

  the minimal N_f=4 route has

    b_H = -8,
    phase = Nf=Nc quantum-deformed/constrained meson.

  It is UV-Landau safe to R=200, but should be interpreted as a constrained
  composite meson branch rather than a weakly coupled UV proof.

  The N_f=8 route has

    b_H = -4,
    phase = inside conformal window.

  This is the cleaner microscopic direction if hidden spectators are allowed.

paper and ledger sync:
  Added the hidden U(4)_H meson audit to paper/gut_framework.tex in the
  crossed-120/unitary-link proof chain.

  Regenerated the conditional theorem ledger.  It now has 56 claims:

    FAIL: 1
    NO_GO: 9
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 36
    TUNED_FALLBACK: 3

  New ledger row:

    Hidden U(4) composite GLSM can realize the unitary crossed-120 link locally.

  The TeX draft was compiled twice from the paper directory.  The refreshed
  paper/gut_framework.pdf has 103 pages.  A log scan for Warning, undefined,
  Overfull, Underfull, Error, and Fatal returned no matches.

current obstacle:
  O3 is reduced but not closed.  The unitary link has a threshold-silent
  composite meson realization, yet the actual nonperturbative hidden-sector
  dynamics, radial stabilization, and compatibility with the rest of A5--A7
  still need to be derived rather than assumed.

next attempted nontrivial idea:
  Decide whether to make the hidden link branch an N_f=N_c quantum-deformed
  meson model or an N_f=8 conformal-window model.  The sharper route is:

    1. write a Seiberg-style effective superpotential with meson B and
       baryon/determinant constraint for N_f=N_c;
    2. add radial/source drivers and check F-flatness plus D-flatness;
    3. verify that the determinant/quantum constraint does not force
       det B away from the unitary completions;
    4. if N_f=4 fails, switch to N_f=8 and audit spectator decoupling,
       conformal anomalous dimensions, and induced visible thresholds.

proposed next script:

    code/construct_quantum_deformed_link_moduli.py

verification plan:
  1. Use B=Qtilde Q/f^2 with det B and baryon variables for the N_f=N_c hidden
     branch.
  2. Check whether the unitary completions satisfy the quantum-deformed
     constraint after allowed baryon vevs.
  3. Compute the Hessian of the meson/baryon/radial driver sector and verify
     that no nonunitary light moduli reappear.
  4. Record whether this closes O3 conditionally, or whether the model must
     move to the N_f=8 conformal-window branch.

## 2026-05-09 01:15 Asia/Taipei heartbeat -- quantum-deformed hidden-link moduli audit

status:
  The task is still incomplete.  The N_f=N_c hidden-SQCD quantum deformation is
  compatible with the required unitary crossed-120 link, but it does not derive
  the unitary lock by itself.  This is a useful split result: it validates the
  hidden composite branch as a consistent moduli-space embedding, while adding
  a no-go against using the quantum deformation alone to close O3.

new audit:
  Added:

    code/construct_quantum_deformed_link_moduli.py

  Outputs:

    output/quantum_deformed_link_moduli/summary.json
    output/quantum_deformed_link_moduli/report.md
    output/quantum_deformed_link_moduli/finite_quantum_samples.csv

mathematical construction:
  For hidden SU(4) SQCD with N_f=N_c=4, use the gauge-invariant moduli

    M = Qtilde Q,
    Baryon = calB,
    anti-Baryon = calBtilde,

  with quantum-deformed constraint

    det M - calB calBtilde = Lambda_H^8.

  In dimensionless variables

    m = M/f^2,
    beta = calB/f^4,
    betatilde = calBtilde/f^4,

  the tested equations are

    det m - beta betatilde = (Lambda_H/f)^8,
    P m P = W_kappa.

  For each sampled unitary link m, choose

    beta = betatilde = sqrt(det m - (Lambda_H/f)^8).

numerical verification:
  The samples use Lambda_H/f in {0.3, 0.7, 1.0} and the same unitary
  completion angle grid as the D-term quotient audit.  Results:

    all_unitary_completions_satisfy_quantum_constraint_with_baryons = True
    max quantum constraint residual = 2.220446e-16
    max baryon magnitude = 1.402261
    visible threshold vector = (0,0,0)

linearized rank audit:
  Holomorphic fixed-block plus quantum-deformed constraint:

    complex variables = 18
    complex constraints = 5
    complex rank = 5
    complex nullity = 13
    real nullity = 26

  With the D-term/radial unitary lock retained and baryon variations included:

    real variables = 20
    real rank = 9
    real nullity = 11

  Therefore the quantum deformation removes no dangerous nonunitary directions
  by itself; the D-term/radial unitary lock removes 15 extra real moduli in
  this linearized comparison.

paper and ledger sync:
  Added the quantum-deformed hidden-link moduli audit to
  paper/gut_framework.tex.

  Added two ledger rows:

    Nf=Nc quantum-deformed hidden moduli are compatible with the unitary link.
    Nf=Nc quantum deformation alone enforces the unitary crossed-120 link.

  The first is PASS_CONDITIONAL; the second is NO_GO.  The conditional theorem
  ledger now has 58 claims:

    FAIL: 1
    NO_GO: 10
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 37
    TUNED_FALLBACK: 3

  The TeX draft was compiled twice from the paper directory.  The refreshed
  paper/gut_framework.pdf has 103 pages.  A log scan for Warning, undefined,
  Overfull, Underfull, Error, and Fatal returned no matches.

current obstacle:
  O3 remains open in its strong form.  The quantum-deformed hidden moduli space
  allows the unitary link, but unitarity still comes from the D-term/Kahler or
  radial-lock sector rather than from the holomorphic quantum constraint.

next attempted nontrivial idea:
  Make the radial/unitarity lock itself dynamical inside the hidden model.
  The least artificial route is a hidden vectorlike pair plus singlet/radial
  driver sector that fixes Q^\dagger Q and Qtilde Qtilde^\dagger without
  adding visible thresholds.  If that cannot be made holomorphic enough, move
  to the N_f=8 conformal-window branch and use anomalous dimensions to make
  the unitary-link constraint an IR-attractive fixed manifold.

proposed next script:

    code/construct_hidden_radial_lock_sector.py

verification plan:
  1. Write the minimal hidden-source/radial driver variables and their charge
     assignments.
  2. Linearize F- and D-flatness around Q=fI, Qtilde=fB and compute whether
     radial/nonunitary modes get masses.
  3. Check that the remaining light modes are only unitary link moduli plus
     hidden singlets.
  4. Confirm again that the induced visible threshold vector is zero and that
     the hidden beta function remains safe to R=200.

## 2026-05-09 01:22 Asia/Taipei heartbeat -- hidden radial-lock D-term sector

status:
  The task is still incomplete as an unconditional first-principles GUT, but
  O3 has been narrowed again.  The missing unitary lock can be realized by a
  hidden radial/D-term moose at the finite-rank component level.  This is the
  cleanest current A5-A6 closure: the remaining caveat is the fully propagating
  endpoint gauge/vectorlike completion, not the link geometry itself.

new audit:
  Added:

    code/construct_hidden_radial_lock_sector.py

  Outputs:

    output/hidden_radial_lock_sector/summary.json
    output/hidden_radial_lock_sector/report.md
    output/hidden_radial_lock_sector/finite_radial_lock_samples.csv
    output/hidden_radial_lock_sector/rank_audit.csv
    output/hidden_radial_lock_sector/charge_table.csv

mathematical construction:
  Use hidden bifundamental matrices Q and Qtilde with link meson

    B = Qtilde Q / f^2.

  The radial/hidden moment maps are

    mu_L = Q Q^dagger - f^2 I_4,
    mu_R = Qtilde^dagger Qtilde - f^2 I_4,
    mu_H = Q^dagger Q - Qtilde Qtilde^dagger.

  On the branch

    Q = f I_4,
    Qtilde = f B,
    B in U(4),

  all moment maps vanish.  The hidden U(4)_H quotient removes the internal
  frame, leaving B as the physical constrained source/link coordinate.

rank and Hessian audit:
  Linearizing on the 64 real components of (Q,Qtilde):

    radial D-term rank = 32
    hidden moment rank = 16
    combined D rank = 32
    combined D nullity before quotient = 32
    hidden gauge orbit rank = 16
    residual after radial D and hidden quotient = 16

  The residual 16 real dimensions are exactly dim_R U(4).  Imposing the
  visible fixed block gives:

    fixed-block rank on residual link = 7
    residual unitary completion moduli = 9

finite numerical verification:
  For the same unitary-completion angle grid:

    all_finite_samples_Dflat_unitary_and_locked = True
    max D residual = 2.220797e-15
    max |log singular| = 1.221245e-15
    completed-partner lock window = 2.216814e-3
    visible threshold vector = (0,0,0)
    hidden SU(4)_H beta b = -8

paper and ledger sync:
  Added the radial D-term moose audit to paper/gut_framework.tex.

  Added one ledger row:

    Hidden radial D-term moose dynamically realizes the crossed-120 unitary lock.

  The conditional theorem ledger now has 59 claims:

    FAIL: 1
    NO_GO: 10
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 38
    TUNED_FALLBACK: 3

  The TeX draft was compiled twice from the paper directory.  The refreshed
  paper/gut_framework.pdf has 104 pages.  A log scan for Warning, undefined,
  Overfull, Underfull, Error, and Fatal returned no matches.

current obstacle:
  O3 is now reduced to a UV-completion caveat: if endpoint copy groups are made
  fully propagating gauge groups, one must add vectorlike/anomaly-completing
  hidden singlet matter and verify that it remains threshold-silent and safe
  to R=200.  The local D-term geometry itself passes.

next attempted nontrivial idea:
  Build the vectorlike endpoint-gauge completion card.  The goal is not to add
  new visible matter, but to show that any endpoint-gauge anomaly completion is
  entirely visible-singlet, vectorlike, and either asymptotically free or
  safely below the R=200 Landau target.

proposed next script:

    code/audit_endpoint_vectorlike_completion.py

verification plan:
  1. List the endpoint U(4)_L x U(4)_R x U(4)_H charges for Q,Qtilde and the
     required conjugate/vectorlike partners.
  2. Compute cubic anomaly proxies for each hidden copy gauge factor.
  3. Compute one-loop hidden beta coefficients for the minimal vectorlike
     completion.
  4. Confirm visible Spin(10) threshold vector remains zero, or classify any
     nonzero visible charge as a no-go.

## 2026-05-09 01:31 Asia/Taipei heartbeat -- endpoint vectorlike completion audit

status:
  The task remains incomplete as a full first-principles GUT, but the A5-A6
  hidden unitary-link sector is now conditionally closed at the finite-rank
  action-bookkeeping level.  Raw endpoint gauging is anomalous; the minimal
  vectorlike endpoint completion cancels the anomalies, is one-loop beta-safe
  to R=200, and remains visible-threshold silent.

new audit:
  Added:

    code/audit_endpoint_vectorlike_completion.py

  Outputs:

    output/endpoint_vectorlike_completion/summary.json
    output/endpoint_vectorlike_completion/report.md
    output/endpoint_vectorlike_completion/field_content.csv
    output/endpoint_vectorlike_completion/anomaly_audit.csv
    output/endpoint_vectorlike_completion/beta_audit.csv
    output/endpoint_vectorlike_completion/visible_threshold_audit.csv

field content:
  Raw hidden radial-link fields:

    Q       ~ (4_L, bar4_H, 1)
    Qtilde  ~ (1, 4_H, bar4_R)

  Vectorlike completion:

    Qc        ~ (bar4_L, 4_H, 1)
    Qtilde_c  ~ (1, bar4_H, 4_R)

  All fields are visible Spin(10) singlets.

anomaly audit:
  Raw endpoint gauging gives cubic anomaly proxies:

    A_L = +4
    A_H = 0
    A_R = -4

  Therefore raw endpoint gauging is a no-go.  With Qc and Qtilde_c included:

    A_L = A_H = A_R = 0.

beta and threshold audit:
  Using

    b = sum_R T(R) - 3 C_2(SU(4)),
    T(4)=1/2,
    C_2(adj)=4,

  the vectorlike-completed hidden beta coefficients are:

    b_L = -8
    b_H = -4
    b_R = -8

  With convention d alpha^{-1}/d log mu = -b/(2pi), there is no one-loop UV
  Landau obstruction before R=200.  Since all endpoint-completion fields are
  visible singlets:

    visible threshold vector = (0,0,0).

paper and ledger sync:
  Added the endpoint vectorlike completion audit to paper/gut_framework.tex.

  Added two ledger rows:

    Raw endpoint gauging of the hidden radial link is anomaly-free.
    Vectorlike endpoint completion is anomaly-free, beta-safe, and threshold-silent.

  The first is NO_GO; the second is PASS_CONDITIONAL.  The conditional theorem
  ledger now has 61 claims:

    FAIL: 1
    NO_GO: 11
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 39
    TUNED_FALLBACK: 3

  The TeX draft was compiled twice from the paper directory.  The refreshed
  PDF has 104 pages, and the log scan found no Warning/undefined/Overfull/
  Underfull/Error/Fatal lines.

current obstacle:
  The A5-A6 hidden unitary-link sector is now conditionally consistent at the
  local action/rank/anomaly/beta/threshold level.  The main remaining blockers
  are therefore again phenomenological and reproducibility-side:

    O1. full joint CKM/PMNS/flavor fit;
    O2. channel-specific dressed d=5 proton decay with physical flavor,
        soft spectrum, and lattice/chiral inputs.

  A residual theoretical caveat remains: the global nonperturbative hidden
  dynamics beyond the finite-rank D-term/vectorlike completion card is not a
  complete UV theorem.

next attempted nontrivial idea:
  Return to the phenomenological bottleneck and build a reproducible full
  flavor + d=5 pipeline around the now-stabilized hidden-link sector.  The
  most efficient route is not another toy Wilson proxy, but a single benchmark
  card carrying Y_u,Y_d,Y_e,Y_nu, CKM/PMNS observables, triplet Wilson tensors,
  soft dressing inputs, and Knu/e pi widths.

proposed next script:

    code/build_full_flavor_d5_pipeline.py

verification plan:
  1. Load the current best two-kernel/shadow/contact flavor cards and exact
     unitary-link triplet source.
  2. Fit or score all SM charged masses, CKM, PMNS, and neutrino splittings in
     one table.
  3. Construct C_5L and C_5R in the same field basis, rotate to mass basis,
     and apply a documented soft-dressing card.
  4. Export a supplemental reproducibility package: matrices, Wilson tensors,
     channel widths, thresholds, and all input constants.

## 2026-05-09 02:02 Asia/Taipei heartbeat -- full flavor plus dressed d=5 closure pipeline

status:
  The task remains incomplete as an unconditional GUT.  The hidden-link
  endpoint/vectorlike sector is locally closed, so the bottleneck is now
  decisively phenomenological: full flavor plus dressed dimension-five proton
  decay.

new closure pipeline:
  Added:

    code/build_full_flavor_d5_pipeline.py

  Outputs:

    output/full_flavor_d5_pipeline/summary.json
    output/full_flavor_d5_pipeline/report.md
    output/full_flavor_d5_pipeline/candidate_scoreboard.csv
    output/full_flavor_d5_pipeline/component_status.csv
    output/full_flavor_d5_pipeline/input_manifest.csv

mathematical bridge:
  The pipeline uses the same mass-basis Wilson definitions as the paper:

    C5L^{abcd} = sum_AB (Y_QQ^A)_{ij} W_AB (Y_QL^B)_{kl}
                 U_Q^{ia} U_Q^{jb} U_Q^{kc} U_L^{ld}

    C6_ch = D_ch C5_ch,
    Gamma_ch = K_ch |C6_ch|^2.

  Hence a lifetime margin mu=tau/tau_target below one requires a common
  amplitude suppression mu^{-1/2}.  This gives a direct numerical bridge
  between the flavor/Wilson score and the proton lifetime target.

numerical result:
  The exact reproducibility card passes exact-input and PMNS checks, and the
  current Knu bound passes with margin 1.113033.  However:

    baseline CKM score = 5.449970e+00
    operator strict closures = 0
    operator loose closures = 0
    best operator CKM score = 1.041311e-03
    best operator future Knu margin = 3.200720e-01
    best operator suppression still needed = 1.767568
    publication-level closure = False

  Therefore the current branch has a reproducible no-closure certificate for
  simultaneous full flavor and future-stress dressed d=5 proton safety.  This
  is not a refutation of the conditional EFT branch; it is a clean diagnosis
  that the current CP1 two-kernel/finite-Clebsch profiles are not enough.

paper and ledger sync:
  Added a new TeX proposition, "Full flavor plus dressed d=5 closure
  pipeline", recording the suppression rule and candidate scoreboard.

  Added a theorem-ledger row:

    Full flavor plus dressed d=5 pipeline is publication-complete.

  Its status is NO_GO.  The conditional theorem ledger now has 62 claims:

    FAIL: 1
    NO_GO: 12
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 39
    TUNED_FALLBACK: 3

  The TeX draft compiled twice from the paper directory after this update.  The
  refreshed PDF has 105 pages, and the log scan found no Warning/undefined/
  Overfull/Underfull/Error/Fatal lines.

current obstacle:
  The bottleneck is now sharper than "do flavor and proton decay": one needs a
  triplet-sector mechanism that lowers the Knu Wilson amplitude by at least a
  factor of roughly 1.77 at the best operator-level flavor point, while also
  nudging the CKM score below 1e-3 and preserving mass/seesaw quality.

next attempted nontrivial idea:
  Use the already discovered antisymmetric 120-like QQ Knu null and crossed
  120A/120B LLLL+RRRR null as the next constructive direction.  The next useful
  script should not add arbitrary triplet matrices; it should build a
  flavor-compatible 10+126bar+120+120' Clebsch card whose triplet subblock lies
  near the component nullspace while its doublet subblock keeps the best CKM
  point.

proposed next script:

    code/fit_clebsch_null_flavor_d5.py

verification plan:
  1. Start from the best operator CKM row in
     output/full_flavor_d5_pipeline/candidate_scoreboard.csv.
  2. Parameterize triplet Clebsch angles around the antisymmetric QQ and crossed
     120A/120B null directions, with the doublet Yukawa sector held to the
     existing flavor score.
  3. Recompute C5L and C5R in the same mass basis; require both LLLL Knu and
     RRRR uusd channels to improve.
  4. Accept only rows with CKM score < 1e-3, mass score <= 0.2, seesaw residual
     < 1e-10, and future Knu margin > 1.

## 2026-05-09 08:06 Asia/Taipei heartbeat -- Clebsch-null flavor/d5 bridge

status:
  The task remains incomplete as a first-principles GUT.  The full flavor plus
  dressed d=5 closure pipeline gave a no-closure result for finite
  CP1/two-kernel Clebsch profiles, so this heartbeat tested the more
  structured crossed-120 nullspace target.

new bridge script:
  Added:

    code/fit_clebsch_null_flavor_d5.py

  Outputs:

    output/clebsch_null_flavor_d5/summary.json
    output/clebsch_null_flavor_d5/report.md
    output/clebsch_null_flavor_d5/closure_rows.csv

mathematical idea:
  Use the component-level identity

    Y_QQ^T pure antisymmetric 120-like => sym(Y_QQ^T)=0

  so the LLLL Knu tensor vanishes.  Then choose the 10-5bar triplet source in
  the crossed 120_B-like direction to null the monitored RRRR uusd tensor.  A
  finite mass lift

    W_kappa = U diag(1,1/kappa,1/kappa,1/kappa) V^dagger

  leaks only at O(1/kappa).

numerical result:
  Ordinary finite doublet-reused Clebsch profiles still fail future d=5:

    ordinary best CKM future Knu margin = 2.986321e-01
    ordinary source-consistent future Knu margin = 3.200720e-01

  Accepting the crossed 120A/120B post-Spin(10)/constrained projector gives:

    kappa=30 future Knu margin  = 1.668117e+10
    kappa=100 future Knu margin = 1.853464e+11
    loose conditional closures = 2
    strict conditional closures = 0

  Therefore the crossed projector conditionally closes the dressed d=5 gap,
  but does not close the paper.  The source-consistent CKM score remains

    chi_CKM^2 = 1.453203e-03,

  so it misses the strict 1e-3 target by a factor 1.453203.

selection-rule caveat:
  The crossed projector is not enforceable by a field-only unbroken Spin(10)
  grading once both 16 16 120_A and 16 16 120_B Yukawa terms are allowed.  It
  must be treated as a post-Spin(10)-breaking Pati-Salam/constrained
  triplet-sector projector unless an explicit stronger Higgs/source symmetry is
  constructed.

paper and ledger sync:
  Added a new TeX proposition, "Clebsch-null flavor/d=5 bridge".

  Added a theorem-ledger row:

    Crossed-120 Clebsch-null bridge closes the d=5 gap without closing strict flavor.

  Its status is PASS_CONDITIONAL.  The conditional theorem ledger now has 63
  claims:

    FAIL: 1
    NO_GO: 12
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 40
    TUNED_FALLBACK: 3

  TeX compiled cleanly after the sync pass:

    pdflatex x2 from paper/
    PDF pages: 106
    log scan for Warning/undefined/Overfull/Underfull/Error/Fatal: clean

current obstacle:
  The proton-side gap is now conditionally closed if the crossed 120 projector
  is accepted, so the sharp remaining task is to lower the source-consistent
  CKM score by about 31.2 percent, from 1.453203e-3 to below 1e-3, without
  leaving the crossed projector source label or spoiling the mass score.

next attempted nontrivial idea:
  Fit a small doublet-only deformation around the source-consistent
  d5_both_F_minus_0 row while freezing the crossed triplet projector.  This
  should be framed as a 10+126bar+120+120' doublet-Higgs mixing correction,
  not as a free triplet Wilson retuning.

proposed next script:

    code/fit_source_consistent_ckm_with_crossed120.py

verification plan:
  1. Start from the d5_both_F_minus_0 matrix card.
  2. Allow only doublet-sector Clebsch/mixing perturbations that preserve the
     crossed 120A/120B triplet source assignment.
  3. Require CKM score < 1e-3, mass score <= 0.2, seesaw residual < 1e-10.
  4. Reuse the crossed-projector kappa=30 leakage row for d=5 and verify that
     the projected threshold remains zero in the complete-degenerate branch.

## 2026-05-09 09:11 Asia/Taipei heartbeat -- Source-consistent CKM repair with crossed-120 frozen

status:
  The full first-principles GUT task is still incomplete, but the previous
  strict flavor-plus-d5 numerical bottleneck has been locally closed under the
  already stated crossed-120 conditional assumption.

new script:

    code/fit_source_consistent_ckm_with_crossed120.py

outputs:

    output/source_consistent_ckm_crossed120/summary.json
    output/source_consistent_ckm_crossed120/report.md
    output/source_consistent_ckm_crossed120/scan_rows.csv

mathematical idea:
  Freeze the source-consistent CP1/operator tensors H,F,G_A,G_B from the
  d5_both_F_minus_0 card and freeze the crossed 120_A/120_B triplet projector
  at kappa=30.  Vary only the doublet-Higgs mixing coefficients

    r_u,r_d,a_u,b_u,a_d,b_d,a_e,b_e,a_nu,b_nu.

  This tests whether the CKM miss is a doublet-mixing artifact rather than a
  proton-side Wilson obstruction.  The d5 margin is not retuned.

numerical result:
  The source seed was

    CKM score  = 1.453203e-03
    mass score = 1.602662e-01
    crossed d5 future margin = 1.668117e10
    seesaw residual = 5.859e-12.

  The best mass-valid local doublet refit gives

    CKM score  = 7.634719e-04
    mass score = 1.490597e-01
    crossed d5 future margin = 1.668117e10
    seesaw residual = 5.174e-12
    ||delta x||/||x0|| = 4.995e-02.

  There are 3 sampled strict conditional closures satisfying

    CKM < 1e-3,
    mass score < 0.2,
    seesaw residual < 1e-10,
    d5 future margin > 1.

interpretation:
  This is a local conditional closure, not a publication-level or
  first-principles completion.  It still relies on the crossed 120_A/120_B
  projector, which is forbidden by a field-only unbroken Spin(10) grading and
  must be derived from a post-Spin(10)-breaking constrained/source mechanism.

paper and ledger sync:
  Added a TeX proposition,

    Source-consistent CKM repair with crossed 120 frozen.

  Added a theorem-ledger row:

    Source-consistent doublet-only CKM repair closes strict flavor with frozen
    crossed-120 d=5 projector.

  The theorem ledger now has 64 claims:

    FAIL: 1
    NO_GO: 12
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 41
    TUNED_FALLBACK: 3

  TeX compiled cleanly after the sync pass:

    pdflatex x2 from paper/
    PDF pages: 106
    log scan for Warning/undefined/Overfull/Underfull/Error/Fatal: clean

current obstacle:
  The numerical flavor+d5 bottleneck is now conditionally closed.  The sharp
  remaining physics bottleneck is action-level derivation of the crossed
  120_A/120_B triplet projector, compatible with the doublet-only mixing refit,
  threshold silence, and the existing source/constrained-sector UV logic.

next attempted nontrivial idea:
  Construct an explicit post-Spin(10) Pati-Salam constrained-source
  superpotential that enforces crossed triplet pairing while leaving the
  doublet sector free to realize the new local CKM refit.  The candidate
  should separate triplet source labels from doublet Higgs mixing by a
  source/link grading rather than by a forbidden field-only Spin(10) charge.

proposed next script:

    code/audit_crossed120_action_level_source_symmetry.py

verification plan:
  1. Define PS-fragment source charges for 120_A and 120_B triplet fragments,
     doublet fragments, and link/driver fields.
  2. Require the crossed triplet mass block allowed, same-source triplet blocks
     forbidden or lifted, and all doublet-mixing operators needed by the
     CKM-refit card allowed.
  3. Build the component Hessian and verify the triplet projector rank,
     threshold vector, and finite-leakage d5 margin.
  4. Replay the local CKM-refit Yukawa matrices with the derived source
     selection rules and check that the theorem-ledger PASS_CONDITIONAL row is
     not merely imposed by hand.

## 2026-05-09 09:41 Asia/Taipei heartbeat -- crossed-120 action-level source symmetry

status:
  The task is still incomplete as a first-principles GUT derivation.  This
  heartbeat upgrades the crossed 120_A/120_B flavor+d5 repair from a naked
  imposed projector to a conditional post-Spin(10)-breaking Pati-Salam
  source/spurion selection rule.

new artifact:
  Added

    code/audit_crossed120_action_level_source_symmetry.py

  with outputs

    output/crossed120_action_level_source_symmetry/summary.json
    output/crossed120_action_level_source_symmetry/report.md
    output/crossed120_action_level_source_symmetry/operator_ledger.csv
    output/crossed120_action_level_source_symmetry/charge_table.csv.

mathematical idea:
  Use a post-breaking source grading

    U(1)_R x Z4_src x Z2_frag x Z2_inert

  acting on PS fragments/sources rather than on a single unbroken Spin(10)
  multiplet.  The allowed operator classes are

    Y_QQ_A B_QQ T_A,
    Y_QL_B B_QL T_B,
    Y_D_A B_16_16 D_A,
    Y_D_B B_16_16 D_B,
    S_AB Tbar_A T_B,
    S_BA Tbar_B T_A,
    S_lock L Lbar.

  The forbidden classes include same-source triplet bare masses, wrong
  crossed Yukawas, inert Yukawa leakage, and triplet-doublet off-block mixing:

    Tbar_A T_A,
    Tbar_B T_B,
    Y_QQ_B B_QQ T_B,
    Y_QL_A B_QL T_A,
    B_16_16 L,
    S_lock D_A Lbar,
    S_lock T_A D_A.

numerical verification:
  The operator ledger passes all fourteen audited classes:

    operator_ledger_passes = true.

  The local source-consistent CKM+d5 closure remains intact:

    chi2_CKM  = 7.634719e-04
    chi2_mass = 1.490597e-01
    M_Knu^{10^35 yr} margin = 1.668117e10
    seesaw residual = 5.174e-12.

  The same audit also keeps the previous hard warnings visible:

    literal triplet-only mediator threshold overshoot at R=200 = 270.361...
    inert 5+5bar completion lock window |log(M_D/M_T)| <= 2.216814e-3
    equivalent mass-lock percent window = 0.221927 percent
    holomorphic crossed-link nullity = 24 real moduli.

interpretation:
  This is a real advance, but still conditional.  It shows that a PS
  fragment/source EFT can make the crossed triplet projector, physical
  doublet Yukawa/mixing repair, and inert partner lift mutually compatible.
  It does not yet prove a microscopic unbroken Spin(10) selection rule.
  The remaining constraint is the NLSM/D-term/composite unitarity mechanism
  needed to remove the 24 real holomorphic link moduli without releasing new
  non-universal thresholds.

paper and ledger sync:
  Added a TeX proposition,

    Post-Spin(10) source symmetry for the crossed 120 branch.

  Added the theorem-ledger row,

    Post-Spin(10) source symmetry makes the crossed-120 flavor+d=5 closure
    action-level compatible.

  The theorem ledger now has 65 claims:

    FAIL: 1
    NO_GO: 12
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 42
    TUNED_FALLBACK: 3.

  TeX compiled cleanly after the sync pass:

    pdflatex x2 from paper/
    PDF pages: 107
    log scan for Warning/undefined/Overfull/Underfull/Error/Fatal: clean.

current obstacle:
  The immediate bottleneck is no longer merely "invent a crossed 120
  projector"; it is to derive the unitary/constrained source link dynamics
  that fixes AB=1 and PBP=W_kappa without leaving the 24 real relative
  orientation moduli as physical flat directions or threshold-carrying modes.
  The broader publication bottleneck remains the same: full flavor/PMNS fit,
  channel-specific d=5 proton decay, and supplemental reproducibility.

next attempted nontrivial idea:
  Build the crossed 120 link as a constrained or composite unitary sigma-model
  variable rather than as a generic holomorphic matrix.  The intended
  mechanism is that the holomorphic equations AB=1 and PBP=W_kappa set the
  algebraic projector, while D-terms/Kahler curvature/composite unitarity
  remove the 24 real moduli and keep the inert 5+5bar completion in complete,
  threshold-silent multiplets.

proposed next script:

    code/audit_crossed120_unitary_link_stabilization.py

verification plan:
  1. Start from the crossed-link solution of AB=1 and PBP=W_kappa.
  2. Add explicit D-term or NLSM constraints such as A^\dagger A=1, or a
     composite meson constraint with the same tangent-space projection.
  3. Compute the tangent Hessian and verify that all 24 real relative
     orientation modes are lifted or gauge/equivalence directions.
  4. Re-run the crossed source-symmetry ledger, the CKM+d5 local closure, the
     inert-partner mass-lock audit, and the conditional theorem ledger.
  5. If any lifted mode carries a non-universal SM beta vector, feed it back
     into the two-loop RGE/proton scan instead of declaring it harmless.

## 2026-05-09 10:18 Asia/Taipei heartbeat -- reconcile crossed-link unitarity bottleneck

status:
  The first-principles GUT task remains incomplete.  However, this heartbeat
  corrects the immediate bottleneck listed in the previous 09:41 note: the
  dangerous nonunitary crossed-link moduli are already addressed by the stored
  D-term/Kahler, composite GLSM, hidden radial-lock, and endpoint-vectorlike
  audits.  The active bottleneck should therefore shift to publication-level
  closure of full flavor/PMNS, channel-specific d=5 proton decay, and a single
  supplemental reproducibility pipeline.

checks rerun:
  Re-ran

    code/construct_unitary_link_dterm_quotient.py
    code/construct_composite_unitary_link_glsm.py
    code/construct_hidden_radial_lock_sector.py
    code/audit_conditional_theorem_ledger.py

  and inspected

    output/unitary_link_dterm_quotient/summary.json
    output/hidden_radial_lock_sector/summary.json
    output/endpoint_vectorlike_completion/summary.json
    output/full_flavor_d5_pipeline/summary.json.

mathematical reconciliation:
  The holomorphic equations AB=1 and PBP=W_kappa leave 24 real nonunitary
  moduli.  Imposing the D-term/Kahler constraint

    B^\dagger B = I_4

  linearizes to

    B^\dagger delta B + delta B^\dagger B = 0,

  so the tangent space is anti-Hermitian and has real dimension 16.  The
  fixed visible block condition P delta B P=0 has rank 7 on this D-flat
  tangent space, leaving 9 real unitary completion moduli.  These residual
  moduli are harmless for the completed-partner threshold lock because B is
  unitary: all singular values of the mass link remain equal to one.

numerical verification:
  D-term/Kahler quotient:

    real variables in B = 32
    D-term linear rank = 16
    D-flat tangent dimension = 16
    fixed-block rank on D-flat tangent = 7
    residual unitary completion moduli = 9
    max finite-completion unitarity residual = 1.785e-15
    max |log singular value| in finite samples = 6.661e-16
    completed-partner lock window = 2.216814e-3

  Hidden radial-lock realization:

    real variables in Q,Qtilde = 64
    radial D-term rank = 32
    hidden gauge orbit rank = 16
    residual unitary link dimension = 16
    residual after fixed block = 9
    max D residual = 2.221e-15
    max |log singular value| = 1.221e-15
    visible threshold vector = (0,0,0).

  Endpoint/vectorlike completion:

    raw endpoint gauging is anomalous in SU(4)_L and SU(4)_R;
    adding Qc and Qtilde_c cancels all hidden cubic anomaly proxies;
    b_L=-8, b_H=-4, b_R=-8 for the vectorlike completion;
    vectorlike completion is one-loop safe to R=200;
    visible threshold vector remains (0,0,0).

  Conditional theorem ledger remains unchanged:

    FAIL: 1
    NO_GO: 12
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 42
    TUNED_FALLBACK: 3.

TeX sync:
  Updated the post-Spin(10) crossed-120 source-symmetry proposition in
  paper/gut_framework.tex so it no longer leaves the 24-moduli statement as
  the active bottleneck.  It now points to the later unitary-link audits:
  the D-term quotient removes the nonunitary directions, the fixed-block
  driver has rank 7 on the 16-real-dimensional unitary link, and finite
  completions keep the completed-partner mass splitting at machine precision.

  Recompiled

    pdflatex -interaction=nonstopmode -halt-on-error gut_framework.tex

  successfully.  The PDF has 107 pages.  A log scan for
  Warning/undefined/Overfull/Underfull/Error/Fatal is clean.

current obstacle:
  The crossed-link unitarity issue is now locally conditionally controlled.
  What is not finished is the global phenomenology/reproducibility closure.
  The older full_flavor_d5_pipeline still reports

    baseline CKM completed = false
    d5 current bound passes = true
    d5 future 1e35 passes = false
    publication_level_complete = false.

  Later source-consistent crossed-120 refits give a strong local closure, but
  the paper still needs a single unified pipeline that merges:

    full mass/CKM/PMNS observables,
    the source-consistent crossed-120 flavor card,
    channel-specific d=5 Wilson tensors and dressing,
    d=6 proton bounds,
    threshold/RGE cards,
    exact input manifests and hashes.

next attempted nontrivial idea:
  Promote the local source-consistent crossed-120 refit into the full
  publication pipeline rather than treating it as a separate local audit.
  The creative step is to make one benchmark card the single source of truth:
  it should contain the Yukawa matrices, PMNS/CKM rotations, crossed triplet
  inverse block, unitary-link/radial-lock card, inert partner lock, and all
  channel-specific proton-decay constants.

proposed next scripts:

    code/build_publication_closure_card.py
    code/audit_publication_flavor_d5_reproducibility.py

verification plan:
  1. Merge output/source_consistent_ckm_crossed120 with the exact matrix card
     in output/locked_link_full_flavor_d5_card.
  2. Recompute masses, CKM, PMNS, seesaw residual, and Majorana spectrum from
     only that merged card.
  3. Recompute C5L and C5R channel-by-channel for K+ nu, e+ pi0, mu+ pi0,
     and K0 mu+ using the same rotations and dressing inputs.
  4. Require present proton limits and the 1e35 yr stress target to be clearly
     labelled as separate gates.
  5. Emit a manifest with hashes for every input and output used by the paper.
  6. Update the theorem ledger so the remaining OPEN items are either closed
     by this card or explicitly downgraded to future-work assumptions.

## 2026-05-09 10:48 Asia/Taipei heartbeat -- publication closure candidate card

status:
  The first-principles GUT task is still incomplete.  This heartbeat closes a
  narrower bookkeeping bottleneck: the source-consistent crossed-120 local
  flavor+d=5 branch is now represented by a single reproducible publication
  candidate card.  It passes the local gates, but it is not yet a
  publication-final package.

new artifacts:
  Added

    code/build_publication_closure_card.py
    code/audit_publication_flavor_d5_reproducibility.py

  with outputs

    output/publication_closure_card/summary.json
    output/publication_closure_card/publication_closure_card.json
    output/publication_closure_card/report.md
    output/publication_closure_card/input_manifest.csv
    output/publication_flavor_d5_reproducibility/summary.json
    output/publication_flavor_d5_reproducibility/report.md
    output/publication_flavor_d5_reproducibility/gate_status.csv
    output/publication_flavor_d5_reproducibility/recompute_differences.csv.

mathematical setup:
  The card selects the source-consistent crossed-120 row

    all10_radius_0p30_ckmheavy_1.

  It recomputes

    V_CKM = U_u^\dagger U_d

  from the left rotations of Y_u Y_u^\dagger and Y_d Y_d^\dagger, recomputes
  sector singular-value ratios, and replays the inverse type-I seesaw

    M_R = -m_D^T m_nu^{-1} m_D

  against the fixed PMNS benchmark.  The d=5 proton gate is the finite-lift
  crossed-120 kappa=30 worst Knu margin against the 1e35 yr stress target.

numerical verification:
  From the card's own Yukawa matrices:

    CKM score       = 7.634719e-04
    mass score      = 1.490597e-01
    seesaw residual = 5.173996e-12
    future d5 margin at 1e35 yr = 1.668117e10.

  CKM observables:

    |V_us| = 0.2349862183
    |V_cb| = 0.0429226120
    |V_ub| = 0.0036712892
    J      = 3.579814639e-05.

  Heavy Majorana masses from the replay:

    M1 = 2.380447592e10 GeV
    M2 = 3.220379683e13 GeV
    M3 = 3.926531008e15 GeV.

  Recompute differences from the stored card are exactly zero at printed
  precision for

    CKM score, mass score, seesaw residual, |V_us|, |V_cb|, |V_ub|.

local gates:
  The reproducibility audit returns true for

    card recomputes within tolerance,
    strict CKM,
    loose mass,
    seesaw residual,
    future 1e35 d5 margin,
    post-Spin(10) source symmetry,
    D-term unitary lock,
    hidden radial lock,
    endpoint vectorlike safety.

paper and theorem-ledger sync:
  Added a TeX proposition:

    Single-card source-consistent flavor and d=5 candidate.

  Updated the theorem ledger with a PASS_CONDITIONAL row:

    Single-card source-consistent crossed-120 flavor+d=5 candidate is reproducible.

  The theorem ledger now has 66 claims:

    FAIL: 1
    NO_GO: 12
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 43
    TUNED_FALLBACK: 3.

  TeX compiled successfully:

    gut_framework.pdf has 107 pages
    log scan for Warning/undefined/Overfull/Underfull/Error/Fatal: clean.

interpretation:
  The earlier full_flavor_d5_pipeline remains useful as a legacy obstruction
  record, but it no longer describes the strongest local branch.  The current
  strongest branch passes local source-consistent CKM, mass, seesaw, source
  symmetry, unitary-link, endpoint, and d=5 stress gates from one card.

  This is not an unconditional or publication-final theorem.  The crossed
  projector is still a post-Spin(10) source-sector mechanism, not a field-only
  unbroken Spin(10) derivation.

current obstacle:
  The remaining active bottleneck is final publication closure:

    1. replace internal flavor targets by a final cited input table;
    2. regenerate all channel-specific d=5 widths from this exact card;
    3. emit final tables for K+nu, e+pi0, mu+pi0, and K0mu+;
    4. lock TeX tables to generated JSON/CSV artifact hashes.

next attempted nontrivial idea:
  Build the channel-specific proton-decay replay directly from

    output/publication_closure_card/publication_closure_card.json

  rather than from older Wilson proxy outputs.  The new replay should treat
  the card as the single source of truth for Yukawas, rotations, crossed
  inverse block, and seesaw data.

proposed next script:

    code/audit_publication_channel_d5_tables.py

verification plan:
  1. Read the publication closure card and recompute all left/right flavor
     rotations.
  2. Build C5L and C5R tensors for K+nu, e+pi0, mu+pi0, and K0mu+ using the
     crossed-120 inverse block in the same card.
  3. Apply the existing dressing constants and width normalization, but record
     them explicitly in the manifest.
  4. Emit channel-by-channel lifetime margins for current bounds and the 1e35
     yr stress target.
  5. If any channel fails, identify whether the failure is a flavor rotation,
     dressing, or triplet-filter issue rather than hiding it in a scalar Knu
     proxy.

## 2026-05-09 11:24 Asia/Taipei heartbeat -- publication-card d=5 channel scaffold

status:
  The full first-principles GUT task remains incomplete.  This heartbeat makes
  the proton-side publication bottleneck sharper: the single publication card
  can now generate channel-level d=5 rows, but the generated table is still a
  proxy/class-level scaffold, not an exact dressed proton-decay proof.

new artifacts:
  Updated

    code/build_publication_closure_card.py

  so the card also embeds the source-consistent triplet tensor data
  \(H,F,G_A,G_B\) from the two-kernel source model.  Added

    code/audit_publication_channel_d5_tables.py

  with outputs

    output/publication_channel_d5_tables/summary.json
    output/publication_channel_d5_tables/channel_table.csv
    output/publication_channel_d5_tables/report.md
    output/publication_channel_d5_tables/input_manifest.csv.

mathematical setup:
  The channel scaffold rebuilds the flavor rotations from the publication
  card and evaluates

    C_L^{abcd}
      = Y_QQ^{ij} Y_QL^{kl}
        U_{q1}^{ia} U_{q2}^{jb} U_{q3}^{kc} U_l^{ld},

    C_R^{abcd}
      = Y_UE^{ij} Y_UD^{kl}
        U_u^{ia} U_e^{jd} U_u^{kb} U_d^{lc}.

  It compares two hypotheses:

    finite_Clebsch_profile_F_quarter_phase,
    crossed_pure_120_source_proxy.

  The crossed pure 120 source has exact antisymmetric residuals

    ||G_A + G_A^T||_F = ||G_B + G_B^T||_F = 0,

  with normalized largest singular values

    sigma_max(Y_QQ) = 0.6,
    sigma_max(Y_QL) = 0.024.

numerical verification:
  The scaffold emits 14 rows covering

    K+ nu_bar, K0 mu+, e+ pi0, mu+ pi0

  across LLLL and RRRR monitors.  The crossed kappa=30 class-level finite-lift
  margins are

    LLLL margin at 1e35 yr = 1.668117e10,
    RRRR margin at 1e35 yr = 3.218681e11.

  Representative raw central proxy amplitudes are

    crossed pure LLLL K+nu      |C| = 0, tau(ST=1) = infinity,
    finite Clebsch LLLL K+nu    |C| = 1.942324e-3, tau(ST=1) = 1.380314e28 yr,
    finite Clebsch RRRR e+pi0   |C| = 5.398852e-8, tau(ST=1) = 6.239844e36 yr,
    finite Clebsch RRRR mu+pi0  |C| = 2.394907e-7, tau(ST=1) = 3.171023e35 yr.

paper and theorem-ledger sync:
  Added a TeX proposition:

    Publication-card d=5 channel scaffold.

  Regenerated the theorem ledger with a new PASS_CONDITIONAL row:

    Publication-card d=5 channel table scaffold is generated.

  The theorem ledger now has 67 claims:

    FAIL: 1
    NO_GO: 12
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 44
    TUNED_FALLBACK: 3.

  TeX compiled successfully with pdflatex x2:

    paper/gut_framework.pdf has 108 pages,
    log scan for Warning/undefined/Overfull/Underfull/Error/Fatal: clean.

current obstacle:
  The d=5 publication item is still open.  The scaffold explicitly reports

    exact_channel_wilson_complete = false.

  Missing before a final theorem:

    1. triplet mass-eigenstate mixing matrices,
    2. short-distance and long-distance SUSY dressing matrices by channel,
    3. final C5L and C5R tensor arrays after the crossed inverse block,
    4. channel-specific chiral/lattice reduction operators with cited
       uncertainty propagation.

next attempted nontrivial idea:
  Promote the crossed inverse block from a class-level leakage ratio to an
  explicit triplet mass-eigenstate map.  In practice, extend the publication
  card with a tensor-valued `triplet_eigenstate_card`:

    M_T, U_T, V_T, Lambda_T^{-1},
    C5L^{abcd}, C5R^{abcd}

  so every channel table row is computed from the same diagonalized triplet
  sector rather than inheriting a class-level margin.

verification plan:
  1. Build the triplet mass matrix in the source basis
     (120_A,120_B,completed partners).
  2. Diagonalize it and export the inverse block
     \(Y_L^T M_T^{-1} Y_R\) as exact four-index tensors.
  3. Replay K+nu, K0mu, e+pi0, and mu+pi0 with explicit wino/higgsino
     dressing factors.
  4. Replace the `PROXY_ONLY_CLASS_LEVEL_PASS` labels by exact channel gates,
     or keep the OPEN item if any required tensor remains implicit.

## 2026-05-09 13:38 Asia/Taipei heartbeat -- triplet eigenstate C5 tensor card

status:
  The full first-principles GUT task remains incomplete, but the d=5 proton
  bottleneck advanced from a class-level leakage table to an explicit
  source-basis tensor card.  The crossed triplet inverse block is now
  diagonalized and contracted into exported C5L/C5R proxy arrays.

important convention correction:
  The publication CKM repair is doublet-only, while the crossed triplet
  projector is frozen from the source-consistent triplet sector.  Therefore
  `audit_publication_channel_d5_tables.py` was corrected to rebuild triplet
  component bases from the triplet-source `model_data.mixing_coefficients`,
  not from the repaired doublet `selected_row.mixing_coefficients`.

new artifact:
  Added

    code/build_publication_triplet_eigenstate_card.py

  with outputs

    output/publication_triplet_eigenstate_card/summary.json
    output/publication_triplet_eigenstate_card/triplet_eigenstate_card.json
    output/publication_triplet_eigenstate_card/channel_table.csv
    output/publication_triplet_eigenstate_card/report.md
    output/publication_triplet_eigenstate_card/input_manifest.csv.

mathematical setup:
  In the source-consistent component basis

    B_10 = (H, r_u F, a_u G_A, b_u G_B),
    B_5bar = r_d (H, F, a_d G_A, b_d G_B),

  the crossed component-null direction is

    p = (0,0,2,0),
    q approximately (-3.09e-7,
                     4.49e-7 + 6.41e-7 i,
                     8.86e-6 + 5.41e-6 i,
                     1.163 + 1.627 i),

  with residual 1.019781e-25.  Completing p and q to unitary frames U,V gives

    W_kappa = U diag(1, 1/kappa, 1/kappa, 1/kappa) V^\dagger,
    kappa = 30.

  The mass singular values are proportional to

    M_lock (1, kappa, kappa, kappa),
    M_lock = 3.887851789e15 GeV,

  so the finite block condition number is exactly 30.

  The exported tensors are

    C5L^{abcd}
      = sum_{I,J} W_{IJ} (B_10^I)^{ij} (B_5bar^J)^{kl}
        U_u^{ia} U_u^{jb} U_d^{kc} U_l^{ld},

    C5R^{abcd}
      = sum_{I,J} W_{IJ} (B_10^I)^{ij} (B_5bar^J)^{kl}
        U_u^{ia} U_e^{jd} U_u^{kb} U_d^{lc}.

numerical verification:
  The rank-one block keeps monitored LLLL channels exactly null and gives
  minimum unfiltered RRRR lifetime

    2.139208e42 yr.

  The finite kappa=30 block has worst unfiltered row

    LLLL mu+ pi0:
      |C5| = 3.949138e-5,
      tau(ST=1) = 1.762753e30 yr,
      S_T^max(1e35 yr) = 4.198515e-3.

  Other limiting finite rows:

    LLLL K+ nu_bar:
      |C5| = 4.156717e-5,
      tau(ST=1) = 4.555538e30 yr,
      S_T^max(1e35 yr) = 6.749472e-3.

    RRRR mu+ pi0:
      |C5| = 6.793427e-7,
      tau(ST=1) = 5.956870e33 yr,
      S_T^max(1e35 yr) = 2.440670e-1.

    RRRR e+ pi0:
      |C5| = 1.314489e-7,
      tau(ST=1) = 1.591044e35 yr,
      S_T^max(1e35 yr) = 1.261366.

  With the already-used reference triplet filter

    S_T = 1e-5,

  the worst finite-block margin becomes

    min tau(ST=1e-5) / 1e35 yr = 1.762753e5.

paper and theorem-ledger sync:
  Added a TeX proposition:

    Publication triplet eigenstate C5 card.

  Updated the conditional theorem ledger with a new PASS_CONDITIONAL row:

    Publication-card triplet eigenstate card exports source-basis C5 tensors.

  The theorem ledger now has 68 claims:

    FAIL: 1
    NO_GO: 12
    OPEN: 3
    PASS: 3
    PASS_AS_KINEMATICS: 1
    PASS_CONDITIONAL: 45
    TUNED_FALLBACK: 3.

  TeX compiled successfully with pdflatex x2:

    paper/gut_framework.pdf has 109 pages,
    log scan for Warning/undefined/Overfull/Underfull/Error/Fatal: clean.

current obstacle:
  The d=5 publication item is still open.  We now have explicit source-basis
  C5L/C5R tensors, but not a final physical decay calculation.  Missing:

    1. chargino/neutralino and sfermion dressing matrices acting on these exact
       exported tensors,
    2. short- and long-distance running factors by operator,
    3. channel-specific chiral reductions with uncertainty propagation,
    4. a final present-bound and 1e35 yr stress table sourced only from the
       new eigenstate card.

next attempted nontrivial idea:
  Build `audit_publication_dressed_c5_from_eigenstate_card.py`: read the
  exported C5L/C5R arrays, apply the existing MSSM dressing proxy as an
  explicit matrix operation rather than a scalar channel prefactor, and emit
  final-like channel lifetimes with a clear `DRESSED_PROXY` status.

verification plan:
  1. Parse `triplet_eigenstate_card.json` and reconstruct C5L/C5R exactly.
  2. Apply wino/higgsino dressing matrices to C5L/C5R in the same flavor
     basis used by the publication card.
  3. Replay K+nu, K0mu, e+pi0, and mu+pi0 with central and envelope chiral
     constants.
  4. Compare to the present channel bounds and to the uniform 1e35 yr stress.
  5. Keep the OPEN d=5 item unless every row is sourced from the eigenstate
     card and no scalar leakage shortcut remains.

## 2026-05-09 14:05 Asia/Taipei note -- PSLT/Another Physics index-theorem hint

status:
  A useful external suggestion was reviewed: do not present PSLT/Another
  Physics as an unconditional derivation of a unique GUT.  Instead, isolate the
  strongest rigorous theorem that the documents can support:

    two-center divisor R = p_+ + p_- on CP1
    + protected Spin^c Dolbeault carrier
    + no extra unpaired SM-charged kernels
    => exactly three chiral SM-family copies.

mathematical core:
  The proposed clean theorem is

    L_R = O(R) = O(2),
    D_R = sqrt(2)(dbar_L + dbar_L^\dagger),
    ker D_R^+ = H^0(CP1,O(2)),
    ker D_R^- = H^1(CP1,O(2)).

  Since

    h^0(CP1,O(2)) = 3,
    h^1(CP1,O(2)) = h^0(CP1,O(-4)) = 0,

  the protected internal index is exactly

    ind D_R = 3.

interpretation:
  This is a strong first-principles-style conditional theorem for the family
  count.  It does not prove Spin(10), threshold viability, Yukawa texture,
  seesaw, or d=5 proton safety.  It should be used as a front-end family-index
  theorem, not as a replacement for the existing conditional Spin(10) EFT
  model-building chain.

caveats to preserve:
  1. The theorem assumes CP1, the two-center divisor, and the Spin^c carrier.
     These are axioms/inputs, not derived from empty first principles.
  2. The "ordinary spin gives two modes" contrast is useful but should be
     stated as a convention check: the three-family result depends on the
     canonical Spin^c/Dolbeault carrier, not on an arbitrary spin twist.
  3. The visibility formula, g_N, B_N, and rank-2 kinetics remain EFT/spectral
     layer data; they affect formation/visibility, not the protected family
     count.
  4. The anomaly calculation fixes one SM family representation up to
     normalization and assumptions about Yukawa invariance; it does not by
     itself determine family number.

roadmap action:
  Add a future theorem/proposition section before the Spin(10) branch:

    "Conditional Spin^c family-index theorem from the two-center divisor."

  It should explicitly separate:

    PASS_CONDITIONAL: three-family protected kernel from O(2) on CP1;
    OPEN/ASSUMPTION: derivation of CP1, two-center divisor, and exclusivity
    from deeper PSLT dynamics;
    separate EFT layer: Omega, V_eff, WKB/rank-2 kinetics, B_N visibility.

## 2026-05-09 15:07 Asia/Taipei heartbeat -- index theorem integrated, publication bottleneck unchanged

status:
  The overall first-principles GUT task is still incomplete.  The new
  PSLT/Another Physics insight is useful and should be promoted to a formal
  front-end theorem, but it does not close the remaining publication-level
  Spin(10) EFT checks.

current obstacle:
  The family-count subproblem is now conditionally clean:

    two-center CP1 divisor + protected Spin^c Dolbeault carrier
    + no extra SM-charged unpaired kernels
    => h^0(CP1,O(2)) = 3 and h^1(CP1,O(2)) = 0.

  The remaining blockers are downstream:

    1. insert the conditional Spin^c family-index theorem into TeX with the
       assumptions visibly labeled;
    2. keep CP1/two-center/exclusivity as OPEN inputs rather than hidden
       conclusions;
    3. continue the exact channel-specific d=5 proton-decay calculation from
       the triplet eigenstate C5 tensor card;
    4. keep full flavor and supplemental reproducibility tied to the same
       publication card.

next attempted nontrivial idea:
  Treat the Spin^c theorem as a "protected kernel layer" in the paper: the
  PSLT geometry supplies a conditional index theorem for three copies, while
  the crossed-120/source-consistent Spin(10) EFT supplies the conditional
  phenomenology.  This prevents the paper from overclaiming and gives a sharp
  interface between geometry and model-building.

verification plan:
  1. Add a TeX proposition before the Spin(10) branch:
       "Conditional Spin^c family-index theorem from the two-center divisor."
  2. Include the exact Riemann-Roch/Serre-duality check:
       ker D_R^+ = H^0(CP1,O(2)) = 3,
       ker D_R^- = H^1(CP1,O(2)) = H^0(CP1,O(-4)) = 0.
  3. Add an ordinary-spin contrast:
       K_CP1^{1/2} tensor O(2) = O(1), so the ordinary spin twist would give
       two sections, not three.
  4. Mark the theorem PASS_CONDITIONAL and mark CP1/two-center/Spin^c/no-exotic
     exclusivity as explicit assumptions.
  5. Resume the d=5 publication path with the exact eigenstate C5 tensors and
     no scalar leakage shortcut.

sync result:
  Added the TeX proposition "Conditional Spin^c family-index theorem" to
  paper/gut_framework.tex in the O(2) family-geometry section.  Recompiled
  paper/gut_framework.tex with pdflatex successfully; paper/gut_framework.pdf
  remains 109 pages and the log scan reports no Warning/undefined/Overfull/
  Underfull/Error/Fatal lines.

## 2026-05-09 15:39 Asia/Taipei heartbeat -- dressed C5 replay from eigenstate card

status:
  The task remains incomplete.  The recommended next step was executed: a new
  dressed d=5 replay now starts directly from the publication triplet
  eigenstate C5 tensor card, so the scalar leakage shortcut is no longer the
  active bottleneck.

new artifact:
  Added

    code/audit_publication_dressed_c5_from_eigenstate_card.py

  and generated

    output/publication_dressed_c5_from_eigenstate_card/summary.json
    output/publication_dressed_c5_from_eigenstate_card/report.md
    output/publication_dressed_c5_from_eigenstate_card/dressed_channel_rows.csv
    output/publication_dressed_c5_from_eigenstate_card/dressed_point_rows.csv

mathematical/numerical check:
  The replay reads the exported C5L/C5R tensors from
  output/publication_triplet_eigenstate_card/triplet_eigenstate_card.json and
  applies the existing chargino/neutralino plus positive sfermion-eigenstate
  dressing kernel,

    K^{pq}_{ab,a'b'} =
      sum_{r,s} U^p_{ar} U^{p*}_{a'r} U^q_{bs} U^{q*}_{b's}
      D_{pq}(m_chi,m_sfermion_pr,m_sfermion_qs),

  then evaluates

    C6_proxy = S_T * max |K.C5| / M_T

  for K+ nubar, K0 mu+, e+ pi0, and mu+ pi0 under central/max/min chiral
  width normalizations.

result:
  The rank-one inverse block is extremely safe on the audited stress grid:

    rank_one central unsafe 1e35 rows = 0,
    rank_one max-width unsafe 1e35 rows = 0.

  The finite kappa=30 block is not safe at the reference filter S_T=1e-5 on
  the full soft/chiral stress grid:

    finite central unsafe 1e35 rows = 25 / 7056,
    finite max-width unsafe 1e35 rows = 74 / 7056,
    finite min-width unsafe 1e35 rows = 8 / 7056.

  Worst finite central row:

    channel = p_to_muplus_pi0,
    operator = LLLL,
    scenario = democratic_all_stress,
    epsilon = 0.9,
    spectrum = near_unsafe_20TeV,
    pair = 01,
    selected index = 0001,
    tau(S_T=1e-5) = 5.314364e33 yr,
    margin versus 1e35 yr = 5.314364e-2,
    S_T^max(1e35 yr) = 2.305290e-6.

  Worst finite max-width row has the same channel/operator/soft point and
  requires

    S_T^max(1e35 yr) = 1.026080e-6.

interpretation:
  The publication d=5 obstruction has changed character.  It is no longer
  "missing exact C5 tensors"; those tensors now exist and have a direct dressed
  replay.  The obstruction is a real model-building one: the finite kappa=30
  crossed triplet block plus S_T=1e-5 fails under the democratic-all-stress
  near-unsafe 20 TeV soft spectrum.

TeX/theorem-ledger sync:
  Added a TeX proposition "Dressed replay from the publication C5 eigenstate
  card" after the triplet eigenstate C5 proposition.

  Updated code/audit_conditional_theorem_ledger.py with a new OPEN row:

    Publication-card eigenstate C5 tensors have a dressed channel replay.

  Regenerated output/conditional_theorem_ledger.  New status counts:

    FAIL: 1,
    NO_GO: 12,
    OPEN: 4,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 45,
    TUNED_FALLBACK: 3.

  Recompiled paper/gut_framework.tex successfully after adding the proposition:

    paper/gut_framework.pdf has 110 pages,
    log scan for Warning/undefined/Overfull/Underfull/Error/Fatal: clean.

current obstacle:
  Decide how to close the finite-block d=5 failure without hiding it:

    A. tighten the triplet filter to S_T <= 1.0e-6 and rerun threshold/RGE;
    B. impose a physically motivated soft-alignment condition excluding the
       democratic_all_stress near_unsafe_20TeV corner;
    C. promote the rank-one/near-rank-one crossed triplet inverse block to an
       action-level completion, since rank_one is safe but finite kappa=30
       leaks through LLLL mu+ pi0.

next attempted nontrivial idea:
  Prefer Route C first: derive a constrained rank-one or near-rank-one
  crossed-triplet inverse block from the source/link action, then quantify how
  small the three orthogonal singular values must be.  Numerically this is a
  scan in kappa with the new dressed C5 replay, not a scalar leakage scan.

verification plan:
  1. Add a kappa scan to audit_publication_dressed_c5_from_eigenstate_card.py
     or a companion script, replacing finite kappa=30 by kappa in
     {30,50,100,300,1000,3000}.
  2. For each kappa, rerun the dressed eigenstate-card replay and record the
     global S_T^max under central and max-width normalizations.
  3. Identify the smallest kappa for which S_T=1e-5 passes the full stress
     grid, and the smallest kappa for which max-width 1e35 passes.
  4. If kappa must be too large to realize naturally, switch to Route B and
     formalize a soft-alignment assumption with an explicit excluded stress
     norm.
  5. Recompile TeX and regenerate the conditional theorem ledger after the
     kappa/soft-alignment decision.

## 2026-05-09 15:47 Asia/Taipei heartbeat -- dressed C5 kappa scan

status:
  The task remains incomplete, but the d=5 obstruction is now quantified as a
  rank-one-locking requirement.

new artifact:
  Added

    code/scan_publication_dressed_c5_kappa.py

  and generated

    output/publication_dressed_c5_kappa_scan/summary.json
    output/publication_dressed_c5_kappa_scan/report.md
    output/publication_dressed_c5_kappa_scan/kappa_scan.csv

derivation:
  Since C5 is linear in the inverse triplet block, the arbitrary-kappa tensor
  is reconstructed exactly from the two exported endpoints:

    C5(kappa) = C5_rank_one + (30/kappa) (C5_finite30 - C5_rank_one).

  This avoids rebuilding the flavor sector and tests only how much the three
  orthogonal triplet inverse-propagator singular values must be suppressed.

numerical result:
  At S_T=1e-5, the dressed eigenstate-card scan gives:

    kappa = 30:
      central unsafe 1e35 rows = 25,
      max-width unsafe 1e35 rows = 74,
      central global S_T^max = 2.305290e-6,
      max-width global S_T^max = 1.026080e-6.

    kappa = 100:
      central unsafe 1e35 rows = 1,
      max-width unsafe 1e35 rows = 18,
      central global S_T^max = 7.684301e-6,
      max-width global S_T^max = 3.420268e-6.

    kappa = 300:
      central unsafe 1e35 rows = 0,
      max-width unsafe 1e35 rows = 0,
      central global S_T^max = 2.305290e-5,
      max-width global S_T^max = 1.026080e-5.

  Therefore the smallest scanned passing value is

    kappa_min = 300.

interpretation:
  The finite-block d=5 problem can be recast as a precise rank-one-locking
  requirement:

    orthogonal inverse-block singular values <= 1/300

  relative to the protected crossed triplet direction.  This is stronger than
  the previous kappa=30 finite-lift card by a factor of 10, but it is no longer
  an unknown proton-decay gap.

TeX sync:
  Added the proposition "Rank-one locking requirement from the dressed C5 scan"
  to paper/gut_framework.tex after the dressed replay proposition.

  Recompiled paper/gut_framework.tex twice successfully:

    paper/gut_framework.pdf has 111 pages,
    log scan for Warning/undefined/Overfull/Underfull/Error/Fatal: clean.

current obstacle:
  Need an action-level reason for kappa >= 300.  Without it, the branch is a
  tuned fallback.  Three possible closures remain:

    A. derive kappa >= 300 from the crossed triplet source/link superpotential;
    B. use a soft-alignment assumption to remove the democratic_all_stress
       near_unsafe_20TeV corner;
    C. tighten the triplet filter to S_T <= 1e-6 and re-run threshold/RGE.

next attempted nontrivial idea:
  Route A is most structural: construct a rank-one-locking driver where three
  orthogonal triplet eigenstates receive masses enhanced by a small hierarchy
  parameter h^{-1}, with h <= 1/300, while the protected crossed direction
  remains at M_lock.  The same driver must be complete/threshold-silent or its
  threshold vector must be scanned.

verification plan:
  1. Build a minimal source-link superpotential for the triplet inverse block
     with one protected singular direction and three orthogonal lifted
     directions.
  2. Derive the Hessian eigenvalues and show kappa = M_orth/M_parallel.
  3. Check whether kappa >= 300 can arise from an order-one coupling ratio,
     a seesaw-like Schur complement, or a symmetry-protected small parameter.
  4. Feed any new non-complete fields into the threshold/RGE/proton scan.
  5. If Route A is too tuned, switch to Route B and quantify the minimal
     soft-alignment cut needed to restore S_T=1e-5.

## 2026-05-09 16:05 Asia/Taipei heartbeat -- finite-link clockwork locking route

status:
  The task remains incomplete.  The publication-card dressed d=5 bottleneck is
  now sharpened one step further: kappa >= 300 can be generated by a finite
  source/link hierarchy, but only as a conditional completion.

new artifact:
  Added

    code/audit_rank_one_clockwork_locking.py

  and generated

    output/rank_one_clockwork_locking/summary.json
    output/rank_one_clockwork_locking/report.md
    output/rank_one_clockwork_locking/clockwork_scan.csv

derivation:
  Replace a bare 300:1 singlet ratio by a nearest-neighbour link chain

    F_a = X_a - q X_{a+1},        a=0,...,n-1.

  The constraint matrix has a null vector

    v_a proportional to q^{-a}.

  If the protected crossed direction couples to the first site while the
  orthogonal leakage directions couple to the endpoint, then

    epsilon = |v_n/v_0| = q^{-n},
    kappa = epsilon^{-1} = q^n.

  This converts the rank-one-locking requirement into a finite graded-chain
  problem rather than a single large coupling.

numerical result:
  The dressed C5 scan requires kappa >= 300.  The smallest passing chains by q
  include:

    q=2.0, n=9:  kappa=512,  max-width 1e35 margin at S_T=1e-5 = 3.066621.
    q=2.5, n=7:  kappa=610.352, margin = 4.357930.
    q=3.0, n=6:  kappa=729,  margin = 6.216919.
    q=4.0, n=5:  kappa=1024, margin = 12.266483.

  The preferred moderate-coupling benchmark is

    q=3, n=6, kappa=729, epsilon=1.371742e-3.

  The nonzero singular values of the link constraint matrix for this card are

    s_min = 2.143405,
    s_max = 3.925024,
    condition = 1.831209,

  so the link constraint itself does not create an exponentially light tower.

UV/threshold warning:
  If the three orthogonal chains are implemented literally as propagating
  complete 10+10bar pairs, the q=3,n=6 card adds roughly 21 vectorlike pairs,
  giving delta b10 = 42 on top of the minimal Yukawa/Higgs sector.  The one-loop
  Landau-pole ratio estimate then falls to

    Lambda_LP/M_G = 12.641502,

  which does not reach R=200.  Therefore the clockwork branch must be realized
  as complete/degenerate threshold-silent links below the cutoff, or preferably
  as constrained/composite source data, not as a large elementary propagating
  tower.

interpretation:
  Route A is not dead.  A finite graded-chain mechanism gives an order-one
  explanation for kappa >= 300:

    kappa = 3^6 = 729.

  However, this is only a conditional source/link completion.  The next hard
  step is to embed the clockwork link into the existing unitary-link D-term or
  composite/constrained source sector so that the added fields do not reopen the
  UV Landau-pole and threshold problems.

next attempted nontrivial idea:
  Build a Spin(10)-compatible constrained clockwork link:

    W_link = sum_a Lambda_a (X_a - q X_{a+1})

  for the three orthogonal triplet directions, with the protected crossed
  direction left at the original M_lock.  The driver/link fields should either
  be SM singlet constrained fields or come in complete degenerate multiplets.

verification plan:
  1. Write the component Hessian for the q=3,n=6 constrained chain and verify
     that only the intended protected endpoint mode remains light.
  2. Check whether the unitary-link D-term quotient can impose the chain
     without 24-real-moduli leakage.
  3. Compute the actual threshold vector for a literal complete-multiplet
     realization; if nonzero, feed it into the two-loop RGE/proton scan.
  4. If constrained/composite realization is chosen, state explicitly that the
     clockwork chain is a boundary/source sector rather than an elementary
     perturbative Spin(10) tower.

## 2026-05-09 16:57 Asia/Taipei heartbeat -- constrained clockwork Hessian audit

status:
  The task remains incomplete, but Route A has gained a component-level
  Hessian check.  The q=3,n=6 clockwork lock can be made source-constrained
  without introducing an exponentially light tower.

new artifact:
  Added

    code/audit_constrained_clockwork_source_hessian.py

  and generated

    output/constrained_clockwork_source_hessian/summary.json
    output/constrained_clockwork_source_hessian/report.md
    output/constrained_clockwork_source_hessian/hessian_spectrum.csv

derivation:
  For one orthogonal crossed-triplet direction, take

    W_link = M sum_{a=0}^{n-1} Lambda_a (X_a - q X_{a+1}).

  The constraint matrix C has rank n and a one-dimensional null vector

    v_a proportional q^{-a}.

  For q=3,n=6,

    ||C v|| = 2.220463e-16,
    |v_6/v_0| = 1.371742e-3,
    kappa = 729.

  The raw chiral Hessian

    H_raw = [[0, C^T], [C, 0]]

  has one intended zero mode per chain.  Its nonzero singular masses are

    2.143405 <= |m|/M_lock <= 3.925024.

  Adding a boundary/source driver

    W_bd = M Xi (v . X)

  stacks the row v^T under C.  The closed Hessian becomes full rank with

    zero modes = 0,
    min |m|/M_lock = 1.000000,
    max |m|/M_lock = 3.925024.

numerical result:
  The induced effective inverse block has singular values

    (1, 0.001371742, 0.001371742, 0.001371742),

  hence condition number 729.  Reusing the dressed C5 scaling gives the
  max-width 1e35 margin at S_T=1e-5:

    margin = 6.216919.

interpretation:
  As a constrained/composite source sector, the nonuniversal threshold vector
  is

    (0,0,0).

  As a complete degenerate link sector, the differential one-loop threshold is
  also zero.  However, as a literal propagating visible tower, the earlier UV
  audit still applies: Lambda_LP/M_G ~= 12.641502, below R=200.  Therefore the
  clockwork lock is now a consistent conditional source mechanism, not a
  perturbative elementary Spin(10) tower.

current obstacle:
  The remaining hard gap is microscopic origin: derive or explicitly model the
  constrained/composite source sector that produces W_link and W_bd while
  staying compatible with the crossed-120 unitary-link D-term quotient and the
  existing Yukawa/Majorana charge table.

next attempted nontrivial idea:
  Merge the constrained clockwork chain with the existing unitary-link D-term
  quotient.  The clockwork should generate the small endpoint block W_kappa,
  while the unitary dilation keeps the physical crossed-triplet mass matrix
  singular values locked at M_lock, so threshold safety and proton suppression
  are both maintained.

verification plan:
  1. Construct an explicit combined constraint system:
       C_clock X = 0,
       P B P = W_kappa[X],
       B^\dagger B = I.
  2. Linearize F-terms plus D-terms around q=3,n=6 and verify that the only
     remaining moduli are the known 9 real unitary-completion moduli.
  3. Confirm that the full triplet mass singular values remain locked to
     M_lock after the clockwork-generated W_kappa is inserted.
  4. If the combined quotient adds propagating charged fields, compute their
     threshold vector and feed it into the two-loop RGE/proton scan.

## 2026-05-09 21:00 Asia/Taipei heartbeat -- clockwork plus unitary-link quotient

status:
  The task remains incomplete, but the clockwork rank-one lock now passes the
  combined unitary-link D-term quotient check.  This is a stronger conditional
  Route A result: proton suppression and physical mass locking can coexist in
  one finite-dimensional constrained-source construction.

new artifact:
  Added

    code/audit_clockwork_unitary_link_quotient.py

  and generated

    output/clockwork_unitary_link_quotient/summary.json
    output/clockwork_unitary_link_quotient/report.md
    output/clockwork_unitary_link_quotient/unitary_completion_scan.csv

derivation:
  Use the constrained clockwork result

    epsilon = 3^-6 = 1.371742e-3,
    kappa = 729,

  to build the visible inverse block

    W_kappa = diag(1, epsilon, epsilon, epsilon).

  Since ||W_kappa||=1, it sits on the contraction boundary but still admits a
  Julia/Halmos unitary dilation:

    B = [[W, sqrt(1-W W^\dagger)],
         [sqrt(1-W^\dagger W), -W^\dagger]].

  This realizes the combined constraints

    P B P = W_kappa,
    B^\dagger B = I,
    M_T = M_lock B^\dagger.

numerical result:
  For the q=3,n=6 card:

    dim B = 8,
    ||B^\dagger B - I||_2 = 2.221326e-16,
    ||PBP - W||_F = 0,
    max |log singular(M_T/M_lock)| = 2.220446e-16.

  The D-term linearization has

    rank = 64,
    D-flat tangent dimension = 64.

  The fixed-block F-term on this D-flat tangent has

    rank = 31,
    residual unitary moduli = 33.

  This is larger than the older 2x2 crossed-link quotient's 9 real moduli,
  because the publication-card block is now 4x4.  The enlarged moduli are
  harmless in the tested finite-dimensional quotient: all sampled completions
  keep

    min singular(M_T/M_lock) = max singular(M_T/M_lock) = 1

  up to 1e-15 numerical precision.

threshold/proton interpretation:
  The clockwork source still gives the dressed max-width 1e35 margin

    6.216919 at S_T=1e-5.

  The physical triplet singular spread is

    2.220446e-16,

  so the complete-degenerate nonuniversal threshold vector is

    (0,0,0).

  As before, a literal propagating visible 10+10bar clockwork tower is
  UV-disfavored; this branch must remain constrained/composite or
  cutoff-local complete-degenerate.

current obstacle:
  The finite-dimensional constrained-source algebra now works.  The remaining
  first-principles gap is microscopic origin: derive the boundary/composite
  sector that enforces W_link, W_boundary, and B^\dagger B=I without adding a
  large elementary Spin(10) tower.

next attempted nontrivial idea:
  Build a boundary/strong-sector origin for the combined quotient, for example
  a hidden vectorlike endpoint completion whose meson matrix is B and whose
  quantum-deformed constraint imposes unitarity or fixed determinant, while
  visible Spin(10) sees only the constrained source block.

verification plan:
  1. Write a microscopic hidden-sector ansatz with Q, Qtilde endpoint fields
     whose meson B=Q Qtilde/Lambda^2 carries the unitary-link data.
  2. Check anomaly cancellation and one-loop beta functions for the hidden
     endpoint gauge factors.
  3. Derive whether the meson constraint can impose B^\dagger B=I or only
     det B = constant; if only determinant is fixed, quantify the residual
     nonunitary leakage.
  4. Feed any non-singlet or non-complete endpoint spectrum back into
     threshold/RGE/proton scans.

## 2026-05-09 21:08 Asia/Taipei heartbeat -- TeX sync check after quotient audit

status:
  The task is still incomplete as a first-principles GUT derivation.  The
  conditional finite-dimensional branch is now locally synchronized: the
  clockwork-plus-unitary-link quotient audit is in the roadmap, the TeX paper
  contains the corresponding proposition, and a final pdflatex pass produced
  paper/gut_framework.pdf with 114 pages.

local verification:
  A log scan after the final compile found no undefined references, no
  Overfull/Underfull boxes, no LaTeX errors, and no remaining rerun warning
  beyond the package-identification line for rerunfilecheck.

current obstacle:
  The remaining hard gap is unchanged and microscopic: derive a boundary,
  composite, or strong-sector origin for W_link, W_boundary, and the unitary
  constraint B^\dagger B=I without introducing a large elementary Spin(10)
  tower or a non-universal threshold spectrum.

next attempted nontrivial idea:
  Start from the hidden endpoint/meson route.  Treat B as a constrained meson
  matrix of vectorlike hidden fields, then test whether the strong constraint
  can enforce the full unitary-link condition or only a determinant/radial
  condition.  If the latter happens, the residual angular leakage becomes the
  next scan parameter.

verification plan:
  1. Build the hidden endpoint ansatz and list all global/gauge charges.
  2. Check hidden gauge anomalies and one-loop beta functions.
  3. Derive the meson constraint algebraically and compare it to
     B^\dagger B=I and PBP=W_kappa.
  4. If nonunitary residual modes remain, quantify their effect on the triplet
     singular spread, threshold vector, and dressed d=5 proton margins.

## 2026-05-09 21:18 Asia/Taipei heartbeat -- 8x8 hidden endpoint meson audit

status:
  The task remains incomplete as an unconditional first-principles GUT
  derivation, but the microscopic-origin question is now sharper.  I upgraded
  the older hidden endpoint/meson tests from the crossed-link 2x2 fixed block
  to the current clockwork publication card with an 8x8 unitary link and a
  4x4 visible block.

files:
  Added code/audit_clockwork_hidden_endpoint_meson.py.

outputs:
  output/clockwork_hidden_endpoint_meson/summary.json
  output/clockwork_hidden_endpoint_meson/report.md
  output/clockwork_hidden_endpoint_meson/finite_endpoint_samples.csv
  output/clockwork_hidden_endpoint_meson/hidden_beta_scan.csv

mathematical result:
  On the hidden endpoint branch

    Q = f I_8,
    Qtilde = f B,
    B = Qtilde Q/f^2,
    P B P = W_kappa,
    B^\dagger B = I,

  the radial/hidden D-term rank is 128.  The hidden U(8)_H gauge orbit has
  rank 64, leaving a 64-real-dimensional unitary meson link.  The visible
  4x4 fixed block has rank 31 on this link, so the residual unitary-completion
  moduli count is

    64 - 31 = 33,

  exactly matching the direct clockwork unitary quotient.

numerical result:
  All finite endpoint samples pass:

    max ||D||_2 = 3.081163e-15,
    max ||B^\dagger B-I||_2 = 3.017862e-15,
    max quantum residual = 1.227317e-16,
    max |log singular(B)| = 9.992007e-16,
    visible threshold vector = (0,0,0).

negative result:
  The N_f=N_c=8 quantum-deformed meson constraint

    det m - beta beta_tilde = (Lambda_H/f)^16

  is compatible with the unitary branch, but it does not imply the branch.
  The holomorphic fixed-block plus determinant system has

    66 complex variables,
    17 complex rank,
    49 complex nullity,

  i.e. 98 real holomorphic flat directions.  With the unitary/radial lock and
  baryons included, the real nullity is 35.  Thus the radial/D-term/Kahler
  lock removes 63 real nonunitary directions and remains a necessary
  conditional ingredient.

current obstacle:
  We have not derived the radial/unitary lock from a microscopic holomorphic
  superpotential.  The hidden meson route says that determinant-type strong
  constraints are not enough.  A boundary, D-term, Kähler quotient, or
  conformal-sector mechanism must be made explicit.

next attempted nontrivial idea:
  Promote the radial lock to a concrete hidden-gauge moose or conformal
  endpoint sector with vectorlike anomaly cancellation.  The target is not to
  change the visible threshold vector, but to prove that the D-term/Kahler
  potential naturally fixes Q Q^\dagger and Qtilde^\dagger Qtilde near f^2 I
  while leaving only the unitary meson B.

verification plan:
  1. Construct a charge table for the hidden U(8)_H endpoint sector and any
     spectator flavors needed for N_f=16 conformal-window control.
  2. Check hidden gauge and mixed global anomalies.
  3. Estimate the hidden beta function and the allowed matching window for
     N_f=8 and N_f=16.
  4. Derive the radial mass matrix and show whether nonunitary meson modes
     are lifted above M_lock without visible Spin(10) thresholds.

## 2026-05-09 21:28 Asia/Taipei heartbeat -- 8x8 endpoint vectorlike completion

status:
  The task remains incomplete as an unconditional first-principles GUT
  derivation, but the latest hidden endpoint route now has an 8x8
  anomaly/beta bookkeeping card rather than relying on the older 4x4 crossed
  link result.

files:
  Added code/audit_clockwork_endpoint_vectorlike_completion.py.

outputs:
  output/clockwork_endpoint_vectorlike_completion/summary.json
  output/clockwork_endpoint_vectorlike_completion/report.md
  output/clockwork_endpoint_vectorlike_completion/field_content.csv
  output/clockwork_endpoint_vectorlike_completion/anomaly_audit.csv
  output/clockwork_endpoint_vectorlike_completion/beta_audit.csv
  output/clockwork_endpoint_vectorlike_completion/visible_threshold_audit.csv

mathematical result:
  For endpoint groups

    SU(8)_L x SU(8)_H x SU(8)_R

  the raw fields

    Q       ~ (8, 8bar, 1),
    Qtilde  ~ (1, 8, 8bar)

  have cubic anomaly proxies

    A_L = 8,
    A_H = 0,
    A_R = -8.

  Hence raw endpoint gauging is chiral and not acceptable.  Adding

    Qc       ~ (8bar, 8, 1),
    Qtilde_c ~ (1, 8bar, 8)

  cancels all hidden cubic anomaly proxies.

numerical/beta result:
  For the vectorlike-completed field content, using

    b = sum_R T(R) - 3N,   N=8,

  the one-loop hidden beta coefficients are

    b_L = -16,
    b_H = -8,
    b_R = -16.

  Therefore there is no one-loop UV Landau pole before R=200 for the tested
  matching couplings.  The bookkeeping identifies SU(8)_H as equivalent
  N_f=16, inside the SQCD conformal-window range, while SU(8)_L and SU(8)_R
  sit at the N_f=N_c edge.

threshold result:
  All endpoint-completion fields are visible Spin(10) singlets, so

    Delta b_visible = (0,0,0).

current obstacle:
  Endpoint anomaly and one-loop beta bookkeeping no longer blocks the 8x8
  hidden meson route.  The remaining hard issue is still dynamical: derive the
  radial/Kahler potential or D-term sector that fixes

    Q Q^\dagger = f^2 I,
    Qtilde^\dagger Qtilde = f^2 I

  rather than imposing it as a finite-rank moment-map constraint.

next attempted nontrivial idea:
  Build a radial-driver/mass Hessian audit for the vectorlike endpoint
  completion: include Qc and Qtilde_c, write the most economical hidden
  singlet/radial driver terms, and verify that nonunitary radial meson modes
  are lifted while the unitary B moduli and visible threshold vector remain
  harmless.

verification plan:
  1. Propose W_radial or a D-term potential for Q,Qtilde,Qc,Qtilde_c.
  2. Linearize around Q=fI, Qtilde=fB and conjugate partners at the vectorlike
     locked point.
  3. Count massive nonunitary modes, hidden gauge orbits, and residual unitary
     B moduli.
  4. Confirm no visible Spin(10)-charged thresholds are introduced.

## 2026-05-09 22:25 Asia/Taipei heartbeat -- radial-driver Hessian for 8x8 endpoint lock

status:
  The task remains incomplete as an unconditional first-principles GUT
  derivation.  However, the local hidden endpoint route is now closed at the
  finite-rank D-term/Kahler Hessian level: the radial/unitary lock is no
  longer just a rank-count slogan.

files:
  Added code/audit_clockwork_radial_driver_hessian.py.

outputs:
  output/clockwork_radial_driver_hessian/summary.json
  output/clockwork_radial_driver_hessian/report.md
  output/clockwork_radial_driver_hessian/finite_radial_driver_samples.csv

tested potential:
  Around

    Q = I_8,
    T = B,
    Qc = Tc = 0,
    B^\dagger B = I,
    PBP = W_kappa,

  the tested D-term/Kahler driver is

    V = m_D^2 ||mu_rad/H(Q,T)||^2
        + m_F^2 ||P(TQ)P - W_kappa||^2
        + m_c^2 (||Qc||^2 + ||Tc||^2),

  with

    mu_rad/H = (Q Q^\dagger-I, T^\dagger T-I, Q^\dagger Q-TT^\dagger).

rank result:
  Active Q,T real variables = 256.

    D-term rank on active fields = 128,
    D-term plus fixed-block rank = 159,
    full rank with vectorlike partners = 415,
    full raw nullity = 97,
    hidden gauge orbit rank = 64,
    physical nullity after quotient = 33.

  The decomposition is therefore:

    97 raw flat directions = 64 hidden gauge directions + 33 physical unitary
    completion moduli.

  The 33 physical moduli exactly match the previous unitary quotient audit.

numerical result:
  finite samples give

    max ||B^\dagger B-I||_2 = 3.403932e-15,
    max |log singular(B)| = 1.554312e-15,
    vectorlike partner residual = 0,
    visible threshold vector = (0,0,0).

current obstacle:
  The hidden endpoint sector now passes as a local D-term/Kahler finite-rank
  completion.  What is still not first-principles is the microscopic origin of
  this D-term/Kahler potential itself: we have not derived why the strong or
  boundary dynamics must generate precisely these radial moment-map terms.

next attempted nontrivial idea:
  Either:
    A. formulate the endpoint lock as a hidden supersymmetric gauge quotient
       with FI/radial data and show the above moment maps are its actual
       D-flat equations; or
    B. demote this to an explicit conditional D-term/Kahler postulate and move
       effort back to the remaining phenomenology blockers: full flavor fit
       and fully dressed d=5 proton decay.

verification plan:
  1. If choosing A, write the hidden gauge/Kahler action and derive the moment
     maps rather than imposing them.
  2. Check whether FI/radial parameters are technically natural under the
     hidden beta functions already audited.
  3. If choosing B, mark the endpoint lock as a conditional EFT assumption in
     the final theorem map and prioritize full CKM/PMNS plus d=5 proton decay.

## 2026-05-09 23:31 Asia/Taipei heartbeat -- hidden gauge quotient origin of radial lock

status:
  The task remains incomplete as an unconditional first-principles GUT
  derivation.  But the endpoint radial/unitary equations have now been derived
  as hidden gauge-quotient moment maps, rather than only written as an
  ad hoc real potential.

files:
  Added code/audit_clockwork_hidden_gauge_quotient_origin.py.

outputs:
  output/clockwork_hidden_gauge_quotient_origin/summary.json
  output/clockwork_hidden_gauge_quotient_origin/report.md
  output/clockwork_hidden_gauge_quotient_origin/u1_charge_table.csv
  output/clockwork_hidden_gauge_quotient_origin/u1_trace_audit.csv

moment-map derivation:
  Gauge

    U(8)_L x U(8)_H x U(8)_R

  with endpoint charges

    Q  : ( 1,-1, 0),
    T  : ( 0, 1,-1),
    Qc : (-1, 1, 0),
    Tc : ( 0,-1, 1)

  for the abelian factors.  The D-term maps are

    mu_L = Q Qdag - Qcdag Qc - I,
    mu_H = Qdag Q - T Tdag - Qc Qcdag + Tcdag Tc,
    mu_R = Tdag T - Tc Tcdag - I.

  On the branch

    Q=I_8, T=B, Qc=Tc=0, Bdag B=I,

  these become exactly the radial lock equations used in the Hessian:

    Q Qdag=I,
    Tdag T=I,
    Qdag Q=T Tdag.

rank result:
  Linearized moment-map rank = 128.
  Moment plus fixed-block rank = 159.
  Fixed-block increment rank = 31.

  These exactly match the previous radial-driver Hessian on the active
  Q,T fields.

FI/anomaly result:
  The vectorlike U(1) charge traces vanish:

    Tr Q_U1L = Tr Q_U1H = Tr Q_U1R = 0,

  and the cubic U(1) proxies also vanish.  Thus the FI/radial levels are
  one-loop trace-safe in this bookkeeping.  The nonabelian vectorlike anomaly
  and beta card from the previous heartbeat remains valid.

threshold result:
  All fields are visible Spin(10) singlets, so the direct visible threshold
  vector remains

    (0,0,0).

current obstacle:
  The local endpoint lock is now a hidden gauge quotient with trace-safe FI
  data.  What remains open is not the local D-term algebra; it is whether this
  hidden Kahler/FI sector has a deeper UV origin or should be declared as a
  conditional EFT assumption.

next attempted nontrivial idea:
  Stop pushing this sector unless the goal is a fully UV-complete hidden
  theory.  The rational next move is to update the theorem map: mark the
  endpoint D-term/Kahler quotient as a conditional assumption, then return to
  the two remaining publication blockers:

    1. full CKM/PMNS/flavor fit,
    2. fully dressed d=5 proton decay tables.

verification plan:
  1. Add the hidden gauge quotient result to the conditional theorem ledger.
  2. Make sure the paper states this is conditional on the hidden Kahler/FI
     sector, not a holomorphic theorem.
  3. Resume either the full flavor fit or the dressed d=5 proton decay scan.

## 2026-05-10 00:29 Asia/Taipei heartbeat -- clockwork-rescued dressed C5 replay

status:
  The task remains incomplete as an unconditional first-principles GUT
  derivation.  But the publication-card dimension-five obstruction has moved:
  the old finite kappa=30 eigenstate-card replay is now a genuine NO-GO row,
  while the q=3,n=6 clockwork-rescued branch passes the exact local dressed
  C5 stress replay.

files:
  Added code/audit_publication_dressed_c5_clockwork_rescue.py.
  Updated code/audit_conditional_theorem_ledger.py.

outputs:
  output/publication_dressed_c5_clockwork_rescue/summary.json
  output/publication_dressed_c5_clockwork_rescue/report.md
  output/publication_dressed_c5_clockwork_rescue/dressed_channel_rows_kappa729.csv

mathematical bridge:
  The previous finite eigenstate-card replay used

    W_30 = diag(1, 1/30, 1/30, 1/30)

  and failed because the dressed Wilson tensors scale linearly in the inverse
  crossed-triplet block.  The finite clockwork branch instead generates

    W_kappa = diag(1, epsilon, epsilon, epsilon),
    epsilon = q^{-n},
    kappa = q^n.

  For the preferred card

    q = 3,
    n = 6,
    kappa = 729,
    epsilon = 1.371742112482853e-3.

  Since C5(kappa) is recomputed directly as

    C5(kappa) = C5_rank_one + (30/kappa)(C5_finite30-C5_rank_one),

  this is not a new scalar leakage shortcut; every channel row still starts
  from the exported publication eigenstate C5L/C5R tensors.

numerical result:
  Old finite kappa=30 replay:

    central unsafe 1e35 rows   = 25,
    central S_T^max            = 2.305290e-6,
    max-width unsafe 1e35 rows = 74,
    max-width S_T^max          = 1.026080e-6.

  Exact kappa=729 replay:

    central rows               = 7056,
    central unsafe 1e35 rows   = 0,
    central S_T^max            = 5.601856e-5,
    central worst margin       = 31.3807879,

    max-width rows             = 7056,
    max-width unsafe 1e35 rows = 0,
    max-width S_T^max          = 2.493375e-5,
    max-width worst margin     = 6.21691896,

    min-width rows             = 7056,
    min-width unsafe 1e35 rows = 0,
    min-width S_T^max          = 1.304227e-4,
    min-width worst margin     = 170.100788.

  The same worst channel remains p -> mu+ pi0 under the
  democratic_all_stress / near_unsafe_20TeV row, but it is now safely above
  the 1e35 yr stress target at S_T=1e-5.

ledger update:
  The theorem ledger now records:

    finite kappa=30 publication-card eigenstate C5 replay is sufficient:
      NO_GO,

    clockwork-rescued publication-card dressed C5 replay passes the full
    stress grid:
      PASS_CONDITIONAL.

  Updated status counts:

    FAIL: 1,
    NO_GO: 13,
    OPEN: 3,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 53,
    TUNED_FALLBACK: 3.

current obstacle:
  The local d=5 proton proxy is now conditionally safe, but it is not yet a
  paper-grade proton-decay theorem.  The remaining d=5 obstacle is packaging:
  regenerate the final channel-specific tables from the kappa=729 card with an
  explicit hadronic/chiral input manifest, convention ledger, and exact
  reproduction script.  In parallel, the full CKM/PMNS/flavor fit remains open.

next attempted nontrivial idea:
  Promote the kappa=729 rescue from a local proxy pass to a publication card:
  make a single machine-readable "clockwork-rescued flavor+d5 card" that
  contains Yukawa matrices, seesaw matrices, CKM/PMNS observables, C5L/C5R
  tensors, dressed channel tables, chiral constants, and all hashes.  This
  should prevent the old problem where flavor, triplet tensors, and proton
  tables lived in separate caches.

verification plan:
  1. Generate the final d=5 channel table package from
     output/publication_dressed_c5_clockwork_rescue/summary.json and the exact
     dressed channel CSV.
  2. Record central/min/max hadronic-width cases, present bounds, the 1e35 yr
     stress target, and the worst row for every channel/operator pair.
  3. Merge the card with the existing publication flavor reproducibility
     output and check whether the full CKM/PMNS/flavor observable table can be
     regenerated from the same manifest.
  4. Only then consider changing the remaining d=5 OPEN item to a
     PASS_CONDITIONAL theorem-row.

## 2026-05-10 01:36 Asia/Taipei heartbeat -- single clockwork-rescued publication manifest

status:
  The task remains incomplete as an unconditional first-principles GUT
  derivation.  But the cache-synchronization problem between flavor, seesaw,
  hidden clockwork, and dressed proton decay is now locally closed: all of
  those data have been merged into one hash-locked manifest.

files:
  Added code/build_clockwork_rescued_publication_card.py.
  Updated code/audit_conditional_theorem_ledger.py.

outputs:
  output/clockwork_rescued_publication_card/clockwork_rescued_publication_card.json
  output/clockwork_rescued_publication_card/report.md
  output/clockwork_rescued_publication_card/channel_worst_rows.csv
  output/clockwork_rescued_publication_card/flavor_observables.csv
  output/clockwork_rescued_publication_card/input_manifest.csv

manifest content:
  The new manifest binds together:

    publication_closure_card/publication_closure_card.json,
    publication_flavor_d5_reproducibility/summary.json,
    publication_triplet_eigenstate_card/triplet_eigenstate_card.json,
    publication_dressed_c5_clockwork_rescue/summary.json,
    publication_dressed_c5_clockwork_rescue/dressed_channel_rows_kappa729.csv,
    clockwork_hidden_gauge_quotient_origin/summary.json,
    conditional_theorem_ledger/summary.json.

  Each input is recorded with size and sha256 hash.

flavor result:
  From the single manifest:

    CKM score        = 7.634719e-4,
    mass score       = 1.490597e-1,
    seesaw residual  = 5.173996e-12,

    M_R = (2.380448e10, 3.220380e13, 3.926531e15) GeV.

  The flavor card recomputes exactly from its embedded Yukawa matrices and
  passes the local strict CKM, loose mass, and seesaw gates.

d5 result:
  The exact kappa=729 dressed channel CSV has 21168 rows.  Compressing by
  normalization/operator/channel gives 21 worst-row records.  Every worst row
  passes the 1e35 yr stress target at S_T=1e-5.

  The global worst row is:

    normalization = max_width,
    operator      = LLLL,
    channel       = p -> mu+ pi0,
    scenario      = democratic_all_stress,
    epsilon       = 0.9,
    spectrum      = near_unsafe_20TeV,
    margin        = 6.216918955.

  The weakest K+ nubar row is also safe:

    max_width LLLL p -> K+ nubar margin = 14.8805947.

ledger update:
  Added a PASS_CONDITIONAL row:

    Single clockwork-rescued flavor+d5 manifest is locally complete.

  Updated counts:

    FAIL: 1,
    NO_GO: 13,
    OPEN: 3,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 54,
    TUNED_FALLBACK: 3.

current obstacle:
  Locally, flavor + seesaw + dressed d=5 + hidden clockwork are now in one
  reproducible card.  The remaining obstacle is publication-grade external
  closure: replace internal target values and chiral/hadronic constants by a
  final cited input table, then decide whether the d=5 OPEN row can be
  honestly relabelled PASS_CONDITIONAL.  The full CKM/PMNS wording also needs
  tightening: we currently have a local CKM/seesaw fit, not a full modern
  global-data flavor fit.

next attempted nontrivial idea:
  Build a final "input convention ledger" that contains every numerical
  target and every width prefactor used by the publication card, with a local
  provenance hash.  Since this thread forbids web search, this should be
  presented as a no-web internal convention card, not as a final literature
  refresh.

verification plan:
  1. Extract all CKM, mass-ratio, seesaw, d=6, d=5 width, and proton-bound
     constants into a single JSON/CSV input ledger.
  2. Re-run the clockwork publication card using only that input ledger.
  3. Check that the regenerated flavor_observables.csv and
     channel_worst_rows.csv are bitwise or numerically identical.
  4. Then the remaining d=5 OPEN item can be narrowed to "external citation
     refresh only"; if the user later permits web lookup, replace the local
     input ledger with cited current values.

## 2026-05-10 heartbeat update: no-web input convention ledger

status:
  Incomplete as an unconditional GUT derivation.  The branch remains a
  conditional Spin(10)/Pati-Salam EFT.  The local flavor + seesaw +
  clockwork-rescued dressed d=5 card is now internally convention-locked.

completed in this heartbeat:
  Added `code/build_no_web_input_convention_ledger.py` and generated

    output/no_web_input_convention_ledger/input_convention_ledger.json,
    output/no_web_input_convention_ledger/summary.json,
    output/no_web_input_convention_ledger/constant_rows.csv,
    output/no_web_input_convention_ledger/report.md.

  The ledger records 78 local numerical convention rows: flavor targets,
  flavor gates, seesaw benchmark inputs, d=5 width prefactors, channel bounds,
  display filter, clockwork kappa, lifetime constants, soft-spectrum points,
  MSSM mixing inputs, RGE inputs, and legacy local proton constants.  Its
  constant-row digest is

    f3a354855dc9983fe62c3b9b7434b516e0ddd9f88828844bf2af5381c6f4db04.

  Numerical replay:

    dressed d=5 rows checked        = 21168,
    width-prefactor mismatches      = 0,
    present-bound mismatches        = 0,
    display-filter mismatches       = 0,
    kappa mismatches                = 0,
    max C6 relative error           = 0,
    max tau relative error          = 0,
    max present-margin relative err = 0,
    max 1e35-margin relative err    = 0.

ledger update:
  Added a PASS_CONDITIONAL row:

    No-web input convention ledger reproduces the dressed d=5 card arithmetic.

  Updated counts:

    FAIL: 1,
    NO_GO: 13,
    OPEN: 3,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 55,
    TUNED_FALLBACK: 3.

current obstacle:
  The publication d=5 bottleneck is no longer an internal arithmetic or cache
  mismatch.  It is now a convention-to-literature replacement problem: the
  no-web local targets and width constants must eventually be replaced by a
  cited final input table, then the same ledger and dressed-row replay must be
  regenerated.  Full CKM/PMNS remains a local CKM/seesaw fit rather than a
  full global-data flavor fit.

next attempted nontrivial idea:
  Split the remaining "full flavor + full d=5 + supplemental reproducibility"
  blocker into two tracks:

    A. a no-web internal closure track, where every table in the TeX is
       sourced from the new ledger and manifest hashes;
    B. a later citation-refresh track, only if web/literature lookup is
       allowed, replacing the no-web convention values while preserving the
       same code-level replay.

verification plan:
  1. Insert the no-web input convention ledger into the TeX as a proposition
     and appendix pointer.
  2. Compile and verify the PDF/log.
  3. Next heartbeat: make the TeX tables explicitly point to the generated
     JSON/CSV hashes, then decide whether the d=5 OPEN item should be renamed
     "external input refresh remains open" instead of "channel-specific d=5
     proton decay is completed".

## 2026-05-10 heartbeat update: d=5 open item narrowed

status:
  Incomplete as an unconditional first-principles GUT.  The no-web local
  clockwork-rescued flavor+d=5 package is internally arithmetic-consistent,
  but the final theory still has three open blockers.

completed in this heartbeat:
  The theorem ledger OPEN item was renamed from

    Channel-specific d=5 proton decay is completed

  to the narrower and more accurate

    External cited d=5 input refresh is completed.

  This records the fact that the exact clockwork-rescued dressed replay already
  passes locally:

    local dressed rows   = 21168,
    worst 1e35 margin    = 6.216918955,
    no-web ledger replay = true.

  The TeX no-web input convention proposition now includes short SHA prefixes
  for the key machine artifacts:

    constant_rows.csv                         f3a354855dc9,
    clockwork_rescued_publication_card.json   92adc5b90ba1,
    dressed_channel_rows_kappa729.csv         e9ab804c9577,
    proton_decay_verification.json            8a52caa56c40.

ledger update:
  Counts are unchanged, but the meaning of the d=5 OPEN row is sharper:

    FAIL: 1,
    NO_GO: 13,
    OPEN: 3,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 55,
    TUNED_FALLBACK: 3.

  Current OPEN blockers are:

    1. Full CKM/PMNS/flavor fit is completed.
    2. External cited d=5 input refresh is completed.
    3. A5-A6 have a microscopic first-principles origin.

current obstacle:
  The d=5 proton-decay calculation is locally closed only as a no-web
  convention-locked proxy.  It still needs an externally cited hadronic/chiral
  input table and final flavor target table before it can be called
  publication-final.  The larger first-principles issue remains A5-A6: the
  hidden clockwork/Kahler/FI quotient is conditional, not derived from PSLT
  alone.

next attempted nontrivial idea:
  Build a "no-web table provenance appendix" that makes every numerical table
  in the TeX traceable to one generated JSON/CSV artifact, then audit whether
  the full-flavor blocker can be similarly narrowed into (i) local matrix
  reproducibility and (ii) external target refresh.  This keeps the mathematical
  core honest while reducing publication risk.

verification plan:
  1. Recompile the TeX after the artifact-hash table insertion.
  2. Check the LaTeX log for warnings/errors/overfull boxes.
  3. Next: add a generated table-provenance appendix or CSV-to-TeX manifest,
     then verify that no major numerical claim in the paper is orphaned from a
     machine-readable output.

## 2026-05-10 heartbeat update: table provenance manifest

status:
  Still incomplete as an unconditional first-principles GUT.  The local
  clockwork-rescued flavor+d=5 package is now convention-locked and
  table-provenance locked.  The remaining blockers are unchanged in count:
  full CKM/PMNS flavor fit, external cited d=5 input refresh, and A5-A6
  microscopic origin.

completed in this heartbeat:
  Removed a provenance cycle from `build_clockwork_rescued_publication_card.py`:
  the publication card no longer hashes the conditional theorem ledger as an
  input, because the theorem ledger itself reads the publication card.  The
  publication card now manages only its local flavor+d5+hidden-clockwork
  package, while the theorem ledger owns the OPEN blocker list.

  Regenerated:

    output/clockwork_rescued_publication_card/clockwork_rescued_publication_card.json,
    output/no_web_input_convention_ledger/summary.json,
    output/conditional_theorem_ledger/summary.json.

  The new publication-card hash prefix is

    563d883ce1f6.

  Added `code/build_no_web_table_provenance_manifest.py` and generated

    output/no_web_table_provenance_manifest/provenance_rows.csv,
    output/no_web_table_provenance_manifest/summary.json,
    output/no_web_table_provenance_manifest/report.md.

numerical verification:
  The provenance manifest contains 14 rows.  All artifacts exist.  For the
  11 rows whose numerical key is required to appear directly in the TeX, all
  11 are found:

    required TeX keys found = 11/11,
    all required TeX keys found = true.

  Covered printed keys include:

    convention digest f3a354855dc9...,
    publication card hash 563d883ce1f6,
    d5 row CSV hash e9ab804c9577,
    proton convention hash 8a52caa56c40,
    CKM score 7.634719e-4,
    mass score 1.490597e-1,
    seesaw residual 5.173996e-12,
    d5 rows 21168,
    worst d5 margin 6.216918955,
    weakest K+ nubar margin 14.8805947,
    clockwork kappa 729.

TeX sync:
  Added a "No-web table provenance manifest" proposition to the paper.  The
  TeX no-web input ledger hash table now uses the current publication-card
  prefix 563d883ce1f6.

current obstacle:
  No major local closure-package numerical claim is now orphaned from generated
  artifacts.  The remaining risk is physical rather than bookkeeping:
  replace local no-web inputs by cited external values, then rerun the same
  provenance and d=5 ledger; and separately derive or demote the A5-A6 hidden
  clockwork/Kahler/FI quotient.

next attempted nontrivial idea:
  Start attacking the full-flavor blocker in the same style: build a
  flavor-target provenance ledger that separates local matrix reproducibility
  from external target replacement, then check whether PMNS/CKM target updates
  can be swapped without invalidating the source-consistent crossed-120
  branch.

verification plan:
  1. Compile the updated TeX and check the log.
  2. On the next heartbeat, generate a flavor-target provenance ledger:
     local targets, fitted observables, residuals, matrices, and external
     placeholders separated into distinct machine-readable rows.
  3. If the no-web target ledger is clean, update the OPEN blocker wording
     from "Full CKM/PMNS/flavor fit is completed" to the sharper
     "External cited flavor target refresh and PMNS completion are completed".

## 2026-05-10 12:08 UTC heartbeat: flavor-target provenance split

status:
  Still incomplete as an unconditional first-principles GUT.  The current
  result remains a verified conditional Spin(10)/Pati-Salam EFT branch.  This
  heartbeat narrows the flavor blocker: the local source-consistent flavor card
  is reproducible, while external target refresh and PMNS completion remain
  open.

completed in this heartbeat:
  Added `code/build_no_web_flavor_target_provenance.py` and generated

    output/no_web_flavor_target_provenance/target_rows.csv,
    output/no_web_flavor_target_provenance/seesaw_rows.csv,
    output/no_web_flavor_target_provenance/matrix_manifest.csv,
    output/no_web_flavor_target_provenance/summary.json,
    output/no_web_flavor_target_provenance/report.md.

  Updated `code/audit_conditional_theorem_ledger.py` so the previous OPEN
  blocker

    Full CKM/PMNS/flavor fit is completed

  is now the sharper

    External cited flavor target refresh and PMNS completion are completed.

  Updated `code/build_no_web_table_provenance_manifest.py` to include the new
  flavor-target ledger and its all-Yukawa matrix digest.  Added a new TeX
  proposition, "No-web flavor-target provenance ledger", and updated the
  no-web table provenance manifest proposition.

numerical verification:
  The flavor-target provenance ledger contains

    target rows = 12,
    seesaw rows = 15,
    matrix-manifest rows = 5.

  The replayed local scores exactly reproduce the stored publication flavor
  card:

    CKM score diff = 0.000e+00,
    mass score diff = 0.000e+00.

  The local source-consistent gates remain true:

    local targets match no-web ledger = true,
    card recomputes within tolerance = true,
    local flavor gates pass = true.

  The ledger intentionally keeps the two publication-level items false:

    external_target_refresh_done = false,
    pmns_completion_done = false.

  The combined digest of the embedded Y_u,Y_d,Y_e,Y_nu matrices begins

    dccb2b3d8002.

  Regenerated the conditional theorem ledger:

    FAIL: 1,
    NO_GO: 13,
    OPEN: 3,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 55,
    TUNED_FALLBACK: 3.

  The current OPEN blockers are now:

    1. External cited flavor target refresh and PMNS completion are completed.
    2. External cited d=5 input refresh is completed.
    3. A5-A6 have a microscopic first-principles origin.

  Regenerated the no-web table provenance manifest.  It now has 16 rows, with
  all 12 required TeX keys found:

    required TeX keys found = 12/12,
    provenance_manifest_complete = true.

current obstacle:
  There is no longer a local hidden cache/provenance mismatch in the flavor
  card.  The remaining flavor obstacle is physical and publication-facing:
  choose final cited CKM, quark/lepton mass, neutrino oscillation, phase, and
  uncertainty inputs; then rerun the same source-consistent flavor/d5 card and
  complete PMNS observables in the common field basis.

next attempted nontrivial idea:
  Build an external-input placeholder manifest schema with columns for value,
  uncertainty, scale, scheme, running convention, and citation key.  Then run a
  no-web dry replay using the current local values through that schema; when
  references are allowed, only the manifest rows need replacement.

verification plan:
  1. Compile the TeX twice and check the log.
  2. Add a PMNS observable replay table sourced from the same embedded
     Y_e,Y_nu,m_nu matrices, including angles, phase convention, and
     mass-splitting residuals.
  3. Replace the dry local target rows by cited external target rows and rerun
     `build_no_web_flavor_target_provenance.py`, the conditional theorem
     ledger, and the table provenance manifest.

## 2026-05-10 16:22 UTC heartbeat: PMNS benchmark replay ledger

status:
  Still incomplete as an unconditional first-principles GUT.  The branch is
  still a conditional Spin(10)/Pati-Salam EFT construction.  This heartbeat
  narrows the flavor blocker further by separating an exact local PMNS
  benchmark replay from the still-open source-consistent/global PMNS fit.

completed in this heartbeat:
  Added `code/build_no_web_pmns_benchmark_replay.py` and generated

    output/no_web_pmns_benchmark_replay/observable_rows.csv,
    output/no_web_pmns_benchmark_replay/matrix_rows.csv,
    output/no_web_pmns_benchmark_replay/summary.json,
    output/no_web_pmns_benchmark_replay/report.md.

  Updated `code/audit_conditional_theorem_ledger.py` so the flavor OPEN item
  now records both facts:

    pmns_bench = true,
    pmns_pub = false.

  Updated `code/build_no_web_table_provenance_manifest.py` and the TeX paper
  so the PMNS benchmark pair digest is part of the no-web provenance manifest.

numerical verification:
  The PMNS benchmark replay contains

    observable rows = 13,
    matrix rows = 5.

  The PMNS pair digest begins

    f8c599abcf19.

  The local exact CP1/O(2) seesaw benchmark reconstructs

    sin^2 theta12 = 0.30400000000005034,
    sin^2 theta13 = 0.022200000000032458,
    sin^2 theta23 = 0.5729999999999305,

  against the local target

    (0.304, 0.0222, 0.573).

  Residuals:

    max PMNS angle residual = 6.950e-14,
    max light-mass residual = 1.025e-13 eV,
    max mass-splitting residual = 1.029e-14 eV^2,
    seesaw matrix residual = 2.779e-12.

  The local PMNS benchmark replay passes the 1e-10 gate.

  Regenerated the conditional theorem ledger.  Counts remain:

    FAIL: 1,
    NO_GO: 13,
    OPEN: 3,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 55,
    TUNED_FALLBACK: 3.

  Regenerated the no-web table provenance manifest.  It now has 18 rows, with
  all 13 required TeX keys found:

    required TeX keys found = 13/13,
    provenance_manifest_complete = true.

TeX sync:
  Added a proposition "No-web PMNS benchmark replay".  Updated the no-web
  table provenance proposition from 16/12 rows to 18/13 rows and included the
  PMNS digest.

current obstacle:
  The local PMNS benchmark itself is reproducible, but it is not yet the final
  publication flavor theorem.  The remaining task is to attach a PMNS replay to
  the source-consistent crossed-120 publication card after final cited
  CKM/mass/neutrino target replacement.

next attempted nontrivial idea:
  Build a source-consistent PMNS replay card that uses the current
  publication-closure Y_e and Y_nu matrices, then explicitly states whether
  the PMNS target is inherited from the old exact CP1/O(2) benchmark or must be
  refit.  This will tell us whether the source-consistent CKM repair preserved
  PMNS or only preserved the quark/mass/d5 side.

verification plan:
  1. Extract U_e from the publication-closure charged-lepton matrix.
  2. Construct the PMNS target/replay convention in the same basis and compare
     angles, Jarlskog, masses, and splittings.
  3. If the source-consistent card fails PMNS, add a constrained lepton-sector
     deformation or demote the flavor closure to CKM/mass/seesaw-only until a
     joint PMNS refit is performed.

## 2026-05-10 17:22 UTC heartbeat: source-consistent PMNS compatibility

status:
  Still incomplete as an unconditional first-principles GUT.  The branch remains
  a conditional Spin(10)/Pati-Salam EFT construction.  This heartbeat checks
  whether the source-consistent crossed-120 publication card actually remains
  PMNS-compatible after the CKM repair.

completed in this heartbeat:
  Added `code/build_source_consistent_pmns_replay.py` and generated

    output/source_consistent_pmns_replay/observable_rows.csv,
    output/source_consistent_pmns_replay/matrix_manifest.csv,
    output/source_consistent_pmns_replay/summary.json,
    output/source_consistent_pmns_replay/report.md.

  Updated `code/audit_conditional_theorem_ledger.py` so the flavor OPEN item
  now records:

    pmns_bench = true,
    source_pmns = true,
    pmns_pred = false.

  Updated `code/build_no_web_table_provenance_manifest.py` and the TeX paper to
  include the source-consistent PMNS compatibility digest.

mathematical derivation:
  For the publication card's embedded Y_e and Y_nu, compute U_e from

    U_e^\dagger Y_e Y_e^\dagger U_e = diagonal.

  Fix the same local PMNS benchmark U_PMNS and define

    U_nu = U_e U_PMNS,
    m_nu = U_nu^* diag(m_1,m_2,m_3) U_nu^\dagger.

  With m_D = 100 GeV * Y_nu, reconstruct

    M_R = -m_D^T m_nu^{-1} m_D.

  The replay then checks

    m_nu^reco = -m_D M_R^{-1} m_D^T

  and compares PMNS angles, light masses, splittings, and the matrix residual.
  This is a compatibility proof, not a predictive Majorana texture derivation.

numerical verification:
  The source-consistent PMNS replay contains

    observable rows = 9,
    matrix rows = 4.

  The source PMNS pair digest begins

    e33901f5bb79.

  Residuals:

    max PMNS angle residual = 1.110e-16,
    max light-mass residual = 2.014e-13 eV,
    max mass-splitting residual = 2.022e-14 eV^2,
    seesaw matrix residual = 5.174e-12,
    theta_norm = 4.359e-11.

  Heavy Majorana singular values:

    M_R = (2.3804475922e10, 3.2203796830e13, 3.9265310084e15) GeV,
    condition number = 1.6494927346e5.

  The source-consistent PMNS compatibility gate passes.  The predictive PMNS
  fit gate remains false because M_R is reconstructed from the chosen PMNS
  target.

  Regenerated the conditional theorem ledger.  Counts remain:

    FAIL: 1,
    NO_GO: 13,
    OPEN: 3,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 55,
    TUNED_FALLBACK: 3.

  Regenerated the no-web table provenance manifest.  It now has 20 rows, with
  all 14 required TeX keys found:

    required TeX keys found = 14/14,
    provenance_manifest_complete = true.

current obstacle:
  The CKM-repaired source-consistent card is PMNS-compatible, but only because
  the inverse seesaw reconstructs M_R.  The remaining flavor obstacle is now
  sharply the lack of a predictive or externally refit Majorana/PMNS sector:
  either derive M_R from a constrained Majorana texture, or install cited final
  CKM/mass/neutrino targets and perform a genuine joint source-consistent fit.

next attempted nontrivial idea:
  Build a Majorana-texture rank audit: restrict M_R to the same CP1/O(2)
  Veronese plus trace/contact/shadow basis used elsewhere, then solve for the
  best approximation to the reconstructed source-consistent M_R.  If the
  residual is small and stable under target variation, PMNS can be promoted
  from compatibility to a constrained texture fit.

verification plan:
  1. Decompose the reconstructed M_R into Veronese, trace-lift, and contact
     components.
  2. Report the relative residual, condition number, and sensitivity of PMNS
     angles to coefficient perturbations.
  3. If the residual is too large, mark the Majorana sector as an explicit
     free inverse-seesaw input in the paper rather than a derived PSLT/CP1
     prediction.

## 2026-05-10 18:24 Taipei heartbeat: source Majorana texture rank audit closed

status:
  The task is still incomplete as an unconditional first-principles GUT
  derivation, but the immediate Majorana-texture ambiguity is now sharply
  quantified.  The source-consistent PMNS replay remains compatible only after
  inverse-seesaw reconstruction of M_R; the reconstructed M_R is not a
  Veronese-only CP1/O(2) texture.

files:
  - `code/audit_source_majorana_texture_rank.py`
  - `output/source_majorana_texture_rank/summary.json`
  - `output/source_majorana_texture_rank/report.md`
  - `code/audit_conditional_theorem_ledger.py`
  - `code/build_no_web_table_provenance_manifest.py`
  - `paper/gut_framework.tex`

mathematical derivation:
  Starting from the source-consistent replay, reconstruct

    M_R = -m_D^T m_nu^{-1} m_D.

  Normalize by the largest singular value M_* and decompose the complex
  symmetric matrix into

    M_R / M_* = M_V + zeta K + R_perp,

  where M_V lies in the five-complex-dimensional CP1/O(2) Veronese Majorana
  subspace obeying

    (M_V)_{11} = 2 (M_V)_{02},

  and

    K = (1/sqrt(3)) [[0,0,1],[0,-1,0],[1,0,0]]

  is the orthogonal trace/contact direction.  The projection is just the
  Frobenius-orthogonal split of Sym^2(Sym^2 C^2) into the Veronese component
  plus the spin-zero contact component.

numerical verification:
  - largest singular scale: `3.926531e15 GeV`
  - condition number: `1.649493e5`
  - Veronese-only relative residual: `1.304275e-01`
  - contact fraction: `1.304275e-01`
  - Veronese+contact residual: `2.687332e-17`
  - post-projection Veronese constraint residual: `1.570092e-16`
  - contact-lift essential: `true`
  - predictive Majorana texture closed: `false`

ledger/provenance sync:
  Regenerated the conditional theorem ledger.  Counts are now:

    FAIL: 1,
    NO_GO: 13,
    OPEN: 3,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 56,
    TUNED_FALLBACK: 3.

  Regenerated the no-web table provenance manifest after adding the source
  Majorana rank artifact.  It now has:

    rows = 22,
    required TeX keys found = 15/15,
    provenance_manifest_complete = true.

current obstacle:
  The Majorana/PMNS sector is still not predictive.  The contact component is
  O(0.13), so it cannot be dismissed as a small numerical artifact.  It must
  either be derived from the same shadow/contact/source mechanism used in the
  flavor and triplet sectors, or be declared as an explicit conditional
  inverse-seesaw input.

next attempted nontrivial idea:
  Build a constrained Majorana source action whose F-terms force exactly the
  Veronese-plus-contact split above.  The useful target is not Veronese-only;
  it is a one-contact-lift theorem with a small number of coefficients that
  predicts the PMNS target rather than reconstructing it.

verification plan:
  1. Parameterize M_R by the five Veronese coefficients plus one contact
     coefficient and scan whether PMNS angles and splittings can be fitted
     without arbitrary inverse reconstruction.
  2. Add stability checks under small target perturbations and under the
     crossed-120 flavor source deformations.
  3. Feed the resulting PMNS-compatible coefficient card back into the d=5
     proton scan, because the same right-handed rotations enter the triplet
     Wilson tensors.

## 2026-05-10 19:39 Taipei heartbeat: Majorana contact sensitivity scan

status:
  The task remains incomplete as a first-principles GUT theorem.  The current
  Majorana/PMNS obstruction is now sharper: the source-consistent contact lift
  is not merely nonzero; its complex coefficient must be locked extremely
  accurately if the present PMNS benchmark is to be a prediction rather than an
  inverse-seesaw reconstruction.

files:
  - `code/scan_majorana_contact_sensitivity.py`
  - `output/majorana_contact_sensitivity/summary.json`
  - `output/majorana_contact_sensitivity/report.md`
  - `output/majorana_contact_sensitivity/real_scale_scan.csv`
  - `output/majorana_contact_sensitivity/phase_ring_scan.csv`
  - `paper/gut_framework.tex`
  - `code/audit_conditional_theorem_ledger.py`
  - `code/build_no_web_table_provenance_manifest.py`

mathematical derivation:
  With the source-consistent inverse-seesaw matrix decomposed as

    M_R / M_* = M_V + zeta K,

  scan only the contact source coefficient:

    M_R(s) = M_* (M_V + s zeta K),

  and the phase ring:

    M_R(delta) = M_* (M_V + exp(i delta) zeta K).

  For each point compute

    m_nu(s) = -m_D M_R(s)^{-1} m_D^T,

  Takagi-diagonalize `m_nu`, form

    U_PMNS(s) = U_e^\dagger U_nu(s),

  and compare the three PMNS angles and the two mass splittings to the local
  benchmark.  The first derivative follows directly from

    d m_nu / ds =
      m_D M_R^{-1} (dM_R/ds) M_R^{-1} m_D^T.

numerical verification:
  At Veronese-only `s=0`:

    max PMNS-angle residual = 5.869949e-01,
    max relative splitting residual = 9.974501e-01.

  At the reconstructed point `s=1, delta=0`:

    max PMNS-angle residual = 9.007795e-13,
    max relative splitting residual = 2.122693e-11.

  Under the deliberately loose local gate

    max angle residual <= 3.0e-2,
    max splitting relative residual <= 3.0e-1,

  the adaptive contact windows are

    scale half-width Delta s = 3.208798e-05,
    phase half-width Delta delta = 5.424119e-05 rad.

  Tight gate half-widths are even smaller:

    Delta s_tight = 9.937927e-07,
    Delta delta_tight = 1.799257e-06 rad.

  Local derivatives at `s=1`:

    d sin^2(theta12)/ds = -1.053664e2,
    d sin^2(theta13)/ds =  1.371521e2,
    d sin^2(theta23)/ds = -2.742749e2,
    d Delta m21^2/ds = -1.141987e-1 eV^2,
    d Delta m31^2/ds = -5.363911e1 eV^2.

ledger/provenance sync:
  Regenerated the conditional theorem ledger.  Counts are now:

    FAIL: 1,
    NO_GO: 13,
    OPEN: 3,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 57,
    TUNED_FALLBACK: 3.

  Regenerated the no-web table provenance manifest after adding contact
  sensitivity keys:

    rows = 24,
    required TeX keys found = 17/17,
    provenance_manifest_complete = true.

current obstacle:
  The contact coefficient is a source-locking datum.  The PMNS result cannot
  be honestly promoted to a predictive theorem until the complex coefficient
  `zeta` is derived from an F-term/D-term/source equation, or until the paper
  explicitly labels it as an inverse-seesaw input.

next attempted nontrivial idea:
  Construct a minimal Majorana source-locking sector with one driving field
  imposing

    M_{11} - 2 M_{02} = -sqrt(3) zeta

  and one clockwork/hidden-radial equation fixing both `|zeta|` and `arg zeta`.
  The goal is not to remove the contact term, but to derive its complex value
  from the same shadow/contact mechanism already used elsewhere.

verification plan:
  1. Write an explicit holomorphic source superpotential for the contact
     coefficient and compute its F-flat Hessian.
  2. Check whether the source-locking modes form complete visible-threshold
     multiplets or hidden singlets.
  3. Re-run the PMNS and d=5 scans using the locked coefficient, including
     small source-sector perturbations to quantify stability.

## 2026-05-10 20:13 Taipei heartbeat: affine Majorana source-locking fallback

status:
  The task is still incomplete.  A minimal source-locking superpotential can
  lock the reconstructed contact coefficient without flat directions, but it
  does not predict the coefficient.  This is therefore a controlled conditional
  fallback, not a first-principles Majorana/PMNS theorem.

files:
  - `code/audit_majorana_source_locking_sector.py`
  - `output/majorana_source_locking_sector/summary.json`
  - `output/majorana_source_locking_sector/report.md`
  - `paper/gut_framework.tex`
  - `code/audit_conditional_theorem_ledger.py`
  - `code/build_no_web_table_provenance_manifest.py`

mathematical derivation:
  Introduce hidden-singlet chiral fields

    Z, P, Q, A, B, C

  and the renormalizable holomorphic source superpotential

    W_zeta = A (Z - P Q) + B (P - p0) + C (Q - q0),

  with

    p0 q0 = zeta.

  The F-terms are

    F_Z = A,
    F_P = -A Q + B,
    F_Q = -A P + C,
    F_A = Z - P Q,
    F_B = P - p0,
    F_C = Q - q0.

  At the vacuum

    Z = zeta, P = p0, Q = q0, A = B = C = 0,

  all F-terms vanish.  The holomorphic Hessian in field order
  `(Z,P,Q,A,B,C)` has nonzero entries

    W_ZA = 1,
    W_PA = -q0,
    W_QA = -p0,
    W_PB = 1,
    W_QC = 1.

  This tests whether the source lock has local moduli or visible threshold
  cost.  It does not derive zeta because p0 and q0 are target inputs.

numerical verification:
  Target contact coefficient:

    zeta = 0.1076472949 + 0.0736514853 i,
    |zeta| = 1.304319e-01,
    arg(zeta) = 6.000380e-01 rad.

  Balanced factorization:

    p0 = sqrt(|zeta|),
    q0 = sqrt(|zeta|) exp(i arg zeta).

  Results:

    |p0 q0 - zeta| = 3.103168e-17,
    F-term norm at vacuum = 3.103168e-17,
    Hessian rank = 6/6,
    Hessian singular values =
      (1.287467, 1.287467, 1.000000, 1.000000, 0.776719, 0.776719),
    visible threshold vector = (0,0,0).

  Inherited precision requirement from the previous PMNS sensitivity scan:

    loose scale half-width = 3.208798e-05,
    loose phase half-width = 5.424119e-05 rad,
    tight scale half-width = 9.937927e-07,
    tight phase half-width = 1.799257e-06 rad.

ledger/provenance sync:
  Regenerated the conditional theorem ledger:

    FAIL: 1,
    NO_GO: 13,
    OPEN: 3,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 57,
    TUNED_FALLBACK: 4.

  Regenerated the no-web table provenance manifest:

    rows = 26,
    required TeX keys found = 19/19,
    provenance_manifest_complete = true.

current obstacle:
  The affine source sector locks zeta after p0 and q0 are supplied.  It does
  not explain why the hidden sector should choose those constants to 1e-5
  precision.  The remaining first-principles problem is therefore the origin
  of the hidden source values, not the algebraic existence of a lock.

next attempted nontrivial idea:
  Replace the affine constants p0 and q0 by a hidden quotient/clockwork or
  modular-shadow extremum whose vacuum equations determine |zeta| and arg(zeta).
  The concrete target is a small hidden sector whose F/D equations yield
  p0 q0 = zeta while keeping all added fields hidden singlets or complete
  visible multiplets.

verification plan:
  1. Promote p0 and q0 to mesons of a hidden U(1) or U(N) quotient.
  2. Compute the combined F/D Hessian and check for phase/radial moduli.
  3. Quantify whether Planck-suppressed or soft-breaking perturbations move
     zeta by more than the PMNS tolerance windows.
  4. If no non-tuned source appears, keep the Majorana contact coefficient as
     an explicit conditional EFT datum in the final theorem map.

## 2026-05-10 21:15 Taipei heartbeat: hidden quotient no-go for Majorana zeta

status:
  The task remains incomplete.  The obvious hidden quotient upgrade of the
  affine source constants does not predict the PMNS-sensitive Majorana contact
  coefficient.  This is a useful no-go: the bottleneck has moved from "can zeta
  be locked?" to "what microscopic hidden dynamics chooses zeta?"

files:
  - `code/audit_majorana_hidden_quotient_origin.py`
  - `output/majorana_hidden_quotient_origin/summary.json`
  - `output/majorana_hidden_quotient_origin/report.md`
  - `paper/gut_framework.tex`
  - `code/audit_conditional_theorem_ledger.py`
  - `code/build_no_web_table_provenance_manifest.py`

mathematical derivation:
  Candidate A uses a hidden U(1) quotient with fields P,Q of charges (+1,-1):

    V_D = 1/2 (|P|^2 - |Q|^2)^2.

  At the balanced target |P|=|Q|=sqrt(|zeta|), D-flatness fixes only the radial
  difference.  The radial sum and the gauge-invariant product magnitude/phase
  remain moduli.

  Candidate B adds a holomorphic product constraint:

    W_X = X(PQ - Z),

  with scalar potential

    V = |PQ-Z|^2 + |XQ|^2 + |XP|^2 + |X|^2 + V_D.

  At Z=PQ=zeta and X=0, this enforces Z=PQ but transfers the modulus into Z
  rather than selecting its complex value.

numerical verification:
  Target inherited from the affine source-locking audit:

    |zeta| = 1.304319e-01,
    arg(zeta) = 6.000380e-01 rad.

  Required PMNS tolerance inherited from contact sensitivity:

    loose scale half-width = 3.208798e-05,
    loose phase half-width = 5.424119e-05 rad.

  Hessian audit:

    D-only hidden U(1): rank = 1/4,
    flat real directions before quotient = 3,
    predicts |zeta| = false,
    predicts arg(zeta) = false.

    D plus product constraint: rank = 5/8,
    flat real directions before quotient = 3,
    predicts |zeta| = false,
    predicts arg(zeta) = false.

    affine source fallback: F norm = 3.103168e-17,
    Hessian rank = 6/6,
    singular-value floor = 7.767189e-01,
    visible threshold vector = (0,0,0),
    but predicts |zeta| and arg(zeta) = false.

ledger/provenance sync:
  Regenerated the conditional theorem ledger:

    FAIL: 1,
    NO_GO: 14,
    OPEN: 3,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 57,
    TUNED_FALLBACK: 4.

  Regenerated the no-web table provenance manifest:

    rows = 28,
    required TeX keys found = 21/21,
    provenance_manifest_complete = true.

current obstacle:
  Pure D-flat quotient and the simple product constraint cannot determine
  zeta.  The affine source sector only hides zeta in p0,q0.  Therefore the
  remaining first-principles problem is a genuine hidden dynamics that fixes
  the product magnitude and phase to the PMNS tolerance window.

next attempted nontrivial idea:
  Test whether a discrete clockwork/monomial hidden sector can reduce the
  arbitrary complex input to integer charges plus one real scale, e.g.

    W = X(P^n Q^m - Lambda^{n+m}) + phase-locking term,

  and quantify whether the residual phase/scale still requires a spurion.  If
  yes, mark the Majorana contact coefficient as an irreducible conditional EFT
  datum.

verification plan:
  1. Enumerate small integer monomial constraints (n,m <= 6) and count how many
     independent dimensionful/phase inputs remain.
  2. Compute Hessian ranks and leftover moduli for each monomial clockwork.
  3. Compare the natural discretization precision to the PMNS windows
     Delta s ~ 3.2e-5 and Delta phase ~ 5.4e-5 rad.
  4. Promote only mechanisms that fix both modulus and phase without inserting
     a target complex spurion.

## 2026-05-10 22:29 Taipei heartbeat: monomial clockwork no-go for Majorana zeta

status:
  The task remains incomplete.  The discrete monomial/clockwork upgrade of the
  affine Majorana source does not predict the PMNS-sensitive contact
  coefficient in the small-order regime.  This is now a second no-go after the
  minimal hidden quotient: zeta can be locked, but its complex value is still a
  conditional input unless a stronger hidden dynamics is supplied.

files:
  - `code/audit_majorana_monomial_clockwork_origin.py`
  - `output/majorana_monomial_clockwork_origin/summary.json`
  - `output/majorana_monomial_clockwork_origin/report.md`
  - `code/audit_conditional_theorem_ledger.py`
  - `code/build_no_web_table_provenance_manifest.py`
  - `paper/gut_framework.tex`
  - `roadmap.md`

mathematical derivation:
  The test tries to replace the affine source constants p0,q0 by an integer
  monomial or root-of-unity phase.  In the real-coefficient version the phase
  is restricted to

    theta = 2 pi k / N.

  The target extracted from the inverse-seesaw Majorana contact is

    arg(zeta) = 6.000380e-01 rad.

  The loose PMNS-compatible phase window from the contact-sensitivity scan is

    |theta - arg(zeta)| <= 5.424119e-05 rad.

  Therefore small denominators predict zeta only if one of their discrete
  phases falls inside this very narrow interval.  A complex monomial
  coefficient would trivially fit the phase, but it would be exactly the
  spurion we were trying to remove.  A real monomial scale can fit the
  magnitude only by supplying a continuous hidden scale with relative tolerance

    Delta |zeta| / |zeta| = 3.208798e-05

  for the direct zeta-scale case, and tighter if zeta is generated as a power.

numerical verification:
  Target and tolerance:

    |zeta| = 1.304319e-01,
    arg(zeta) = 6.000380e-01 rad,
    loose scale half-width = 3.208798e-05,
    loose phase half-width = 5.424119e-05 rad.

  Small-denominator scan:

    best N <= 6: N = 6, k = 1,
    phase residual = 4.471595e-01 rad,
    residual / tolerance = 8.243910e3,
    passes loose phase = false.

  Extended denominator check:

    first acceptable denominator = 178,
    k = 17,
    phase residual = 4.147512e-05 rad.

  Verdict:

    small_monomial_clockwork_predicts_phase = false,
    small_monomial_clockwork_predicts_scale = false,
    complex_spurion_needed_for_small_orders = true,
    continuous_scale_tuning_required = true.

ledger/provenance sync:
  Regenerated the conditional theorem ledger after adding the monomial
  clockwork no-go row:

    FAIL: 1,
    NO_GO: 15,
    OPEN: 3,
    PASS: 3,
    PASS_AS_KINEMATICS: 1,
    PASS_CONDITIONAL: 57,
    TUNED_FALLBACK: 4.

  Regenerated the no-web table provenance manifest:

    rows = 30,
    required TeX keys found = 23/23,
    provenance_manifest_complete = true.

  Updated `paper/gut_framework.tex` with a new proposition
  "Monomial clockwork no-go for zeta" and updated the no-web table provenance
  proposition from 28/21 rows to 30/23 rows.  Recompiled
  `paper/gut_framework.pdf` twice.  The log check reports only the package
  line for rerunfilecheck and no unresolved warnings/errors.

current obstacle:
  The Majorana contact coefficient zeta is now the dominant first-principles
  obstruction.  Veronese-only Majorana fails; contact works only if zeta is
  fixed at the 1e-5 level.  The affine source locks it but imports p0,q0; the
  D/product quotient leaves moduli; small monomial/clockwork phases miss the
  target by thousands of tolerance widths.  The honest paper-level status is
  therefore a conditional Spin(10)/PSLT-inspired EFT with zeta as an explicit
  source datum, unless a non-minimal hidden sector is introduced and justified.

next attempted nontrivial idea:
  Stop spending cycles on small-order mechanisms.  There are only two credible
  routes left:

    Route 1: demote zeta formally to an irreducible conditional EFT datum and
    close the theorem ledger as a conditional model-building paper.

    Route 2: audit a high-denominator or modular-shadow hidden sector whose
    denominator/phase is not hand-picked, and include its UV/threshold cost in
    the same ledger.  The first real root that matches the loose phase window
    appears at N=178, so this route must justify why such a large denominator
    is natural rather than disguised tuning.

verification plan:
  1. Add a final "conditional theorem boundary" proposition: PSLT + Spin(10)
     EFT + source zeta implies the current branch; PSLT alone does not imply
     zeta or a unique GUT.
  2. If Route 2 is pursued, scan whether a modular-shadow or high-denominator
     clockwork sector predicts N=178-like phase locking without adding a
     complex spurion, and compute its added Dynkin/threshold/hidden-field cost.
  3. Otherwise, freeze zeta as a benchmark-card datum and move the remaining
     work to external cited input refresh and paper polishing.

## 2026-05-10 23:29 Taipei heartbeat: conditional theorem boundary certificate

status:
  The task remains incomplete as an unconditional first-principles GUT
  derivation, but the logical boundary is now explicit and machine-readable.
  The strongest supported result is a locally verified conditional Spin(10)
  EFT branch, not a PSLT-only theorem.  The dominant first-principles
  obstruction remains the microscopic origin of the Majorana contact
  coefficient zeta.

files:
  - `code/build_conditional_theorem_boundary.py`
  - `output/conditional_theorem_boundary/summary.json`
  - `output/conditional_theorem_boundary/report.md`
  - `code/build_no_web_table_provenance_manifest.py`
  - `output/no_web_table_provenance_manifest/summary.json`
  - `paper/gut_framework.tex`
  - `roadmap.md`

mathematical theorem boundary:
  The locally supported implication is:

    Spin(10) EFT
    + CP1/O(2) family kinematics
    + constrained/composite 54/210 threshold sector
    + source-fixed Majorana zeta
    + clockwork-rescued local d=5 proxy
      => current internally checked benchmark branch.

  The stronger implication is not established:

    PSLT/Another Physics alone
      => unique GUT with predicted zeta.

  In theorem language, zeta is not derived by the current first-principles
  inputs.  It is a conditional source datum unless a new hidden dynamics fixes
  both its magnitude and phase without importing a complex spurion.

numerical verification:
  The boundary certificate reads the current claim ledger:

    claim rows = 84,
    PASS_CONDITIONAL = 57,
    NO_GO = 15,
    TUNED_FALLBACK = 4,
    OPEN = 3.

  It returns:

    unconditional_first_principles_gut_derived = false,
    conditional_spin10_eft_branch_verified_locally = true,
    majorana_zeta_is_current_conditional_datum = true.

  The zeta-specific numerical obstruction is:

    contact fraction = 1.304275e-01,
    loose scale half-width = 3.208798e-05,
    loose phase half-width = 5.424119e-05 rad,
    best small monomial phase residual = 4.471595e-01 rad,
    first acceptable root denominator = 178.

provenance sync:
  Added the theorem-boundary artifact to the no-web table provenance manifest.
  To avoid a hash cycle, the theorem-boundary certificate records only the
  provenance manifest's completeness boolean, not its hash.

  Regenerated the no-web table provenance manifest:

    rows = 32,
    required TeX keys found = 25/25,
    provenance_manifest_complete = true.

  Updated `paper/gut_framework.tex` with a "Conditional theorem boundary"
  proposition and updated the no-web provenance proposition from 30/23 rows to
  32/25 rows.

current obstacle:
  The framework is now logically organized enough that further hidden-sector
  invention should be optional, not automatic.  Without a principled origin for
  zeta, the correct paper posture is "conditional EFT model-building branch".

next attempted nontrivial idea:
  If continuing physics development, only pursue a high-denominator or
  modular-shadow hidden sector if it predicts the phase denominator and scale
  without a target spurion and with acceptable threshold/UV cost.  Otherwise,
  freeze zeta as an explicit benchmark-card datum and spend the next work cycle
  on paper hygiene: theorem-scope wording, cited input refresh, and final
  reproducibility appendix.

verification plan:
  1. Recompile the paper and check for TeX warnings/errors after the boundary
     proposition.
  2. If Route 2 is chosen later, build a separate high-denominator/modular
     audit with the same ledger discipline.
  3. If Route 1 is chosen, mark the long-running heartbeat complete after the
     final conditional-EFT summary is written.

## 2026-05-12 Taipei rewrite: face-projection / Rubik covariance paper pass

status:
  Backed up the prior manuscript and rewrote the main theory framing around
  the "element labels as projection faces" idea.  This is a conceptual rewrite
  of the paper's spine, not a new numerical fit.  The strict conclusion remains
  unchanged: the framework is a locally verified conditional Spin(10) EFT
  branch, not an unconditional PSLT-only GUT proof.

backup:
  - `backups/2026-05-12_rubik_rewrite/gut_framework.tex`
  - `backups/2026-05-12_rubik_rewrite/gut_framework.pdf`

files changed:
  - `paper/gut_framework.tex`
  - `roadmap.md`

new framing:
  The core principle is now stated as a face-projection/Rubik covariance
  principle:

    hidden state x in S,
    visible label e_theta(x) = pi_theta(x),
    e_theta(g x) = e_{g^{-1} theta}(x),

  with legal rotations required to preserve anomaly cancellation, index,
  chirality, charge normalization, and representation dimension.

  The physical translation is:

    one family = one Spin(10) half-spinor 16,
    six visible faces = Q, L, u^c, d^c, nu^c, e^c,
    three families = H^0(CP1,O(2)) protected sections.

mathematical additions to TeX:
  - Changed title to:
      A Face-Projection Spin(10) Effective Framework:
      Rubik Covariance, O(2) Family Geometry, Majorana Contact, and
      Proton-Safe Thresholds.
  - Rewrote the abstract to state the projection principle and conditional
    theorem boundary.
  - Rewrote the introduction so low-energy multiplets are projections rather
    than primitive labels.
  - Added Definition: Face-projection or Rubik covariance principle.
  - Added Proposition: Minimal six-face family object.
  - Added Proposition: Index-protected multiplicity.
  - Updated A1-A3 in the branch map:
      A1 = Spin(10) face-projection EFT with complete 16_i,
      A2 = H^0(CP1,O(2)) protects three copies of the 16 cubie,
      A3 = type-I seesaw with source-fixed Majorana contact.
  - Updated the no-go section's ledger counts to the current 84-row ledger.
  - Added final corollary: Face-projection status of the theory.

numerical/theorem status preserved:
  - claim rows = 84,
  - NO_GO = 15,
  - OPEN = 3,
  - PASS_CONDITIONAL = 57,
  - zeta contact fraction = 1.304275e-01,
  - zeta loose phase half-width = 5.424119e-05 rad,
  - small monomial/clockwork best residual = 4.471595e-01 rad,
  - first acceptable root denominator = 178.

verification:
  - Recompiled `paper/gut_framework.pdf` twice.
  - `rg "Warning|undefined|Overfull|Underfull|Error|Fatal|Rerun" gut_framework.log`
    reports only the package line for `rerunfilecheck`.
  - Regenerated no-web table provenance manifest:
      rows = 32,
      required TeX keys found = 25/25,
      provenance_manifest_complete = true.

current obstacle:
  The rewrite improves the conceptual route from "periodic-table labels" to
  "high-dimensional projection faces", and it gives a cleaner motivation for
  Spin(10) as the minimal six-face family object.  It still does not derive
  the Majorana contact zeta.  Therefore the honest final status remains:

    face-projection motivation + conditional Spin(10) EFT
      != unconditional PSLT-only GUT proof.

next recommendation:
  Treat this as the new master narrative.  The next useful work should be a
  short "paper polish" pass: make all later section headings and terminology
  consistently use face-projection language, then decide whether to freeze zeta
  as a benchmark-card datum or start a separate high-denominator/modular-shadow
  hidden-sector project.

## 2026-05-13 Taipei trim: lean face-projection main paper

status:
  The main TeX has now been fully rewritten as a short face-projection theory
  note.  The long appendix/audit/calculation material has been removed from the
  main paper because it is not yet clear which pieces genuinely continue the
  face-projection architecture.  The old long version is preserved in backup,
  so this is a main-text trim rather than a loss of project history.

backup:
  - `backups/2026-05-13_trim_appendix/gut_framework.tex`
  - `backups/2026-05-13_trim_appendix/gut_framework.pdf`

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `roadmap.md`

new main-paper structure:
  - Title:
      A Face-Projection Spin(10) Effective Framework: Rubik Covariance,
      O(2) Family Geometry, and the Conditional GUT Boundary.
  - Abstract now states the core boundary:
      PSLT/Another Physics do not yet prove a unique GUT unconditionally;
      the surviving result is a conditional Spin(10) face-projection EFT.
  - Section 1 defines the face-projection/Rubik covariance principle:
      e_theta(x)=pi_theta(x),
      e_theta(gx)=e_{g^{-1}theta}(x),
      with legal rotations preserving anomaly cancellation, index, chirality,
      charge normalization, and representation dimension.
  - Section 2 proves the six visible faces of one Spin(10) 16:
      Q, L, u^c, d^c, nu^c, e^c,
      and checks k_Y=5/3.
  - Section 3 proves the protected three-family carrier:
      H^0(CP1,O(2)) has dimension 3 and H^1(CP1,O(2))=0.
  - Section 4 keeps only the conditional EFT branch data A1-A7 and the
      current zeta boundary.
  - Section 5 states the theorem boundary:
      face-projection motivation + conditional Spin(10) EFT
        != unconditional PSLT-only GUT proof.
  - Section 6 explicitly defers the removed detailed calculations until their
      relation to the new architecture is decided.

verification:
  - Recompiled `paper/gut_framework.pdf`.
  - Current PDF length is 6 pages.
  - TeX log check reports no warnings/errors except the normal package line for
      `rerunfilecheck`.
  - Important caveat: the older no-web table provenance manifest was generated
      for the long TeX.  It should not be treated as a verification of the lean
      six-page TeX unless the manifest script is updated for lean-paper mode.

current obstacle:
  The conceptual architecture is now cleaner: low-energy particle labels are
  projections of a high-dimensional Spin(10) half-spin object, and three copies
  are protected by the O(2) index on CP1.  The hard physics obstacle remains the
  same: the Majorana contact parameter zeta and any hidden-sector origin for it
  are not derived from first principles.

next recommendation:
  Freeze this lean draft as the master narrative.  Next work should not restore
  the large appendices wholesale.  Instead, add back only one short conceptual
  appendix at a time, starting with a D5 half-spin weight-hypercube appendix
  that makes the Rubik/face-projection picture mathematically explicit.  After
  that, decide whether zeta is a benchmark-card datum or a separate hidden-sector
  derivation project.

## 2026-05-13 Taipei review-tighten pass

status:
  Applied the reviewer-style tightening pass to the lean face-projection draft.
  The result keeps the same conceptual architecture but lowers overstrong
  theorem language and makes the mathematical objects sharper.

backup:
  - `backups/2026-05-13_review_tighten/gut_framework.before_review_tighten.tex`
  - `backups/2026-05-13_review_tighten/gut_framework.before_review_tighten.pdf`

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `roadmap.md`

changes made:
  - Replaced the loose state-to-label face map with a representation-theoretic
    restriction functor:
      Pi_theta(R)=Res^G_{H_theta} R,
      H_{g theta}=g H_theta g^{-1}.
  - Renamed the Spin(10) claim as a "standard minimal six-face realization"
    rather than a uniqueness theorem.
  - Tightened the assumptions:
      simple compact GUT candidate,
      one irreducible complex chiral representation,
      exactly one SM family plus nu^c,
      no chiral SM exotics,
      minimal representation dimension.
  - Made the hypercharge trace convention explicit:
      trace over one left-handed 16,
      included the nu^c zero hypercharge contribution,
      stated Tr_2 T_3^2=1/2.
  - Promoted the Spin^c/Dolbeault relation into the family theorem:
      D_R=sqrt(2)(dbar_L+dbar_L^\dagger),
      ker D_R^+=H^0(CP1,O(2)),
      ker D_R^-=H^1(CP1,O(2)).
  - Moved the no-extra-unpaired-SM-charged-sector condition into the theorem
    assumptions, not only the remark.
  - Added the missing transvectant lemma:
      Sym^2(Sym^2 C^2)=Sym^4 C^2 + Sym^0 C^2,
      and K_tr is the unique SL(2)-invariant contact direction up to phase.
  - Recast the zeta statement as a benchmark datum, not a proposition:
      M_R/M_*=M_V+zeta K_tr,
      zeta=0.1076472949+0.0736514853 i,
      contact fraction=1.304275e-01.
  - Recast the zeta-origin failure as a limited negative scan for simple
    hidden-quotient/small-monomial-clockwork classes, not a general no-go.
  - Changed the final theorem into a conditional benchmark boundary:
      D_face + D_index + D_zeta + D_companion_audits
        leadsto one conditional benchmark branch,
      while PSLT/Another Physics alone still does not imply a unique GUT with
      predicted zeta.
  - Deferred full flavor, full d=5 proton decay, threshold, and source-sector
    numerical checks to companion artifacts instead of implying the lean note
    contains the full audit package.

verification:
  - Recompiled `paper/gut_framework.pdf`.
  - Current PDF length is 7 pages.
  - Log scan:
      `rg "Warning|undefined|Overfull|Underfull|Error|Fatal|Rerun|does not exist"`
      reports only the normal `rerunfilecheck` package line.

current obstacle:
  The lean note is now suitable as a conditional face-projection model-note
  skeleton.  It still does not derive zeta from first principles, and it still
  does not contain full flavor/proton/threshold/source-sector reproducibility.

next recommendation:
  Do not restore the old calculation appendices yet.  The next targeted
  addition should be a short D5 half-spin weight-hypercube appendix, because it
  directly supports the new face-projection/Rubik-covariance narrative without
  reopening the unresolved full phenomenology package.

## 2026-05-13 Taipei Route-B hidden zeta addition

status:
  Added a conservative Route-B hidden-sector candidate for the Majorana contact
  coefficient.  This is not presented as a PSLT-only derivation of zeta.
  Instead it is a new conditional hidden-sector theorem: a visible-singlet
  sterile transvectant messenger generates the already geometrically fixed
  contact tensor K_tr, while a hidden phase/radial sector supplies the complex
  coefficient.

backup:
  - `backups/2026-05-13_routeB_hidden_zeta/gut_framework.before_routeB_hidden_zeta.tex`
  - `backups/2026-05-13_routeB_hidden_zeta/gut_framework.before_routeB_hidden_zeta.pdf`

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `code/verify_hidden_zeta_origin.py`
  - `output/hidden_zeta_origin/routeB_hidden_zeta_verification.json`
  - `roadmap.md`

TeX additions:
  - Added section:
      Route B: Hidden Transvectant Origin for zeta.
  - Added theorem:
      W_R/M_* = 1/2 N^T M_V N + lambda X^T N
                - 1/2 X^T K_tr^{-1} X
      integrates out X to give
      W_R^eff/M_* = 1/2 N^T (M_V + lambda^2 K_tr) N.
      Hence lambda^2=zeta generates the benchmark contact.
  - Added target square-root coupling:
      zeta = 0.1076472949 + 0.0736514853 i,
      |zeta| = 0.13043190325293763,
      arg zeta = 0.600038020318215,
      sqrt(zeta)=0.34502115743308964+0.10673473744038917 i,
      |sqrt(zeta)|=0.3611535729477664.
  - Added Z_178 phase option:
      theta_178 = 2*pi*17/178 = 0.6000794956295111,
      phase error = 4.1475311296e-05 rad,
      direct zeta_178 error = 5.4097037899e-06.
      This is inside the earlier loose phase window but is not an exact
      prediction unless an axion shift or continuous phase is added.
  - Added instanton/spurion option:
      zeta = A exp(-S_H+i theta_H),
      for A=1, S_H = -log|zeta| = 2.0369040025655094.
  - Added theorem:
      if X is visible singlet and Majorana-only, then delta b_visible=(0,0,0),
      Dirac Yukawas are unchanged, and d=5 colored-triplet Wilson tensors are
      unchanged.  If zeta equals the benchmark value, the seesaw replay is
      unchanged.
  - Updated theorem boundary:
      D_face + D_index + (D_zeta or D_hidden_zeta) + companion audits
        leadsto one conditional benchmark branch.
      Route B improves the conditional explanation of zeta but is still not a
      PSLT-only prediction.

verification:
  - Added and ran `code/verify_hidden_zeta_origin.py`.
  - Wrote JSON output to:
      `output/hidden_zeta_origin/routeB_hidden_zeta_verification.json`.
  - Numerical checks:
      sqrt_zeta_squared_error = 1.3877787807814457e-17,
      K_tr symmetric error = 0,
      K_tr inverse check = 3.8459253727671276e-16,
      messenger_contact_error = 1.2018516789897274e-17,
      phase_error = 4.147531129616855e-05,
      zeta_178_error = 5.409703789992232e-06,
      delta_b_visible = [0,0,0].
  - Recompiled `paper/gut_framework.pdf` twice.
  - Current PDF length is 9 pages.
  - Log scan:
      `rg "Warning|undefined|Overfull|Underfull|Error|Fatal|Rerun|does not exist"`
      reports only the normal `rerunfilecheck` package line.

current obstacle:
  Route B derives the tensor insertion zeta K_tr after adding a hidden sterile
  messenger and phase/radial data.  The remaining open issue is no longer the
  contact tensor direction; it is whether the hidden phase/radial sector can be
  made microscopic, symmetry-protected, and compatible with the full flavor,
  proton, threshold, and UV audits.

next recommendation:
  Audit the Route-B hidden sector as a standalone module before restoring old
  phenomenology appendices.  The minimal next check is to promote the
  Majorana-only selection rule into an explicit charge table/superpotential and
  verify that it forbids X insertions into colored-triplet and Dirac-Yukawa
  operators while allowing the sterile transvectant messenger term.

## 2026-05-14 Taipei review of Route-B hidden zeta gaps

status:
  Reviewed the 2026-05-13 Route-B hidden-zeta addition.  The mechanism is
  algebraically sound as a conditional hidden-sector completion: integrating
  out a visible-singlet sterile transvectant messenger can generate
  zeta K_tr, and the visible-singlet/Majorana-only assumptions protect the
  one-loop visible threshold, Dirac Yukawas, and d=5 triplet Wilson tensors at
  the matching level.  It is still not a PSLT-only derivation.

review verdict:
  Correct and should be kept:
    - Face projection as representation restriction Res^G_{H_theta}R.
    - Spin^c CP1/O(2) index theorem for three protected families.
    - K_tr as the unique SL(2)-invariant second-transvectant contact direction.
    - Schur-complement derivation:
        W_R/M_* = 1/2 N^T M_V N + lambda X^T N
                  - 1/2 X^T K_tr^{-1} X
        => M_R/M_* = M_V + lambda^2 K_tr.
    - Treating zeta as conditional hidden-sector data unless a microscopic
      phase/radial sector is supplied.
    - Z_178 as a candidate/approximation, not a prediction.

must-fix items to add to theory:
  1. Representation precision for X:
     - Define V=H^0(CP1,O(2)).
     - Use N in V after B-L breaking.
     - Use X in V^vee, not ambiguously in V.
     - Treat K_tr in Sym^2 V^vee and K_tr^{-1} in Sym^2 V.
     - Rewrite the messenger theorem coordinate-free:
         X(N) is the natural pairing,
         X K_tr^{-1} X is a scalar.

  2. Post-B-L projector and Majorana-only selection rule:
     - Define N_i=P_{nu^c}(16_i) after B-L breaking.
     - State explicitly that Route B is a post-B-L-breaking EFT matching
       theorem unless a full Spin(10)-covariant source representation is added.
     - Add a minimal hidden charge/projector table allowing the Majorana
       messenger terms but forbidding X insertions into Dirac Yukawa and
       colored-triplet operators.
     - Required allowed terms:
         lambda X(N),
         X K_tr^{-1} X,
         N^T M_V N.
     - Required forbidden structures:
         X times Dirac-Yukawa operators,
         X times colored-triplet QQ/QL/UE/UD operators,
         X leakage into the triplet source sector.

  3. Canonical-normalization/radiative-stability audit:
     - The theorem as written is a tree-level matching theorem after canonical
       normalization, not yet a complete radiative-stability theorem.
     - Estimate:
         delta Z_N ~ |lambda|^2/(16*pi^2) log(M_*/M_X),
         |lambda|^2/(16*pi^2) ~ 8.26e-4.
     - This is small but larger than the loose PMNS phase/splitting windows, so
       the paper must either:
         a. define the benchmark in the already canonical-normalized matching
            basis, or
         b. run an explicit post-matching seesaw replay with delta Z_N included.

  4. Minimal numerical table for Route B:
     - Add a compact table to Section 5 using output from
       `code/verify_hidden_zeta_origin.py`:
         |zeta| = 0.13043190325293763,
         arg zeta = 0.600038020318215,
         sqrt(zeta)=0.34502115743308964+0.10673473744038917 i,
         |lambda|=0.3611535729477664,
         messenger_contact_error=1.2018516789897274e-17,
         K_tr inverse check=3.8459253727671276e-16,
         Z_178 phase error=4.147531129616855e-05,
         zeta_178_error=5.409703789992232e-06,
         instanton action=2.0369040025655094.

priority:
  P0:
    - Fix the X in V^vee representation statement and rewrite Theorem 5.1 in
      coordinate-free form.
    - Add the post-B-L projector P_{nu^c}(16) statement.
  P1:
    - Add explicit Majorana-only charge/projector table.
    - Add canonical-normalization caveat or audit formula.
  P2:
    - Add the compact Route-B numerical verification table.
    - Decide whether Z_178 remains a side observation or is moved to an
      appendix/remark.

next recommendation:
  Implement P0 first in the TeX.  The current Route-B mechanism is defendable,
  but the X in V versus V^vee issue is a genuine mathematical precision gap.
  After that, build the selection-rule table as a standalone hidden-sector
  module before restoring full flavor/proton/threshold appendices.

## 2026-05-14 Taipei P0 Route-B precision fix

status:
  Completed the P0 precision fix for the Route-B hidden transvectant messenger.
  The messenger theorem is now coordinate-free and explicitly post-B-L.  The
  previous ambiguity "X as a family vector" is removed.

backup:
  - `backups/2026-05-14_p0_routeB_precision/gut_framework.before_p0_precision.tex`
  - `backups/2026-05-14_p0_routeB_precision/gut_framework.before_p0_precision.pdf`

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `roadmap.md`

TeX changes:
  - Added coordinate-free type information:
      V=H^0(CP1,O(2)),
      K_tr in Sym^2 V^vee,
      K_tr^{-1} in Sym^2 V,
      K_tr^2=(1/3)I and K_tr^{-1}=3K_tr in the displayed orthonormal basis.
  - Rewrote the Route-B theorem as:
      N_i=P_{nu^c}(16_i), N in V,
      X in V^vee,
      W_R/M_* = 1/2 M_V(N,N) + lambda X(N)
                - 1/2 K_tr^{-1}(X,X),
      with M_V,K_tr in Sym^2 V^vee and K_tr^{-1} in Sym^2 V.
  - Preserved matrix notation only as a chosen-basis representation:
      1/2 N^T M_V N + lambda X^T N - 1/2 X^T K_tr^{-1}X.
  - Rewrote the proof using maps:
      K_tr^{-1}: V^vee -> V,
      K_tr: V -> V^vee,
      F_X=0 gives X=lambda K_tr N,
      W_eff/M_* = 1/2 (M_V+lambda^2 K_tr)(N,N).
  - Added a "Scope of the projector" remark:
      N_i=P_{nu^c}(16_i) is a post-B-L EFT variable.
      A Spin(10)-singlet messenger cannot select nu^c before breaking without
      an additional Majorana source/projector.  Route B therefore assumes a
      post-breaking projector, e.g. from a (B-L)=-2 source sector.
  - Updated the Majorana-only theorem to explicitly use the same post-B-L
      projector N_i=P_{nu^c}(16_i).

verification:
  - Recompiled `paper/gut_framework.pdf`.
  - Current PDF length is 10 pages.
  - Log scan:
      `rg "Warning|undefined|Overfull|Underfull|Error|Fatal|Rerun|does not exist"`
      reports only the normal `rerunfilecheck` package line.

remaining items:
  P1:
    - Build an explicit Majorana-only hidden charge/projector table.
    - Add canonical-normalization/radiative-stability caveat or audit formula.
  P2:
    - Add compact Route-B numerical verification table in the TeX.
    - Decide whether the Z_178 phase option remains in the main text or moves
      to a remark/appendix.

next recommendation:
  Start P1 with the selection-rule table.  The clean target is a minimal charge
  assignment that allows X(N) and X K_tr^{-1} X but forbids X insertions into
  Dirac Yukawa and colored-triplet operators.

## 2026-05-14 Taipei P1 Route-B selection and canonical audit

status:
  Completed P1 for the Route-B hidden transvectant messenger.  The paper now
  contains an explicit post-B-L R-selection rule that keeps X Majorana-only,
  plus a canonical-normalization caveat for loop-level stability.

backup:
  - `backups/2026-05-14_p1_routeB_selection/gut_framework.before_p1_selection.tex`
  - `backups/2026-05-14_p1_routeB_selection/gut_framework.before_p1_selection.pdf`

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `code/verify_hidden_zeta_origin.py`
  - `output/hidden_zeta_origin/routeB_hidden_zeta_verification.json`
  - `roadmap.md`

TeX changes:
  - Added Lemma: Minimal post-B-L R-selection rule.
  - Selection rule:
      R(W)=2,
      R(16_i components, including N_i)=1,
      R(H,T,Tbar)=0,
      R(X in V^vee)=1,
      R(lambda,M_V,K_tr^{-1})=0.
  - Allowed by R-charge:
      X(N): 1+1=2,
      K_tr^{-1}(X,X): 2,
      M_V(N,N): 2,
      baseline Dirac/triplet Yukawa terms 16_i16_jH and 16_i16_jT: 2.
  - Forbidden:
      Any Dirac or colored-triplet operator with at least one extra X has
      R=2+m with m>=1, so it is forbidden while the R-selection rule is exact.
  - Updated the Majorana-only theorem to cite the R-selection lemma.
  - Added Observation: Canonical basis caveat.
      The theorem is tree-level matching in a canonical-normalized EFT basis.
      A microscopic messenger interval can generate
        delta Z_N ~ |lambda|^2/(16 pi^2) log(M_*/M_X).
      For the benchmark,
        |lambda|^2/(16 pi^2)=8.259697e-04.
      If non-negligible, the companion seesaw replay must use
        Y_nuD -> Y_nuD (1 - delta Z_N/2),
        M_R -> M_R - 1/2(delta Z_N^T M_R + M_R delta Z_N).

verification:
  - Updated and reran `code/verify_hidden_zeta_origin.py`.
  - Added JSON field:
      one_loop_lambda_factor = 0.000825969676394408.
  - Recompiled `paper/gut_framework.pdf`.
  - Current PDF length is 11 pages.
  - Log scan:
      `rg "Warning|undefined|Overfull|Underfull|Error|Fatal|Rerun|does not exist"`
      reports only the normal `rerunfilecheck` package line.

remaining issue:
  P1 now supplies a clean selection rule at the holomorphic matching level.
  It is not yet a full microscopic UV completion.  If R-breaking spurions are
  introduced later, they must be checked not to regenerate X insertions into
  Dirac or colored-triplet operators.

next recommendation:
  Move to P2: add a compact numerical Route-B verification table to the TeX,
  using the JSON output, and decide whether the Z_178 phase option should stay
  in the main text or be demoted to a remark/appendix.

## 2026-05-14 Taipei P2 Route-B numerical table and phase demotion

status:
  Completed P2 for the Route-B hidden transvectant messenger.  The lean paper
  now contains a compact numerical verification table for the hidden-zeta
  mechanism, and the Z_178 phase option has been demoted to a side diagnostic
  rather than a premise of the benchmark branch.

backup:
  - `backups/2026-05-14_p2_routeB_table/gut_framework.before_p2_table.tex`
  - `backups/2026-05-14_p2_routeB_table/gut_framework.before_p2_table.pdf`

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `roadmap.md`

TeX changes:
  - Renamed the Z_178 item from a phase option to a phase diagnostic.
  - Added a sentence clarifying that the Route-B theorem uses only
      lambda^2 = zeta,
    while the Z_178 value is retained only as a side diagnostic.
  - Added Table `tab:routeb-zeta-checks` with the compact numerical checks:
      |zeta_tar| = 0.13043190325293763,
      arg zeta_tar = 0.600038020318215,
      sqrt(zeta_tar) = 0.345021 + 0.106735 i,
      |lambda| = 0.3611535729477664,
      ||lambda^2 K_tr - zeta K_tr||_F = 1.20185e-17,
      ||K_tr(3K_tr)-I||_F = 3.84593e-16,
      2pi(17/178)-arg zeta = 4.14753e-05 rad,
      |zeta_178-zeta_tar| = 5.40970e-06,
      -log|zeta| = 2.0369040025655094,
      |lambda|^2/(16pi^2) = 8.25970e-04,
      Delta b_vis^X = (0,0,0).
  - The table caption explicitly states that these are the lean algebraic
    Route-B checks, not a substitute for the deferred full flavor/proton/
    threshold companion audits.

verification:
  - Recompiled `paper/gut_framework.pdf` twice after adding the table.
  - Current PDF length is 11 pages.
  - `pdfinfo` reports file size 303283 bytes.
  - Log scan:
      `rg "Warning|undefined|Overfull|Underfull|Error|Fatal|Rerun|does not exist"`
      reports only the normal `rerunfilecheck` package line.

current theory status after P0-P2:
  Route B is now a clean conditional matching mechanism:
    face projection + Spin^c O(2) index + unique transvectant K_tr
    + post-B-L hidden messenger X in V^vee
    + Majorana-only R-selection
    + canonical-basis caveat
    + compact numerical checks
    => M_R/M_* = M_V + zeta K_tr
  without claiming a PSLT-only first-principles derivation.

remaining hard problems:
  - The radial/phase origin of lambda itself is still conditional.  Z_178 is only
    a diagnostic; an axion, instanton, or explicit hidden potential is needed for
    a dynamical origin.
  - The lean paper still defers full flavor fitting, full d=5 proton-decay
    Wilson tensors, and threshold/proton companion audits.
  - If R-breaking spurions are added later, they must be checked not to
    regenerate X insertions into Dirac or colored-triplet sectors.

next recommendation:
  Choose one of two clean next branches:
    A. Hidden-origin branch: write an explicit phase/radial stabilization
       potential for lambda and verify it preserves the Majorana-only selection
       rule.
    B. Representation branch: add a short D5 half-spin weight-hypercube appendix
       explaining the six SM faces as the Spin(10) 16 branching, while keeping it
       motivational rather than a uniqueness theorem.

## 2026-05-14 Taipei review of post-P2 wording boundaries

status:
  The external 2026-05-13-style assessment is broadly correct.  The current
  draft is defensible as a conditional face-projection Spin(10) EFT note with
  a Route-B hidden-transvectant origin for zeta, but it still must not be
  presented as a PSLT-only first-principles GUT proof, a full flavor fit, or a
  complete proton-decay/threshold closure.

confirmed strengths:
  - Spin(10) is now framed as a standard minimal single-object six-face
    realization, not as an overstrong uniqueness theorem.
  - The CP1 O(2) Spin^c index theorem is the strongest proved part:
      dim H^0(CP1,O(2))=3 and H^1(CP1,O(2))=0
    under the stated branch assumptions.
  - K_tr is now fixed as the unique SL(2)-invariant second-transvectant
    contact direction, not an arbitrary fitted tensor.
  - Route B gives a coordinate-free Schur-complement mechanism with
      N in V, X in V^vee, lambda^2=zeta,
    producing M_R/M_* = M_V + zeta K_tr.
  - The post-B-L R-selection rule and canonical-basis caveat correctly limit
    the claim to tree-level/canonical matching plus visible threshold silence.
  - The compact Route-B numerical table is useful and correctly scoped.

P3 wording fixes to implement in TeX:
  P3.1 Abstract:
    - Update the statement "central unresolved representation-level datum is
      zeta".
    - More precise wording:
        K_tr is fixed by the unique second transvectant and Route B can
        generate zeta K_tr by Schur complement; the remaining open datum is
        the hidden phase/radial sector supplying lambda^2=zeta, plus companion
        flavor/proton/threshold/source audits.
  P3.2 Theorem 5.7 title and first sentence:
    - Rename from "Majorana-only hidden contact does not disturb visible
      audits" to a narrower title such as:
        "Tree-level canonical matching silence of Majorana-only hidden contact".
    - Add explicitly:
        In a canonical-normalized post-B-L EFT at the matching scale...
      so the theorem is not read as an all-orders radiative-stability claim.
  P3.3 R-selection caveat:
    - Add a remark after Lemma 5.6:
        The U(1)_R is used as a holomorphic EFT matching selection rule, not
        yet as an anomaly-free microscopic symmetry.
    - If upgraded to a UV symmetry later, audit continuous/discrete R anomalies
      or introduce spurions whose R-breaking insertions do not regenerate
      X-decorated Dirac or colored-triplet operators.
  P3.4 Projector visibility:
    - Make the statement near Theorem 5.1/Scope remark more explicit:
        P_{nu^c} is an input of the post-B-L EFT matching, not derived by
        face projection alone.
  P3.5 Deferred-audit ledger:
    - Add a small checklist before the conclusion/deferred section:
        proved in lean note:
          Spin(10) face skeleton, O(2) index, K_tr uniqueness,
          Route-B Schur complement;
        conditional inputs:
          C=CP1, R=p_+ + p_-, Spin^c carrier, no unpaired exotics,
          P_{nu^c}, R-selection rule, hidden phase/radial sector;
        deferred audits:
          full flavor fit, full d=5 proton-decay Wilson tensors,
          threshold/proton companion audits, source-sector UV origin;
        not claimed:
          PSLT-only unique GUT proof.

items not worth changing now:
  - Do not promote Z_178 from diagnostic to prediction unless a dynamical
    reason for N=178 and m=17 is derived.
  - Do not restore the long flavor/proton/threshold appendices until their
    assumptions are compatible with the lean Route-B skeleton.

recommended next action:
  Implement P3.1--P3.5 as a wording-boundary pass before choosing between the
  hidden-origin branch and the D5 half-spin representation appendix.  This is
  a low-risk pass and will make the draft harder to attack for overclaiming.

## 2026-05-14 Taipei P3 wording-boundary pass completed

status:
  Completed the P3 wording-boundary pass.  The paper now more accurately
  states what Route B does and does not solve: K_tr is fixed, zeta K_tr can be
  generated by hidden transvectant matching, but the phase/radial origin of
  lambda^2=zeta and the full companion phenomenology remain open.

backup:
  - `backups/2026-05-14_p3_wording_boundary/gut_framework.before_p3_wording.tex`
  - `backups/2026-05-14_p3_wording_boundary/gut_framework.before_p3_wording.pdf`

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `roadmap.md`

TeX changes:
  - Abstract:
      Replaced the older wording that zeta itself is the central unresolved
      representation-level datum.  The abstract now says K_tr is fixed by the
      unique SL(2)-invariant second transvectant, Route B generates
      zeta K_tr when lambda^2=zeta, and the remaining open datum is the hidden
      phase/radial sector that supplies this complex coefficient.
  - Projector scope:
      Made explicit that P_{nu^c} is an input of the post-B-L EFT matching
      problem, not a result of face projection alone.
  - R-selection rule:
      Added a remark that the U(1)_R assignment is a holomorphic EFT matching
      selection rule, not yet an anomaly-free microscopic symmetry.  Any UV
      implementation must use an anomaly-free continuous/discrete R symmetry
      or controlled spurions that do not regenerate X-decorated Dirac or
      colored-triplet operators.
  - Theorem 5.7:
      Renamed it to a narrower tree-level canonical matching theorem:
        Tree-level canonical matching silence of Majorana-only hidden contact.
      The first sentence now specifies a canonical-normalized post-B-L EFT at
      the matching scale.
  - Status ledger:
      Added a lean-note status ledger separating:
        proved in this lean note:
          Spin(10) face skeleton, Spin^c(CP1,O(2)) index,
          K_tr uniqueness, Route-B Schur complement;
        conditional inputs:
          C=CP1, R=p_+ + p_-, protected Spin^c carrier,
          no unpaired SM-charged exotics, P_{nu^c},
          R-selection rule, hidden phase/radial sector;
        deferred audits:
          full flavor fit, d=5 proton-decay Wilson tensors,
          threshold/proton companion audits, source-sector UV origin;
        not claimed:
          PSLT-only unique GUT proof.

verification:
  - Recompiled `paper/gut_framework.pdf` after the wording pass.
  - Current PDF length is 12 pages.
  - `pdfinfo` reports file size 305960 bytes.
  - Log scan:
      `rg "Warning|undefined|Overfull|Underfull|Error|Fatal|Rerun|does not exist"`
      reports only the normal `rerunfilecheck` package line.

current theory status:
  The draft is now cleanly positioned as:
    conditional face-projection Spin(10) EFT note
    + Route-B hidden-transvectant origin for zeta K_tr
    + explicit non-claim of PSLT-only first-principles GUT proof.

next recommendation:
  The next nontrivial scientific step should be one of:
    A. Hidden phase/radial origin:
       build an explicit potential or nonperturbative spurion model for
       lambda, then verify it preserves the Majorana-only selection rule.
    B. D5 half-spin representation appendix:
       add the weight-hypercube derivation showing how the Spin(10) 16
       branches into the six Standard-Model faces, while keeping it as
       motivation/minimality rather than a full uniqueness theorem.

## 2026-05-14 Taipei Route-A main-paper boundary strategy

status:
  Adopted the conservative paper strategy suggested by the latest assessment:
  Route A should be the main paper, while Route B remains a conditional
  candidate mechanism or companion-paper seed.  Also fixed the theorem-boundary
  wording so companion audits cannot be read as optional when Route B is used.

backup:
  - `backups/2026-05-14_routeA_boundary_strategy/gut_framework.before_routeA_boundary.tex`
  - `backups/2026-05-14_routeA_boundary_strategy/gut_framework.before_routeA_boundary.pdf`

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `roadmap.md`

TeX changes:
  - Theorem Boundary:
      Replaced the ambiguous wording
        "A1--A7 and companion audits, or Route-B hidden messenger..."
      with:
        face-projection data + O(2) index data + companion benchmark audits
        + either D_zeta or D_hidden_zeta.
      This makes companion audits common to both the benchmark-zeta path and
      the Route-B hidden-zeta path.
  - Theorem Boundary proof:
      Added that A1--A7 and benchmark-level checks are required whether zeta
      is supplied as a benchmark datum or generated through Route B.
      Route B improves the conditional explanation of zeta but does not
      replace companion phenomenological audits.
  - Lean-note status ledger:
      Rephrased the first row as "proved/constructed" so Route-B Schur
      complement is not conflated with the strictly proved index/representation
      parts.
      Converted the ledger to a compact ragged-right table to avoid overfull
      display-array layout.
  - Deferred calculations:
      Replaced the binary "next paper-level decision" wording with an explicit
      conservative strategy:
        Route A = main paper: conditional face-projection model note.
        Route B = candidate mechanism or companion: hidden origin for zeta.
      Added that promoting Route B to the main line would require restoring only
      flavor/proton/threshold/source calculations that survive the R-selection
      rule and canonical-normalization replay.

verification:
  - Recompiled `paper/gut_framework.pdf`.
  - Current PDF length is 12 pages.
  - `pdfinfo` reports file size 314689 bytes.
  - Log scan:
      `rg "Warning|undefined|Overfull|Underfull|Error|Fatal|Rerun|does not exist"`
      reports only the normal `rerunfilecheck` package line.

current strategic state:
  Route A is now the recommended main-paper form:
    conditional face-projection Spin(10) EFT note with O(2) index and K_tr
    uniqueness.
  Route B is preserved as a valuable conditional mechanism:
    hidden transvectant origin for zeta K_tr,
  but it should not carry the main paper until hidden phase/radial dynamics,
  R-symmetry/spurion consistency, delta Z_N replay, and companion audits are
  restored.

next recommendation:
  For the Route-A main-paper path, the most useful next addition is the short
  D5 half-spin weight-hypercube appendix.  It strengthens the six-face
  representation story without dragging the draft back into unfinished
  hidden-sector phenomenology.

## 2026-05-15 Taipei D5 half-spin weight-hypercube appendix

status:
  Completed the short Route-A appendix deriving the six visible Standard-Model
  faces directly from the D5 half-spin weight hypercube.  This strengthens the
  representation-restriction skeleton of the main paper without reopening
  hidden-sector phenomenology.

backup:
  - `backups/2026-05-15_d5_half_spin_appendix/gut_framework.before_d5_appendix.tex`
  - `backups/2026-05-15_d5_half_spin_appendix/gut_framework.before_d5_appendix.pdf`

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `code/verify_d5_half_spin_hypercube.py`
  - `output/d5_half_spin/d5_half_spin_weights.csv`
  - `output/d5_half_spin/d5_half_spin_summary.json`
  - `output/d5_half_spin/d5_half_spin_report.md`
  - `roadmap.md`

TeX changes:
  - Added Appendix A, "D5 Half-Spin Weight Hypercube".
  - Wrote the D5 root and half-spin convention:
      roots +/-e_a +/- e_b,
      half-spin weights 1/2 sum_a s_a e_a with an even number of minus signs.
  - Split the signs under the Pati-Salam face:
      D5 -> D3 + D2,
      Spin(6) x Spin(4) ~= SU(4)_C x SU(2)_L x SU(2)_R.
  - Proved the parity split:
      even color parity + even weak parity gives (4,2,1) with 8 weights;
      odd color parity + odd weak parity gives (bar4,1,2) with 8 weights.
      Hence 16 -> (4,2,1) + (bar4,1,2).
  - Added the SU(4)_C convention for B-L and the weak-sign convention for
      T_{3L}, T_{3R}.
  - Applied Y = T_{3R} + (B-L)/2 and listed the six visible faces:
      Q:      (3,2),      Y=1/6,   multiplicity 6
      L:      (1,2),      Y=-1/2,  multiplicity 2
      u^c:    (bar3,1),   Y=-2/3,  multiplicity 3
      d^c:    (bar3,1),   Y=1/3,   multiplicity 3
      nu^c:   (1,1),      Y=0,     multiplicity 1
      e^c:    (1,1),      Y=1,     multiplicity 1
  - Explicitly stated that the appendix is a weight-level explanation of the
      standard Spin(10) half-spinor branch, not a new uniqueness theorem.

verification:
  - Added and ran `code/verify_d5_half_spin_hypercube.py`.
  - Generated reproducibility artifacts in `output/d5_half_spin/`.
  - Script summary:
      number of half-spin weights = 16;
      Pati-Salam counts = (4,2,1):8 and (bar4,1,2):8;
      field multiplicities = Q:6, L:2, u^c:3, d^c:3, nu^c:1, e^c:1;
      all expected multiplicities match;
      Tr Y^2 = 10/3, Tr T3L^2 = 2, k_Y = 5/3.
  - Recompiled `paper/gut_framework.pdf`.
  - Current PDF length is 13 pages.
  - `pdfinfo` reports file size 335560 bytes.
  - Log scan:
      `rg "Warning|undefined|Overfull|Underfull|Error|Fatal|Rerun|does not exist"`
      reports only the normal `rerunfilecheck` package line.

current strategic state:
  Route A is stronger and still clean:
    face projection is supported by an explicit D5 half-spin weight appendix,
    the three-family count remains protected by the O(2) index theorem,
    and Route B remains only a conditional hidden-zeta mechanism or companion
    direction.

next recommendation:
  The next natural Route-A polish pass is not more hidden-sector physics, but
  final-paper hygiene:
    tighten the introduction/conclusion around the theorem boundary,
    make sure citations cover Spin(10), Pati-Salam, Riemann-Roch/Spin^c, and
    representation branching,
    and add a minimal reproducibility manifest pointing to the D5 verifier and
    any surviving companion-audit artifacts.

## 2026-05-15 Taipei Route-A final polish

status:
  Completed the requested Route-A final polish after pushing the D5 baseline
  commit to `https://github.com/boypatrick/GUT_routeA`.

baseline push:
  - Initialized this workspace as a git repository.
  - Added a lean `.gitignore` so the GitHub repository keeps the paper/source,
    roadmap, code, and minimal D5/hidden-zeta outputs while excluding local
    backups, uploads, tmp caches, and LaTeX auxiliary files.
  - Committed and pushed:
      `cab54736dae3204bae1247db23a3c47c309c8f4c`
      `Route A D5 appendix baseline`
    to `origin/main`.

backup:
  - `backups/2026-05-15_routeA_final_polish/gut_framework.before_routeA_final_polish.tex`
  - `backups/2026-05-15_routeA_final_polish/gut_framework.before_routeA_final_polish.pdf`
  - `backups/2026-05-15_routeA_final_polish/refs.before_routeA_final_polish.bib`

files changed:
  - `.gitignore`
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `paper/gut_framework.bbl`
  - `paper/refs.bib`
  - `REPRODUCIBILITY.md`
  - `roadmap.md`

TeX changes:
  - Updated draft date to 2026-05-15.
  - Added a new "Scope of the Lean Route-A Note" section immediately after the
    abstract.  It explicitly limits theorem-level claims to:
      (i) six faces from Spin(10) half-spin restriction,
      (ii) three copies from the Spin^c(CP1,O(2)) index,
      (iii) K_tr as the unique second-transvectant direction.
    It also states that full CKM/PMNS fitting, d=5 Wilson tensors, threshold
    matching, and source-sector UV completion remain companion-audit problems.
  - Added standard references for:
      Spin(10)/Pati-Salam and branching: Slansky;
      representation theory/Clebsch-Gordan: Fulton-Harris;
      Spin geometry / Spin^c Dirac: Lawson-Michelsohn;
      Riemann-Roch / algebraic geometry: Griffiths-Harris.
  - Added a "Minimal Reproducibility Manifest" section in the TeX draft.
    It lists only the lean-note reproducibility surface:
      paper source and PDF,
      D5 half-spin verifier and outputs,
      Route-B algebra verifier and output,
      roadmap status log.
  - Added a short conclusion that restates the theorem boundary:
      the lean Route-A stack gives the six-face representation, three-family
      index, and unique contact direction, but not the microscopic source
      sector, zeta phase/radial dynamics, full flavor fit, or proton Wilson
      tensors.
  - Updated Appendix A citation line so the D5 half-spin calculation is tied to
    standard branching / representation references.

manifest:
  - Added `REPRODUCIBILITY.md`.
  - It gives the build command sequence:
      pdflatex, bibtex, pdflatex, pdflatex
    and the two retained lean-note numerical checks:
      `python3 code/verify_d5_half_spin_hypercube.py`
      `python3 code/verify_hidden_zeta_origin.py`.
  - It explicitly says the manifest does not reproduce deferred full
    flavor/proton/threshold/source-sector audits.

verification:
  - Rebuilt the bibliography with BibTeX and recompiled the PDF.
  - Current `paper/gut_framework.pdf` length is 14 pages.
  - `pdfinfo` reports file size 341978 bytes.
  - Log scan:
      `rg "Warning|undefined|Overfull|Underfull|Error|Fatal|Rerun|does not exist|referenced but does not exist"`
      reports only the normal `rerunfilecheck` package line.
  - Reran `code/verify_d5_half_spin_hypercube.py`:
      16 half-spin weights;
      Pati-Salam counts (4,2,1):8 and (bar4,1,2):8;
      field multiplicities Q:6, L:2, u^c:3, d^c:3, nu^c:1, e^c:1;
      Tr Y^2 = 10/3, Tr T3L^2 = 2, k_Y = 5/3.
  - Reran `code/verify_hidden_zeta_origin.py`:
      sqrt_zeta_squared_error = 1.3877787807814457e-17;
      messenger_contact_error = 1.2018516789897274e-17;
      K_tr inverse check = 3.8459253727671276e-16;
      delta_b_visible = [0,0,0].

current strategic state:
  The Route-A paper is now a coherent lean note with:
    explicit theorem boundary at the front,
    explicit status ledger and manifest near the end,
    standard mathematical/physics references,
    and a short conclusion that prevents overclaiming.

next recommendation:
  The next step should be a final read-through for prose only:
    remove any remaining "benchmark audit passes" phrasing that sounds stronger
    than the manifest supports,
    then either submit Route A as a short conditional note or start a separate
    Route-B companion focused on hidden phase/radial dynamics and canonical
    replay.

## 2026-05-15 Taipei Route-B optionalization polish

status:
  Applied the final Route-A boundary refinements suggested by the latest
  assessment.  The paper now presents Route B explicitly as an optional
  conditional extension, keeps its numerical table out of the main theorem
  flow, and places the claim-status ledger immediately before the conclusion.

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `roadmap.md`

TeX changes:
  - Abstract:
      Reworded Route B as an optional hidden-messenger mechanism for
      `zeta K_tr`, explicitly not part of the Route-A theorem core.
  - Section title:
      Renamed the Route-B section to
      "Optional Route B: Hidden Transvectant Origin for zeta".
      Added a first-paragraph warning that the section is an optional
      conditional extension.
  - Main text:
      Removed the Route-B numerical table from the main body and replaced it
      with a pointer to Appendix B.
  - Appendix:
      Added "Optional Route-B Algebraic Checks" as a separate appendix section.
      The table caption and surrounding text now state that these are only
      algebraic Schur-complement checks, not deferred phenomenology audits.
  - Status ledger:
      Moved the Lean-Note Status Ledger to immediately before the conclusion.
      Changed the first row to "optional Route-B Schur complement" so it is not
      read as part of the Route-A theorem core.

verification:
  - Recompiled `paper/gut_framework.pdf`.
  - Current PDF length is 14 pages.
  - `pdfinfo` reports file size 342620 bytes.
  - Log scan:
      `rg "Warning|undefined|Overfull|Underfull|Error|Fatal|Rerun|does not exist|referenced but does not exist"`
      reports only the normal `rerunfilecheck` package line.
  - Reran `code/verify_d5_half_spin_hypercube.py`:
      all field counts match and k_Y = 5/3.
  - Reran `code/verify_hidden_zeta_origin.py`:
      messenger_contact_error = 1.2018516789897274e-17,
      K_tr inverse check = 3.8459253727671276e-16,
      delta_b_visible = [0,0,0].

current strategic state:
  Route A is now the unmistakable main note.  Route B remains present, but as
  an optional conditional extension and appendix-backed algebraic check.

next recommendation:
  This is now ready for a final human read-through for style and notation.
  Scientific next work should be separated into either:
    Route A submission cleanup, or
    a distinct Route-B companion on hidden phase/radial dynamics and canonical
    replay.

## 2026-05-16 Taipei Route-A Figure 2 geometry pass

status:
  Started the reader-facing topology figure set with the highest-value Route-A
  image: the two-center `CP1` divisor geometry behind the `O(2)` family index.

files changed:
  - `paper/gut_framework.tex`
  - `roadmap.md`

TeX changes:
  - Added Figure 2 inside the "Three Families from an O(2) Index" section,
    before the index theorem.
  - The figure is embedded directly as TikZ, so it introduces no external
    image dependency.
  - The image shows:
      `CP1` as a Riemann sphere,
      marked divisor points `p_+` and `p_-`,
      the degree-two divisor `R=p_+ + p_-`,
      the line bundle `L_R = O(R) = O(2)`,
      and the three protected holomorphic sections
      `{1, zeta, zeta^2}`.
  - The caption explicitly states the intended theorem-level message:
      two centers set the degree of the line bundle, while
      Riemann-Roch/Serre duality give three protected sections; the two
      centers are not being counted as two families.

verification:
  - Recompiled `paper/gut_framework.tex`; current PDF length is 15 pages.
  - Log scan reports no undefined references, overfull/underfull boxes, or
    errors; only the normal `rerunfilecheck` package line appears.
  - Rendered page 4 for visual inspection.  The figure now sits after the
    section-opening paragraph and before Theorem 4.1, with no label overlap.

## 2026-05-16 Taipei Route-A Figure 1 face-projection geometry pass

status:
  Replaced the original Figure 1 flowchart with a representation-geometric
  topology image for the face-projection idea.

files changed:
  - `paper/gut_framework.tex`
  - `roadmap.md`

TeX changes:
  - Figure 1 now shows a single projected high-dimensional half-spin object on
    the left and a Standard-Model face `H_theta` on the right.
  - The SM face carries the six visible multiplet labels:
      `Q, L, u^c, d^c, nu^c, e^c`.
  - The projection arrow is labelled by the restriction functor
      `Pi_theta = Res^G_{H_theta}`.
  - The caption explicitly states that this is a representation-geometric
    visualization, not a dynamical particle-conversion process.

verification:
  - Recompiled `paper/gut_framework.tex`; current PDF length remains 15 pages.
  - Log scan reports no undefined references, overfull/underfull boxes, or
    errors; only the normal `rerunfilecheck` package line appears.

  - Rendered page 2 for visual inspection.  Figure 1 now reads as a projected
    half-spin geometry rather than a process diagram, and the caption preserves
    the non-dynamical interpretation.

## 2026-05-16 Taipei Route-A Figure 3 Veronese-contact pass

status:
  Added the third reader-facing topology image: the Veronese/moment sector and
  the unique transverse contact direction `K_tr`.

files changed:
  - `paper/gut_framework.tex`
  - `roadmap.md`

TeX changes:
  - Added Figure 3 in the "Conditional EFT Data" section, immediately before
    the unique `SL(2)`-invariant contact-direction lemma.
  - The figure draws a curved Veronese sheet labelled
    `Sym^4 C^2` and a transverse direction labelled
    `K_tr in Sym^0`.
  - The caption ties the picture directly to the decomposition
      `Sym^2(Sym^2 C^2) = Sym^4 C^2 + Sym^0 C^2`
    and states that `K_tr` is not an arbitrary patch but the unique invariant
    direction outside the visible Veronese sector.

verification:
  - Recompiled `paper/gut_framework.tex`; current PDF length remains 15 pages.
  - Log scan reports no undefined references, overfull/underfull boxes, or
    errors; only the normal `rerunfilecheck` package line appears.
  - Rendered page 5 for visual inspection.  Figure 3 appears as a curved
    Veronese sheet with a transverse contact direction and remains visually
    geometric rather than phenomenology/process-oriented.

## 2026-05-16 Taipei D5 appendix hypercube figure pass

status:
  Added the technical appendix figure showing the actual projected `D5`
  half-spin weight geometry behind the simplified main-text face-projection
  image.

files changed:
  - `paper/gut_framework.tex`
  - `roadmap.md`

TeX changes:
  - Added an appendix figure in the `D5 Half-Spin Weight Hypercube` section.
  - The figure draws the 16 even-parity half-spin weights as a projected
    demihypercube, with faint sign-flip-pair edges.
  - Nodes are colored by Standard-Model multiplet type:
      `Q, L, u^c, d^c, nu^c, e^c`.
  - The legend records the multiplicities
      `(Q,L,u^c,d^c,nu^c,e^c) = (6,2,3,3,1,1)`,
    matching the verifier output.

verification:
  - Recompiled `paper/gut_framework.tex`; current PDF length remains 15 pages.
  - Log scan reports no undefined references, overfull/underfull boxes, or
    errors; only the normal `rerunfilecheck` package line appears.
  - Rendered pages 13--14 for visual inspection.  The D5 appendix figure lands
    on page 14, with readable node colors, faint hypercube edges, and a clear
    multiplicity legend.
  - Reran `code/verify_d5_half_spin_hypercube.py`; it reports 16 half-spin
    weights, Pati--Salam counts `(4,2,1): 8` and `(bar4,1,2): 8`, SM field
    counts `(Q,L,u^c,d^c,nu^c,e^c) = (6,2,3,3,1,1)`, and `k_Y = 5/3`.

## 2026-05-16 Taipei Route-A final-polish wording pass

status:
  Applied the small pre-submission wording pass recommended after the
  2026-05-15 review.  This was intentionally not a structural rewrite.

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `roadmap.md`

TeX changes:
  - Shortened the abstract by replacing the internal "machine-audit and scan
    appendices removed" sentence with the publication-facing sentence:
      "Full phenomenological audits are deferred to companion work."
  - Trimmed the Scope section by removing a repeated theorem-boundary sentence
    while preserving the Route-A skeleton and companion-audit boundary.
  - Compressed "Deferred Calculations" into a short paragraph plus a strategy
    table separating Route A, Route B, and companion audits.
  - Added an explicit final boundary sentence to the Conclusion:
      "This note establishes the representation/index/contact skeleton; it
      does not claim full GUT phenomenology."

verification:
  - Recompiled `paper/gut_framework.tex`; current PDF length remains 15 pages.
  - Log scan reports no undefined references, overfull/underfull boxes, or
    errors; only the normal `rerunfilecheck` package line appears.

## 2026-05-22 Taipei PRD/REVTeX formatting pass

status:
  Converted the Route-A manuscript to APS/PRD REVTeX 4.2 submission style while
  preserving the current theorem boundary and optional Route-B status.

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `paper/gut_framework.bbl`
  - `paper/refs.bib`
  - `roadmap.md`

TeX changes:
  - Switched the manuscript to `revtex4-2` with APS/PRD preprint options.
  - Added the PRD-style front matter for BoYu Chen, Independent Researcher,
    Hsinchu, Taiwan, with the contact email `boypatrick.tw@gmail.com`.
  - Replaced article-only packages/environments with REVTeX-compatible theorem,
    proof, table, figure, and bibliography formatting.
  - Updated the bibliography to `apsrev4-2` and enabled article-title output
    through the APS REVTeX control entry.
  - Converted broad figures and the optional Route-B algebraic table to
    REVTeX-compatible float forms.
  - Tightened a few theorem titles, long numerical displays, and figure labels
    to remove visible overfull issues in the PRD layout.

verification:
  - Ran the BibTeX/LaTeX cycle with `pdflatex`, `bibtex`, and final `pdflatex`;
    the current PDF length is 22 pages.
  - Rendered the latest PDF pages to PNG with `pdftoppm` under
    `tmp/pdfs/prd_format/`.
  - Visually inspected the title/abstract pages, Figures 1--3, the D5 appendix
    figure, the optional Route-B table, and the references pages.
  - No clipping, overlapping body text, unreadable tables, or broken figures
    were found.  Remaining log noise is limited to harmless underfull boxes,
    the standard `nameref` package warning, and the APS REVTeX bibliography
    control citation warning for `apsrev42Control`.

## 2026-06-07 Taipei Route-C GUT amplitude-bootstrap roadmap entry

status:
  Added a future consistency-bootstrap route inspired by modern scattering
  amplitude bootstrap work.  This is explicitly not part of the completed
  Route-A theorem core and not a claim that four axioms already derive the
  full GUT.  It is a proposed action-level audit for narrowing or refuting
  conditional GUT branches after the Route-A representation/index skeleton.

scope:
  Route C asks whether candidate GUT branches can be reconstructed or ruled out
  from on-shell consistency constraints on amplitudes rather than from a fully
  assumed Lagrangian.

bootstrap inputs:
  - Lorentz invariance of four-dimensional scattering amplitudes.
  - Unitarity and positive residues at physical poles.
  - Factorization on massive GUT mediator poles.
  - Crossing symmetry where applicable.
  - Gauge Ward identities for unbroken and broken generators.
  - Anomaly cancellation for chiral matter representations.
  - Controlled high-energy behavior of longitudinal and broken-sector
    amplitudes.

first nontrivial test amplitudes:
  - Four-point amplitudes with external SM-plus-`nu^c` states inside one
    candidate family object:
      `A(16_i 16_j -> 16_k 16_l)`.
  - Heavy mediator pole factorization:
      `A_4 ~ g_{ijX} g_{klX} / (s - M_X^2) + regular`.
  - Ward-identity checks under polarization replacement
      `epsilon_mu -> p_mu`.
  - Low-energy matching to baryon-violating operators such as
      `(g_GUT^2/M_X^2) qqql`.

candidate comparison set:
  - `SU(5)`: economical, but one family is not a single irreducible object
    without the usual `10 + bar5 + 1` split.
  - Pati-Salam: natural quark-lepton unification, but not simple.
  - `Spin(10)`: standard minimal single irreducible six-face object via the
    half-spinor `16`.
  - `E6`: contains the `Spin(10)` structure but usually adds extra states in
    the `27`.

verification plan:
  - Build a symbolic amplitude ansatz with free residues for the candidate
    mediator poles.
  - Enforce pole factorization, Ward identities, and anomaly constraints.
  - Check whether high-energy growth cancels without adding unaudited states.
  - Match the surviving low-energy operators to proton-decay bounds.
  - Record whether the bootstrap prefers `Spin(10)`, allows several branches,
    or refutes the current conditional action-level assumptions.

boundary:
  Route C is a consistency filter and possible derivation program for
  action-level data.  It should not be written as a completed proof that
  PSLT/Another Physics alone uniquely implies the Route-A GUT.

## 2026-06-07 Taipei Route-C workspace scaffold

status:
  Opened a separate Route-C bootstrap workspace so the amplitude-bootstrap
  experiment can develop without contaminating the Route-A PRD manuscript.

files changed:
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/SCATTERING_BOOTSTRAP.md`
  - `route_c_bootstrap/code/bootstrap_candidate_ledger.py`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/output/candidate_ledger.json`
  - `route_c_bootstrap/output/candidate_ledger.md`
  - `roadmap.md`

content:
  - Defined Route C as an on-shell consistency/amplitude-bootstrap program,
    not as a completed GUT derivation.
  - Wrote the first scattering-bootstrap skeleton: external `SM + nu^c`
    family states, heavy mediator pole factorization, Ward identities,
    high-energy behavior, and low-energy `qqql` matching.
  - Added a reproducible pre-amplitude candidate ledger for `SU(5)`,
    Pati-Salam, `Spin(10)`, and `E6`.

verification:
  - Ran `python3 route_c_bootstrap/code/bootstrap_candidate_ledger.py`.
  - The minimal single-object filter keeps only `Spin(10)` as the standard
    minimal survivor, while recording why `SU(5)`, Pati-Salam, and `E6` are
    not eliminated as mathematical ideas but fail this specific filter.

next:
  - Add the first symbolic pole-residue ansatz and Ward-identity checker.
  - Decide whether to model the first mediator as a generic broken GUT gauge
    boson or specialize immediately to the `Spin(10)` broken-generator sector.

## 2026-06-07 Taipei Route-C staged workplan

status:
  Added a complete staged Route-C workplan before implementing the next
  amplitude scripts.  The plan keeps Route C as a separate consistency-audit
  program rather than a new claim inside the Route-A manuscript.

files changed:
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `route_c_bootstrap/README.md`
  - `roadmap.md`

content:
  - Defined the core Route-C question: whether the Route-A
    representation/index skeleton can be extended to an action-level GUT branch
    by on-shell consistency.
  - Listed the required bootstrap checks: Lorentz invariance, unitarity,
    factorization, crossing, Ward identities, anomaly cancellation, controlled
    high-energy behavior, low-energy matching, and proton bounds.
  - Ordered the work into P0--P8:
      P0 candidate ledger,
      P1 external state and charge table,
      P2 symbolic pole ansatz,
      P3 factorization/positivity checker,
      P4 Ward-identity checker,
      P5 anomaly ledger,
      P6 high-energy growth audit,
      P7 low-energy matching/proton report,
      P8 comparative theory scorecard.
  - Added the final comparison set:
      `SU(5)`, Pati-Salam, `Spin(10)`, `E6`, and superstring-derived
      completions.
  - Added a superstring comparison section treating superstrings as a
    UV-completion class with infinite tower factorization, Regge softness,
    modular/anomaly constraints, and compactification/exotics requirements.

next:
  - Implement P1: a machine-readable external state and charge table for
    `Q, L, u^c, d^c, nu^c, e^c`, with hypercharge-normalization verification.

## 2026-06-07 Taipei Route-C P1 external-state charge ledger

status:
  Implemented P1 for the Route-C bootstrap workspace.  This fixes the
  left-handed Weyl external-state conventions and anomaly bookkeeping before
  any four-point amplitude ansatz is introduced.

files changed:
  - `route_c_bootstrap/code/external_state_charge_table.py`
  - `route_c_bootstrap/output/external_state_charges.json`
  - `route_c_bootstrap/output/external_state_charges.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `roadmap.md`

content:
  - Added a machine-readable one-family state table for
    `Q, L, u^c, d^c, nu^c, e^c` using left-handed Weyl conventions.
  - Recorded `SU(3)_C`, `SU(2)_L`, `Y`, `B-L`, multiplicities, electric-charge
    components, chirality convention, and Pati-Salam origin for each state.
  - Added a schematic current-sector ledger separating SM-preserving currents
    from broken-GUT currents that need massive mediator and Goldstone/Higgs
    completion data in later stages.

verification:
  - Ran `python3 route_c_bootstrap/code/external_state_charge_table.py`.
  - Verified exactly:
      `Tr Y^2 = 10/3`,
      `Tr T_3L^2 = 2`,
      `Tr Y^2 / Tr T_3L^2 = 5/3`.
  - Verified exact cancellation of:
      `SU(3)^3`,
      `SU(3)^2 U(1)_Y`,
      `SU(2)^2 U(1)_Y`,
      `grav^2 U(1)_Y`,
      `U(1)_Y^3`,
      `SU(3)^2(B-L)`,
      `SU(2)^2(B-L)`,
      `grav^2(B-L)`,
      `(B-L)^3`,
      `U(1)_Y^2(B-L)`,
      `U(1)_Y(B-L)^2`.
  - Verified the Witten `SU(2)` condition: four left-handed doublets, hence an
    even doublet count.

next:
  - Implement P2: construct the first symbolic four-point pole ansatz with
    charge-conservation filters and declared mediator representations.

## 2026-06-07 Taipei Route-C P2 symbolic pole ansatz ledger

status:
  Implemented P2 for the Route-C bootstrap workspace.  The new script builds
  the first symbolic four-point pole ledger from the P1 external-state table.
  This remains a charge/conjugacy filter only; it is not yet a unitarity,
  residue-positivity, Ward-identity, or proton-bound audit.

files changed:
  - `route_c_bootstrap/code/four_point_pole_ansatz.py`
  - `route_c_bootstrap/output/four_point_pole_ansatz.json`
  - `route_c_bootstrap/output/four_point_pole_ansatz.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `roadmap.md`

content:
  - Built an all-incoming left-handed chiral-bilinear seed ansatz:
      `A_4(12|34) = sum_X R_s(X)/(s-M_X^2) + C6(12|34)`,
      with symbolic residue
      `R_s(X)=g_12X g_34Xbar`.
  - Generated all two-external-state pair products from
      `Q, L, u^c, d^c, nu^c, e^c`.
  - Declared each possible mediator representation by conjugating the pair
    product and flipping the additive `Y` and `B-L` charges.
  - Added a schematic current-transition charge ledger for later vector
    exchange and Ward-identity checks, without claiming explicit GUT generator
    matrices yet.

verification:
  - Ran `python3 route_c_bootstrap/code/four_point_pole_ansatz.py`.
  - Generated:
      pair types = 21,
      pair-product components = 31,
      tested pair-component pairings = 496,
      allowed symbolic pole components = 18,
      forbidden by Abelian charge = 455,
      forbidden by non-Abelian conjugacy after Abelian pass = 23.
  - Diagnostic proton-operator seeds:
      `Q Q Q L`: 2 allowed symbolic pole components,
      `u^c u^c d^c e^c`: 2 allowed symbolic pole components,
      `Q Q u^c e^c`: 0,
      `Q L u^c d^c`: 0.
  - Fixed a representation-matching issue during implementation: exchange
    symmetry suffixes such as antisymmetric/symmetric should not be used as
    representation labels for pair-product conjugacy.  Symmetry constraints are
    deferred to the residue and spin-statistics stages.
  - Fixed a second conjugation-convention issue: `SU(2)` triplets are real, so
    `3` must conjugate to `3` rather than `bar3`.  This adds the expected
    triplet contraction in the `Q Q Q L` seed and changes the P2 count from
    the earlier draft value `17` to `18`.

boundary:
  A P2-allowed pole means only that the SM-face charge table and non-Abelian
  pair-product conjugacy do not forbid the symbolic term.  It does not imply
  mediator existence, positive residue norm, Ward-identity cancellation, or
  proton-safety.

next:
  - Implement P3: convert the 18 allowed symbolic pole components into residue
    matrices over two-particle channels and test positive semidefiniteness
    under declared mediator assumptions.

## 2026-06-07 Taipei Route-C P3 residue positivity ledger

status:
  Implemented P3 for the Route-C bootstrap workspace.  The new script turns
  the P2 charge-allowed symbolic poles into mediator-sector channel blocks and
  records the conditional Gram-matrix positivity test.

files changed:
  - `route_c_bootstrap/code/residue_positivity_checker.py`
  - `route_c_bootstrap/output/residue_positivity.json`
  - `route_c_bootstrap/output/residue_positivity.md`
  - `route_c_bootstrap/code/four_point_pole_ansatz.py`
  - `route_c_bootstrap/output/four_point_pole_ansatz.json`
  - `route_c_bootstrap/output/four_point_pole_ansatz.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `roadmap.md`

content:
  - For each declared mediator sector `X`, built a two-particle channel block
    with formal residue:
      `R_{alpha beta}^{(X)} = g_{alpha X} g^*_{beta X}`.
  - Recorded the unit-coupling positive-metric spectrum for each block.  A
    block with `n` channels has spectrum `[n,0,...,0]`, hence is PSD under the
    positive-norm mediator assumption.
  - Added a wrong-sign mediator stress test.  The same unit-coupling block has
    spectrum `[-n,0,...,0]` with a ghost or wrong-sign metric, so unitarity
    would fail.
  - Checked every P2 pole for the factorized form
      `g_leftX g_rightXbar`.

verification:
  - Ran `python3 route_c_bootstrap/code/residue_positivity_checker.py`.
  - Generated:
      mediator sectors = 26,
      total vertex channels = 31,
      P2 allowed poles checked = 18,
      factorization checks passed = 18,
      PSD blocks under positive metric = 26,
      largest channel-block size = 3.
  - Verified all factorization checks pass and all mediator blocks are PSD
    under the stated positive-norm condition.

boundary:
  P3 is a conditional residue-positivity ledger, not a complete unitarity proof.
  It assumes the declared mediator exists with positive Hilbert-space norm and
  canonical normalization.  It does not yet check explicit GUT generator
  algebra, spin-statistics projections, Ward identities, high-energy growth,
  or proton bounds.

next:
  - Implement P4: start Ward-identity checks for unbroken SM currents and
    identify which broken-generator amplitudes require explicit
    Goldstone/Higgs-sector completion.

## 2026-06-07 Taipei Route-C P4 Ward-identity readiness ledger

status:
  Implemented P4 for the Route-C bootstrap workspace.  The new script separates
  unbroken SM current sectors from broken/off-face current sectors and records
  which amplitudes require massive-vector plus Goldstone/Higgs/source
  completion before a true Ward-identity cancellation can be claimed.

files changed:
  - `route_c_bootstrap/code/ward_identity_ledger.py`
  - `route_c_bootstrap/output/ward_identity_ledger.json`
  - `route_c_bootstrap/output/ward_identity_ledger.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `roadmap.md`

content:
  - Added the unbroken Ward target:
      `epsilon_mu -> p_mu`, with `p_mu M^mu = 0`.
  - Added the broken massive-vector target:
      `p_mu M^mu(V_X) = M_X M(phi_X)`.
  - Classified the 36 multiplet-level current transitions from the P2 current
    ledger into unbroken diagonal SM-face currents, broken Pati-Salam
    leptoquark currents, broken `SU(2)_R` charged currents, and broken
    `Spin(10)` off-face currents.
  - Inspected the 26 P3 mediator sectors and marked all as requiring
    Goldstone/Higgs/source completion if interpreted as vector mediators,
    because none is an unbroken SM adjoint sector in the current pole ledger.
  - Recorded missing action-level data rather than hiding it:
      component-level `SU(3)_C` and `SU(2)_L` generators,
      explicit broken `Spin(10)`/Pati-Salam generator matrices,
      broken-vector mass matrix,
      Goldstone/Higgs/source sector,
      spin-statistics and numerator structures.

verification:
  - Ran `python3 route_c_bootstrap/code/ward_identity_ledger.py`.
  - Generated:
      unbroken SM current sectors = 3,
      current transitions checked = 36,
      massless diagonal transitions ready = 6,
      broken/off-face transitions needing completion = 30,
      mediator sectors inspected = 26,
      mediator sectors needing completion if vector = 26,
      all broken transitions flagged = true.

boundary:
  P4 is a Ward-identity readiness ledger, not a complete Ward-identity proof.
  It reports where the unbroken checks can begin and where broken-sector
  completion data are missing.  Actual cancellations are deferred to later P4
  refinements and the P6 high-energy-growth audit.

next:
  - Implement P5: consolidate anomaly and chiral-consistency ledgers for
    `SU(5)`, Pati-Salam, `Spin(10)`, `E6`, and superstring-derived
    completions, using P1 as the SM-family baseline.

## 2026-06-07 Taipei Route-C P5 anomaly and chiral-consistency ledger

status:
  Implemented P5 for the Route-C bootstrap workspace.  The new script compares
  `SU(5)`, Pati-Salam, `Spin(10)`, `E6`, and superstring-derived completions
  against the P1 one-family `SM + nu^c` anomaly baseline.

files changed:
  - `route_c_bootstrap/code/anomaly_chiral_consistency_ledger.py`
  - `route_c_bootstrap/output/anomaly_chiral_consistency.json`
  - `route_c_bootstrap/output/anomaly_chiral_consistency.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `roadmap.md`

content:
  - Used the P1 exact SM-family baseline:
      `Q + L + u^c + d^c + nu^c + e^c`,
      `Tr Y^2 / Tr T3L^2 = 5/3`,
      all listed SM, `B-L`, mixed Abelian, and Witten `SU(2)` anomaly checks
      passing.
  - Recorded standard anomaly-index checks for:
      `SU(5): A(10)+A(bar5)+A(1)=1-1+0=0`,
      Pati-Salam: `2 A(4)+2 A(bar4)=0` plus even `SU(2)_L` and `SU(2)_R`
      doublet counts,
      `Spin(10)`: anomaly-safe half-spinor `16`,
      `E6`: anomaly-consistent `27` but with extra `10 + 1` lifting audit.
  - Added superstring-derived completions as a UV-completion class rather than
    a single four-dimensional candidate.  Required checks include
    Green-Schwarz/tadpole/modular consistency, massless spectrum, chiral index,
    and exotics-lifting audits.

verification:
  - Ran `python3 route_c_bootstrap/code/anomaly_chiral_consistency_ledger.py`.
  - Generated:
      candidates inspected = 5,
      field-theory candidates = 4,
      UV-completion classes = 1,
      Route-C minimal single-object survivors = [`Spin(10)`],
      baseline all anomalies pass = true.

candidate status:
  - `SU(5)`: anomaly-consistent as `10 + bar5 + 1`, but fails the single
    irreducible family-object criterion.
  - Pati-Salam: anomaly-consistent and natural, but product group and not a
    single object.
  - `Spin(10)`: standard minimal anomaly-safe single-object survivor via `16`.
  - `E6`: anomaly-consistent but requires extra-state lifting for `10 + 1`.
  - Superstring-derived completions: not directly comparable as one group;
    compactification-dependent UV-completion class.

boundary:
  P5 separates anomaly consistency from Route-C structural filters.  Passing
  anomaly checks is necessary but not sufficient; it does not replace Ward,
  high-energy, proton, threshold, compactification, or exotics-lifting audits.

next:
  - Implement P6: controlled high-energy-growth audit, starting from the P4
    broken-vector completion requirements and checking which symbolic branches
    would need Higgs/Goldstone/source data or tower-like UV completion.

## 2026-06-07 Taipei Route-C P1-P5 TeX derivation ledger

status:
  Added a standalone TeX derivation ledger so the Route-C bootstrap derivations
  do not live only in generated Markdown/JSON outputs and scripts.

files changed:
  - `route_c_bootstrap/tex/route_c_derivation_ledger.tex`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `roadmap.md`

content:
  - Recorded the P1 one-family `SM + nu^c` charge table, exact
    `Tr Y^2 / Tr T3L^2 = 5/3` derivation, perturbative anomaly cancellations,
    `B-L`/mixed-Abelian anomaly checks, and Witten `SU(2)` even-doublet
    condition.
  - Recorded the P2 four-point symbolic pole ansatz
      `A_4(12|34)=sum_X R_s(X)/(s-M_X^2)+C6`
    and the machine-verified counts:
      21 pair types, 31 pair-product components, 18 allowed symbolic poles.
  - Recorded the P3 residue-factorization statement
      `Res_X A_{alpha beta}=g_{alpha X}g^*_{beta X}`
    as a Gram-matrix positivity check, including the 26 PSD mediator blocks and
    18 passed factorization checks.
  - Recorded the P4 Ward-identity boundary:
      unbroken `p_mu M^mu=0` checks are bookkeeping-ready, while broken-vector
      channels require the generalized
      `p_mu M^mu(V_X)=M_X M(phi_X)` Goldstone/Higgs/source completion.
  - Recorded the P5 candidate comparison:
      `SU(5)` anomaly-consistent but not one irreducible family object,
      Pati-Salam natural but product-group/non-single-object,
      `Spin(10):16` standard minimal anomaly-safe single-object survivor,
      `E6` anomaly-consistent with `10 + 1` lifting audit,
      superstring-derived completions as compactification-dependent UV class.

boundary:
  The TeX ledger is a derivation record for Route C P1-P5.  It is not a claim
  that the bootstrap has derived a full GUT or full phenomenology.

next:
  - Use `route_c_bootstrap/tex/route_c_derivation_ledger.tex` as the source
    appendix/note when P6 extends the chain to controlled high-energy growth.

## 2026-06-07 Taipei Route-C P6 controlled high-energy-growth audit

status:
  Implemented P6 for the Route-C bootstrap workspace.  The new script consumes
  the P3 residue-factorization ledger and P4 Ward-completion ledger, then
  classifies high-energy-growth risks for finite broken-vector, scalar or
  auxiliary, contact-only, and tower-like UV comparison branches.

files changed:
  - `route_c_bootstrap/code/high_energy_growth_audit.py`
  - `route_c_bootstrap/output/high_energy_growth_audit.json`
  - `route_c_bootstrap/output/high_energy_growth_audit.md`
  - `route_c_bootstrap/tex/route_c_derivation_ledger.tex`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `roadmap.md`

content:
  - Added the high-energy target that finite massive-vector branches must avoid
    uncancelled longitudinal growth such as `A ~ s/M_X^2` or `A ~ s^2/M_X^4`.
  - Used the P4 generalized broken-vector Ward target
      `p_mu M^mu(V_X)=M_X M(phi_X)`
    as the finite-completion requirement.
  - Classified all 26 P3 mediator sectors as requiring explicit
    Goldstone/Higgs/source completion if interpreted as finite broken vectors.
  - Recorded that scalar/auxiliary interpretations avoid the longitudinal
    vector Ward problem at this bookkeeping level, while still requiring
    spin-statistics, action-existence, low-energy matching, and perturbative
    unitarity checks.
  - Recorded that contact-only four-fermion EFT data are not UV softness
    proofs because they generically scale like `A_contact ~ s/Lambda^2`.
  - Kept superstring/tower-like UV completion as a comparison class, not a
    P6 conclusion.  It becomes motivated only if finite
    Goldstone/Higgs/source completions fail.

verification:
  - Ran `python3 route_c_bootstrap/code/high_energy_growth_audit.py`.
  - Generated:
      mediator sectors inspected = 26,
      finite-vector branches needing completion = 26,
      unbroken-vector branches bookkeeping-ready = 0,
      scalar/auxiliary interpretations without longitudinal-vector risk = 26,
      contact-only components needing UV completion = 18,
      broken transitions needing completion = 30,
      tower-like UV forced now = false.

boundary:
  P6 is not a full high-energy amplitude proof.  It is a completion-requirement
  and growth-risk ledger.  It does not claim that superstring theory is
  required; it only defines when a tower-like UV completion becomes a serious
  comparison class.

next:
  - Implement P7: low-energy matching and proton-bound reporting, using the
    P2/P3 symbolic pole components only after respecting the P6 completion
    status and marking pre-flavor-audit Wilson coefficients as conditional.

## 2026-06-07 Taipei Route-C P7 low-energy matching/proton-bound readiness

status:
  Implemented P7 for the Route-C bootstrap workspace.  The new script consumes
  the P2 symbolic pole ledger, P3 factorization ledger, and P6 high-energy
  completion ledger.  It converts allowed symbolic poles into conditional
  dimension-six matching rows and marks physical proton bounds as unevaluable
  until completion/flavor/hadronic inputs are supplied.

files changed:
  - `route_c_bootstrap/code/low_energy_matching_proton_report.py`
  - `route_c_bootstrap/output/low_energy_matching_proton_report.json`
  - `route_c_bootstrap/output/low_energy_matching_proton_report.md`
  - `route_c_bootstrap/tex/route_c_derivation_ledger.tex`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `roadmap.md`

content:
  - Added global `B` and `L` bookkeeping for the P1 left-handed Weyl
    convention:
      `B(Q)=1/3`,
      `B(u^c)=B(d^c)=-1/3`,
      `L(L)=1`,
      `L(nu^c)=L(e^c)=-1`.
  - Classified all 18 P2 allowed symbolic poles into:
      12 `B_and_L_conserving`,
      4 `standard_BNV_seed`,
      2 `BNV_with_sterile_neutrino`.
  - Added the symbolic matching template
      `C6[operator; X] = g_leftX g_rightX^*/M_X^2`.
  - Attached the P6 matching gate to each BNV row.  All 6 BNV vector-pole
    branches remain blocked by P6 finite broken-vector completion.
  - Added a proton-bound interface:
      `Gamma(p -> channel a) = sum_ij C_i^phys C_j^{phys *} H_ij^(a)`,
    with the single-coefficient schematic
      `|C_i^phys| < sqrt(1/(tau_a^exp H_ii^(a)))`.

verification:
  - Ran `python3 route_c_bootstrap/code/low_energy_matching_proton_report.py`.
  - Generated:
      allowed symbolic poles processed = 18,
      B and L conserving poles = 12,
      standard BNV seed poles = 4,
      BNV-with-sterile-neutrino poles = 2,
      baryon-violating symbolic poles = 6,
      BNV vector poles blocked by P6 completion = 6,
      physical proton bounds evaluable now = 0,
      all physical bounds conditional = true.

boundary:
  P7 is a bound-readiness ledger, not a proton lifetime calculation.  It does
  not insert numerical experimental lifetime limits.  Physical bounds require a
  P6-completed high-energy branch, mediator masses/couplings, physical flavor
  rotations, RG factors, lattice/chiral matrix elements, and the experimental
  lifetime limit for the selected channel.

next:
  - Implement P8: candidate-theory comparison scorecard for `SU(5)`,
    Pati-Salam, `Spin(10)`, `E6`, and superstring-derived completions using the
    explicit P1-P7 gates rather than anomaly cancellation or minimality alone.

## 2026-06-07 Taipei Route-C P8 comparative theory scorecard

status:
  Implemented P8 for the Route-C bootstrap workspace.  The new script compares
  `SU(5)`, Pati-Salam, `Spin(10)`, `E6`, and superstring-derived completions
  using the explicit P1-P7 gates.  It is a hard-gate scorecard, not a weighted
  score and not a completed GUT proof.

files changed:
  - `route_c_bootstrap/code/theory_comparison_scorecard.py`
  - `route_c_bootstrap/output/theory_comparison_scorecard.json`
  - `route_c_bootstrap/output/theory_comparison_scorecard.md`
  - `route_c_bootstrap/tex/route_c_derivation_ledger.tex`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `roadmap.md`

content:
  - Added the P1-P7 gate matrix:
      C0 representation pre-filter,
      P1 charge/anomaly baseline,
      P2 charge-filtered pole ledger,
      P3 residue factorization/PSD,
      P4 Ward-completion readiness,
      P5 anomaly/chiral/exotics ledger,
      P6 high-energy-growth completion gate,
      P7 proton-bound readiness.
  - Compared five candidates:
      `SU(5)`,
      Pati-Salam,
      `Spin(10)`,
      `E6`,
      superstring-derived completions.
  - Recorded conservative verdicts:
      `SU(5)` is a conditional branch if the single-object filter is relaxed,
      Pati-Salam is a conditional intermediate face but not a final simple
      object,
      `Spin(10)` is the leading conditional finite field-theory branch,
      `E6` is conditional with exotics-lifting debt,
      superstring-derived completions are a UV-completion comparison class not
      forced by P1-P7.

verification:
  - Ran `python3 route_c_bootstrap/code/theory_comparison_scorecard.py`.
  - Generated:
      candidates compared = 5,
      leading conditional field-theory branch = `Spin(10)`,
      tower-like UV forced now = false.
  - Final status counts:
      conditional_branch_if_single_object_filter_is_relaxed = 1,
      conditional_intermediate_face_not_final_simple_object = 1,
      leading_conditional_route_c_branch = 1,
      conditional_branch_with_exotics_lifting_debt = 1,
      uv_completion_class_not_forced_by_p1_p7 = 1.

boundary:
  P8 closes the first Route-C pass as a comparative filter.  It does not
  convert `Spin(10)` into a completed action-level GUT and does not claim that
  superstring theory is required.

next:
  - Stop broadening the comparison for now.  Choose the leading finite branch,
    `Spin(10)`, and supply the missing action-level completion data requested
    by P4-P7: broken `D5` generator matrices, broken-vector mass/Goldstone
    sector, Higgs/source completion, mediator masses/couplings, physical
    flavor rotations, and proton-bound inputs.

## 2026-06-07 Taipei Route-C P9 Spin(10)-locked action-completion ledger

status:
  Implemented P9 for the Route-C bootstrap workspace.  The branch is now locked
  to the P8-leading finite field-theory candidate, `Spin(10)`, for the next
  action-level completion pass.  P9 is a sparse generator and interface ledger,
  not a completed spectrum, flavor fit, or proton-lifetime calculation.

files changed:
  - `route_c_bootstrap/code/spin10_action_completion_ledger.py`
  - `route_c_bootstrap/output/spin10_action_completion_ledger.json`
  - `route_c_bootstrap/output/spin10_action_completion_ledger.md`
  - `route_c_bootstrap/tex/route_c_derivation_ledger.tex`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `roadmap.md`

content:
  - Added a 16-state Pati-Salam/SM-face basis for the `Spin(10)` half-spinor:
      `16 -> (4,2,1) + (bar4,1,2)`.
  - Added sparse broken-generator transition maps:
      6 `SU(4)_C` leptoquark root maps,
      2 broken `SU(2)_R` charged root maps,
      24 `Spin(10)`/Pati-Salam `(6,2,2)` Clebsch maps.
  - Added Goldstone/Higgs completion templates for:
      `Spin(10) -> Pati-Salam`,
      `SU(4)_C -> SU(3)_C x U(1)_{B-L}`,
      `SU(2)_R -> U(1)_{T3R}`.
  - Added symbolic mediator/coupling inputs:
      `g_10`,
      `M_{(6,2,2)}`,
      `M_{LQ}`,
      `M_{W_R}`,
      and optional scalar-triplet data `M_T, Y_T`.
  - Added physical flavor rotation and proton-bound input interfaces without
    inserting numerical flavor or lifetime claims.

verification:
  - Ran `python3 route_c_bootstrap/code/spin10_action_completion_ledger.py`.
  - Generated:
      basis dimension = 16,
      broken generator sparse maps = 32,
      P4 broken transition pairs = 30,
      `Spin(10)` adjoint vector transition pairs = 22,
      non-adjoint P4 completion pairs = 8,
      generated pairs are subset of P4 broken pairs = true,
      P9 generator layer passes = true.

boundary:
  P9 deliberately does not force every P4 charge-bookkeeping transition to be a
  `Spin(10)` adjoint gauge vector.  The 8 non-adjoint P4 pairs remain
  scalar/source/auxiliary completion candidates if a later branch activates
  them.  P9 also does not choose a Higgs potential, diagonalize mediator
  masses, fit flavor rotations, insert current experimental proton-lifetime
  limits, or compute proton lifetimes.

next:
  - Implement P10: choose a concrete `Spin(10)` breaking order-parameter/source
    branch, diagonalize the broken-vector mass matrix, and replay P6/P7 with
    explicit masses, couplings, and flavor rotations.

## 2026-06-08 Taipei Route-C P10 Spin(10) staged breaking mass matrix

status:
  Implemented P10 for the Route-C bootstrap workspace.  The branch is now a
  concrete staged/source `Spin(10)` breaking mass-matrix ledger:
    `staged_orthogonal_source_branch`.
  This promotes the P9 symbolic inputs
    `M_(6,2,2)`,
    `M_LQ`,
    `M_WR`
  into a diagonalizable block mass matrix while preserving the hypercharge zero
  mode.  It is still not a full Higgs potential, threshold spectrum, flavor
  fit, or proton-lifetime calculation.

files changed:
  - `route_c_bootstrap/code/spin10_breaking_mass_matrix.py`
  - `route_c_bootstrap/output/spin10_breaking_mass_matrix.json`
  - `route_c_bootstrap/output/spin10_breaking_mass_matrix.md`
  - `route_c_bootstrap/tex/route_c_derivation_ledger.tex`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `roadmap.md`

content:
  - Chose the staged breaking chain:
      `Spin(10) -> SU(4)_C x SU(2)_L x SU(2)_R`,
      `SU(4)_C -> SU(3)_C x U(1)_{B-L}`,
      `SU(2)_R -> U(1)_{T3R}`,
      `U(1)_{T3R} x U(1)_{B-L} -> U(1)_Y`.
  - Added the block mass matrix:
      `diag(M_(6,2,2)^2 I_24, M_LQ^2 I_6, M_WR^2 I_2, M_neutral^2)`.
  - Added symbolic mass formulae:
      `M_(6,2,2)^2 = kappa_PS g_10^2 v_PS^2`,
      `M_LQ^2 = (2/3) g_4^2 v_4^2`,
      `M_WR^2 = g_R^2 v_R^2`.
  - Added neutral mixing block:
      `M_neutral^2 = v_Y^2/4 [[g_R^2, -g_R g_BL],[-g_R g_BL, g_BL^2]]`
    in the `(W_R^3, B_{B-L})` basis.
  - Recorded the hypercharge zero mode:
      `B_Y proportional to g_BL W_R^3 + g_R B_{B-L}`,
      `g_Y = g_R g_BL / sqrt(g_R^2 + g_BL^2)`.
  - Recorded the origin of the leptoquark coefficient:
      normalized `T_BL = sqrt(3/8) diag(1/3,1/3,1/3,-1)`,
      hence `Delta T_BL^2 = (4/3)^2 (3/8) = 2/3`.

verification:
  - Ran `python3 route_c_bootstrap/code/spin10_breaking_mass_matrix.py`.
  - Generated:
      active matrix dimension including hypercharge zero mode = 34,
      positive broken eigenvalue count = 33,
      zero eigenvalue count = 1,
      all P9 generator maps assigned to mass blocks = true,
      P10 mass matrix layer passes = true.
  - The count matches:
      `dim Spin(10) - dim G_SM = 45 - 12 = 33`.

boundary:
  P10 supplies a diagonalizable source-level mass matrix.  It does not choose
  numerical scales, compute threshold corrections, fit physical flavor
  rotations, activate the scalar/source branch for the 8 non-adjoint P4 pairs,
  insert RG or hadronic matrix elements, or evaluate numerical proton
  lifetimes.

next:
  - Implement P11: replay P6/P7 with the staged `Spin(10)` mass blocks, either
    symbolically or over declared ranges for `v_PS`, `v_4`, `v_R`, `v_Y`, and
    the gauge couplings.

## 2026-06-08 Taipei Route-C P11 staged Spin(10) mass replay gate

status:
  Implemented P11 for the Route-C bootstrap workspace.  P11 uses the P10
  staged `Spin(10)` mass blocks to replay the P6/P7 matching gates.  It supplies
  explicit adjoint-vector mass denominators but conservatively refuses to
  identify the P7 all-incoming chiral-pair pole rows with adjoint current-vector
  exchange unless they pass the adjoint-current gate.

files changed:
  - `route_c_bootstrap/code/spin10_mass_replay_matching_gate.py`
  - `route_c_bootstrap/output/spin10_mass_replay_matching_gate.json`
  - `route_c_bootstrap/output/spin10_mass_replay_matching_gate.md`
  - `route_c_bootstrap/tex/route_c_derivation_ledger.tex`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `roadmap.md`

content:
  - Added the P10 mass replacement dictionary:
      `M_(6,2,2) -> sqrt(kappa_PS) g_10 v_PS`,
      `M_LQ -> sqrt(2/3) g_4 v_4`,
      `M_WR -> g_R v_R`,
      `M_Zprime -> 0.5 v_Y sqrt(g_R^2 + g_BL^2)`.
  - Added current-vector replay rows for:
      `M_(6,2,2)`,
      `M_LQ`,
      `M_WR`,
      `M_Zprime`.
  - Applied an adjoint-current mass gate to all 18 P7 chiral-pair pole rows.
  - Recorded that no P7 chiral-pair row currently matches an adjoint
    current-vector mass block; all 18 remain scalar/source mass debt.

verification:
  - Ran `python3 route_c_bootstrap/code/spin10_mass_replay_matching_gate.py`.
  - Generated:
      current vector mass blocks available = 4,
      P7 rows replayed = 18,
      P7 rows with candidate adjoint mass blocks = 0,
      P7 rows remaining scalar/source mass debt = 18,
      baryon-violating or sterile-BNV rows = 6,
      physical proton bounds evaluable now = 0.

boundary:
  P11 improves the adjoint current-vector side of the matching problem, but it
  does not turn the P7 chiral-pair pole ledger into adjoint-vector exchange and
  does not unlock numerical proton bounds.  Physical proton limits still
  require a completed Wilson-basis choice, flavor rotations, RG factors,
  hadronic matrix elements, and experimental channel limits.

next:
  - Implement P12: choose whether proton matching proceeds through completed
    `Spin(10)` current-current vector exchange or through scalar/source
    chiral-pair poles.  The two branches require different Wilson-basis maps.
  - Record both branches as required future attempts:
      Branch V: completed `Spin(10)` current-current vector exchange using
        P10 adjoint masses and an explicit current Wilson basis.
      Branch S: scalar/source chiral-pair poles using the P7 all-incoming
        chiral-pair ledger and scalar/source mass denominators.
    Try Branch S first.

## 2026-06-08 Taipei Route-C P12-S scalar/source chiral-pair branch

status:
  Implemented the first P12 branch for the Route-C bootstrap workspace.  Both
  post-P11 directions are now recorded as required future attempts:
    Branch V = completed `Spin(10)` current-current vector exchange using P10
      adjoint masses and an explicit current Wilson basis;
    Branch S = scalar/source chiral-pair poles using the P7 all-incoming
      chiral-pair ledger and scalar/source mass denominators.
  The branch activated first is Branch S, because P11 showed that all 18 P7
  chiral-pair pole rows remain scalar/source mass debt rather than adjoint
  current-vector matches.

files changed:
  - `route_c_bootstrap/code/scalar_source_chiral_pair_branch.py`
  - `route_c_bootstrap/output/scalar_source_chiral_pair_branch.json`
  - `route_c_bootstrap/output/scalar_source_chiral_pair_branch.md`
  - `route_c_bootstrap/tex/route_c_derivation_ledger.tex`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `roadmap.md`

content:
  - Added the scalar/source ansatz:
      `L ⊃ lambda_{ab,R} psi_a psi_b S_R + h.c. + M_{S_R}^2 |S_R|^2`,
      `C6(12|34;R)=lambda_{12,R} lambda^*_{34,R}/M_{S_R}^2`,
      with `M_{S_R}^2 > 0`.
  - Converted all 18 P7 chiral-pair pole rows into scalar/source matching rows.
  - Grouped them into 12 unique scalar/source sectors with symbolic mass
    denominators.
  - Recorded the 6 baryon-violating or sterile-BNV rows:
      two `QQQL`,
      two `u^c u^c d^c e^c`,
      two `u^c d^c d^c nu^c`.
  - Kept physical proton bounds unevaluable, because scalar/source flavor
    tensors, a chiral/Fierz Wilson basis, physical flavor rotations, RG
    evolution, hadronic matrix elements, and experimental channel limits are
    not yet supplied.

verification:
  - Ran `python3 route_c_bootstrap/code/scalar_source_chiral_pair_branch.py`.
  - Generated:
      P7 rows converted to scalar/source rows = 18,
      unique scalar/source sectors = 12,
      B and L conserving rows = 12,
      standard BNV seed rows = 4,
      BNV-with-sterile-neutrino rows = 2,
      baryon-violating or sterile-BNV rows = 6,
      physical proton bounds evaluable now = 0.
  - Pass flags:
      all P11 scalar/source debt rows accounted for = true,
      every scalar/source row has a mass symbol = true,
      every source sector has a positive mass condition = true,
      P12 scalar/source layer passes = true.

boundary:
  P12-S removes the P11 ambiguity by explicitly treating the P7 chiral-pair
  rows as scalar/source exchanges, not adjoint-vector exchanges.  It does not
  compute proton lifetimes and does not close Branch V.  Branch V must still be
  attempted later before making any final statement about proton matching.

next:
  - Implement P13-S: choose scalar/source flavor tensors and a chiral/Fierz
    Wilson basis for the six BNV or sterile-BNV rows; alternatively return to
    Branch V before inserting numerical proton limits.

## 2026-06-08 Taipei Route-C P13-S scalar/source flavor tensors and Wilson basis

status:
  Implemented P13-S for the Route-C bootstrap workspace.  The scalar/source
  branch now has a symbolic flavor-tensor basis and a chiral all-left Wilson
  basis for the six P12-S baryon-violating or sterile-BNV rows.  Branch V is
  still explicitly retained as a required future attempt.

files changed:
  - `route_c_bootstrap/code/scalar_source_flavor_wilson_basis.py`
  - `route_c_bootstrap/output/scalar_source_flavor_wilson_basis.json`
  - `route_c_bootstrap/output/scalar_source_flavor_wilson_basis.md`
  - `route_c_bootstrap/tex/route_c_derivation_ledger.tex`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `roadmap.md`

content:
  - Chose four canonical all-left chiral Wilson basis classes:
      `O_QQQL_S`,
      `O_QQQL_T`,
      `O_UUDE`,
      `O_UDDN`.
  - Introduced generic symbolic scalar/source flavor tensors
      `Lambda_{ab,R}^{ij}`
    with pair-exchange symmetry fixed by the source channel:
      `QQ` singlet source symmetric,
      `QQ` triplet source antisymmetric,
      `u^c u^c` antisymmetric,
      `d^c d^c` antisymmetric,
      distinct-field pairs general `3x3`.
  - Mapped the two `QQQL` rows to `O_QQQL_S` and `O_QQQL_T`.
  - Mapped the two `u^c u^c d^c e^c` rows to `O_UUDE`.
  - Mapped the two `u^c d^c d^c nu^c` rows to `O_UDDN`.
  - Marked two rows as requiring chiral/color Fierz recoupling before
    numerical Wilson coefficients can be inserted.
  - Marked one direct `O_UDDN` row as requiring the explicit antisymmetric
    projection on the two `d^c` family indices.

verification:
  - Ran `python3 route_c_bootstrap/code/scalar_source_flavor_wilson_basis.py`.
  - Generated:
      BNV or sterile-BNV rows processed = 6,
      canonical Wilson basis count = 4,
      direct source-channel rows = 4,
      Fierz/color recoupling required rows = 2,
      canonical family projection required rows = 1,
      flavor tensors introduced = 11,
      independent complex vertex components = 78,
      physical proton bounds evaluable now = 0.
  - Pass flags:
      all P12 BNV rows mapped = true,
      every row has a basis id = true,
      every row has left and right flavor tensors = true,
      Branch V retained = true,
      P13 scalar/source basis layer passes = true.

boundary:
  P13-S chooses symbolic flavor tensors and the chiral/Fierz Wilson-basis
  bookkeeping layer only.  It does not choose numerical couplings, physical
  flavor rotations, RG factors, hadronic matrix elements, experimental proton
  lifetime limits, or the still-open Branch V current-current vector branch.

next:
  - Implement P14-S: compute the two non-direct scalar/source chiral/color
    Fierz recoupling matrices and the direct `O_UDDN` antisymmetric family
    projection, or return to Branch V before inserting numerical proton
    limits.

## 2026-06-11 Taipei Route-C P14-V vector-branch matching gate before proton limits

status:
  Returned to Branch V before inserting proton limits.  Implemented a
  current-current Spin(10) vector matching gate from the P9 broken-generator
  maps and P10 staged vector mass denominators, while preserving the P11 result
  that the P7 chiral-pair rows are scalar/source mass debt rather than adjoint
  vector exchange rows.

files changed:
  - `route_c_bootstrap/code/spin10_vector_branch_matching_gate.py`
  - `route_c_bootstrap/output/spin10_vector_branch_matching_gate.json`
  - `route_c_bootstrap/output/spin10_vector_branch_matching_gate.md`
  - `route_c_bootstrap/tex/route_c_derivation_ledger.tex`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `roadmap.md`

content:
  - Defined the vector-current matching template:
      `J_X^mu = sum_a c_a psi_target(a)^dagger bar_sigma^mu psi_source(a)`.
  - Defined the tree-level Branch-V gate:
      `L_eff[X] = - g_X^2 J_X^mu J_X,mu^dagger / M_X^2`.
  - Attached P10 staged mass denominators:
      `M_(6,2,2) = sqrt(kappa_PS) g_10 v_PS`,
      `M_LQ = sqrt(2/3) g_4 v_4`,
      `M_WR = g_R v_R`,
      `M_Zprime = 0.5 v_Y sqrt(g_R^2+g_BL^2)`.
  - Generated vector current-pair rows directly from P9 broken-generator maps,
    rather than reusing P7 scalar/source poles.
  - Kept P13-S as a parallel scalar/source Wilson-basis branch.

verification:
  - Ran `python3 route_c_bootstrap/code/spin10_vector_branch_matching_gate.py`.
  - Generated:
      broken vector maps = 32,
      current transition entries = 80,
      current pair rows = 72,
      Pati-Salam SU(4)_C leptoquark pair rows = 36,
      Spin(10)/Pati-Salam off-face pair rows = 24,
      broken SU(2)_R charged-current pair rows = 12,
      physical proton bounds evaluable now = 0.
  - Gate counts:
      Pati-Salam leptoquark mixed pairs requiring crossing/Fierz = 24,
      Pati-Salam leptoquark same-sector noncanonical pairs = 12,
      off-face diquark-like pairs requiring crossing/Fierz = 12,
      off-face mixed pairs requiring crossing/Fierz = 12,
      SU(2)_R charged-current non-proton-seed rows = 12.
  - Preserved P11 boundary:
      P7 rows with candidate adjoint mass blocks = 0,
      P7 rows remaining scalar/source mass debt = 18.
  - Pass flag:
      Branch V matching gate passes = true.

boundary:
  P14-V is a matching-gate layer, not a proton-lifetime calculation.  It gives
  explicit `J_X J_X^\dagger/M_X^2` rows for Branch V, but physical proton
  limits remain blocked by current-current to all-left Fierz recoupling,
  physical flavor rotations, numerical masses/couplings, RG running, hadronic
  matrix elements, and experimental channel limits.

next:
  - Implement `P15_V_current_to_all_left_fierz_and_flavor_gate`, or return to
    the P13-S scalar/source recoupling matrix path.  Do not insert numerical
    proton limits until one branch has flavor, RG, and hadronic inputs.

## 2026-06-11 Taipei Route-C P15-V vector current to all-left Fierz/flavor gate

status:
  Implemented P15-V for Branch V.  The vector-current rows from P14-V are now
  mapped through a fixed two-component Weyl Fierz/crossing convention into a
  crossed all-left bookkeeping skeleton.  This stage does not produce proton
  lifetimes and does not discard the P13-S scalar/source branch.

files changed:
  - `route_c_bootstrap/code/spin10_vector_all_left_fierz_gate.py`
  - `route_c_bootstrap/output/spin10_vector_all_left_fierz_gate.json`
  - `route_c_bootstrap/output/spin10_vector_all_left_fierz_gate.md`
  - `route_c_bootstrap/tex/route_c_derivation_ledger.tex`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `roadmap.md`

content:
  - Fixed the input current product:
      `(psi_t1^dagger bar_sigma^mu psi_s1)
       (psi_s2^dagger bar_sigma_mu psi_t2)`.
  - Fixed the two-component Fierz identity:
      `(chi^dagger bar_sigma^mu psi)(eta^dagger bar_sigma_mu xi)
       = 2 (chi^dagger eta^dagger)(psi xi)`.
  - Chose the crossed all-left skeleton:
      `(psi_s1 psi_t2)(bar(psi_t1) bar(psi_s2))`.
  - Assigned the symbolic vector coefficient prefactor:
      `-2 g_X^2 c1 c2^*/M_X^2`.
  - Audited the crossed skeleton's `B`, `L`, and `B-L` charges for every
    Branch-V row.

verification:
  - Ran `python3 route_c_bootstrap/code/spin10_vector_all_left_fierz_gate.py`.
  - Generated:
      P14 current-pair rows consumed = 72,
      P15 rows generated = 72,
      all-left status counts = `{B_and_L_conserving_crossed_skeleton: 72}`,
      canonical BNV basis counts = `{none: 72}`,
      canonical BNV rows evaluable now = 0,
      physical proton bounds evaluable now = 0,
      all rows have crossed fields = true,
      all rows have charge audit = true,
      Branch V all-left gate passes = true.

boundary:
  P15-V gives Branch V a fixed crossed all-left bookkeeping convention.  Under
  the current sparse-map pairing, it does not generate a canonical BNV proton
  operator.  This means proton limits remain blocked; it is not a proton-decay
  exclusion or proof.  The vector branch still needs physical Hermitian vector
  multiplet assembly, cross-root Clebsch phases, external-state crossing
  conventions, projection to canonical BNV Wilson basis if available, physical
  flavor rotations, RG running, hadronic matrix elements, and experimental
  channel limits.  Branch S / P13-S remains a separate scalar/source Wilson
  basis branch and must not be discarded.

next:
  - Implement `P16_choose_vector_physical_multiplet_or_return_to_scalar_source`.
    Either assemble physical Hermitian vector multiplets and cross-root Clebsch
    phases to search for canonical BNV vector operators, or return to the
    P13-S scalar/source recoupling path.  Do not insert proton limits yet.

## 2026-06-11 Taipei Route-C P16-V physical Hermitian vector multiplet assembly

status:
  Implemented P16-V for Branch V.  The P15 same-map current-current gate found
  no canonical vector BNV rows; P16-V now assembles charge-conjugate root maps
  into symbolic physical Hermitian vector multiplets and audits the cross-root
  products `J_q^mu J_-q,mu`.  This produces canonical vector BNV skeletons, but
  does not yet produce proton lifetime bounds.

files changed:
  - `route_c_bootstrap/code/spin10_vector_physical_multiplet_assembly.py`
  - `route_c_bootstrap/output/spin10_vector_physical_multiplet_assembly.json`
  - `route_c_bootstrap/output/spin10_vector_physical_multiplet_assembly.md`
  - `route_c_bootstrap/tex/route_c_derivation_ledger.tex`
  - `route_c_bootstrap/README.md`
  - `route_c_bootstrap/output/README.md`
  - `route_c_bootstrap/ROUTE_C_WORKPLAN.md`
  - `roadmap.md`

content:
  - Replaced the P15 same-map product by the physical cross-root vector product:
      `J_q^mu J_-q,mu`.
  - Kept the relative physical Clebsch phase symbolic:
      `xi_{root,minus_root}`.
  - Used the same two-component all-left Fierz convention as P15:
      `C_phys = -2 g_X^2 xi c_q c_-q / M_X^2`.
  - Added a canonical vector BNV basis detector for:
      `O_V_QQ_UbarEbar ~ Q Q bar(u^c) bar(e^c)`,
      `O_V_QQ_DbarNbar ~ Q Q bar(d^c) bar(nu^c)`.
  - Kept Branch S / P13-S as a parallel scalar/source Wilson-basis branch.

verification:
  - Ran `python3 route_c_bootstrap/code/spin10_vector_physical_multiplet_assembly.py`.
  - Generated:
      P15 same-map canonical BNV rows = 0,
      physical cross-root rows = 448,
      Pati-Salam SU(4)_C leptoquark rows = 144,
      Spin(10)/Pati-Salam off-face rows = 288,
      broken SU(2)_R charged-current rows = 16,
      B,L conserving physical pairs = 160,
      B-L preserving BNV noncanonical pairs = 144,
      canonical vector BNV basis candidates = 144,
      `O_V_QQ_DbarNbar` candidates = 72,
      `O_V_QQ_UbarEbar` candidates = 72,
      physical proton bounds evaluable now = 0,
      Branch V physical multiplet gate passes = true.
  - Checked family/mass origin:
      `M_LQ` physical pairs are B,L conserving,
      `M_WR` physical pairs are B,L conserving,
      all canonical vector BNV candidates come from the off-face `M_(6,2,2)`
      Hermitian cross-root block.

boundary:
  P16-V changes the Branch-V readiness status but remains pre-flavor,
  pre-RG, and pre-hadronic.  Proton bounds cannot be inserted yet.  The missing
  vector-side data are physical Hermitian generator normalization, cross-root
  Clebsch phases, color/weak projection to the canonical vector BNV basis,
  physical flavor rotations, numerical masses/couplings, RG running, hadronic
  matrix elements, and experimental channel limits.  Branch S remains active.

next:
  - Implement `P17_vector_clebsch_projection_and_flavor_interface`.
    Fix a Hermitian generator normalization and cross-root Clebsch convention
    for the 144 canonical vector BNV candidates, then export the flavor-rotation
    interface.  Do not insert proton limits until RG and hadronic inputs are
    supplied.

## 2026-06-11 Taipei Route-D workspace scaffold

status:
  Opened a new independent Route-D workspace.  Route D is currently unscoped
  and should not be cited as support for the Route-A paper, Route-B hidden-zeta
  mechanism, or Route-C amplitude-bootstrap audit until D0--D2 are completed.

files changed:
  - `route_d/README.md`
  - `route_d/ROUTE_D_WORKPLAN.md`
  - `route_d/code/README.md`
  - `route_d/output/README.md`
  - `route_d/tex/README.md`
  - `roadmap.md`

content:
  - Added a Route-D boundary statement and promotion criteria.
  - Added a workplan with D0--D4 milestones:
      D0 scope/boundary,
      D1 first object and assumptions,
      D2 first nontrivial derivation or refutation,
      D3 reproducibility artifact,
      D4 promote, keep independent, or retire.
  - Added placeholder README files for code, output, and TeX notes.

next:
  - Choose the Route-D scope before writing derivations.  Candidate scopes
    include entanglement/operator-algebra interpretation,
    energy-spectrum/PSLT formalization, topology/geometry refinement, or an
    entirely separate branch.

## 2026-06-11 Taipei Route-D string-constrained lift scoping

status:
  Scoped Route D as a string-derived or string-constrained lift of the Route-A
  framework.  The goal is not to make the GUT unconditional, but to test whether
  standard string structures can explain or constrain the current conditional
  inputs: the `Spin(10)` local origin, the `O(2)` family carrier, the
  Majorana-only selection rule, the hidden phase/radial sector for `zeta`, and
  possible modular flavor data.

files changed:
  - `route_d/README.md`
  - `route_d/ROUTE_D_WORKPLAN.md`
  - `route_d/STRING_GRAFT_ASSESSMENT.md`
  - `roadmap.md`

assessment:
  - High-value grafts:
      F-theory local `D5 -> E6` enhancement for the `16` matter curve,
      matter-curve index `K_{P1}^{1/2} tensor O(3) = O(2)`,
      E3-instanton origin `zeta ~ A exp(2 pi i tau_Gamma)` with
      Green-Schwarz/charged-zero-mode Majorana-only selection.
  - Medium-value comparison:
      heterotic standard embedding and `SU(4)` bundle branch as a separate
      string comparison, not automatically the same compactification as the
      F-theory picture.
  - Speculative but testable:
      modular/flavor identification via benchmark elliptic data `(I,J)` and
      `j(E_M)`.

boundary:
  Route D must not claim a unique string vacuum, a ten-digit prediction of
  `zeta`, a completed full phenomenology closure, or a PSLT-only derivation.
  The safe paper use is currently an Outlook paragraph or, after D1-F and
  D2-E3 checks, a short string-embedding appendix.

next:
  - D1-F: write the F-theory local placement audit:
      `78 = 45_0 + 1_0 + 16_-3 + bar16_+3`,
      `K_{P1}^{1/2} tensor O(3) = O(2)`,
      `h0(P1,O(2))=3`, `h1=0`.
  - D2-E3: write the E3-instanton `zeta K_tr` audit with exact caveats:
      zero-mode selection required, no ten-digit `zeta` prediction, and
      family-blind instanton data only imply the invariant contact direction
      under explicit equivariance/locality assumptions.

## 2026-06-11 Taipei Route-D D1-F local F-theory placement audit

status:
  Completed the first Route-D execution step: a local F-theory placement audit
  for the Route-A skeleton.  The audit supports a conservative appendix-level
  statement that the `Spin(10):16` object and the `O(2)` family carrier have a
  standard local F-theory interpretation, while preserving the global
  compactification and hypercharge-flux boundary.

files changed:
  - `route_d/README.md`
  - `route_d/ROUTE_D_WORKPLAN.md`
  - `route_d/code/verify_d1_f_theory_local_placement.py`
  - `route_d/output/d1_f_theory_local_placement.json`
  - `route_d/output/d1_f_theory_local_placement.md`
  - `route_d/tex/d1_f_theory_local_placement.tex`
  - `route_d/tex/d1_f_theory_local_placement.pdf`
  - `roadmap.md`

verified:
  - Katz-Vafa-style local branching:
      `E6 -> SO(10) x U(1)`,
      `78 = 45_0 + 1_0 + 16_-3 + bar16_+3`,
      dimension check `45+1+16+16=78`.
  - Matter-curve carrier arithmetic:
      `Sigma=P1`,
      `K_{P1}^{1/2}=O(-1)`,
      `L_flux=O(3)`,
      `K_{P1}^{1/2} tensor L_flux=O(2)`,
      `h0(P1,O(2))=3`, `h1(P1,O(2))=0`.
  - The standalone note compiles with `pdflatex`.

boundary:
  This is a local placement and index audit only.  It does not construct a
  global F-theory compactification, does not prove net chirality or absence of
  exotics beyond the selected flux datum, and does not verify the global
  topological condition required for massless hypercharge flux.

next:
  - D2-E3: audit the E3-instanton interpretation of `zeta K_tr`, especially
    the charged-zero-mode/Green-Schwarz Majorana-only selection rule and the
    caveat that no ten-digit prediction of `zeta` follows from this route.

## 2026-06-11 Taipei Route-D D2-E3 E3-instanton zeta audit

status:
  Completed the second Route-D execution step: a conditional E3-instanton and
  Green-Schwarz selection-rule audit for the Route-B coefficient
  `zeta K_tr`.  The result supports a conservative string-origin
  interpretation of the hidden phase/radial sector and Majorana-only selection
  rule, while explicitly preserving the zero-mode/global-compactification
  caveats.

files changed:
  - `route_d/README.md`
  - `route_d/ROUTE_D_WORKPLAN.md`
  - `route_d/code/verify_d2_e3_instanton_zeta.py`
  - `route_d/output/d2_e3_instanton_zeta.json`
  - `route_d/output/d2_e3_instanton_zeta.md`
  - `route_d/tex/d2_e3_instanton_zeta_audit.tex`
  - `route_d/tex/d2_e3_instanton_zeta_audit.pdf`
  - `roadmap.md`

verified:
  - Benchmark coefficient:
      `zeta = 0.1076472949 + 0.0736514853 i`,
      `|zeta| = 0.13043190325293763`,
      `arg(zeta) = 0.600038020318215`.
  - Unit-prefactor instanton interpretation:
      `S_eff = -log|zeta| = 2.0369040025655094`.
  - In the convention `zeta = A exp(2 pi i T_Gamma)`, unit prefactor gives
      `Im(T_Gamma) = 0.3241833406119675`.
  - Toy GS charge bookkeeping:
      if `q(N)=+1`, then `q(NN)=+2`, and an instanton factor with charge `-2`
      makes `exp(-S+i phi) N N` neutral.
  - Correction-size warning:
      `|zeta|^2 = 0.01701248138618368`,
      `|zeta|^2 / Delta_s = 530.1823731560442` for
      `Delta_s = 3.208798e-5`, so this route cannot justify a ten-digit
      prediction without a concrete compactification and correction audit.
  - The standalone note compiles with `pdflatex`.

boundary:
  D2-E3 does not construct an E3 divisor, does not count universal or charged
  zero modes in a global compactification, does not prove the absence of
  unwanted instanton-generated operators, and does not predict the benchmark
  `zeta` to high precision.  It supports only the conditional statement that
  `zeta K_tr` has a standard string-instanton interpretation under the stated
  zero-mode and locality/equivariance assumptions.

next:
  - D5-P promotion decision: decide whether D1-F + D2-E3 should become
    (i) an Outlook paragraph, (ii) a short appendix in the Route-A manuscript,
    or (iii) a separate Route-D companion note.
  - If promoting beyond outlook, draft a compact appendix that includes only
    the local F-theory branching/index result and the conditional E3/GS
    instanton interpretation, with all global caveats retained.

## 2026-06-11 Taipei Route-D D5-P promotion decision

status:
  Decided and implemented promotion path for Route D.  D1-F and D2-E3 are now
  included in the Route-A PRD manuscript as a short optional appendix, not as
  part of the theorem core.

decision:
  Promote D1-F + D2-E3 to a short appendix rather than only an Outlook
  paragraph.  The appendix is titled "Optional Route-D String-Constrained
  Placement" and keeps the local/global boundary explicit.

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `paper/gut_framework.bbl`
  - `paper/refs.bib`
  - `route_d/ROUTE_D_WORKPLAN.md`
  - `roadmap.md`

content:
  - Added a Route-D appendix with:
      local `D5 -> E6` F-theory placement,
      `78 = 45_0 + 1_0 + 16_-3 + bar16_+3`,
      `K_{P1}^{1/2} tensor O(3) = O(2)`,
      `h0(P1,O(2))=3`, `h1=0`,
      E3-instanton interpretation
      `zeta_Gamma = A_Gamma exp(2 pi i T_Gamma)`,
      GS/Stueckelberg toy charge ledger for Majorana-only insertion,
      and the precision caveat from `|zeta|^2 / Delta_s`.
  - Added string/F-theory/instanton references to `paper/refs.bib`.
  - Updated the minimal reproducibility manifest to include the two Route-D
    verification scripts and outputs.
  - Updated the status ledger to classify Route D as optional UV
    interpretation with caveats.

verified:
  - `python3 route_d/code/verify_d1_f_theory_local_placement.py`
  - `python3 route_d/code/verify_d2_e3_instanton_zeta.py`
  - Main manuscript rebuild:
      `pdflatex`,
      `bibtex`,
      `pdflatex`,
      `pdflatex`
    in `paper/`.
  - Rendered pages 21--26 of `paper/gut_framework.pdf` with `pdftoppm` and
    visually spot-checked the Route-D appendix, Route-B table, and references.

boundary:
  The appendix does not claim a global F-theory compactification, a verified
  massless-hypercharge flux, a counted E3 charged-zero-mode spectrum, absence
  of all unwanted instanton operators, or a ten-digit string prediction of
  `zeta`.  It is a conservative string-constrained interpretation only.

next:
  - Optional cleanup before commit: decide whether to keep the Route-D appendix
    in the main manuscript or move it to a companion note if the paper needs to
    be shorter.
  - Do not expand Route D further until a concrete global compactification or a
    modular/flavor audit is supplied.

## 2026-06-12 Taipei Route-A external-review polish pass

status:
  Accepted the low-risk 2026-06-11/12 external-review suggestions and applied
  them as a manuscript polish pass.  This pass strengthens notation hygiene,
  theorem cross-references, and claim-boundary wording without changing the
  Route-A theorem core.

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `roadmap.md`

content:
  - Renamed the Figure 2 local family-curve coordinate from `\zeta` to `\xi`,
    avoiding conflict with the Majorana contact coefficient `\zeta`.
  - Added a conditional tangent-bundle remark:
    `T_{\CP^1} \simeq \mathcal O(2)` and
    `H^0(\CP^1,T_{\CP^1}) \simeq \mathfrak{sl}_2(\mathbb C)`, while
    explicitly retaining `C=\CP^1` and `L_R\simeq\mathcal O(2)` as branch
    inputs.
  - Labeled the transvectant-contact lemma and replaced the stale
    `Lemma 4.1` Route-B cross-reference with `Lemma~\ref{lem:ktr-contact}`.
  - Added an `SL(2)` covariance caveat: the family-geometry language is
    spurionic/coordinate covariance, not an exact fundamental global symmetry.
  - Updated the minimal reproducibility manifest to name the exact Route-B
    algebraic verification output:
    `output/hidden_zeta_origin/routeB_hidden_zeta_verification.json`.
  - Added float-placement control around Figure 3 so the Veronese/contact
    figure no longer interrupts the `K_{\rm tr}` uniqueness lemma.

verified:
  - Rebuilt `paper/gut_framework.pdf` with `pdflatex -interaction=nonstopmode`.
  - Final LaTeX log has no `LaTeX Error`, no undefined references, and no
    overfull boxes; remaining warnings are a benign `nameref` warning and two
    underfull-box notices.
  - Rendered pages 7--10 of the rebuilt PDF with `pdftoppm` and visually
    spot-checked the tangent-bundle remark, Figure 3 placement, the
    `K_{\rm tr}` lemma, and the new `SL(2)` caveat.
  - Text search found no remaining stale `Lemma 4.1` reference and no remaining
    Figure 2 `\zeta` coordinate labels.

boundary:
  This polish does not promote Route B or Route D into the theorem core and
  does not add full flavor, proton-decay, threshold, or global string
  compactification claims.  It only sharpens the Route-A manuscript and its
  optional-extension caveats.

next:
  - Optional final rhetoric pass: decide whether to rename Proposition III.1
    as an "Observation" or "Standard minimality lemma" if an even softer
    comparison with `SU(5)`, Pati-Salam, and `E_6` is desired.
  - The next substantive scientific milestone remains a minimal benchmark-card
    or companion-audit package, not another expansion of Route D without new
    global compactification data.

## 2026-06-12 Taipei P4 theory-stitch polish pass

status:
  Accepted the follow-up external-review suggestions that were low-risk and
  compatible with the Route-A/optional-extension boundary.  Implemented them
  as short remarks and cross-references rather than as new theorem-core claims.

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `roadmap.md`

content:
  - Added Route-D visibility in the abstract, Route-A scope, strategy table,
    and conclusion while keeping it explicitly optional and local.
  - Extended the tangent-bundle reading with:
      `\xi\partial_\xi` vanishing at `0` and `\infty`, so the two marked
      points can be viewed as a Cartan choice on the rational curve;
      and the genus cap
      `h^0(\Sigma_g,T_{\Sigma_g}) = 3,1,0` for `g=0,1,>=2`.
  - Added a `K_{\rm tr}` Killing-form remark:
      using `V\simeq H^0(\CP^1,T_{\CP^1})\simeq \mathfrak{sl}_2(\mathbb C)`,
      the invariant contact line is the Killing-form line up to basis, sign,
      and normalization.
  - Added cross-references from the `SL(2)` covariance caveat, hidden-spurion
    option, and `R`-selection-rule status to the optional Route-D appendix.
  - Strengthened the `P_{\nu^c}` projector caveat with an optional
    `\overline{126}_H`/Pati-Salam source-sector interpretation, explicitly not
    a completed UV model.
  - Added a printed-precision caveat:
      long decimal values are reproducibility anchors, not ten-digit physical
      predictions; only a few significant figures should be treated as
      physically meaningful before concrete UV replay.
  - Reframed the `Z_{178}` phase observation as a Diophantine diagnostic,
    noting that tighter phase windows force higher-denominator approximants
    such as the continued-fraction convergents `70/733` and `87/911`.

verified:
  - Rebuilt `paper/gut_framework.pdf` twice with
    `pdflatex -interaction=nonstopmode` after adding the new appendix label and
    cross-references.
  - Final LaTeX log has no `LaTeX Error`, no undefined references, no rerun
    request, and no overfull boxes; remaining output is a benign `nameref`
    warning plus three underfull-box notices.
  - Rendered pages 7--11, 14--16, and 23--25 with `pdftoppm`.
  - Visually spot-checked the new genus cap, Killing-form remark, Route-B
    precision/Diophantine caveats, and Route-D appendix opening.

boundary:
  This pass does not turn Route D into a string-derived proof, does not make
  `Z_{178}` a phase prediction, does not promote `SL(2)` to an exact global
  symmetry, and does not claim full source-sector, flavor, proton-decay,
  threshold, or global compactification closure.

next:
  - If another polish pass is needed, keep it rhetorical only: e.g. soften
    Proposition III.1 to an Observation/standard-minimality statement.
  - Do not add more UV narrative until the deferred companion audits or a
    concrete compactification/source-sector construction exists.

## 2026-06-13 Taipei Audit 0 convention-card launch

status:
  Started the deferred companion-audit package with an explicit Audit 0
  convention/invariant card.  This is the common data layer for later flavor,
  source-sector, threshold, and proton-decay audits; it is not itself a
  phenomenology closure.

files changed:
  - `code/audit0_conventions_card.py`
  - `output/audit0/invariant_card.json`
  - `output/audit0/invariant_card.md`
  - `roadmap.md`

content:
  - Added a reproducible builder for
    `output/audit0/invariant_card.json`, with a stable digest that excludes
    timestamp-only metadata.
  - Recorded the deferred-audit dependency graph:
    `0 -> (1 || 4a) -> 3 -> 2`, with `4b` as an optional parallel
    Route-D/string-geometry track.
  - Fixed the convention anchors for follow-up audits:
      `K_{\rm tr}` matrix, inverse convention, D5 half-spin counts,
      hypercharge trace normalization, `\zeta`, `\sqrt{\zeta}`, contact
      fraction, Veronese-plus-contact residual, and local binary-quartic
      invariants `(I,J)` for the Veronese Majorana component.
  - Added the canonical `\delta Z_N` replay protocol:
      `\delta Z_N \sim |\lambda|^2/(16\pi^2)\log(M_*/M_X)`,
      `Y_{\nu D}\to Y_{\nu D}(I-\delta Z_N/2)`, and
      `M_R\to M_R-\frac12(\delta Z_N^T M_R+M_R\delta Z_N)`.
  - Recorded the precision policy: long decimals are reproducibility anchors,
    while physical claims should stay at a few significant figures until a
    concrete UV/source-sector replay justifies more.
  - Preserved the `Z_{178}` item as a Diophantine side diagnostic only, with
    selected continued-fraction approximants `17/178`, `70/733`, `87/911`,
    and `157/1644`.

verified:
  - Ran `python3 code/audit0_conventions_card.py`.
  - Parsed `output/audit0/invariant_card.json` with `python3 -m json.tool`.
  - Re-ran the builder and confirmed the stable card digest stayed
    `a68f7c93e3eca0b63c95d7f7ac8a281fc58c429040fc98f1eca1846efb1d18bc`.
  - Confirmed all seven source artifacts in the Audit 0 manifest are present.

boundary:
  Audit 0 does not claim a full CKM/PMNS fit, a `d=5` proton lifetime bound,
  threshold closure, source-sector UV completion, global F-theory
  compactification, or a ten-digit physical prediction of `\zeta`.

next:
  - Audit 1: build the final target-table and convention layer for the full
    flavor/seesaw fit.
  - Audit 4a: in parallel, decide the field-theory source-sector/heavy-spectrum
    schema needed before any paper-grade threshold audit.
  - Audit 3 must wait for an Audit 4a spectrum; Audit 2 must wait for flavor
    rotations, source spectrum, and threshold-fixed scales.

## 2026-06-13 Taipei Audit 1 / Audit 4a parallel scaffolds

status:
  Opened the two parallel post-Audit-0 workstreams as executable convention
  cards.  Audit 1 fixes the flavor/seesaw target-table and fit-output contract;
  Audit 4a fixes the source-sector/heavy-spectrum schema required before
  threshold and proton-decay audits can be final.  Neither card is a completed
  numerical fit or UV model.

files changed:
  - `code/audit1_flavor_target_conventions.py`
  - `output/audit1/target_table_conventions.json`
  - `output/audit1/target_table_conventions.md`
  - `code/audit4a_source_spectrum_schema.py`
  - `output/audit4a/source_spectrum_schema.json`
  - `output/audit4a/source_spectrum_schema.md`
  - `roadmap.md`

Audit 1 content:
  - Recorded the 19-observable fit contract:
      6 quark Yukawas, 3 charged-lepton Yukawas, 4 CKM quantities, and
      6 neutrino/PMNS quantities.
  - Marked all publication target values as `REQUIRES_PUBLICATION_REFRESH`.
    The local `no_web_input_convention_ledger` values are retained only as
    reproducibility anchors.
  - Recorded pure predictions that must not be fit targets:
      lightest neutrino mass, two Majorana phases, `m_{\beta\beta}`, and the
      heavy-neutrino spectrum.
  - Carried forward the CP1/O(2) family basis, PMNS convention, charged-lepton
    rotation convention, local seesaw checks, and `\delta Z_N` replay protocol.
  - Fixed downstream exports needed by Audit 2:
      physical flavor rotations, physical Yukawa eigenvalues, and triplet
      flavor tensors in the physical basis.

Audit 4a content:
  - Selected the constrained 54/210 field-theory source-sector interface as the
    near-term default track, while retaining a CMSGUT-like
    `210+\overline{126}+10` spectrum import as a fallback and Route D as an
    optional parallel 4b geometry track.
  - Defined the required heavy-spectrum schema fields:
      `state_id`, sector, Spin(10)/Pati-Salam/SM representation, multiplicity,
      mass, mass expression, one-loop threshold beta vector, `d=5` role,
      source artifact, and status.
  - Imported local evidence from constrained 54/210, combined conormal,
    drive-sector, completed-120 partner, and no-web RGE artifacts.
  - Recorded acceptance gates:
      correct vacuum little group, no unpaired SM-charged exotics,
      pseudo-Goldstone control, Landau control, threshold export, proton export,
      and a post-`B-L` source for `P_{\nu^c}`.

verified:
  - Ran `python3 code/audit1_flavor_target_conventions.py`.
  - Parsed `output/audit1/target_table_conventions.json` with
    `python3 -m json.tool`.
  - Re-ran the Audit 1 builder and confirmed stable digest
    `2016f2bc8a353261bd29c57109bf10df225709209226cdffbb66ef63946a0676`.
  - Ran `python3 code/audit4a_source_spectrum_schema.py`.
  - Parsed `output/audit4a/source_spectrum_schema.json` with
    `python3 -m json.tool`.
  - Re-ran the Audit 4a builder and confirmed stable digest
    `be735ff9f65a62f53a7cd1cbf504b4113d0f65dcaec553a4f6bb55e410471fbc`.

boundary:
  Audit 1 does not claim current PDG/nuFIT freshness, a global CKM/PMNS fit,
  posterior uncertainty, proton safety, or threshold closure.  Audit 4a does
  not claim a complete Spin(10) source-sector UV action, a full heavy spectrum,
  threshold closure, `d=5` proton safety, or a global F-theory compactification.

next:
  - Audit 1a: refresh or explicitly freeze the publication target table with
    cited quark/lepton/neutrino inputs and uncertainties.
  - Audit 4a.1: instantiate the first non-placeholder
    `heavy_spectrum.json` candidate for the constrained 54/210 track.
  - Only after Audit 4a.1 exists should Audit 3 compute threshold/unification
    bands.  Audit 2 remains blocked until Audit 1 exports physical flavor
    rotations and Audit 4a exports triplet inverse data.

## 2026-06-13 Taipei TeX sync for Audit 0/1/4a scaffolds

status:
  Synchronized the Route-A manuscript with the new deferred-audit convention
  cards.  The update is intentionally small: it makes the generated cards
  visible in the reproducibility/deferred-calculation surface without promoting
  them to theorem-core results or completed phenomenology.

files changed:
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `roadmap.md`

content:
  - Added Audit 0 to the minimal reproducibility manifest:
    `code/audit0_conventions_card.py` and `output/audit0/invariant_card.*`.
  - Added Audit 1 and Audit 4a scaffolds to the same manifest:
    `code/audit1_flavor_target_conventions.py`,
    `code/audit4a_source_spectrum_schema.py`, and local outputs under
    `output/audit1/` and `output/audit4a/`.
  - Clarified that Audit 0/1/4a files are convention/schema cards for future
    work, not phenomenology results.
  - Added the companion-audit dependency graph to the Deferred Calculations
    section:
      `0 -> (1 || 4a) -> 3 -> 2`, with `4b` optional.
  - Explicitly stated the current blockers:
      Audit 3 is blocked until a source spectrum exists; Audit 2 is blocked
      until Audit 1 exports physical flavor rotations and Audit 4a exports
      triplet inverse data.

verified:
  - Rebuilt `paper/gut_framework.pdf` with
    `pdflatex -interaction=nonstopmode`.
  - Final LaTeX log has no `LaTeX Error`, no undefined references, no rerun
    request, and no overfull boxes; remaining messages are the existing benign
    `nameref` warning and three underfull-box notices.
  - Rendered pages 19--20 with `pdftoppm` and visually checked the updated
    manifest/deferred-calculation text.

boundary:
  This pass does not add target-table freshness, a global flavor fit, a source
  UV model, threshold closure, proton safety, or any new Route-B/Route-D
  theorem claim.

next:
  - Continue with Audit 1a target refresh/freeze or Audit 4a.1
    `heavy_spectrum.json`, not additional manuscript narrative.

## 2026-06-13 Taipei reviewer triage and Audit 0.5 phase-transfer test

status:
  Accepted the latest reviewer triage as the working execution order.  The
  manuscript side is now essentially closed except for small typo/boundary
  fixes; progress should move to companion-audit artifacts.  Also implemented
  the cheap Audit 0.5 phase-transfer diagnostic.

files changed:
  - `code/audit05_phase_transfer_test.py`
  - `code/audit1_flavor_target_conventions.py`
  - `code/audit1b_covariant_rank_contract.py`
  - `output/audit05/phase_transfer_test.json`
  - `output/audit05/phase_transfer_test.md`
  - `output/audit1/target_table_conventions.json`
  - `output/audit1/target_table_conventions.md`
  - `output/audit1b/covariant_rank_contract.json`
  - `output/audit1b/covariant_rank_contract.md`
  - `paper/gut_framework.tex`
  - `paper/gut_framework.pdf`
  - `roadmap.md`

paper-side triage:
  - Checked the Appendix-B local `E_6` branching in `paper/gut_framework.tex`.
    The source already has
    `\overline{\mathbf{16}}_{+3}` in
    `\mathbf{78}=\mathbf{45}_0\oplus\mathbf{1}_0\oplus
    \mathbf{16}_{-3}\oplus\overline{\mathbf{16}}_{+3}`.  No TeX correction
    was needed; the earlier concern appears to be PDF/text-extraction related.
  - Added Audit 0.5 to the minimal reproducibility manifest as an optional
    phase-transfer diagnostic, explicitly not a phenomenology result.

Audit 0.5 content:
  - Added `code/audit05_phase_transfer_test.py`.
  - Compared `arg(\zeta)` against the finite visible-spurion phase table:
      `arg I`, `2 arg I`, `arg J`, and `arg I + arg J`,
      where `(I,J)` are the Audit-0 binary-quartic invariants of the Veronese
      Majorana component.
  - The distance rule is now explicit: real single-coefficient monomials are
    measured modulo `pi`, while the `2 arg I` row is measured modulo `2 pi`
    when interpreted as `lambda=cI`, `\zeta=lambda^2` with `c^2>0`.
  - Used the Audit-0 phase windows:
      loose `5.424119231661329e-05` rad and tight
      `1.799256517286863e-06` rad.
  - Result: no loose or tight hit.  The closest candidate is `arg I` with
      absolute phase error `5.372532875265e-01` rad.
  - The JSON now embeds the full `I,J,\zeta` numerical data, scheme labels,
    quartic invariant convention, phase-distance definitions, and the
    coefficient-normalization caveat.  `output/audit05/` is now part of the
    tracked reproducibility surface.
  - Solved the diagnostic two-real-coefficient system
      `\zeta=c1 I+c2 J`:
      `c1=1.037751489216e+01`, `c2=-2.163199491664e+02`,
      residual `1.387778780781e-17`, naturalness index
      `1.646438908603`, cancellation index `2.585476554589`.
      This is a priced fit, not a phase prediction.  The `O(1)` cancellation
      index is mild: it does not exclude the two-coefficient class as a
      possibility, but it confirms that the class is unconstrained rather than
      predictive.
  - Interpretation: the zero-parameter and single-real-parameter visible
    spurion phase-transfer table is falsified for the current local benchmark.
    This supports treating `arg(\zeta)` as an independent hidden CP phase at
    lowest order, while leaving continuous axion/radial hidden phases,
    instanton-prefactor dependence, and explicitly priced multi-spurion fits
    alive.

Audit 1a contract update:
  - Updated `code/audit1_flavor_target_conventions.py` so every future flavor
    fit must state both `target_table_version` and
    `zeta_role in {fixed_benchmark, free_parameter}`.
  - Added a dual target-table policy:
      `target_table_v1_regression` is the frozen local regression anchor with
      `zeta_role=fixed_benchmark`;
      `target_table_v2_publication` requires refreshed PDG/nuFIT-like source
      labels and uses `zeta_role=free_parameter`.
  - Added the phase policy inherited from Audit 0.5:
      do not lock `arg(\zeta)` at tree level to CKM/PMNS phases or to the
      visible invariant phases `{arg I, 2arg I, arg J, arg I+arg J}`.

Audit 1b rank-contract correction:
  - Added `code/audit1b_covariant_rank_contract.py` and tracked
    `output/audit1b/covariant_rank_contract.*`.
  - The contract checks the shared-spurion Veronese-sector map
      `T_a = alpha_a Phi + beta_a H(Phi)`
    in the binary-quartic convention
      `a x^4 + 4 b x^3 y + 6 c x^2 y^2 + 4 d x y^3 + e y^4`.
  - Numerical complex-Jacobian ranks at generic points verify
      `rank = 2k + 3`, `fiber = 2C`, and
      `constraints = 3(k-1)C = 6(k-1)R`
    for `k=1,...,5`.
  - Consequence: the original literature `(h,f)` two-tensor projection idea is
    hollow when the family basis is unknown, because `k=2` gives only `6R`
    visible constraints while scanning a full `U(3)` costs `9R`.
  - Correct 1b design: use internal companion tensors whose basis is fixed by
    the `K_tr` contact direction up to residual `O(3)`.  With `k=3` aligned
    tensors the net test has `9R` constraints; with `k=4`, `15R`.
  - Future 1b projection must report residuals tensor-by-tensor; a pooled
    residual can hide whether each added tensor contributes the expected
    `6R` constraints.

Audit 4a.1 stage-1 technical package:
  - Use Pati-Salam block language rather than raw SO(10) tensor components.
  - First branch remains CMSGUT-like
      `210\oplus126\oplus\overline{126}\oplus10`.
  - Stage 1 should implement the five SM-singlet vevs:
      `p,a,omega` in `210` Pati-Salam blocks
      `(1,1,1),(15,1,1),(15,1,3)`, plus
      `sigma` in `(\overline{10},1,3)` for `126_H` and
      `bar_sigma` in `(10,1,3)` for `\overline{126}_H`.
  - Acceptance is not a custom smoke test: reproduce the literature special
    points where the vacuum cubic has enhanced-symmetry limits such as SU(5),
    flipped SU(5), and the source-named `G_LR` limit.  Do not claim a full
    Pati-Salam point unless a primary-source convention map explicitly supplies
    one.  Record all sign/normalization differences against BMSV/Aulakh-style
    tables in a conventions-diff file.

verified:
  - Ran `python3 code/audit05_phase_transfer_test.py`.
  - Parsed `output/audit05/phase_transfer_test.json` with
    `python3 -m json.tool`.
  - Audit 0.5 digest:
    `cb8f3b3dbec52185b7facffcfa4cd1567fc3a40c983bbf74fe62fe1f8cf97506`.
  - Ran `python3 code/audit1_flavor_target_conventions.py`.
  - Audit 1 target-table convention digest:
    `fa582e4c56abcc5f04e167fd28cac75f684d9d5417aab1315d5284b4a7fd19f9`.
  - Ran `python3 code/audit1b_covariant_rank_contract.py`.
  - Audit 1b covariant-rank contract digest:
    `1bd7d80dd8cd4896bbfa51960c6d3301d09acf581226726e58ab7786bac3154b`.
  - Rebuilt `paper/gut_framework.pdf` with
    `pdflatex -interaction=nonstopmode`.
  - Final LaTeX log has no `LaTeX Error`, no undefined references, no rerun
    request, and no overfull boxes; remaining messages are the existing benign
    `nameref` warning and three underfull-box notices.
  - Rendered page 19 with `pdftoppm` and visually checked the manifest update.

adopted execution order:
  1. Audit 1a is a short decision layer:
       keep `target_table_v1` frozen as the regression table that reproduces
       the current benchmark, and create `target_table_v2` as the publication
       target table with explicit source/version labels.
  2. Audit 1a must add two mandatory fields:
       `target_table_version` and
       `zeta_role in {fixed_benchmark, free_parameter}`.  The publication fit
       must not silently freeze a `\zeta` value that was reverse-engineered
       from a previous PMNS target.
  3. Audit 1a should decide now:
       target scale/scheme, light-quark theory-error floor, NO/IO and
       `\Delta m^2_{3\ell}` convention, and whether cosmological
       `\Sigma m_\nu` is included as a prior or reported in a parallel
       no-cosmology run.  `m_{\beta\beta}` remains an output, not a target.
  4. Audit 4a.1 is the critical path:
       instantiate the first non-placeholder `heavy_spectrum.json`.  The
       preferred first branch is a CMSGUT-like
       `210\oplus126\oplus\overline{126}\oplus10` chain because it has known
       literature spectra, a finite one-complex-parameter vacuum branch, a
       natural `\overline{126}` source for `P_{\nu^c}`, and known perturbativity
       stress points that Audit 3 can quantify.
  5. Audit 4a.1 schema must store symbolic masses as functions of couplings and
       vacuum branch, not only one numerical spectrum.  It must also store
       `goldstone_count == 33`, doublet/triplet mass matrices, and the relevant
       triplet inverse-propagator block for Audit 2.
  6. Audit 1b is a fail-fast side test only in the corrected internal form:
       do not treat a literature `(h,f)` two-tensor projection with unknown
       `U(3)` orientation as a pass/fail result.  Use at least three aligned
       internal companion tensors after `K_tr` fixes the family basis up to
       residual `O(3)`.
  7. Add a later `verify_all.py` entry point that reruns the local verify/scaffold
       scripts and checks digests.  Also record an explicit RGE-tool decision:
       external package convenience versus self-contained reproducibility.

boundary:
  Audit 0.5 is not a derivation of `\zeta`.  The new priority list does not
  claim updated PDG/nuFIT targets, a full flavor posterior, a full CMSGUT
  spectrum, threshold closure, proton safety, or a global string compactification.

next:
  - Main critical path: begin Audit 4a.1 with a symbolic CMSGUT-spectrum schema
    and a Pati-Salam conventions-diff/literature-special-point stage-1
    validator; do not run Audit 3 or Audit 2 until that spectrum exports real
    masses and triplet inverse data.
  - Cheap side path: implement the corrected Audit 1b internal projection
    residuals for the available companion tensors; published minimal-SO(10)
    matrices may be used only as warm-start material unless their family basis
    is fixed relative to `K_tr`.

## 2026-06-13 Taipei Audit 4a.1 CMSGUT vacuum-branch validator

implemented:
  - Added `code/audit4a1_cmsgut_vacuum_branches.py`.
  - Generated `output/audit4a1/vacuum_branches.json`,
    `output/audit4a1/vacuum_branch_report.md`, and
    `output/audit4a1/conventions_diff.md`.
  - Added `output/audit4a1/` to the lean reproducibility output whitelist.
  - Updated the TeX reproducibility manifest and deferred-audit boundary to
    include Audit 4a.1.

Audit 4a.1 content:
  - CMSGUT-like first branch:
      `210\oplus126\oplus\overline{126}\oplus10`.
  - Uses Pati-Salam block language, not raw SO(10) tensor components.
  - Registers the five SM-singlet vevs:
      `p` in `(1,1,1)`,
      `a` in `(15,1,1)`,
      `omega` in `(15,1,3)`,
      `sigma` in `(\overline{10},1,3)` for `126_H`,
      `bar_sigma` in `(10,1,3)` for `\overline{126}_H`.
  - Records the stage-1 D-flatness convention:
      `|sigma| = |bar_sigma|`,
      with `sigma = bar_sigma` allowed after gauge/source phase fixing.
  - Fixes the Aulakh-Girdhar 2005 vacuum convention:
      `x=-lambda*omega/m`,
      `xi=lambda*M/(eta*m)`,
      `8*x^3 - 15*x^2 + 14*x - 3 = -xi*(1-x)^2`.
  - Cross-checks the cubic against ABMSV 2004 after the noted
    `omega`-sign convention change.
  - Validates the source-named special points:
      `SU5_x_half`: `x=1/2`, `xi=-5`;
      `SU5_x_minus_one`: `x=-1`, `xi=10`;
      `flipped_SU5_x_third`: `x=1/3`, `xi=-2/3`;
      `GLR_x_zero`: `x=0`, `xi=3`.
  - Explicitly does not claim a full Pati-Salam special point: the primary
    source labels `xi=3` as `G_LR`, not full
    `SU(4)_C x SU(2)_L x SU(2)_R`.

verified:
  - Ran `python3 code/audit4a1_cmsgut_vacuum_branches.py`.
  - Parsed `output/audit4a1/vacuum_branches.json` with
    `python3 -m json.tool`.
  - Audit 4a.1 digest:
    `8aaa5979c5dc0832ee7edecfd7531ded34a0dadd9c6118406487502880a240ff`.

boundary:
  Audit 4a.1 is now a stage-1 vacuum-cubic and source-named special-point
  validator.  It does not claim an F/D-flat solution, full Pati-Salam special
  point, Goldstone count, complete heavy spectrum, doublet-triplet fine tuning,
  colored-triplet inverse block, threshold closure, or proton safety.

next:
  - Proceed to symbolic mass matrices in the same convention.
  - Add the Goldstone-count check `33`.
  - Export the doublet/triplet mass matrices and the colored-triplet inverse
    block needed by Audit 2.

## 2026-06-14 Taipei Audit 4a.1 CMSGUT mass-export stage-2 schema

implemented:
  - Added `code/audit4a1_cmsgut_mass_export.py`.
  - Generated `output/audit4a1/mass_export_schema.json` and
    `output/audit4a1/mass_export_schema.md`.
  - The new artifact inherits the Audit 4a.1 Aulakh-Girdhar vacuum convention
    from `output/audit4a1/vacuum_branches.json`.
  - Added the script and output to the TeX reproducibility manifest and
    updated the deferred-audit boundary.

Goldstone gate:
  - Generic CMSGUT branch target:
      `Spin(10) -> SU(3)_C x SU(2)_L x U(1)_Y`.
  - Dimension count:
      `dim Spin(10)=45`,
      `dim G_SM=8+3+1=12`,
      broken/eaten generator count `45-12=33`.
  - Sector decomposition exported:
      `SU4C_over_SU3C_U1BL_offdiagonal`: `6`,
      `SU2R_charged`: `2`,
      `orthogonal_U1R_BL`: `1`,
      `PS_broken_bidoublet`: `24`.
  - Sector sum:
      `6+2+1+24=33`.

mass-block schema:
  - Exported a `4x4` doublet mass-matrix placeholder.
  - Exported a `5x5` triplet mass-matrix placeholder.
  - Exported a `5x5` triplet inverse-block placeholder required by Audit 2.
  - All matrix entries are explicitly marked
    `schema_placeholder_pending_literature_import` or blocked until imported
    and inverted.  No Aulakh-Girdhar/BMSV mass entries are claimed yet.

verified:
  - Ran `python3 code/audit4a1_cmsgut_mass_export.py`.
  - Parsed `output/audit4a1/mass_export_schema.json` with
    `python3 -m json.tool`.
  - Audit 4a.1 mass-export digest:
    `94f14ed3cb2eac9cfa582a59dd938e9aeca9b1d2d728f453294e9faa4e4ebea1`.
  - Stage gates now pass for:
      `goldstone_count_33_exported`,
      `symbolic_mass_matrix_schema_exported`,
      `doublet_mass_matrix_schema_exported`,
      `triplet_mass_matrix_schema_exported`,
      `triplet_inverse_block_schema_exported`.

boundary:
  Audit 4a.1 stage 2 proves only the group-theoretic eaten-generator count and
  fixes the mass-block export schema.  It does not claim scalar-Hessian
  Goldstone eigenvectors, Aulakh-Girdhar/BMSV mass-matrix entries, doublet
  fine tuning, triplet inverse-propagator entries, non-placeholder
  `heavy_spectrum.json`, threshold closure, or proton safety.

next:
  - Import the literature doublet/triplet mass-matrix entries in the inherited
    Aulakh-Girdhar convention.
  - Verify scalar/chiral Goldstone directions against the mass matrices, not
    only by generator-dimension counting.
  - Invert the triplet mass block and export the entries needed by Audit 2.
  - Decompose all heavy states into SM beta-vector rows for Audit 3.

## 2026-06-14 Taipei Audit 4a.1 CMSGUT literature mass-matrix import

implemented:
  - Added `code/audit4a1_cmsgut_literature_mass_import.py`.
  - Generated `output/audit4a1/literature_mass_matrices.json` and
    `output/audit4a1/literature_mass_matrices.md`.
  - Transcribed the Aulakh-Girdhar Appendix I electroweak doublet matrix
    `H_doublet_4x4` from source lines `2601-2624`.
  - Transcribed the Aulakh-Girdhar Appendix I proton-decay triplet matrix
    `T_triplet_5x5` from source lines `2629-2648`.
  - Transcribed all Aulakh-Girdhar Appendix I mixed chiral/gauge matrices:
      `G_mixed_neutral_6x6` from source lines `2654-2669`;
      `E_mixed_4x4` from source lines `2671-2685`;
      `F_mixed_3x3` from source lines `2688-2699`;
      `J_mixed_4x4` from source lines `2701-2714`;
      `X_mixed_3x3` from source lines `2718-2731`.
  - Recorded the local BMSV note as a qualitative cross-reference only: the
    workspace copy discusses triplet mixings/proton decay but does not provide
    a second doublet/triplet matrix-entry table.
  - Added a hand-audit-ready adjugate/cofactor contract for the symbolic
    triplet inverse:
      `S_i^j = (-1)^(i+j) det(T with row j and column i removed)/det(T)`.

numeric gates:
  - Mixed chiral/gauge Goldstone smoke gates on F-flat sample `x=0.1`:
      `G_mixed_neutral_6x6`: null ratio `5.459949185844699e-33`,
      full determinant `19.126896386195`, pass;
      `E_mixed_4x4`: null ratio `7.950733724378489e-17`,
      full determinant `-9.664268911298`, pass;
      `F_mixed_3x3`: null ratio `0.0`,
      full determinant `0.85034843469`, pass;
      `J_mixed_4x4`: null ratio `2.0651915121288813e-17`,
      full determinant `-4.848831190909`, pass;
      `X_mixed_3x3`: null ratio `1.8687473874522437e-17`,
      full determinant `-3.541563628851`, pass.
  - Triplet inverse smoke gate:
      full `5x5` triplet inverse residual norm `2.242837501662494e-15`;
      condition number `40.37`;
      pass.
  - Audit-2-required numeric inverse entries exported for the smoke sample:
      `S_1^1`, `S_1^2`, `S_2^1`, `S_2^2`, `S_1^4`, `S_2^4`.

verified:
  - Ran `python3 code/audit4a1_cmsgut_literature_mass_import.py`.
  - Parsed `output/audit4a1/literature_mass_matrices.json` with
    `python3 -m json.tool`.
  - Audit 4a.1 literature-import digest:
    `8c5af27aeb06d7d094c8f7d1d22d9032c11bfe1bca8e0b2bbe41cfea90d5e2f2`.

boundary:
  This is the first source-anchored mass-matrix import and numeric smoke gate.
  It does not yet export a scalar-Hessian Goldstone check, an expanded
  symbolic rational triplet inverse, a non-placeholder `heavy_spectrum.json`,
  threshold closure, or proton safety.

next:
  - Expand the adjugate/cofactor contract into CAS-backed or hand-audited
    symbolic inverse entries for the `5x5` triplet matrix.  Completed by the
    2026-06-15 symbolic inverse ledger below.
  - Export scalar Hessian Goldstone directions and the non-placeholder heavy
    spectrum.
  - Feed the symbolic triplet inverse into Audit 2 Wilson-tensor construction.

## 2026-06-15 Taipei Audit 4a.1 triplet symbolic inverse ledger

implemented:
  - Added `code/audit4a1_triplet_symbolic_inverse.py`.
  - Generated `output/audit4a1/triplet_symbolic_inverse.json` and
    `output/audit4a1/triplet_symbolic_inverse.md`.
  - Promoted the previous adjugate/cofactor contract
      `S_i^j = (-1)^(i+j) det(T with row j and column i removed)/det(T)`
    into explicit hand-audited Leibniz expansions.
  - Exported the Audit-2-required source-basis inverse entries:
      `S_1^1`, `S_1^2`, `S_2^1`, `S_2^2`, `S_1^4`, `S_2^4`.

symbolic content:
  - `det(T)` is exported as the full `5! = 120` signed product terms.
  - Each required cofactor minor is exported as `4! = 24` signed product
    terms, with the removed row/column and retained minor matrix recorded.
  - The formulas are exact unexpanded rational expressions in the
    source-anchored `T_ij` entries, not CAS-simplified polynomials.

numeric gate:
  - Reused the generic F-flat sample `x=0.1` from the literature-import card.
  - Determinant expansion versus `numpy.linalg.det(T)` absolute error:
      `7.994039446406413e-15`.
  - Maximum error between the cofactor formulae and `numpy.linalg.inv(T)` for
    the six required entries:
      `1.0103182026100664e-15`.
  - Gate pass: `true`.

verified:
  - Ran `python3 code/audit4a1_triplet_symbolic_inverse.py`.
  - Parsed `output/audit4a1/triplet_symbolic_inverse.json` with
    `python3 -m json.tool`.
  - Audit 4a.1 symbolic inverse digest:
    `177df81d1f6a9fed2cb284aed989f28401261831fdba0d97f9e2d77252bd6801`.

boundary:
  This closes the source-basis symbolic triplet inverse blocker for Audit 2.
  It does not yet construct physical flavor rotations, Wilson tensors,
  scalar-Hessian Goldstone eigenvectors, a non-placeholder
  `heavy_spectrum.json`, threshold closure, or proton safety.

next:
  - Thread these symbolic `S_i^j` rational entries into the Audit 2
    Wilson-tensor source-basis builder.  Completed by the 2026-06-16 Audit 2
    source-basis contract ledger below.
  - Continue Audit 4a with scalar-Hessian Goldstone directions and the
    non-placeholder heavy spectrum.

## 2026-06-16 Taipei Audit 2 source-basis Wilson contract ledger

implemented:
  - Added `code/audit2_source_basis_wilson_builder.py`.
  - Generated `output/audit2/source_basis_wilson_contract.json` and
    `output/audit2/source_basis_wilson_contract.md`.
  - Consumed `output/audit4a1/triplet_symbolic_inverse.json`.
  - Exported formal source-basis Wilson contracts:
      `C5L_{ab,cd}=sum_{(i,j)} S_i^j (Y_QQ^i)_{ab} (Y_QL^j)_{cd}`;
      `C5R_{ab,cd}=sum_{(i,j)} S_i^j (Y_UE^i)_{ab} (Y_UD^j)_{cd}`.
  - Recorded the inherited source-index convention:
      left/unbarred source columns `i in {1,2}`;
      right/barred source rows `j in {1,2,4}`;
      summed entries `S_1^1`, `S_1^2`, `S_2^1`, `S_2^2`, `S_1^4`, `S_2^4`.

numeric gate:
  - Deterministic random tensor seed: `20260616`.
  - The random tensors only test source-basis algebra; they are not a
    phenomenological flavor point.
  - `C5L` symbolic/direct max absolute error: `0.0`.
  - `C5R` symbolic/direct max absolute error: `0.0`.
  - Max source `S_i^j` entry error inherited from the symbolic inverse card:
      `1.0103182026100664e-15`.
  - Gate pass: `true`.

verified:
  - Ran `python3 code/audit2_source_basis_wilson_builder.py`.
  - Parsed `output/audit2/source_basis_wilson_contract.json` with
    `python3 -m json.tool`.
  - Audit 2 source-basis contract digest:
    `ed7f07bd2fdfdec51982cbfa9461f007cb2f809d8f8e33cf248fb999c83703e1`.

boundary:
  This closes the algebraic handoff from the Audit 4a.1 symbolic triplet
  inverse to an Audit 2 source-basis Wilson contract.  It does not attach
  Audit 1 physical flavor rotations, construct mass-basis Wilson tensors,
  apply SUSY dressing, include lattice matrix elements, compute channel
  widths, or prove proton safety.

next:
  - Attach Audit 1 physical flavor rotations and the triplet Yukawa map.
  - Promote the source-basis `C5L/C5R` tensors to mass-basis Wilson tensors.
  - Continue the separate Audit 4a scalar-Hessian Goldstone and
    non-placeholder heavy-spectrum gates.

# Route-F integration audit

Last updated: 2026-07-13

Route F has been opened as the canonical integration and theory-closure lane:

- workspace: `route_f/`;
- full cross-route review: `route_f/THEORY_AUDIT.md`;
- ordered work packages and gates: `route_f/ROADMAP.md`;
- recent primary-literature matrix: `route_f/LITERATURE_2023_2026.md`;
- diagnostic arithmetic card: `route_f/output/route_f_diagnostics.{json,md}`;
- Route-E cited-evidence existence audit:
  `route_f/output/route_e_evidence_audit.{json,md}`.

The P0 integration blockers are:

1. repair Route E's H3/Cartan selection, because a one-dimensional abelian Lie
   algebra admits a non-degenerate ad-invariant bilinear form even though its
   Killing form vanishes;
2. repair Route B's Majorana-only rule (`X L H_u` is allowed by the displayed
   post-breaking charges) and include tree-level Kahler/full `N-X` matching;
3. recover or rerun the evidence for Route-E lanes declared done
   (DYN-0--DYN-5, DYN-7--DYN-9b and Route-E string-pricing cards
   `RE-SC3/4/5`, whose paths are under `route_d/`); the current audit is a
   29-item dynamics P0 existence subset plus 4 core artifacts, not an
   exhaustive extraction of every path;
4. freeze one non-supersymmetric `Spin(10)` action before further flavor,
   amplitude, or proton-decay claims.

All later Route-A/B/C/D/E work should consult `route_f/ROADMAP.md` first to
avoid repeating toy ledgers or mixing incompatible SUSY/non-SUSY branches.

## Route-E `code_dyn` re-audit

Last updated: 2026-07-13

The 19 Route-E DYN source scripts have now been restored under
`route_E/code_dyn/`.  Route F was re-audited and synchronized:

- all 19 scripts pass static Python compilation;
- a historical-layout replay in `/tmp` ran 16 scripts with `219/219` internal
  checks green;
- DYN-9b-2 remains blocked by the missing Route-E string card `RE-SC3`,
  DYN-9b-3 by the missing 9b-2 ledger, and DYN-8 by `RE-SC3/4/5` plus
  downstream closure (these use historical D3--D5 filenames under `route_d/`,
  distinct from `RD-D3H/RD-D4M/RD-D5P`);
- direct execution from `route_E/code_dyn/` is not a valid DAG because the
  scripts still resolve historical `route_E`, root `route_d`, and root `paper`
  paths from the moved location;
- no generated DYN ledger is present in the workspace, and `route_E/` remains
  untracked, so clean-clone evidence closure is still absent;
- DYN-5's bilinear-as-Yukawa loop, DYN-4a's unresolved pseudo-profile
  interval, unflavored DYN-7/9b-3 at `M_1 ~ 2.4e10 GeV`, and DYN-8's stale
  210-vs-45 branch map prevent promotion of green arithmetic gates to physics
  conclusions.

Canonical records:

- `route_f/CODE_DYN_REAUDIT.md`;
- updated `route_f/THEORY_AUDIT.md`;
- F0-A1--A4 in `route_f/ROADMAP.md`;
- regenerated `route_f/output/route_e_evidence_audit.{json,md}`.

Status: F0-A advanced from `open` to `in-progress`; source recovery is real,
but deployment, generated evidence, scientific validation, and string-card
closure remain open.  Both `route_E/` and `route_f/` are currently untracked,
so these canonical records describe the present worktree and are not yet
available in a clean clone.

## Route-E dynamics execution update

Last updated: 2026-07-14.  This section supersedes the path/profile/status
statements in the 2026-07-13 snapshot immediately above; canonical details are
in `route_f/ROADMAP.md`.

- **Execution substrate completed:** all recovered scripts now use the shared
  canonical `route_E` root resolver; expensive caches are run-local and keyed by source
  plus NumPy version.  `route_E/code_dyn/run_route_e_dynamics.py` implements a
  fail-closed isolated DAG with 19 recovered scripts plus DYN-5V/DYN-7F guards,
  minimal input snapshots, atomic manifests, SHA-256 chain of custody, and
  Git/Python/NumPy/BLAS/SciPy provenance.
- **Isolated replay verified:** DYN-0 -> DYN-4a passes mechanically with
  literal ledger `all_pass=true`.  Combined DYN-5/DYN-7 guard smoke also
  passes mechanically, while the manifest correctly sets
  `physics_promotion_allowed=false`.  The heavy 21-node full replay has not
  been run.
- **DYN-4a repaired and narrowed:** `23/23` gates; connected-local candidate
  `chi2=39.193276` versus benchmark `47.455523`, with root/Hessian/local-stencil
  convergence.  It is a conditional local profile, not a global-basin theorem
  or Bayesian posterior.
- **DYN-5 invalidated, not promoted:** DYN-5V `9/9` establishes
  `delta Z_tree=|zeta|/3=0.0434773011`, full-6x6/Schur matching, absence of a
  cubic loop tensor, and the allowed `X L H_u` operator.  Status remains
  `invalid_pending_rederivation` until an interacting messenger and valid
  selection sector are supplied.
- **DYN-7/9b-3 fail closed:** DYN-7F `7/7` places
  `M1=2.38045e10 GeV` in the tau-resolved regime and repairs the historical
  Davidson--Ibarra double square root (old bound high by `3.91`).  DYN-7 is
  `blocked_missing_branch_thermal_inputs`; DYN-9b-3 also needs upstream
  evidence and flavored kinetics.  Historical unflavored hit fractions are
  diagnostics only.
- **Remaining F0-A blockers:** recover/reimplement `RE-SC3/4/5`, run the full
  DAG from a clean clone, and repair DYN-8's stale 210-vs-45 branch map.  The
  older statement that the DYN main line was closed is withdrawn.

### Post-recovery blocker execution (2026-07-14)

This subsection supersedes the remaining-blocker sentence immediately above.

- Commit `6662dd6` integrated and pushed the Route-E/Route-F evidence set on
  top of the concurrently updated remote `main` without overwriting it.
- RE-SC3/4/5 are present and tracked; the required-card 21-node dry-run has no
  preflight errors.  Their status remains `unpromoted_pricing_only`.
- The exact canonical implementation is `route_E/code_dyn/`; historical root
  DYN paths now delegate to it, eliminating the old-ledger overwrite hazard.
- DYN-9b-2's GUT-normalized hypercharge replay is corrected
  (`y_t(M_X)=0.44116481`), but the lane remains a preliminary fixed-kernel
  scaling study pending a global non-SUSY Spin(10) fit.  The former SO(10)
  lock claim is withdrawn (`h=3f` gives `Y_nu=0`, `Y_u=4f`): actual archival
  suppression is `19.5x/342.2x`, while `9.6x/169.2x` assumes a top-like
  `Y_nu`.  Exact zeta invariance is limited to uniform positive-real scaling;
  complex scaling is phase-covariant.
- DYN-9b-3's SM Davidson--Ibarra ceiling is corrected to
  `2.307794855e-6`.  At `M1=2.38045e10 GeV` it remains blocked on tau-resolved
  kinetics, spectator effects, reheating history, and initial abundance.
- DYN-8 now consumes DYN-5V/DYN-7F, resolves the 210/45 map contradiction,
  exits nonzero on a failed check, and passes `30/30` disclosure checks while
  recording `physics_promotion_allowed=false`.
- The H3 logic blocker is repaired by theorem demotion plus an explicit H3+
  axiom: original invariant-contact H3 proves `N_fam<=3`; `N_fam=3`
  is conditional on a nondegenerate adjoint-trace/Killing contact.  A physical
  origin for H3+ remains open.
- Route-F's independent promotion gate passes `18/18`; it also exposes the
  RE-SC5 toy-window lower edge `M_I~=101 GeV` and blocks RE-SC4's numerical
  selectivity gap until DYN-5 is rederived.

Remaining physics work: construct an interacting/selection-safe messenger,
perform the branch-local global non-SUSY flavor fit, solve two-flavor or
density-matrix kinetics, add RE-SC5 threshold/experimental/proton envelopes,
and execute the expensive full DAG plus clean-clone replay.
