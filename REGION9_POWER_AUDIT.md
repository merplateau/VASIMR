# Region 9 power investigation

Update: a compatible cold straight-tube repair and crossed source controls
are now documented in [REGION9_COMPATIBLE_FIX.md](REGION9_COMPATIBLE_FIX.md).
The sections below retain the earlier diagnostic evidence and chronology.

User-requested branch `fix-gonglv-bu-shouheng`, based on unified main
3f9c8d686ea772a2a78cae38a61eaf550dfbda9b. Worktree:
`D:/Projects/VASIMR-fix-gonglv-bu-shouheng`.

This branch contains investigation controls, not an accepted production fix.
It does not import archived experimental solvers. Main and all archived
inputs, numerical releases and results remain unchanged.

## Reproduction and controls

Use the historical 61x101 straight-tube frozen background/geometry, 560 kHz,
1 A, type-11 antenna, m=+1, cold Level 0. The old historical selector 5 is
NOT carried over: this investigation deliberately exercises main's legacy
selector 0. Original model-3 input is retained for validation compatibility;
main Level 0 explicitly selects collisional cold model 1. Each solve takes
approximately 8-9 seconds, including launcher overhead.

Build v6.1.2, commit a80f52dfd1936be35cd0e8adac079b569f4158b3,
SHA256 b631bbaf1cd5bb06dd0954a4619fec44584ef3efe761a3f1ba2a60e90ac12066.

`region9AuditVariant` defaults to zero:

- 0: original main equations plus read-only native diagnostic output.
- 1: replace only Region 9 Er divergence row with adjacent vacuum Er equation.
- 2: use original plasma curl-curl template on Region 9 (all components).
- 3: also use that curl-curl template in ordinary vacuum Region 2.

Variant 0 (6.1.2@11) reproduces original release 6.1.1@102 exported full
complex fields, signed deposition and dielectric moments exactly. All
non-vacuum variant backgrounds are identical, as are backgrounds within the
vacuum family. A failed input-only attempt @101 is retained: it selected
model 1 while retaining the model-3 electron-collision switch, so main
rejected it before a field solve. No numerical result is taken from it.

## Closed PEC, plasma present

No axial PML, no outgoing boundary power. Relative defect below is
(P_source-P_species)/max(abs(P_source),abs(P_species)).

| Variant | Case | Source W | Species W | Relative defect |
|---|---|---:|---:|---:|
| original | 6.1.2@21 | 0.19140909 | 0.00904796 | +95.27% |
| Region 9 Er -> vacuum Er | 6.1.2@22 | 0.13322010 | 0.02482227 | +81.37% |
| Region 9 -> curl-curl | 6.1.2@23 | 0.04365245 | 0.01547343 | +64.55% |
| vacuum + interface -> old curl-curl | 6.1.2@24 | 9.70086060 | 23.25957992 | -58.29% |

All linear-system residuals are small (~1e-14 for variants 0-2, ~1e-11
for variant 3). Algebraic convergence does not establish power consistency.
Opening PML does not remove the defect; see audit.json.

## Lossless vacuum counterexample

For a separate copied snapshot, only density block 8 is zeroed. Original
resources are never edited. No PML; PEC outer boundary. The actual dumped
species conductivity is exactly zero, and material work is zero. The same
region classification is retained to isolate the internal numerical split.

| Variant | Case | Average source work W | Material work W |
|---|---|---:|---:|
| original | 6.1.2@31 | +0.00328357685 | 0 |
| Region 9 Er -> vacuum Er | 6.1.2@32 | -0.00287335639 | 0 |
| Region 9 -> curl-curl | 6.1.2@33 | -0.00221851504 | 0 |
| vacuum + interface -> old curl-curl | 6.1.2@34 | -0.37360970790 | 0 |

The source should have zero average work in the lossless closed domain.
The original control has residual 8.05e-15 and max native |E|~1.82 V/m,
so its 3.28-mW defect is not an unconverged iteration or an enormous-field
rounding artifact. Variant 3 additionally produces a large longitudinal
near field and is not accepted as a fix.

## Concrete coefficient mismatch

At m=+1, r=0.05 m, z=0, dr=0.0025 m, dz=0.01 m, no material exists
at the tested node. For a compatible lossless discretization the electric
mass-weighted coupling must satisfy M_i A_ij = conjugate(M_j A_ji).
Directly from dumped original matrices:

- Legacy vacuum template: i*0.000487804878 versus i*0.000500000000;
  relative mismatch 2.4390%.
- Old curl-curl template: -i*0.009756097561 versus -i*0.009750000000;
  relative mismatch 0.0625%.

For example the old curl-curl Er/Etheta entries yield
M_Er A_Er,Etheta = -i*m*r/(r+dr/2)*dz,
whereas conjugate(M_Etheta A_Etheta,Er) = -i*m*(r-dr/2)/r*dz.
They are only asymptotically equal, not exactly power adjoints at finite dr.
This vacuum-interior check is independent of Region 9 and of plasma damping.

## Interpretation and remaining work

The evidence rejects the idea that simply deleting or replacing the Region 9
row fixes the problem. Region 9 strongly affects the result, but adjacent
vacuum/Maxwell stencils also lack a compatible discrete energy structure.
The continuous curl-curl equation is not implicated; its component-wise
legacy realization is not the exact volume-adjoint curl composition used
by a power-compatible scheme.

No candidate above is promoted to a production repair. A repair must use a
consistent discrete curl/adjoint pair, handle the |m|=1 axis/PEC constraints
consistently, and use matching material extraction/volume-adjoint current
injection and J.E work. Verify lossless PEC first, then collisional PEC,
then outgoing flux/PML, then kinetic/device cases and grid refinement.

## Data and reproduction

Controls and build/run logs live at:
`D:/Data/resource/fix-gonglv-bu-shouheng-20261110`.
Native dump includes E, interpolated E, antenna J, B, conductivity, masses,
region map, permittivity, actual assembled COO matrix and RHS in double
precision. The analysis verifies the solve residual, source versus matrix
work, nodal J.E against exported signed species work, complete baseline
field/deposition/moment regression and background invariance.

With Python + NumPy + SciPy:

    python tools/region9_audit/analyze.py --results PATH_TO_RESULTS --output audit
    python tools/region9_audit/analyze.py --vacuum --results PATH_TO_VACUUM_RESULTS --output audit

The two JSON reports are included alongside the analysis script. The reported
vacuum Ampere residual is an additional native finite-difference diagnostic,
not a certified continuum-error estimate or a replacement for grid refinement.

## Exact same-field decomposition (v6.1.3, 2026-11-10)

Commit a14cee2529a35e424de3b4aca8e96e46379ccadb adds only a cold diagnostic:
copy the actual sparse matrix, temporarily assemble ep=I on exactly the same
region map, save A0, and restore matrix, ep, RHS, radius, region map and indices.
No alternative field is solved for the decomposition. Build executable SHA256:
7ab0b709b8eadcecef89b57f2857b0c0a5238c188d6d40440b8c6ad31ef4202e.
New closed-PEC runs 6.1.3@1 and @2 reproduce the entire native double audit
binary of 6.1.2@21 and @31 byte-for-byte. Exported fields, signed deposition,
background and dielectric moments are also exactly equal. Transfer archive
SHA256 c2e986f614c2de5feaef2ae249e43709767a838ffc067d6d710be670340b5068.

Let M be the native electric cylindrical volume weights, e the native field,
A the solved matrix, A0 its same-geometry ep=I counterpart, T the actual field
interpolation, V the plasma-node integration weights, and sigma the summed
species conductivity. Define

    Pgeo = -pi/(omega*mu0) Im[e^H M A0 e]
    Pmat = -pi/(omega*mu0) Im[e^H M (A-A0) e]
    Pspecies = pi Re[(T e)^H V sigma (T e)]

Actual algebraic residual establishes Psource=Pgeo+Pmat to rounding precision.
This is a diagnostic split under these explicit weights, NOT a unique local
heat decomposition or a new conservation law for the legacy stencils.

| Closed-PEC case | Source W | Species W | Pgeo W | Pmat W | Pmat-Pspecies W |
|---|---:|---:|---:|---:|---:|
| Plasma, @1 | 0.191409089770 | 0.009047956439 | 0.184407511260 | 0.007001578511 | -0.002046377928 |
| Lossless vacuum, @2 | 0.003283576851 | 0 | 0.003283576851 | 0 | 0 |

For plasma the entire 0.182361133331-W gap equals
0.184407511260 - 0.002046377928 W. Source vs actual matrix work differs by
4.44e-16 W; relative linear residual is 2.40e-14. Thus tightening the solver
cannot remove this accounting failure. Vacuum has zero conductivity and
PEC has zero physical outgoing flux: its 3.28358 mW is an artificial real-work
defect, not wall absorption, radiation, or reactive energy storage.

Grouping A0 entries by symmetric (unordered) node pairs makes conjugate
partners fall into the same category. In plasma, pairs touching Region 9
contribute +0.191491571200 W; remaining pairs sum -0.007084059940 W.
Their sum is Pgeo. In vacuum, Region-9 pairs contribute +0.003279919508 W,
99.889% of its positive net real-work defect. These coupling contributions
can have either sign; the plasma Region-9 contribution exceeds the final
net defect, so they must not be described as positive heat fractions.

### Concrete code mechanism

In src/fun_fdfd.f90:set_A, Region 1 uses component curl-curl rows, Region 2
uses vector-Helmholtz rows, and Region 9 replaces the radial Maxwell row
with a first-order divergence constraint. The neighboring equations retain
their original second-order Maxwell couplings. This mixed assembly does not
supply a mutually compatible interface flux/work identity. At r=0.035 m,
z=0, coupling from the interface radial row to the next radial field has
A0_ij=+413.3333333, whereas reverse A0_ji=-154838.7096774. Their weighted
values are +0.0003745833333 versus -0.1500000000000. Constraint rows need
not individually be Hermitian; this coefficient example documents the mixed
row construction, while the lossless on-solution nonzero real work is the
actual conservation counterexample. Ordinary vacuum and plasma bulk rows
also have the smaller coupling-adjoint errors documented above. Replacing
only one interface row therefore does not constitute a full repair.

There is a second, smaller inconsistency: the material action M(A-A0)e is
not -i*omega*mu0*T^H*V*sigma*T*e. The reconstructed interpolation T matches
the dumped interpolated field exactly. Applying its explicit volume adjoint
recovers Pspecies to 5e-18 W, but the actual material matrix gives
0.00700158 W rather than 0.00904796 W. Native matrix assembly interpolates
permittivity coefficients and staggered fields with different recipes from
the point-field extraction used by the species power routine. Hence merely
changing the output integration cannot make both operators consistent.
The material-action vector discrepancy is 35.6% on this field (not a global
operator norm, and not a dissipation-error percentage).

This controlled cold case identifies an interface-dominated geometric
failure plus a distinct material work mismatch. Its numerical percentages
must not be transferred to the kinetic VASIMR case. The earlier full-device
same-field audit independently located most of that case's gap in the
vacuum/geometric work budget. A production repair and full-device regression
remain outstanding; no candidate is merged into main or used in the paper.

Reproduce with tools/region9_audit/decompose.py --results PATH
--plasma-baseline PATH_TO_6.1.2@21 --vacuum-baseline PATH_TO_6.1.2@31
--output OUTPUT. Full values are in decomposition.json.
