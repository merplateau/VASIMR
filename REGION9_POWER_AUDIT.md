# Region 9 power investigation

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
