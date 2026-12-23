# Unified paper code

## Odd azimuthal modes on Windows and Linux (v7.0.0)

Use the compatible PEC cell formulation (solverType=1, region9AuditVariant=7,
region9CellAxisConsistent=1, region9CutCellInterface=0, quanboOpenBoundary=0).
The following entries select a ten-mode online PIC run with both optional
responses enabled. Other geometry, material and time controls are still needed.

```fortran
&ini
    iswitch_antenna_type = 11
    iswitch_RF_magnetic_field = 1
/
&fdfdConfig
    iswitch_specific_mode = 2
    mTruncation = 9
    quanboPhysicsLevel = 3
    quanboLinearSolver = 2
    quanboIonSck2 = 1
/
```

The double strap (11) accepts positive odd cutoffs 1, 3, 5, 7 and 9.
Both signs are included in steps of two. The right and left single straps
(1 and -1) use cutoff 1. Selection 1 still reads m_specific. A loop uses
the axisymmetric path. The magnetic switch and the ion SCK second harmonic
default to zero. SCK requires the Level 3 field-Schur solve. The PIC startup
uses a cold solve until the first adequate background is available.

The antenna current is Fourier decomposed once per field update. PIC uses the
complex sum of the installed fields with each azimuthal phase at each RK stage.
B_rf uses the same time phase, current scaling and gating as E_rf. Frozen or
replayed fields and an independent second RF frequency do not carry this B_rf.
Higher modes enforce vanishing on-axis fields. In the first cell their
transverse and axial amplitudes scale as r^(|m|-1) and r^|m|, respectively.
SCK assembles its two gradient channels at the current signed m and records
ion_sck_m<M>_solve<NNNNNN>.bin for each kinetic PIC field update.

Single-mode PIC work files retain version 1. A multiple-mode interval writes
rf_pic_spatial_total_solve<NNNNNN>.bin with the work of the combined field.
The stream has nine int32 values (2, nr, nz, mode count, solve, level, first
step, last step, step count), the signed int32 modes and the original float64
payload (duration, ledger, closure, exterior work and its absolute sum, r, z,
volume and work in Fortran order). Per-mode full-wave work remains separate.

Build Windows releases with compile1.bat 7.0.0 at the annotated tag. For Linux
set MKL_RT to the absolute oneMKL runtime library path and run
`bash src/build_linux.sh /path/to/new-build` with GNU Fortran. The Linux
build produces vasimr and build.txt. Use a launcher that checks the case
resources and supplies the HYPIC_* provenance variables. The Windows build
uses Intel IFPORT, while Linux uses the POSIX environment adapter and exits
on unattended convergence. Both build the same physics modules.

Run `python3 src/check_odd_modes.py` with GNU Fortran for the magnetic and
electric interpolation checks. On a 31 x 61 diagnostic mesh, left and right
paired-mode tests and the ten-mode test reached a kinetic update with both
switches enabled. Each SCK weak work agreed with its adjoint current work.
Single-mode and ten-mode controls passed with both switches off. With the
switches off at 181 x 301, the startup background, ten complex field files
(including signed ion/electron deposition) and ten power reports matched the
archived 6.1.47@110 Linux startup byte for byte. These checks cover startup
and the coupling implementation. Steady-state predictions with both switches
enabled still require physical validation.

## Bundled Level 3 fit (v6.1.50)

For `solverType=1` and `quanboPhysicsLevel=3`, omitting `quanboFitFile` selects
the tagged `examples/quanbo/paper_eplus_j8_h8_k2_1000.dat` through `run1.bat`.
The fit keeps the eight kinetic poles and uses eight positive Helmholtz terms
on the original 2–1000 m⁻¹ band. Explicit fit paths still select their original
resources, including archived runs. The launcher verifies the bundled file
against the build commit and records its SHA-256.

## PEC initialization correction (v6.1.25)

The field-input reader also initializes quanboOpenBoundary. Its default is
now 0, matching the module default. Existing explicit PEC inputs and their
v6.1.24 numerical references are unchanged. The omitted-selector regression
is recorded in D:/Data/resource/vasimr_step_deposition_20261113.
Build v6.1.25 at its tag; copy the archived scientific inputs to fresh case
identities before running a new release.

## VASIMR PEC configuration

VASIMR now uses PEC axial end planes at z=-0.5 and +0.5 m:
Er=Etheta=0 on each end; the radial outer conductor has Etheta=Ez=0.
The default quanboOpenBoundary is 0. PML requires an explicit input value 1.
The compatible Maxwell/material/source path is selected explicitly by
region9AuditVariant=7 in the new VASIMR examples. Mirror keeps its existing
selectors and its archived 3/100-eV comparison; those inputs already specify
quanboOpenBoundary=0.

Build a fresh numerical release with compile1.bat 6.1.24 after its annotated
tag exists. Copy the requested example to D:/Data/nml before running it.

| Case | Mode | Parallel flow | PEC reference |
|---|---|---|---|
| 6.1.24@1 | -1 | Original supplied PIC flow | 6.1.23@12 |
| 6.1.24@2 | +1 | Original supplied PIC flow | 6.1.23@13 |
| 6.1.24@3 | -1 | Zero everywhere | 6.1.23@14 |
| 6.1.24@4 | +1 | Zero everywhere | 6.1.23@15 |

Density, both ion temperatures, electron temperature, magnetic field, type-11
antenna, 1-A peak current, 560-kHz frequency, 181x301 grid, J=8/NH=8 closure,
and auxiliary homogeneous truncation/axis regularity are fixed across the
flow comparison. Zero flow is supplied through velocity snapshot block 6;
temperature still reads the original moment snapshot.

Use right field-Schur GMRES with VASIMR_PRECONDITIONER_COLD_VARIANCE=1,
VASIMR_FIELD_LEFT_PRECONDITIONING=0, OMP_NUM_THREADS=8 and MKL_NUM_THREADS=1.
The full-case raw residual target is 1e-6. The optional initial field changes
only the initial guess and must be recorded by checksum. It is never an
accepted substitute for recomputing the residual and physical solution.

Completed PEC references and resource identities are recorded in
examples/paper/validation_pec_6.1.23.json. Compare complete complex E/B/Jp,
signed species deposition, unchanged backgrounds, integrated powers and raw
residuals after cleanup or merging. At 1 A, finite-flow two-mode reference
deposition is 68.6926553 mW ions and 48.3126195 mW electrons. Preserve old
tags, binaries, inputs and results; every new run needs a fresh identity.
The small closed-device regression is examples/region9_audit/6.1.24@5.nml.
The merge/recompute audit is D:/Data/resource/vasimr_pec_merge_20261113.

## Archived v6.1.1 consolidation

The following records the earlier unified baseline and its historical checks.
It does not supersede the current VASIMR PEC configuration above.

main is the sole working branch. VASIMR full regressions and Mirror source/checkpoint equivalence are verified.

This source merges the paper VASIMR v6.0.31 and Mirror v6.0.55 histories.
Relative to Mirror v6.0.55, input validation accepts uniform/zero drift
without changing finite-value checks, cold-limit checks, or numerical operators.
The original Maxwell/interface selector remains an input for each device.
No MAXEB, electron-parallel, experimental solver, or later power-audit code
has been integrated.

## Paper regression cases

Build: compile1.bat 6.1.1
Run each case sequentially with run1.bat 6.1.1@N.
Inputs in examples/paper reference the preserved Windows resources in D:/Data.

| N | Case | Archived source | Archived run |
|---|---|---|---|
| 1 | VASIMR finite PIC flow | v6.0.31 / 8ce386d | 6.0.31@9 |
| 2 | VASIMR zero flow | v6.0.31 / 8ce386d | 6.0.31@10 |
| 3 | Mirror 3 eV, original PIC flow | v6.0.55 / afa9526 | 6.0.55@0 |
| 4 | Mirror 100 eV, original PIC flow | v6.0.55 / afa9526 | 6.0.55@3 |

Mirror's current manuscript compares temperatures, not finite/zero flow.
A new Mirror zero-flow run is a new scientific control, not a replacement
for an existing accepted manuscript result.

Original tags, executable manifests, namelists, resources, and results stay
unchanged. New validation results have distinct 6.1.1@N output directories.
The integration audit, all-ref Git bundle, baseline/resource checksums, logs,
and regression reports live in D:/Data/resource/paper_main_unification_20261110.

Background replay dispatches on the existing iswitch_mirror_mode input: Mirror
retains its occupancy/temperature gate; VASIMR retains its v6.0.31 supplied
effective-moment replay without reapplying that gate. The rejected 6.1.0
candidate and diagnostic output are preserved in the audit directory.

## Validated consolidation

Both complete 181x301 VASIMR cases pass field, signed deposition, background,
power and residual checks. Mirror retains the original numerical path and inputs;
its 80-iteration checkpoint agrees with the archived 80-iteration checkpoint.
The user stopped the slow Mirror reruns after reviewing this evidence: Mirror
3-eV final convergence and a new 100-eV solve were NOT completed or claimed. See examples/paper/validation_6.1.1.json.
The numerical release is v6.1.1 (91b8e09). Old tags are unchanged.

Historical worktree contents, including ignored executables, inputs and outputs,
are archived under D:/Data/archive/VASIMR-worktrees-20261110. They are no longer
registered Git worktrees. A compatibility directory junction at the original
D:/Projects/VASIMR-worktrees path keeps existing resource paths valid.
The complete pre-cleanup Git bundle and ref list are in the integration audit.
To restore a deleted branch, import its refs/heads/name from that bundle.
No remote branch or remote tag is changed by this local consolidation.

Regression thread settings: VASIMR OMP=24/MKL=1; Mirror OMP=4/MKL=4.
Mirror OOC core cap is 1600 MB. Existing output directories are immutable:
copy the input to a fresh positive run number and change all three output
paths before rerunning. v6.1.1 is an immutable numerical build; future source
changes require a new commit, annotated version tag, and build version.
