# Unified paper code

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
