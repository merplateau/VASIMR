# Unified paper code

The working branch will become main only after the archived paper cases pass.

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
