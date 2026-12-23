# Project working rules

- Work in main in D:/Projects/VASIMR. Reuse this directory for ordinary work.
  Create another branch or worktree only when the user explicitly requests it.
- Only change code on main unless the user explicitly authorizes another
  branch. This applies on FOURIER, Shunyuan and local machines.
- Use release tags va.b.c. Only the user selects major a and minor b.
  You may increment patch c within the authorized major and minor.
- Give every simulation a fresh a.b.c@n ID. Run only an executable compiled
  from the exact commit tagged va.b.c. Verify the tag, commit and binary
  hash before launch. Never run a patched or untagged build as a case.
- VASIMR PEC examples target v6.1.24; the archived unified baseline is v6.1.1.
  Read PAPER_MAIN.md, examples/paper/validation_pec_6.1.23.json and
  examples/paper/validation_6.1.1.json before changing paper numerical paths.
- Preserve historical tags, release binaries/manifests, inputs and results.
  Give every new run a fresh identity and output directory; never overwrite
  an existing result or modify a frozen background to make a regression pass.
- Mirror and VASIMR share one codebase. Keep their documented background replay
  and numerical selectors; finite/zero drift is an input choice, not a branch.
- Current Mirror manuscript cases compare 3 and 100 eV at the same PIC flow.
  Do not describe them as a finite/zero-flow pair.
- Do not merge archived MAXEB, electron-parallel, experimental solver or later
  power-audit branches unless the user explicitly requests those features.
- For numerical changes, compare full complex fields, signed deposition,
  backgrounds, integrated powers and residuals against the archived cases.
