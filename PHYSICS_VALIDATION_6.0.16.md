# VASIMR 6.0.16: shared step-index build correction

The 6.0.15 compile rejected use of `iz_expansion` because it is local to grid
initialization. No 6.0.15 executable or case was produced.

Version 6.0.16 uses `nz_vac(1)`, the validated grid-aligned step index already
stored in the shared geometry arrays. The electromagnetic interface correction
is otherwise unchanged.
