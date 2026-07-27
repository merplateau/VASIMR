# VASIMR 6.0.13: safe masked-Es endpoint stencil

The first tagged 6.0.12 debug runtime reached the coupled FDFD/PARDISO main
loop, then `/check:all` detected an out-of-bounds masked-Es access at the
downstream endpoint. Fortran does not guarantee short-circuit evaluation of
`.and.`, so a condition that first tested `iz<nz` could still evaluate
`plasma_active_mask(:,iz+1)` at `iz=nz`.

Version 6.0.13 computes the existence of each radial and axial neighbour in
separate guarded statements before selecting centred or one-sided Boltzmann-Es
stencils. This preserves the intended field closure and makes both the outlet
and local step shoulder bounds-safe.

No 6.0.12 production case is released. The failed smoke output remains
diagnostic evidence only and is never reused. Formal abrupt-expansion cases
start at 6.0.13.
