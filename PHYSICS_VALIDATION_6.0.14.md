# VASIMR 6.0.14: nonconducting plasma-vacuum step interface

## Failure evidence

Both 6.0.13 abrupt-expansion trials produced approximately 2.3 GW of initial
FDFD medium power and 75 kOhm of loading, independent of whether the expanded
radius was 0.0700 m or 0.0995 m. The antenna source norm was identical to the
stable straight-tube baseline and the FDFD residual was approximately
`4e-10`. Deposition peaked near `z=0.15--0.16 m`, between the antenna and the
step at `z=0.2 m`.

## Root cause

`r_var_1` is the plasma-vacuum interface inside the unchanged metal radius
`r_met_1`; it is not a conducting wall. The generic multi-section
`Find_Region` transition table nevertheless classified the internal
vacuum-to-plasma shoulder as axial PEC regions 4/14. This imposed zero
tangential electric field on the annular material interface and created an
artificial high-Q cavity upstream of the step.

## Correction

For `iswitch_wall_expansion=2`, version 6.0.14 repairs the two axial planes
around the step after generic region construction:

- the annulus immediately upstream uses ordinary vacuum Maxwell rows;
- the first expanded plane uses ordinary plasma Maxwell rows;
- the narrow and expanded radial plasma-vacuum interfaces retain Region 9.

The dielectric mask still clears normal plasma conductivity at the shoulder.
The metal boundary and particle wall are unchanged. A manufactured regression
forbids internal Region 4/7/14 codes on the repaired material interface.
