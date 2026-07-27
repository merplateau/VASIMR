# VASIMR 6.0.12: coupled abrupt-expansion release

## Scope

Version 6.0.12 releases `iswitch_wall_expansion=2` for coupled PIC, Boltzmann
electrostatic-field and FDFD operation. It is intended for a controlled
comparison with the straight-tube, downstream-of-mirror injection baseline.

The released geometry is a grid-aligned two-radius cylinder:

- the source/upstream radius is `r_var_1`;
- at `wall_expansion_z` the active plasma radius changes discontinuously to
  `wall_expansion_max_radius`;
- `nr_wall(z)` and `plasma_active_mask(r,z)` are shared by particle boundaries,
  density/statistical closures, Es, dielectric tensors and power integration.

MCC remains explicitly gated because the collision-pairing model is not local
to the two-dimensional active mask.

## Production validation gate

Before a formal long case, the exact tagged debug executable must complete a
short RF+Es mode-2 run with:

- no PARDISO failure or empty-row diagnostic;
- finite FDFD residual and dielectric health;
- finite PIC/FDFD powers and species power closure;
- clean particle-boundary and density-conservation diagnostics.

The first comparison case keeps the 6.0.11@1 physics fixed and changes only:

```text
iswitch_wall_expansion = 2
wall_expansion_z = 0.2 m
wall_expansion_max_radius = 0.0995 m
```

The maximum radius is one radial mesh interval inside `r_met=0.1 m`, retaining
the metal boundary/vacuum node required by the present FDFD discretization.
This is numerically the closest supported representation of expansion to the
metal wall.

## Interpretation boundary

This is a geometric expansion, not by itself a magnetic nozzle. The imported
background magnetic field is unchanged. Therefore changes in radial loss,
thrust and deposition isolate geometric containment and the resulting
density/dielectric feedback; they must not be described as magnetic-nozzle
conversion efficiency.
