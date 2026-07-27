# VASIMR 6.0.17 inlet background control

## Scope

This release makes the analytic inlet guard density an explicit
`injectionConfig` parameter:

```fortran
inlet_background_density = 1.0d17
```

The default is the historical `1.0d17 m^-3`, so an older NML that omits the
field retains its previous numerical behavior.  A supplied value must be
finite, positive, and smaller than both analytic peak-density controls.

The same value is used by:

- the initial analytic PIC density;
- the continuously injected radial particle CDF; and
- the flux-mapped analytic FDFD density at and upstream of the internal inlet.

This shared parameter prevents a PIC/FDFD profile mismatch when the guard
density is reduced.

## Validation

`src/check_hybrid_upstream_target.py` checks that the field is present in the
injection namelist, retains the compatibility default, feeds both PIC and FDFD
profiles, and is recorded in `1physical_configuration.dat`.

The first production comparison is `6.0.17@1`, derived from `6.0.16@4` with
only:

```fortran
inlet_background_density = 1.0d14
```

changed relative to the old default.
