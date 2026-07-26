# VASIMR 6.0.10 - Ilin-style hybrid upstream target

## Scope

This patch adds `iswitch_analytic_profile=3` for one deliberately narrow use:

- place the PIC inlet on an aligned grid plane downstream of the magnetic-field
  maximum and upstream of the ICRH resonance/antenna;
- use a prescribed analytic density, ion temperature, electron temperature,
  and parallel drift at and upstream of that inlet in the FDFD dielectric;
- use the existing PIC-derived density, drift, and ion-temperature closures at
  the first strictly downstream grid node and beyond.

Modes 0, 1, and 2 retain their prior meanings. Historical NML and output data
are not modified.

## Analytic upstream density

For each upstream axial node, an inlet-mapped radius is defined by the paraxial
flux-surface relation

```text
r_inlet^2 B_inlet = r^2 B(z).
```

The prescribed constant upstream parallel speed then gives `n/B=constant`
along each flux tube (apart from the fixed low-density background):

```text
n(r,z) = n_bg
       + (n0-n_bg) [B(z)/B_inlet]
         exp[-r_inlet^2/(2 width_ne_r^2)].
```

At the inlet this exactly recovers the same Gaussian radial density specified
by `n0_set` and `width_ne_r` for particle injection.

The upstream dielectric uses:

- `vl_in_FDFD`
- `till_uni`
- `tipp_uni`
- `tell_uni`
- `t2pp_uni`

The effective FDFD density is stored separately in `ni_in_FDFD`; PIC density is
not overwritten. Profile output records the effective density actually used by
the most recent FDFD solve.

## Verification

`src/check_hybrid_upstream_target.py` verifies:

- inlet continuity of the analytic radial profile;
- the axis and flux-surface `n/B` invariants;
- inclusive analytic ownership of the inlet node;
- the switch to PIC density at the first downstream node;
- use of the effective density by both electron and ion dielectric terms;
- use of prescribed upstream drift and temperatures;
- profile and online-diagnostic exposure of the effective FDFD density.

A two-period `/Od /check:all` runtime smoke with `z_inject_plane=-0.05 m`
completed cleanly. Its recorded target showed:

```text
axis density at z=-0.500000 m : 1.9699e18 m^-3
axis density at B peak       : 1.0239e19 m^-3
axis density at PIC inlet    : 1.0000e19 m^-3
first downstream axis density: 8.9786e18 m^-3 (PIC/initial target)
```

The dielectric statistic at and upstream of the inlet recorded
`Ti_parallel=1 eV`, `Ti_perpendicular=0.1 eV`, and `Te=3 eV`; the first
downstream node switched to the PIC closure.

This smoke validates implementation and coupling ownership only. It is not a
converged physical result.
