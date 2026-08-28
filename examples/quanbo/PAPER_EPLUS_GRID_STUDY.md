# Paper E+ grid study

This study reuses snapshot 5 of the clean-converged `6.0.22@1` case.  Every
profile is interpolated directly from the original 301 by 301 snapshot; no
profile is interpolated from another study grid.  The frequency, antenna,
geometry, closure, fit, and cold-channel settings are identical to
`paper_eplus_2d_61x101.nml`.

The wall step at `z=0.21 m` and maximum radius `r=0.1475 m` must coincide with
grid nodes.  The selected grids satisfy both constraints.  The PML cell counts
keep the radial PML thickness at approximately 0.03 m; the common 0.04 m axial
thickness cap remains active.

| Grid (nr x nz) | dr [m] | dz [m] | PML cells | Output | Ion power at 1 A [W] | Cold-electron power [W] | Maximum true residual | High-k bound |
|---|---:|---:|---:|---|---:|---:|---:|---:|
| 121 x 201 | 1.2500e-3 | 5.0000e-3 | 24 | `D:\Data\6.0.25@6` | 3.7845874e-2 | 4.9123088e-2 | 9.4891e-10 | 3.0818e-2 |
| 121 x 301 | 1.2500e-3 | 3.3333e-3 | 24 | `D:\Data\6.0.25@8` | 3.6946672e-2 | 2.5877112e-2 | 8.9054e-10 | 3.9236e-3 |
| 181 x 301 | 8.3333e-4 | 3.3333e-3 | 36 | `D:\Data\6.0.25@7` | 3.8631669e-2 | 2.5075198e-2 | 9.2912e-10 | 3.8405e-3 |

The independent post-processing integrals differ from the solver health values
by 0.061%, 0.047%, and 0.031%, respectively.  The finest calculation used
about 23.7 GB resident and 26.4 GB private memory on the 32 GB Windows host, so
a uniformly refined 241 by 401 calculation was not attempted.

Generate the three namelists with:

```text
python src/generate_quanbo_grid_study_inputs.py \
  examples/quanbo/paper_eplus_2d_61x101.nml examples/quanbo
```

After a run, generate each six-panel diagnostic with
`src/plot_quanbo_paper_eplus.py`; the grid size is read from
`1profile_schema.dat` and included in the figure title.
