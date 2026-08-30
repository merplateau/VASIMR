# HYPIC paper magnetic-mirror example

This example restores the configuration in Section 3 of M. Wu, A. Xu and
C. Xiao, *Computer Physics Communications* **301** (2024) 109207.  The paper
uses `0 <= z <= 1 m`; HYPIC v1.1 moved the origin to the device centre, so the
same geometry appears here as `-0.5 <= z <= 0.5 m`.

The three coil rectangles `(r1,r2,z1,z2)` and ampere-turns are:

- main: `(0.10,0.12,-0.30,0.30) m`, `4.50e5 A`;
- left mirror: `(0.07,0.10,-0.35,-0.30) m`, `1.31e5 A`;
- right mirror: `(0.07,0.10,0.30,0.35) m`, `1.31e5 A`.

The plasma radius is 0.07 m.  The single-loop antenna occupies
`0.08 <= r <= 0.09 m`, `-0.02 <= z <= 0.02 m`, and is driven at 13.56 MHz
with 10 A peak current.

The background run uses the paper's `101 x 101` grid and 100000 proton macro
particles.  Ions and electrons start at 3 eV with zero imposed parallel drift.
The initial density has Gaussian widths `(sigma_r,sigma_z)=(0.025,0.40) m`;
replacement particles use `sigma_z=0.10 m`.  The four saved backgrounds span
2000 RF periods, or 147.5 microseconds at 13.56 MHz.

Run `6.0.26@1.nml` first.  It evolves the collisional electrostatic PIC
background with the original HYPIC fixed-population rule.  A particle lost at
either end or the radial wall is immediately replaced, in the same array slot,
from the centred Gaussian source; `n_active` therefore stays exactly 100000.

Then run `6.0.26@2.nml`.  It loads the final density, ion drift and anisotropic
temperature from the first run and performs one 2-D QuanBO-CYL Level-3 solve.
Only the ion `E+` cyclotron channel is kinetic.  The ion `E-` channel, the
remaining ion response, and all electron channels use the collisional cold
dielectric.  Axial boundaries retain the HYPIC ideal-conductor condition.

After copying both Windows result directories to one local results folder,
late-time fixed-N and moment checks can be run with:

```text
python src/check_hypic_mirror_case.py BACKGROUND_DIRECTORY
```

The publication-style background and full-wave figures are produced with:

```text
python src/plot_hypic_mirror_case.py \
  --background BACKGROUND_DIRECTORY \
  --wave FULL_WAVE_DIRECTORY \
  --output FIGURE_DIRECTORY
```
