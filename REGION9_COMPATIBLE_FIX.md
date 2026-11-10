# Compatible closed-tube repair and controlled results

Branch: fix-gonglv-bu-shouheng. Worktree:
D:/Projects/VASIMR-fix-gonglv-bu-shouheng. Main/paper are not modified.
This is a cold straight-PEC |m|=1 implementation and verification, not yet
an acceptance of the full kinetic/open VASIMR device solver.

## Implemented change

The new set_A path (region9AuditVariant=4 or 5) builds a single discrete
cylindrical Faraday curl C. With native electric/magnetic volume measures
M_E, M_B and the exact point interpolation T used by totalsolve, it assembles

    P^H [C^H M_B C - omega^2 mu0 eps0 M_E
         - i omega mu0 T^H V sigma T] P u
      = i omega mu0 P^H M_E J_antenna,       E = P u.

P eliminates fixed PEC samples, enforces Etheta_axis=i*m*Er_axis for |m|=1
using the existing second-order Er extrapolation, sets Ez_axis=0, and reflects
the zero-volume top Ez ghost into the final physical axial edge. The rows
are scaled by positive native free-DOF volumes. Dependent constraint rows
are retained only to return the complete native field in the existing
format. No divergence row is substituted for a Maxwell row at Region 9.
The axis Br output is made consistent with the same regular curl limit.

T, species conductivity, and V are identical in matrix material action and
species work. V=plasma_node_area*dz/(2*pi), with half endpoint axial weights.
Both internal total and species power outputs use these same weights in
the new path. The original cold conductivity (including its legacy normal
component treatment) and the frozen density/B/temperature/moments are kept;
this experiment isolates discretization, not a changed damping model.

## A second independent issue: closed-antenna source continuity

Fixing only the operator exposed an enormous longitudinal field driven by
the original staggered source. At 560 kHz, displacement terms are very small
relative to the curl terms. The resulting large reactive field makes a
small real power the difference of very large quantities and reduces
attainable double-precision accuracy. This is not an acceptable final field.

The type-11 source describes a closed two-strip winding with Jr=0. Its native
azimuthal current must obey, for m != 0,

    i*m*Jtheta(r,z)/r + [Jz(r,z+dz/2)-Jz(r,z-dz/2)]/dz = 0.

The original source's relative defect is 1.21378 under this discrete test.
For variants 5 and 6, the existing axial strip current Jz and radial source
are preserved exactly, as is the 1-A input normalization. Jtheta, including
end-arc return current, is obtained from that identity on the actual grid.
Its relative divergence defect falls to 8.65e-16. The azimuthal source DOES
change: its norm difference is about 1.58 times the old azimuthal norm.
This is an explicit source discretization correction, not a claim that the
entire original source array stayed unchanged. It is not applied to arbitrary
impressed currents, open feeds, other antenna types or kinetic cases.

A compatible Maxwell operator can in principle conserve power for a
non-solenoidal impressed current too; divergence-free current is not a
mathematical prerequisite of the power identity. The source correction
represents this particular CLOSED winding consistently and avoids its
spurious large charge excitation/poor numerical conditioning.

## Crossed controls (all use the same 61x101 frozen cold background)

560 kHz, peak-current setting 1 A, type-11 antenna, plasma radius 0.035 m,
metal radius 0.15 m, z in [-0.5,0.5] m, closed PEC, no PML. These are fast
straight-tube controls, not the original kinetic VASIMR device.

Relative real-power defect = abs(Psource-Pspecies)/max(abs(Psource),abs(Pspecies)).

| Path | Case | Psource W | Pspecies W | Relative defect |
|---|---|---:|---:|---:|
| Original operator + original source, m=+1 | 6.1.2@21; reproduced by 6.1.6@6 | 0.191409089770 | 0.009047956439 | 0.952729745 |
| Original operator + compatible source, m=+1 | 6.1.6@5 | 0.010710622271 | 0.007954595817 | 0.257317118 |
| Compatible operator + original source, m=+1 | 6.1.5@1 | 33.1939691268 | 33.1898194718 | 0.000125012 |
| Compatible operator + compatible source, m=+1 | 6.1.6@1; final output correction 6.1.7@1 | 0.0105782444204000 | 0.0105782444204004 | 3.51e-14 |
| Compatible operator + compatible source, m=-1 | 6.1.6@3; final output correction 6.1.7@3 | 0.159635935538820 | 0.159635935538819 | 2.96e-15 |

The operator-only control is retained as an intermediate failure: max native
E is 6.47e7 V/m, complex source magnitude 1.31e6 VA and residual 1.55e-8.
Do not present its small relative real-power gap as a satisfactory repair.
The full corrections have max native E=4.79 V/m (+1), 8.82 V/m (-1), and
residuals 2.27e-14 and 1.09e-14. Signed species work is never clipped.

In lossless vacuum, compatible cases 6.1.6@2 and @4 give Psource=+/-1.69e-16 W,
species=0, with no outgoing flux. The original case gave 3.28358 mW.
Source-only correction with the original operator still gives -2.98e-8 W
(vacuum case 6.1.6@7), so source continuity alone does not repair Maxwell.

## Checks and reproducibility

- Original default-path native fields, currents, species tensors, eps, masses,
  RHS and sparse matrix are exactly reproduced by the new release control.
- Cold-case frozen moments and density/B/temperature background exports agree
  exactly across variants. Axial antenna current agrees exactly before/after.
- Both signs of m are checked. Axis regularity relative error is O(1e-16).
- On independent DOFs, the native-volume weighted vacuum matrix has relative
  adjoint error 1.53e-15. Geometry and material work separately close.
- All raw fields and matrices are double precision; text field truncation is
  not used to assess closure. Archive SHA256 and ZIP CRCs are verified.
- The internal species ledger is also checked. A pre-existing REAL(real*8)
  conversion rounded each cell to single precision when KIND was omitted.
  v6.1.7 uses KIND=8 in this integral for the new compatible path only.
  This output fix does not change the complete native audit binary compared
  with v6.1.6, which is checked byte-for-byte for both cold modes.

Relevant commits/releases:
- bb535ff / v6.1.4: first assembly; compile failed due to imported name np.
  No solver result is taken from that attempt. Historical tag/log preserved.
- 32d07d8 / v6.1.5: explicit module imports, successful operator-only controls.
- 0d1cab9 / v6.1.6: compatible closed-winding source and crossed controls.
- 6646530 / v6.1.7: keep internal species integral double precision.

v6.1.7 executable SHA256:
5767996e259163151e5bb1d774180b0ef32eecd2fe33aa9a95d3ff9564c801ef.
v6.1.6 executable SHA256:
3c6d2717d3320dd0d9354284e218447b11ebe2a83205be596e7cd4371f563c52.

Raw runs, logs, inputs, manifests and archives are preserved at
D:/Data/resource/fix-gonglv-bu-shouheng-20261110 and D:/Data/X.Y.Z@N.
Inputs are also in examples/region9_audit. Run the analysis/figures with
Python + NumPy + SciPy + Matplotlib:

    python tools/region9_audit/plot_compatible.py \
      --results D:/Data/resource/fix-gonglv-bu-shouheng-20261110/compatible_616_results \
      --corrected-results D:/Data/resource/fix-gonglv-bu-shouheng-20261110/compatible_617_results \
      --baseline D:/Data/resource/fix-gonglv-bu-shouheng-20261110/results/6.1.2@21 \
      --operator-only D:/Data/resource/fix-gonglv-bu-shouheng-20261110/compatible_615_results/6.1.5@1 \
      --output PATH

The local VPaper workspace retains the same data under
 data/fix-gonglv-bu-shouheng and figures/summary under
 output/fix-gonglv-bu-shouheng/compatible_617.

## Scope still to validate

The guarded implementation supports cold, straight PEC |m|=1 controls.
It rejects unsupported kinetic/open/expanded geometry requests. No archived
experimental solver was imported. There is no automatic merge to main and
no manuscript replacement. Remaining production work: grid convergence,
source support/filling refinement, expansion/shoulder geometry, dielectric
interfaces if modeled, open boundaries/PML energy flux, and matching the
nonlocal kinetic field extraction/current injection and kinetic power ledger.
Power closure is demonstrated here; full-device accuracy is not inferred
from closure alone.
