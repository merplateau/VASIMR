# Cut-cell shoulder control (v6.1.27)

The current committed PEC reference is 5760804 (v6.1.25). Its explicit-PEC
scientific references are 6.1.24@1/2. Historical inputs/results stay immutable.

region9CutCellInterface=1 is an explicit numerical control for compatible
variant7, step geometry2 and PEC. The default0 retains the old operator.
This patch changes the expansion plane only: it retains the existing radial
closure and bulk stencils. It restores the complete cold tensor at the axial
shoulder, computes exact plasma r dr dz volume/centroid/covariance of the
half and L-shaped nodal cells, and uses plasma-side axial Ez reconstruction.
The same mean trace/mass drives the ion E+ system and its power-adjoint
injection. The full rr/zz/rz/zr cold covariance is retained in the material
matrix and the cold-variance preconditioner. Species deposition and the
independent quadrature output use this same covariance. No curve filtering
or replacement of native solved samples is performed.

At affected nodes compatible N is the plasma-volume mean, not the old
cross-interface midpoint field. Compatible pm includes internal cut fractions;
its historical endpoint convention is unchanged (axial trapezoid integration).
Compare native E and physical integrals when assessing the new solution.

Run python tools/step_interface/test_cutcell.py with gfortran for a focused
cold-material test using the ACTUAL assembly, independent rectangular Gauss
integration, half-cell moments, L-corner cross moments and E+ mean traces.
Its small geometry stubs are only unit-test support, not a replacement solver.
Production builds and solves continue to use Intel ifx and MKL.

Examples: @1 is the unchanged small reference, @2 corrected small reference,
@3 corrected finite-flow m=-1, @4 corrected finite-flow m=+1. Physical inputs,
antenna1A/560kHz and raw residual1e-6 for full cases match the PEC reference.
Validation/audit: D:/Data/resource/vasimr_interface_20261113. This is a
candidate numerical correction; release status depends on the recorded full
field, signed deposition, power and mesh-comparison results.

Initialization note: solver/PEC controls are validated after fdfdConfig; geometry is validated only after grid_ini reads gridConfig. v6.1.26 shoulder runs stopped at an early guard and are not numerical references.

## Same-case production comparison (completed)

The 181x301 finite-flow PEC VASIMR comparison is 6.1.24@1/2 versus
6.1.27@3/4, with unchanged background/source/antenna/current/frequency and
identical archived initial guesses. The unchanged small flag0 result is
byte-identical to the archived reference. Raw residuals for new full modes
are 9.7234431e-8 and 8.5175861e-8 (89/87 iterations).

Summed ion power: 68.6926553 -> 68.1055209 mW.
Summed electron power: 48.3126195 -> 47.7811592 mW.
Summed source: 117.0052463 -> 115.8867130 mW.
Source-minus-species errors: -5.1936e-9 and +3.8125e-8 W.
Independent cold-electron conductivity and cut covariance reconstruction,
exact cut volume/centroid checks, native source integration, species work,
background identity, and PEC traces all passed.

LOCAL FIX NOT ACCEPTED: the shoulder electron peak decreases, but an
adjacent upstream peak remains. Combined electron line power at z=.21 is
.209489594 -> .098732855 W/m. Do not describe the interface artifact as
resolved or enable this candidate by default. Weighted complex native E
changes are substantial (47.77% / 61.98%), while B relative L2 changes are
0.258% / 0.983%; global power agreement alone is insufficient.
The existing radial zero-normal-current projection has deliberately been
retained. Its compatibility with the revised axial shoulder/corner needs
separate physical and discrete analysis; current tests do not establish a
unique explanation for the remaining corner enhancement.

The manuscript/reference cases retain their original settings. Candidate
new examples explicitly select region9CutCellInterface=1; omitted selector
still means0. Figures and detailed reports are under the VPaper project:
output/vasimr_interface_20261113. Inputs, hashes and native results are
archived at D:/Data/resource/vasimr_interface_20261113.

## Supplementary axial refinement (completed)

Finite-flow m=+1, fixed nr61, nz301 versus601; old and candidate paired on
each grid, same frozen-profile interpolant (radial every third original
sample, axial piecewise-linear, original shared nodes retained exactly).
This is a supplementary cohort, not a substitute for the full181x301 case.
All four solves passed raw residual, PEC and integrated-power checks.

The new upstream peak remains one axial grid point before the expansion:
z=.206666667 -> .208333333 m, height .03957569 -> .04159979 W/m.
Its excess over the neighboring linear background times dz decreases
6.2159231e-5 -> 3.4399551e-5 W. The fixed [.19,.23] m electron power changes
.92312188 -> .90335818 mW (2.14%). The old treatment gives
.93353772 -> .91272242 mW (2.23%). Two axial levels at fixed radial grid do
not establish full 2D convergence or distinguish all physical corner effects.
They confirm that this candidate has not eliminated the grid-localized peak.
Do not smooth/omit that sample in figures or promote the selector to default1.

Machine-readable validation is tools/step_interface/validation_6.1.27.json.
The negative local result is preserved alongside successful consistency tests.

## Continued corner investigation (v6.1.28, experimental)

The default0 and shoulder-only1 controls are retained. New explicit controls:
2: shoulder1 plus complete radial conductivity tensor, old radial trace retained
   as a diagnostic ablation. It is not a claimed consistent final formulation.
3: complete conductivity, exact half/L-shaped plasma cell moments at radial
   walls and shoulder, plasma-side normal Er/Ez reconstruction with the same
   trace/mass/covariance in Maxwell, E+, deposition and power audit.
Global PEC-end intersections use the physical half-volume once, with a
one-sided axial trace; PEC end planes and antenna remain unchanged.

These controls test whether the retained zero-normal-current tensor projection
and its cross-interface normal-field averaging cause the upstream one-cell
peak. Removing that projection admits normal polarization current and its
interface charge through the Maxwell solve. It changes a constitutive boundary
closure, so keep it explicit and do not claim equivalent old interface physics.
It does not introduce a kinetic electron sheath or particle-loss boundary model.

Small regression1/2 checks historical controls0/1. Case3 checks full new trace
on the small stepped grid. Cases4/5 use the SAME finite-flow nr61nz301 frozen
profiles with tensor-only2 versus unified3;6/7 use nr61nz601. Full181x301
controls3 for original m=-1/+1 are8/9 and require local comparative inspection
before being launched. All targets remain1e-6 except the strict legacy small
regression. No interpolation or filtering of solved deposition curves is used.
Production validation is pending; no new default or manuscript change.

## Cell electric Hodge diagnostic (v6.1.29, explicit selector4)

The radial tensor ablation2 and unified nodal reconstruction3 did not remove
one-cell peaks on either axial grid. A pure cold Level0 solve reproduces the
peak, excluding ion auxiliaries as a necessary cause in these controls.
An independent Python reconstruction matches the production cold operator
and tensor current to the recorded residual. With the same curl geometry,
source, PEC and full conductivity, a primal-cell Hcurl electric mass removes
the spike/dip in the cold diagnostic. Comparing OLD and NEW fields with the
SAME cell quadrature still distinguishes them; this is not just remapping.

Selector4 implements that cold material/electric mass: Er linear in z, Ez
linear in r, and r*Etheta bilinear within each primal cell. The material face
is aligned to cell faces; conductivity is interpolated within the plasma
cell and never averaged across the material jump. The vacuum mass uses the
same basis. Curl geometry and the given antenna dual load are unchanged.
The old nodal E+ trace (control3) and its volume adjoint are retained for the
warm delta response. This is an explicit experimental discretization change,
not an added kinetic sheath model. Defaults and manuscript inputs stay0.

PRIMARY physical cold work is material_cell_gauss_mN.bin: int32(nr,nz,m,4),
float64(omega,eps0,mu0,Ipeak),r[nr],z[nz],real power[nr-1,nz-1,4,2] in W
and complex E[nr-1,nz-1,4,3] in V/m, all Fortran order. q=2*(gx-1)+gy
for two Gauss nodes each direction. Every power value includes pi*r*dr*dz/4.
material_warm_node_mN.bin stores int32(nr,nz,m) and the signed nodal warm
ion delta density[nr,nz] in the same azimuth-integrated convention as the
compatible dep field; its physical weights are compatible pm (half endpoints).
Keep cold Gauss and warm node work separate when constructing physical slabs.

Compatible N/Jp remain nodal constitutive samples, NOT cell Gauss values.
Compatible dep is a conservative dual-node export of the SAME raw Gauss
work plus warm nodal work. For selector4 material_quadrature is Gauss-export
minus nodal-point work; it is a signed ledger correction, not a variance1/12.
Use raw Gauss work for scientific cell profiles, not this visualization export.
The actual assembled cell mass and cold power export pass independent Gauss
checks; old E+ traces are checked separately. Production cold/reference and
warm/full-case validation remains pending until recorded numerical runs.

## Coupled cold/warm consistency and axis material control (v6.1.30)

The full181x301 selector4 m=-1 solve converged and closed global power but
showed a large unphysical axis cancellation (axis ion total about -1.0185W,
source only .0902W). It is NOT accepted. The m=+1 inactive-axis helicity
was much less affected. Cold and coarse m=+1 checks alone were insufficient.

Explicit5 retains electron/vacuum Hcurl cell integration, and retains the
EXACT prior nodal cold ion mean+covariance and its matching warm delta. This
avoids subtracting a nodal cold E+ term from a different cell ion mass.
Its actual ion action matches the previous selector3 ion action to3.3e-16.
Explicit6 additionally treats the kinetic axis as the existing zero-measure
constraint boundary: W keeps its finite/even regularity equation; the RF
material feedback and cold subtraction on that boundary are both excluded.
The axis W equation has no RF source, so a positive-measure material feedback
there was one-sided. Interior warm input/output and signed powers remain
paired. This is a numerical axis-closure control; no PEC or particle boundary
is changed. An omitted warm-axis nodal area is O(dr^2), to be assessed under
refinement. Never interpret this as proof of complete 2D convergence.

For5/6 raw cell power contains the electron channel only. Raw
material_ion_cold_node_mN.bin adds int32(nr,nz,m)+real nodal ion cold work,
in the compatible azimuth-integrated density convention. Combine that signed
nodal cold work and material_warm_node for physical ion slab integration.
Compatible nodal export and material_quadrature still reproduce the complete
physical cold+warm work. Gauss field/power output and all signed values remain
available, without curve filtering or clipping.

The local-symbol preconditioner is separately corrected: actual cold cell/
ion-node matrix plus a NODE warm delta on the actual kinetic material domain.
It no longer spreads a node-only warm correction into the entire cell mass.
This preconditioning change alone leaves A unchanged; controls5/6 do change
A explicitly as above. The original0..3 controls and historical tags remain.
Production/full-case validation is pending, defaults and paper remain0.

## Completed native-field validation: prefer explicit5 for this VASIMR case

Production source9bc723632eb79264b03c7344309cc3d15497fb59, v6.1.30;
exe SHA256 cc2c5ff4c65d74a86968ccc9ff4484a66db3b18520e2344b4f0ff14b791eda9c.
The final SAME181x301 finite-flow VASIMR solves are6.1.30@14(m=-1)
and@15(m=+1), explicit5. Their raw relative residuals are8.0342e-8
and8.1497e-8. Frozen backgrounds, full antenna current arrays, original
initial-field identities and every physical namelist setting were checked.
Only the explicit numerical selector and run/output identities differ.

The ion cold-node mean/covariance and electron cell-Gauss work were
independently reconstructed from all native complex E values and the frozen
collision/dielectric inputs; native means, stored Gauss fields, signed power,
source work, compatible power ledger, geometric slab integration, PEC fields
and all archive file hashes passed. Old0/1/3 replay controls are byte-identical.

Explicit6 is ONLY an axis-closure diagnostic, not the preferred fix. Full
@8/@9 and5@14/@15 show that changing the auxiliary-axis material feedback
is unnecessary for this electron-corner improvement. The m=-1 corner-window
work changes by only1.7e-9W between these closures; the full complex native
E difference is nevertheless0.44% in the electric-mass norm, so these are not
identical operators. The original auxiliary axis conditions remain in5.

Cold controls reproduce the artifact without the warm auxiliaries. On the
same cold-field quadrature, the previous full-tensor nodal electron peaks
.1621/.1440W/m become .04055/.04041W/m on301/601 axial grids. Keeping
the ORIGINAL diagonal vacuum mass with the new electron material gives
.04055421/.04041092W/m, essentially the same peaks as the cell vacuum mass.
This isolates the electron material discretization rather than curl geometry
or the vacuum mass as the relevant change in that cold control.

The original0 nodal work reconstruction also contributes to its one-plane
spike. Figures explicitly distinguish ORIGINAL native nodal work (using its
OWN recorded volumes), original complex E evaluated with the common cell
rule/tensor, and the newly SOLVED field. The second curve is a diagnostic,
not an alternative energy ledger for the old operator. No plotted filtering,
negative-power clipping or post-solve background changes are used.

All-species cell control4 is rejected for full warm m=-1 despite its global
power closure; its ion cold mass did not match the nodal cold subtraction.
The ion-preserving5 path avoids that mismatch. The earlier shoulder-only1,
normal-tensor2/3, cell4, and axis6 paths remain explicit for historical replay.

The coarse61-radial controls include both helicities and301/601 axial meshes;
full181x301 controls compare radial resolution at the original axial grid.
This supports removal of the one-plane numerical feature, but is not a
joint two-dimensional asymptotic convergence proof and does not imply every
remaining broad corner enhancement must vanish. Signed ion work remains
available, including its negative values. Raw immutable numerical archives
remain on FOURIER. The compact analysis archive includes per-file hashes and
only casts 2D plot arrays to32-bit AFTER the double-precision native checks.

Detailed evidence: examples/step_interface/validation_6.1.30.json and
 tools/step_interface/vacuum_ablation_6.1.30.json. This validation does not
change the global default0 or the manuscript/Mirror inputs and figures;
new VASIMR comparisons explicitly select5. All original selectors/releases
and the shared Mirror codebase are preserved.

