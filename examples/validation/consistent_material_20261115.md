# Consistent material integration for the straight PEC RF box

Checkpoint: 5c2ab8ce9f1b6d16c8ed8866933ffcdfa9fe9bcc (`before 修复边缘材料积分`).

The previous node-mean cold susceptibility plus independent diagonal 1/12
subcell variances can leave an unpaired parallel-dielectric contribution in
the last radial material block. With a tilted field and |P| >> |S|, the
approximate normal Schur coefficient contains (4 S + b_r^2 P)/12. Its
accidental zero was moved from z~0.584 m to ~0.720 m by doubling this variance
alone; the calculated cold-field spike moved with it. Removing the variance
was a diagnostic, not a production fix.

For region9AuditVariant=7, straight geometry, PEC, selector 0, assemble the
complete cold epsilon tensor in each primal cell with the existing
cylindrical H(curl) trace T_q and positive 2x2 Gauss weights w_q:

    M_epsilon = sum_q w_q T_q^H epsilon_q T_q.

This retains diagonal and cross terms on the same field reconstruction.
The corresponding constant-orientation normal material Schur complement
contains epsilon_rr - epsilon_rz epsilon_zr/epsilon_zz = S P/epsilon_zz,
rather than the unpaired negative b_r^2 P variance. Curl, prescribed antenna
current, electric/auxiliary PEC and existing straight-axis rows are retained.
No tuned variance factor, clipping, smoothing or filter is introduced.

Species RF work uses the same T_q, tensor interpolation and quadrature.
The kinetic E+ channel and fit bank remain the same; its node response is
added to the cold cell operator and its node RF work is retained, including
negative work. The preconditioner uses the cold cell operator plus local
node warm delta, matching the actual operator's principal part.

The full RF box extends upstream of the PIC injection plane. RF node work
weights on this new path therefore cover the entire RF box, with half
volumes only at its axial ends. The old PIC-only weight was zero upstream
and halved the internal injection plane; it cannot conservatively receive
the new Gauss-cell power. Archived step/PML paths retain their previous
selection and weighting behavior. This release does not validate a nozzle
or change the source projection/current normalization.

Validation before release: actual Fortran cell-work routine on a curl-free
cylindrical polynomial with a strongly tilted anisotropic tensor agrees
with independent high-order physical-volume integration to ~6e-15 relative;
species additivity and RF/PIC weight scope checks pass. Intel production
compiler build passes. Same-source/grid/background candidate cases 53
(cold) and 47 (3 eV warm, m=-1) have residuals 3.54e-13 and 7.76e-10;
source minus integrated signed species work relative errors are 2.95e-13
and 1.48e-10. Native results and validation manifests are retained under
D:/Data/resource/magnetic_beach_material_fix_20261115. Official release
reruns and radial controls use new immutable 6.1.34 case identities.
