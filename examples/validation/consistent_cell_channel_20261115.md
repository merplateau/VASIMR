# Common cell space and integral coupling at the cylindrical axis

Parent 25fdd78c5b8e5895c264330a061fdec39b8e6a73 preserves 6.1.36. That
version removed the unmatched cold resonant channel and greatly improved
axial refinement, but it retained a first-layer radial defect. The separate
axis auxiliary extrapolation was not paired with its finite-volume current
feedback. Making only that response row a control-volume equation passed
the actual cold-limit test but did not remove the first-layer defect.

The remaining issue is point extraction: an average of adjacent Er edges
and a point Etheta value is not the integral of the actual electric cell
shape. With the regular first-cell pole projection, its first electric row
overweights even a constant transverse field moment by 1/6. The defect is
O(h^2) as an integrated row but O(1) relative to the row's own mass, so a
persistent axis point error can coexist with apparently converging powers.

Use the actual common electric cell shape w_l, including its regular pole
projection P, and regular scalar basis psi_a in rho=r^2 and z. Define

    B[a,l] = integral psi_a * u_plus^H * w_l * r dr dz
    M[a]   = integral psi_a * r dr dz
    g      = M^-1 B E.

The physical circular frame u_plus=(b_z,-i,-b_r)/sqrt(2) is evaluated inside
the integral. The auxiliary response is driven by g, and current is fed
back by B^H q. The actual RF work is the same cell integral of E^H j. Cold
and kinetic E+ both use this SAME B and M; the resonant cold rank-one tensor
is removed before integrating the other cold channels. Replacing kinetic
response by the local cold response therefore gives exactly the discrete
cold matrix, including the axis. The cold current and power output and
Schur approximation follow this same definition.

The existing regular scalar weak transport forms use the same positive
lumped mass, Hermitian signed derivative and positive derivative-energy
matrix. The finite active helicity participates in the response equation;
the opposite helicity vanishes on the axis. Since the first scalar cell is
linear in r^2, its radial derivative is zero at the axis by construction.
No separate source-free extrapolation row is needed. Outer PEC and auxiliary
outer boundary choices are retained. The archived selector-7 quadrature is
preserved; the new default regular-pole path uses five-point tensor Gauss
integration for coupling and RF work. The nonnegative scalar derivative
forms retain their matching Gauss-Lobatto quadrature and mass.

Tests extract the ACTUAL Fortran cell-integrated coupling, auxiliary rows,
cold matrix and Schur elimination. The local cold-limit relative operator
error is 5.6e-16 (versus 0.00629 with the old constrained auxiliary rows).
Lossless local response energy is Hermitian to 6.7e-16, and the Helmholtz
derivative-energy matrix is Hermitian and nonnegative. The constant-field
first-row integral error is 5.6e-6, versus 1/6 for point extraction; this
remaining number is quadrature error, not a measured full-wave field error.
The regular electric curl-gradient and adjoint tests remain required.

Same-case full complex fields and native signed deposition are compared
on independently varied radial and axial grids. No source amplitude is
renormalized, no result is smoothed, and no negative work is clipped.
Five-point Gauss deposition is exported from its actual cells rather than
redistributing a nodal density for the displayed two-dimensional result.
Grid differences, not power closure alone, determine practical resolution.

Historical versions and diagnostic candidates remain archived. Earlier
6.1.35 and 6.1.36 studies are failed intermediate validations, not the final
mesh-convergence result. No physical input, pole fit or temperature has been
altered to obtain the axis improvement.
