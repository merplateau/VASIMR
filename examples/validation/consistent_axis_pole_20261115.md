# Regular first-cell pole projection for the straight PEC box

Checkpoint 553b31fa081615ba78593db110187cf8b3c7820f preserves 6.1.34.

The primal first cell r in [0,h] represents a regular |m|=1 field by
Er=a(z), Etheta=i*m*a(z), Ez=r*b(z). Its electric edge cochains therefore
share Etheta(0)=Etheta(h)=i*m*Er(h/2), with Ez(0)=0. This is a choice of
lowest-order regular approximation space, not a row penalty or smoothing.
For a smooth potential r*f(r^2,z)*exp(i*m*theta), the first-cell axis
approximation error is O(h^2).

Use the same congruent map P for curl, complete material mass and the
kinetic extraction C and its mass-adjoint injection. Constrained rows
reconstruct the saved cochains, and point field/current/work routines use
the same first-cell limit. The old extrapolation from two independent Er
edges assigned an axis theta value inconsistent with the cell trace;
even a discrete gradient then acquired a nonzero axis curl.

Independent tests extract the actual Fortran assembled curl matrix and C:
for both m signs, the old curl-gradient weak residual is 2.21e-4 on a
9x9 manufactured grid, versus 1.12e-16 with the pole space. Matrix energy
Hermiticity and C-adjoint work identities pass at roundoff. Manufactured
axis errors on 9/17/33 grids have observed orders 1.99 and 2.00.

Same-source diagnostic warm case, za=0.50 m, n(0,0)=1e19 m^-3, Ti=Te=3 eV,
U=0, m=-1: residual 7.26e-10, relative integrated species/source gap
1.15e-10. At z=0.46 m the first three Re(Etheta) values change from
6.026/4.327/2.627 to 2.579/2.579/2.585 V/m. Cold control also closes power.
These are pre-release diagnostics; production reruns and r/z refinement
results are retained under D:/Data/resource/magnetic_beach_axis_consistent_20261115.

Mesh controls fix the entire background reconstruction and source:
the archived physical background tables are interpolated bilinearly;
Jz is a common piecewise-constant field on the original radial dual
annuli and axial primal cells, conservatively averaged onto each mesh.
The existing divergence-free Jtheta rule is retained. Optional
dev_rf_jz_snapshot in fdfdConfig loads this fixture only when
dev_Only4CalE=1 and the regular-pole path is active. With this option
omitted, native antenna construction is unchanged. The run/analysis
scripts hash frozen fixtures before and after solving and compare
actual saved Jz to the fixture. Base-mesh fixture/native equivalence
must pass before grid results are accepted.

Validated scope is the straight PEC compatible path with selector 0 and
|m|=1. Archived stepped geometry, PML, other modes and strong axis selector
8 retain their prior paths. No conclusion about global mesh convergence
follows from power closure alone; compare local complex fields and signed
deposition on independent radial and axial sequences.
