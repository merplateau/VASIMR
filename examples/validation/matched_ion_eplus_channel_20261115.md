# One discrete ion E+ channel for cold and kinetic response

Parent 38963934aff4fe15f6288486ceb62afad567338c (v6.1.35) retains the
regular first-cell pole space. This change addresses a second, independent
inconsistency exposed by the axial mesh study near ion cyclotron resonance.

Previously the complete cold dielectric used cell Gauss integration while
the kinetic correction inserted chi_kin - chi_cold,+ through a node
extraction C. The resulting operator contained

    M_cell(cold,+) - C^H W chi_cold,+ C.

These two terms approximate the same continuum response but do not cancel
discretely. A large cold resonant pole can amplify their quadrature error.
Source/species power can still close because both assembly and power use
the same erroneous difference. Energy closure alone does not detect this.

For exp(i*m*theta), define the local unit vector
u=(b_z,-i,-b_r)/sqrt(2), E_plus=u^H E, and
sigma_plus=-i*epsilon0*omega*chi_plus*u*u^H. Remove this rank-one ion
channel from the full cold species tensor BEFORE cell quadrature. Retain
the nonresonant ion tensor and full electron tensor on the existing cell
trace. Both cold and kinetic E+ now use the SAME C and its mass adjoint:

    K_cold = K_curl - M_cell(nonresonant) - C^H W chi_cold,+ C
    K_warm = K_curl - M_cell(nonresonant) - C^H W chi_kin C.

Replacing chi_kin by its local cold limit therefore reproduces K_cold
exactly, including on the axis. This is a partition of the physical
susceptibility before discretization, not a damping or smoothing term.
No negative kinetic work is removed. PEC and auxiliary boundary conditions,
the source, plasma profiles, fitting coefficients and solver tolerance are
unchanged. The Schur approximation, saved physical current and species
work use the same partition. Vacuum geometry audit probes explicitly turn
off material partitioning while retaining the regular pole space.

The prescribed-response tests extract the actual Fortran cell assembly and actual node injection
on a tilted inhomogeneous magnetic field. Discrete cold-limit difference
is exactly zero; changing resonant chi from 1e3 to 1e6 changes the warm
nonresonant base by 2.20e-13 relative, versus 998 without the partition.
The minimum cold absorption-energy eigenvalue is positive (8.42e-5).
The prior curl-gradient, energy-adjoint and manufactured second-order pole
checks remain required. Full complex fields and signed native deposition
are checked on independent radial and axial refinements; their measured
differences, not global power balance, determine mesh adequacy.

Scope remains the regular-pole compatible straight PEC path, |m|=1.
Historical versions, archived geometry paths, PML and other mode paths are
preserved. Validation artifacts and frozen source fixtures are archived in
D:/Data/resource/magnetic_beach_axis_consistent_20261115.

Validation scope correction (subsequent axis-control-volume study):
The zero cold-limit difference above supplies a prescribed local cold current
through C; it does not eliminate the actual auxiliary response equations.
The separate axis extrapolation in 6.1.36 still leaves a 0.00629485 relative
Schur-operator defect in that stronger test. See
axis_auxiliary_control_volume_20261115.md for the paired response correction
and actual auxiliary cold-limit verification. The channel partition remains
necessary, but is not sufficient on its own to fix the axis.
