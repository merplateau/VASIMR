# Restrict common E+ partition to matched response implementations

The regular electric cell space is a geometric discretization. The separate
ion E+ partition and integral auxiliary coupling, however, have matching
implementations only for PhysicsLevel=0 (local cold) and PhysicsLevel=3
(paper E+ realization). Levels 1 and 2 must retain their previous response
paths rather than removing a cold channel without the matching replacement.

Add that explicit activation guard. No arithmetic in either tested 0/3
operator changes. The activation test covers 192 combinations of level,
mode, geometry, archived selector, outer boundary and vacuum-probe state.
Version 6.1.37 grid solves all use level 3 and remain the numerical mesh
study. Version 6.1.38 repeats both base modes and a local-cold regression;
the entire native field files, including current and RF work, must be byte
identical to the corresponding validated integral-coupling results before
the 6.1.37 grid data are associated with this unchanged level-3 operator.

This guard preserves other response implementations. It does not improve
the remaining radial resolution of the outer-plasma Er layer; the measured
mesh differences and that limitation remain in the final validation report.
