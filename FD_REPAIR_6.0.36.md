FD-only mirror candidate, version 6.0.36

Base: immutable v6.0.33 (b33b4c31a1a76fccb468da9c6af5f2529df4c9be).
Selector fdfdConservativeInterface=3. Original selectors 0 and 1 remain.
Original native electric degrees of freedom and second-order Yee curl remain.
Cold tensors, cold E+ subtraction, nonlocal kinetic response and power use
four independent three-point FD sampling branches and weighted-adjoint injection.
Responses are combined after applying each branch, never by averaging input E.
No FE elements, weak Gauss integration or change of geometry/plasma/antenna.
Plasma wall normal traces contain only plasma-side edges. Normal Er may jump.
The existing truncated auxiliary bulk boundary closure is retained; this
candidate does not add a sheath/orbit wall model.

Raw rf_fd_final.bin contains native fields, four separate reconstructed fields,
signed species power and native species current. Checkpoints are marked unaccepted.
Historical point field exports explicitly use branch 1; power is the average of
four separately evaluated J.E terms. No smoothing or clipping is used.

Native matrix, work, cold subtraction, eight-pole/eight-Helmholtz and quadratic
wall trace tests pass. Global frozen-case mesh convergence is still being checked.

Interface closure: quadratic extrapolation alone failed constant normal-current
response and left a finite-amplitude boundary layer in an analytic oblique
anisotropic/vacuum test. Version 6.0.36 uses a second-order two-point wall trace
and a first-order adjacent-row FD closure that preserves constant response
under the weighted adjoint. Cylindrical coefficients include dr/(8*r).
The analytic complex field error decreases by about four per grid doubling;
both normal traces converge. Native cylindrical wall constant-response error
is below 2e-15. All cold and kinetic power uses this same closure.
