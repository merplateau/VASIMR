# VASIMR 6.0.23 replay unit-label correction

`6.0.23` changes no solver equation or numerical result. It corrects the
`1play_trajectory.dat` work-column header from joules to eV.

The mover stores kinetic energy as `mass/(2*q) * v^2` and electric work as
`charge_number * integral(E dot v dt)`. For singly charged ions both are in
electron-volts. The `6.0.22@1` values are therefore valid but must be read as
eV despite that executable's incorrect header comment.
