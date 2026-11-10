# VASIMR uniform-flow counterfactual

This independent build starts from the archived paper commit
4677ed1793cc838ae75d1821512bf5fee105eb06. The only numerical-source edit
replaces the assertion that the prescribed drift must be nonuniform with
a diagnostic accepting uniform drift. The Maxwell matrix, Doppler operator,
thermal response, fitting checks, geometry checks and boundary conditions
are unchanged. Density, temperatures and magnetic geometry come from the
same frozen paper background. All parallel drift values are set to 1000 m/s.

The original 6.0.25@10 inputs, outputs, resources and executable are retained.
The failed 6.0.25@11 attempt is also retained. New results use 6.0.30@1.
Compilation and runtime checks are recorded with the new case.