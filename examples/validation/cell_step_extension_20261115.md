# Explicit consistent-cell extension to real flowing VASIMR

Parent checkpoint: 2e84f1dfd699cd6e3fe4f99eb8fb090d191e2d96.

The straight-cylinder regular-axis and E+ integral coupling is explicitly enabled for an aligned step-shaped plasma/vacuum interface by region9CellAxisConsistent=1, with region9AuditVariant=7, region9CutCellInterface=0, PEC outer boundaries and physics level 0 or 3. Default is 0. Historical selectors including 8 remain unchanged.

The electromagnetic domain remains the full PEC cylinder; the internal expanding plasma interface is not a conducting shoulder. Electric curl and source retain the prior congruent pole projection. Scalar mass, source/feedback B and derivative H,G forms must integrate the SAME plasma cells. With explicit step opt-in, cells whose midpoint is outside the step plasma are skipped BEFORE all quadrature. This prevents vacuum cells touching expanded-plane scalar nodes from imposing an artificial derivative penalty. B and adjoint B^H use the same 5x5 quadrature. The positive derivative rule is unchanged. Interfaces must align with radial/axial cell faces; new inputs are rejected otherwise. Auxiliary outer PEC and the proven pole regularity are retained.

Tests: 384 actual predicate combinations preserve default paths and scope. Arbitrary complex electric/auxiliary work with tilted B, nonuniform density/drift and anisotropic T agrees with actual assembled feedback for both m signs to 8e-16 relative error. Real-PIC-flow 61x101 diagnostic warm solve: raw residual 7.5421921e-8 and relative source/work gap 5.6070943e-8. Local cold control: residual 2.847677e-14, power gap 3.81e-13. These are algebra/control tests, not mesh convergence.

Production runs use fresh 6.1.39 identities, archived 6.1.33@13/14 Gaussian-tail physical inputs and antenna, unchanged full 181x301 mesh, actual PIC flow/T, and zero initial guess. Backgrounds and source are checked against archived native results. Signed work, including negative ion bands, is retained. Existing straight-case global radial Er convergence is not claimed by this extension.
