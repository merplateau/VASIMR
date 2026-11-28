# Online VASIMR RF–PIC cases

The helical cases select only m=-1. Those decks retain the finite-flow `6.0.31@9`
magnetic/antenna/injection inputs and use the compatible cell-material PEC
operator. The full-size inlet is at -0.07 m, one node downstream of the field
maximum at -0.0733333333 m. The coarse 61×101 smoke cases use every third
magnetic node and the reference physical scale. Their inlet at -0.06 m is one
coarse node downstream of the sampled maximum at -0.07 m. The 181×301 cases use the
separately audited J=8, NH=10 response fit over [2,1000] m⁻¹. The spectral gate
remains 0.8. On this discrete path the historical narrow fit failed that gate
on the full mesh in `6.1.39@1`.

| Case | Purpose |
|---|---|
| `6.1.43@1` | Online smoke, cold startup followed by Level 3 |
| `6.1.43@2` | Same smoke geometry, always cold |
| `6.1.43@3` | Full-size online PIC–Level 3, 65 RF periods |
| `6.1.43@4` | Same full-size PIC conditions, always cold |
| `6.1.43@5` | Frozen-background Level 3 field-only regression |

Online Level 3 selects the cold Maxwell response for the initial solve. The
normal RF gate and refresh schedule still apply. A completed one-period
statistical sample must pass the existing effective population threshold and
provide positive finite temperatures plus finite signed flow. The first
interior PIC plane must have at least two accepted nodes, with support within
three radial nodes of the axis. A rejected window holds the installed field
and reports its sample and support counts. The cold control opts into the same
RF background construction with `quanboPicColdControl=1` at Level 0.

Density and electron temperature are averaged from the PIC density closure
at the same sampling steps. Those density fields are evaluated by the mover
on its pre-advance state, and the ion velocity moments use the corresponding
step endpoints. Downstream densities and valid ion moments pass through.
The RF-only U/T closure fills insufficient nodes by linear interpolation over
accepted radii, with one-sided values at endpoints. Entire unsampled planes use
the closest supported axial plane. The raw PIC arrays remain available and
unmodified. Across the inlet, the RF background is mapped from the first
interior plane with the trapezoidal poloidal flux integral. The density scales
with |B|. The small mapped wall-side segment outside the anchor plasma uses a
one-sided log-density slope and endpoint moments. The number of such nodes is
recorded. A nonmonotone flux interval or undefined match fails explicitly.

`1rf_pic_refresh.dat` records actual solve numbers and exact sample endpoints.
`rf_pic_background_m<M>_solve*.bin` contains int32 `nr,nz,anchor,samples`, followed
by float64 r, z, raw and applied arrays `(nr,nz,5)` in the order n, U, Tparallel,
Tperp, Te, and the original effective count. Field/deposition audit filenames
carry the same per-case solve ID. The original mover accumulates Lorentz RF
work by field ID in `1rf_pic_applied.dat` and PIC energy channels by power
window in `1rf_pic_energy.dat`. The solver's signed frequency-domain species
deposition does not contribute a particle heat source.

## Spatial PIC ion RF work

`rec_pic_rf_spatial=1` in `&recConfig` records the same signed RF work used by
`1rf_pic_applied.dat`, split by the locations of the four RK4 stage evaluations.
The stages contribute in the 1:2:2:1 quadrature ratio. A stage is binned to the
nearest radial and axial grid node. The thread-local accumulators never enter
the particle update or the field solve. The option defaults to off.

`rf_pic_spatial_m<M>_solveNNNNNN.bin` uses little-endian int32
`schema=1,nr,nz,m,solve,level,first_step,last_step,steps`, then float64
`duration_s,ledger_J,grid_minus_ledger_J,exterior_J,exterior_abs_net_J`.
The remaining float64 arrays are `r(nr),z(nz),volume(nr,nz),work_J(nr,nz)`,
with Fortran radial index fastest. Plasma node volumes match the compatible
field audit, including axial end factors. A bin outside that plasma geometry
uses its full annular control volume and is accounted for explicitly.
Divide work by volume and duration to obtain signed W/m³. Radially sum
`work_J/duration_s` and divide by the axial control width to obtain W/m.
The diagnostic checks its full spatial integral against the same field
interval's RF ledger before writing. Outputs are tied to installed solve IDs.

`6.1.44@1` exercises this diagnostic with the coarse online smoke geometry.
`6.1.44@2` repeats `6.1.43@9` at 10 km/s, 500 A, m=-1 and with the static
electric field disabled. The only added input is the spatial recorder.

### Axisymmetric single loop (6.1.45)

- `6.1.45@1` is a 61 × 101 cold-to-kinetic PIC smoke run for the ring.
- `6.1.45@2` repeats `6.1.44@2` with an axisymmetric type-0 ring
  centred at the axial grid node 0.05333333333333334 m, nearest the
  downstream cold ion cyclotron resonance. The 500 A peak current is
  preserved by cross-section overlap integration of the unit-current source.
- `6.1.45@3` repeats the archived `6.1.44@1` helical smoke input for regression.

Variant 7 with the consistent cell axis retains the PEC curl and material
inner products. For m=0, the first radial cell uses linear transverse
electric traces and an even axial trace, with homogeneous axis values for
the cyclotron auxiliary amplitudes. The axisymmetric source has only an
azimuthal component. Level 0 and Level 3 use the same electric traces and
adjoint E+ coupling. Spatial ion RF work uses the same installed-field
windows as in 6.1.44.

### Full-length PIC beam prefill (6.1.46)

`pic_initial_beam_fill=1` in `&injectionConfig` fills the physical PIC domain
from the injection plane to the outlet with the inlet radial density
profile. The initial ion volume Maxwellian shares the inlet drift and
parallel/perpendicular temperatures. Continuous births still use the
existing flux-weighted axial inlet sampler. The cold startup uses the same
prefill density. The optional startup diagnostic `1pic_initial_beam.dat`
records actual particle counts and their weighted velocity moments.

`6.1.46@1` is the coarse single-loop smoke at the upstream boundary.
`6.1.46@2` is the 500 A production deck with the inlet at -0.5 m and a peak
inlet and prefill density of 8.2e18 m^-3.

### Upstream contraction on the compatible PEC grid (6.1.47)

A positive `wall_contraction_radius` together with `wall_contraction_z` in
`&gridConfig` adds a larger upstream bore to the coupled step geometry.
`r_var_1` remains the throat radius. The cell midpoint uses the local
bore for the dielectric and kinetic integration. A shoulder node owns
half of each neighboring axial cell for PIC and signed power diagnostics.
PIC tests segment crossings against the physical contraction aperture.

`6.1.47@1` is the coarse smoke. `6.1.47@2` uses the aligned production
contraction upstream of the magnetic peak and the broadened inlet beam.
