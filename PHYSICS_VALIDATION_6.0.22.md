# VASIMR 6.0.22 replay and convergence validation

## Scope

Version 6.0.22 makes frozen-field replay suitable for particle-level RF-work
diagnostics and changes automatic convergence to a shorter stability window.

## Frozen/replay lifecycle

- `iswitch_frozen_field=1` records `replay_field.bin` after a graceful main-loop exit.
- `dev_only_replay=1` with `iswitch_frozen_field=0` retains the legacy replay-only path.
- Enabling both runs the coupled case first, records the final field, reloads the
  serialized artifact, and then runs trajectory replay in the same case directory.
- `iswitch_play_trajectory=1` can also request the post-run replay path.
- `replay_max_particles` limits the representative replay population (default 4096).
- `replay_record_stride` limits text-output cadence (default 5 PIC steps).

Replay now uses `push_RK4_particle`, the production stage-consistent RK4 field
interpolation and work quadrature. `1play_trajectory.dat` reports interval and
cumulative RF, electrostatic, and numerical work for each stable particle ID.

## CV3/S3 convergence

The existing `CV/S` metrics remain a 20-loading-sample diagnostic. New `CV3/S3`
metrics use the latest seven samples, approximately one third of the long window.
Automatic convergence now requires:

1. at least seven valid loading samples;
2. `CV3 < convergeGateCV` and `S3 < convergeGateS`; and
3. the gate to remain satisfied for `convergeGateTrf` RF periods.

Both long and short metrics are printed and recorded in
`1online_diagnostics.dat`; the console marks `CV3` as the convergence metric.

## Validation

- Intel ifx debug build with runtime checks: PASS.
- `src/check_replay_short_convergence.py`: PASS.
- `src/check_mirror_outcome_work.py`: PASS, including the new 87-column online schema.
- Python syntax checks for SimuLive, plotting, and case summary tools: PASS.

The release production case is a 1500 A Ar replay counterpart of `6.0.21@22`.
