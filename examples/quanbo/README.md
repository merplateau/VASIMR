# QuanBO-CYL Level-2 response-bank example

`argon_560khz_ti1ev_bank_v2.dat` is the compact runtime file used by the
uniform-column and coarse VASIMR smoke tests. The normalization is independent
of density and absolute frequency:

```text
d = (omega-Omega_i+i nu)/omega
kappa = |k_parallel| v_ti/omega
```

Its audited box is `-0.45 <= Re(d) <= 1`, `nu/omega=0.02`, and
`0 <= kappa <= 0.10`. The 16-state fit has peak-relative error
`3.358200894864834e-4` and relative passivity margin
`4.286899370922576e-4`.

Regenerate the compact file and its full JSON audit with:

```powershell
python src\fit_quanbo_response_bank.py `
  --detuning-min -0.45 --detuning-max 1.0 --collision 0.02 `
  --kappa-max 0.10 --states 16 `
  --detuning-samples 31 --kappa-samples 280 `
  --output examples\quanbo\argon_560khz_ti1ev_bank_v2.json `
  --fortran-output examples\quanbo\argon_560khz_ti1ev_bank_v2.dat
```

Do not use this bank when the runtime detuning or solution-spectrum gates fail.
Generate a bank for the required parameter box instead of relaxing those gates.

## Uniform-flow trial bank

`argon_560khz_ti1ev_flow20k_bank_v2.dat` is the wider 20-state bank used by
the constant-flow `U_parallel=1e4` and `2e4 m/s` straight-cylinder trials. Its
audited box is `-1.35 <= Re(d_eff) <= 1.9`, `nu/omega=0.02`, and
`0 <= |k_parallel| v_ti/omega <= 0.10`; its peak-relative error is
`3.8588905805328244e-4` and its relative passivity margin is
`1.1391295704752325e-4`.

For the uniform-flow closure, configure

```fortran
&ini
    iswitch_v_closure_type = 1
    vl_in_FDFD = 1.0d4
    iswitch_T_closure_type = 1
    till_uni = 1.0
/
&fdfdConfig
    solverType = 1
    quanboPhysicsLevel = 2
    quanboAssumeZeroParallelFlow = 0
    quanboFitFile = '...\argon_560khz_ti1ev_flow20k_bank_v2.dat'
/
```

The runtime expands the required detuning interval by
`abs(U_parallel/v_ti)*kappa_max` and refuses to extrapolate. This example is a
constant-flow Doppler study, not a statistical-flow VASIMR production model.
