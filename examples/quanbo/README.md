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
