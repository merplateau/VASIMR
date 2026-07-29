# SimuLive

Start the read-only monitor on the Windows workstation:

```bat
simulive.bat
```

The default address is `http://127.0.0.1:8765/`. A different port and data
root can be supplied as the first and second arguments:

```bat
simulive.bat 8877 D:\Data
```

The convergence page refreshes every five seconds and can switch between
discovered `X.Y.Z@N` case directories. The Frame page discovers numbered
snapshots and renders the former `plotType*.m` diagnostics without MATLAB:
particle positions, density, kinetic energy, deposited power, mode/species
deposition, RF fields and spectra, dielectric statistics, and magnetic fields.
All axes and color ranges are derived from the selected data.

| Former MATLAB script | SimuLive view |
| --- | --- |
| `plotTypeL.m` | Loading and total kinetic-energy histories |
| `plotTypeP.m` | Particle spatial distribution |
| `plotTypeA.m` | Axial kinetic energy and deposited power |
| `plotTypeN.m` | Ion-density profiles and 2D map |
| `plotTypeD.m` / `plotTypeD2.m` | 2D, species, and mode deposition |
| `plotTypeE1.m` / `plotTypeE2.m` | Left-hand RF field and antenna axial spectrum |
| `plotTypeS.m` | Selectable dielectric-statistic maps |
| `plotTypeBr1.m` / `plotTypeBr2.m` | Axis field and magnetic field lines |
| `plotPlasma.m` | Electron temperature, RF components, and PIC/electrostatic fields |

From a Mac connected to the same Tailscale network, forward the local-only
monitor port through SSH:

```sh
ssh -N -L 8765:127.0.0.1:8765 WINDOWS_USER@TAILSCALE_HOST
```

Then open `http://127.0.0.1:8765/` on the Mac. Stop the monitor with `Ctrl+C`
in its Windows terminal. SimuLive reads case output on demand and does not
modify case data. Large Frame files can take several seconds the first time
they are selected; parsed results are retained in a small in-memory cache.
