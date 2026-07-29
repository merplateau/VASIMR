# VASIMR live convergence monitor

Start the read-only monitor on the Windows workstation:

```bat
monitor1.bat
```

The default address is `http://127.0.0.1:8765/`. A different port and data
root can be supplied as the first and second arguments:

```bat
monitor1.bat 8877 D:\Data
```

The page refreshes every five seconds and can switch between discovered
`X.Y.Z@N` case directories.

From a Mac connected to the same Tailscale network, forward the local-only
monitor port through SSH:

```sh
ssh -N -L 8765:127.0.0.1:8765 WINDOWS_USER@TAILSCALE_HOST
```

Then open `http://127.0.0.1:8765/` on the Mac. Stop the monitor with `Ctrl+C`
in its Windows terminal. The monitor only reads the small append-only history
and input files; it does not modify case data.
