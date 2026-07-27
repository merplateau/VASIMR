# VASIMR 6.0.15: step-interface build correction

The 6.0.14 release compile correctly rejected a dummy argument named
`FindRegion` because the same name is already use-associated from the global
module. No 6.0.14 executable or case was produced.

Version 6.0.15 renames the local dummy argument to `region_map`; the
nonconducting plasma-vacuum interface correction is otherwise unchanged.
