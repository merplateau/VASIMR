# VASIMR 6.0.11 - Device Guard-safe release finalization

## Incident

The `v6.0.10` source, manufactured regressions, `/check:all` build, and
two-period hybrid-target runtime smoke all passed. Its immutable release EXE
was nevertheless rejected before solver initialization:

```text
Code Integrity event 3077
Policy: VerifiedAndReputableDesktop
Reason: did not meet Enterprise signing level requirements
```

The `6.0.10@1` output directory was never created.

Read-only diagnosis showed that an executable written directly by the trusted
Intel compiler carried the OS-managed extended attribute
`$KERNEL.PURGE.ESBCACHE` and executed normally. `compile1.bat` previously built
the executable under `tmp` and finalized it with `cmd.exe move`; the moved file
no longer carried that system attribute and Device Guard rejected it. Copying
the rejected executable elsewhere did not restore trust.

## Change

`compile1.bat` now writes the executable directly to its already validated,
previously nonexistent final `bin` path. It retains all prior release guards:

- clean worktree;
- matching annotated tag and HEAD commit;
- refusal to overwrite an existing executable or manifest;
- SHA256 calculation and immutable manifest;
- removal of partial output on compile, hash, or manifest failure;
- final read-only executable and manifest.

The manifest alone continues to use a temporary path before finalization.
No security policy, system setting, or trust attribute is modified or copied by
the build script; the OS remains solely responsible for assigning trust to the
compiler output.

## Physics identity

The solver physics is unchanged from `v6.0.10`. This patch exists only because
the changed release-finalization path produces a different traceable artifact
and therefore requires a new commit, annotated tag, executable hash, and case
namespace.
