# Restore main 3f9c8d6 axis treatment

Explicit selector region9CutCellInterface=8 restores the original strong Region==10 electric equations for |m|=1 and the original staggered mode-1 boundary. Historical selectors 0..7 are retained. This is a comparison of the requested historical treatment, not a claim that it preserves the newer variational power identity.

- Er(dr/2)=Er(3dr/2), Etheta(0)=i m [1.5 Er(dr/2)-0.5 Er(3dr/2)], Ez(0)=0.
- Native Etheta-axis columns remain explicit, with the original strong equation; their residual is not folded into neighbouring Er rows through a conjugate projection.
- No standalone nodal cold-ion axis volume is injected into the new compatible field block. Cold electron cell integration and all non-axis modern material/curl/interface rules remain.
- Use the pre-regular-weak auxiliary assembly: active W/Phi satisfy 3u0-4u1+u2=0; inactive axis values vanish. Its interior equations are the existing archived auxiliary path, with all non-axis interfaces retained.
- Disable the post-branch direct warm axis feedback. Just as in old main, signed axis current/power is still recorded from the extrapolated state; it is not forcibly zeroed.
- Apply the identical strong electric rows after assembling the cold matrix, the full coupled matrix, and the Schur preconditioner. This prevents auxiliary additions or a local-symbol approximation from overwriting the restored constraints.

Boundary-row unit verification compiles the actual historical Region==10 code block from 3f9c8d6 and compares its rows exactly with the new production helper for both helicities. It also checks unrelated electric/auxiliary rows remain intact, idempotence and selector-0..7 no-op behavior. Full changed-source compilation and actual fdfd_ini input parsing pass locally. A real Intel/MKL build and fresh same-case solves are still required.

Production comparisons use the same frozen PIC density, Ti_parallel, Ti_perp, Te, flow, magnetic field, antenna parameters and PEC. The source is still the later compatible antenna; only axis treatment is reverted, not the entire code to 3f9c8d6. Retain negative work. Record both source and species powers independently even if the historical strong-row treatment does not close their balance.
