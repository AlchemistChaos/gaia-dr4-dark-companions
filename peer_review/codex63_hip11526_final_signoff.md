# HIP 11526 · final three-item check

**SIGN_OFF** — All three requested checks pass for receipt `f8285799aace2f25`.

1. **Boundary fit.** Replaying the Step 6 warm start and independently fitting the 2 × 1.10 M☉ case both give χ² = 192.58467, Δχ² = +124.13 at the 520 yr ceiling. Research line 113 agrees. Step 6 contains no stale global-optimum wording.
2. **Tycho comparisons.** Research lines 90–94 and AO line 40 distinguish the 138.26 yr finer-epoch Δχ² = +3.83 excluding Tycho from +6.14 at tabulated epochs. The finer reference is 68.451. The earlier 146 yr +3.38 agrees with the prior fit’s arithmetic. That comparison is historical and is absent from the new receipt. The 292.28 yr residual magnitudes reproduce at 2.71σ in RA and 2.68σ in Dec.
3. **Portability.** All six revised Red-Team scripts resolve the checkout via `Path(__file__).resolve().parents[3]`. A byte scan of 115 files across the requested scope, including all 26 Python scripts, found zero user-home paths.

Local verification only. No Git or network actions. Only this verdict was overwritten.
