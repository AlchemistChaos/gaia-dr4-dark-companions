# Wave 10A · final sign-off v3

**SIGN_OFF** — All three requested checks pass for the reviewed local package.

1. **Portability and JSON.** No user-home paths across 21 scripts, 14 JSON receipts and two Markdown files. All 14 receipts passed strict parsing and serialization. All 14 PR #8 reproduction files exist, including the relative-root fetch helper and tile map. The six primary/secondary records match FITS HDU 1 for both CROWDSAP and FLFRCSAP. Sector 2/69/107 CROWDSAP is 0.99909/0.99812/0.99790.
2. **ApJL Letter submission (`TIC 134100174`).** Replaying the saved float64 vectors and jitters gave zero difference for all four scores. M0 and fixed M2 χ² are 149.571085 and 2298.283092. Two-stage and alternating Δ(−2 ln L) are +149.51066 and +149.45380. The 80 draws reproduce BTJD 1581.93719 and 80/80 concealment. The obsolete 350-year and Gaia descriptions are gone from p3c/p2. The submitted TeX and three figure PDFs match the local submission tar byte for byte.
3. **TIC 34040424 and PR #8.** The signed-off fit receipt and NPZ are unchanged, with identical preferred vectors. The legacy entry point delegates to the polish driver. The research note and PR use the adopted 0.15 Gaia-band caps, distinguish observed turnaround from inferred crossing, and report correlated velocities and the 20.8561399 d linear ephemeris. The χ² components and orbital elements agree with the receipt. The figure uses S96’s total impact uncertainty 0.0392. The WebP is 140.64 KiB.

The preserved fit receipt’s older “explicitly rejected” wording is stronger than the evidence. Use the revised public wording “strongly disfavored” for the uncapped mirror.

SHA-256 prefixes — defense `ee8642cf0773ada8`, fit `e2c5a47376f17fb4`, NPZ `4cebe4f48db677b2`, PR `8c667d3ee3222632`. Local checks only. No Git or network actions. Only this verdict was overwritten.
