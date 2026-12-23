# Gaia DR4 Archive Audit · Option A · Pass 7 · SIGN_OFF

**All five corrections pass. No blocker remains within the requested scope.** Replacing just these five passages with their previous wording in memory reproduced the previous `main.tex` SHA-256 exactly. No other manuscript changes were detected.

| TeX line | Preview page | Verified correction |
|---|---:|---|
| 232 | 5 | The benchmark spans five orbital products. |
| 294 | 10 | Escaping the two error types repairs all three headers. |
| 307 | 12 | Figure 3d counts 12 absolute residuals above 20.0 μs, six above +20.0 μs and six below −20.0 μs. |
| 338 | 13 | The 0.0066 d and 6.58 d values are labeled median absolute offsets. |
| 421 | 15 | Bright exceeds Transition in 11 of 12 HEALPix-0 pixels. The statement appears once. The ratio changes from 3.05 to 3.01 after excluding catalogued orbital matches. |

## Package verification

All three requested SHA-256 prefixes match. The submission metadata, five figure PDFs and six frozen companion files are byte-identical to their previously recorded full digests. The POSIX USTAR contains six regular files with UID/GID 0, blank ownership names and no PAX overrides. All six match the local files and saved build inputs byte for byte.

The preview matches the saved PDF. All 27 rendered pages clear the 60 pt minimum. The smallest bottom margin is **66 pt on page 5**. The saved log has zero errors, overfull boxes or float warnings. It retains 229 underfull boxes, 13 font warnings and 45 incomplete-`\ifx` notices.

Only this verdict was overwritten. No build, Git or network operation was performed.

## Verified SHA-256 digests

```text
1976a8b5ef5c20d1e143581c63453bb3dce41a34e79f566b29b55463eaf96a47  main.tex
5dd92e2ca38c6515bb0a0163e8572d80003572b116b44251a7d2268eff36ca6e  Gaia_DR4_Archive_Audit_Preview.pdf
ce160928931657be9d974c4e560590a720f2701bf9ae83171fbbdec7ffd2d8f0  arxiv_gaia_dr4_audit_submit.tar.gz
e95cc410ee3606d9a7ca2a514afcb3e5264b8ccabb7ba930ca06e386d02caff6  ARXIV_SUBMISSION_METADATA.txt
d1f7e0d4f3c62cfeaa7a0ce7f05eea7060775a7966fbf802aa7ca71b69a5bb87  fig1_tperi_proof.pdf
5ff6f0c50abe4d83c5220e22845e4e704e73352de43b1c16d139dd97ca6b4b9c  fig2_bh1_and_phase_cdf.pdf
40732f6adaa7f59f02b8aff3801241f77cd0b4f68ae74aeaa72abbb9b43ab289  fig3_archive_defects_overview.pdf
4eb8828f8becbc8e00c9f27f177468f4d2fa20d8abc31be01e08e0798452bd33  fig4_dr3_dr4_scale_shifts.pdf
448665c7315c36a04d2b7baf29f36d924febfdeda618f408f6931d9e0c70f2e0  fig5_g13_ecliptic_and_hgca.pdf
86cf555ac32a64b97f9fc82e60c1cf0851dc53dad7f1f74e9aa991b01db9b432  dr4_metadata_rules.json
f4d48bd3b0c3cd61a96293d2564071fb976b6d93e331416f4c529d40138f7403  dr4_metadata_rules.schema.json
ab65330efc9ed0731ee121c50db4ec7dc997773e1ae5395bbe5c54c37821b2f3  dr4_client_sanitize.py
c344d48ccce469fc6d041aad33e82c2c104d258cecba3474146e8d6400c9f303  pass5_ipd_percentiles.json
a91a9c9f3634652d62cd18239ceb886fe66082659a2a61590d3fd7e9a1999e43  pass5_phase_cdf.json
0f2ea7c8dfed587fc8f438b8611e9be1c754a75b6063c3826cb571b0714c7e3e  pass5_receipts.json
89ee9df1dec7d173be57b47c62e396dba9ff712744258a86f463265539c295ce  build_arxiv_figures.py
```
