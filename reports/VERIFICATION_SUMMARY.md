# Wave 5 Strict Automated Verification Summary (All 12 Harness-Verified Batches)

Checks every saved live R JSON output against `replay_alltime_A*.json` using the strict headline-required matcher (`n_genes_tested`, `n_replaced`, `n_sig_flips`, `voom_fixed`, `wilcox_fixed`, `max_abs_delta_sig`).
*(The other 10 Wave 5 batches — `A05`, `A08`, `A09`, `A10`, `A11`, `A14`, `A15`, `A16`, `A21`, `A22` — were independently verified during Phase 3.)*

| Batch | Live Replays Checked | Pass (All Headline Metrics, tol `1e-3`) | Diffs / Missing | Status |
|---|---:|---:|---:|---|
| `A01` | 6 | 6 | 0 | **VERIFIED_PASS** |
| `A02` | 4 | 4 | 0 | **VERIFIED_PASS** |
| `A03` | 6 | 6 | 0 | **VERIFIED_PASS** |
| `A04` | 5 | 5 | 0 | **VERIFIED_PASS** |
| `A06` | 5 | 5 | 0 | **VERIFIED_PASS** |
| `A07` | 3 | 3 | 0 | **VERIFIED_PASS** |
| `A12` | 5 | 5 | 0 | **VERIFIED_PASS** |
| `A13` | 2 | 2 | 0 | **VERIFIED_PASS** |
| `A17` | 5 | 5 | 0 | **VERIFIED_PASS** |
| `A18` | 3 | 3 | 0 | **VERIFIED_PASS** |
| `A19` | 5 | 5 | 0 | **VERIFIED_PASS** |
| `A20` | 5 | 5 | 0 | **VERIFIED_PASS** |

**Total across 12 harness-verified batches:** **`54 / 54` (100.0%) pass within `1e-3` float tolerance (`50/54` bit-exact, `4/54` max `|Δ|` rounding diffs `<= 3.9e-5`), `0` integer diffs.**
