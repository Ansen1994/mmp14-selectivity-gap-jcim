# F9k — lesion type (lytic vs mixed), descriptive only

Nine-patient test set: lytic 6 vs mixed 3; C(9,3)=84 assignments, smallest
attainable exact p = 0.0119. Reported descriptively; no multiplicity correction,
and no claim of association. Across the 11 BC patients with a record the split
is 8 lytic vs 3 mixed (BC_12 is missing).

| variable | mean mixed | mean lytic | diff | Cliff's d | permutation p |
|---|---|---|---|---|---|
| MMP14 | 0.0611 | 0.0787 | -0.0176 | -0.056 | 0.845 |
| sc_invasion_ecm | 0.0216 | 0.0331 | -0.0115 | +0.222 | 0.893 |
| sc_emt | 0.0585 | -0.0063 | +0.0647 | +0.444 | 0.393 |
| sc_osteomimicry | 0.0224 | 0.0058 | +0.0166 | +0.222 | 0.559 |
| sc_proliferation | 0.0871 | -0.0022 | +0.0892 | +0.889 | 0.024 |
| sc_hypoxia | 0.0304 | -0.0392 | +0.0696 | +0.333 | 0.536 |
| sc_ifn_response | 0.0066 | 0.0737 | -0.0671 | -0.222 | 0.441 |
| sc_basal_stem | -0.0768 | -0.0469 | -0.0300 | +0.222 | 0.952 |

Source: `scripts/f9k_lesion_group.py`; clinical field `Lesion` from
`Table S1 patient infor_corrected_2026-10.xlsx`.
