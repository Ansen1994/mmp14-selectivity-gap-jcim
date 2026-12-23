# F6 MMPA controls (same-document restriction)

distinct pairs crossing ¦Ä¡Ü0¡ú¦Ä¡Ý1: 184; pair¨Ctarget combinations: 241

| subset | pairs | |¦¤¦Ä|¡Ý1 | |¦¤¦Ä|¡Ý2 |
|---|---|---|---|
| all pairs | 4771 | 1723 (36.1%) | 319 (6.7%) |
| same-document anti-target | 2358 | 606 (25.7%) | 89 (3.8%) |
| same-document anti-target + MMP14 | 2334 | 592 (25.4%) | 88 (3.8%) |

A same-document pair means the two members' measurements for the pair's
largest-shift anti-target share at least one ChEMBL document (same paper/assay).
`same_doc_both` additionally requires a shared document for MMP14.
Source: F6_mmpa_pairs.csv + results/f9/family_activities_v2.json +
results/f6/chembl_CHEMBL3869_activities.csv; script scripts/f6_mmpa_controls.py.
