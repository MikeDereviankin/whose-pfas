# Data

| File | Contents |
| --- | --- |
| `PFAS_AFFF_Site_v5.csv` | 328 samples: `Sample_ID`, `General_Area` (nine sampling areas), `X_coord`, `Y_coord` (site grid, 0 to 100) and concentrations of 43 PFAS (non-detects recorded as 0). Two further columns, `Source_Type` and `Mix_Alpha`, are dropped on loading (`R/00_setup.R`) and are not used anywhere in the workflow. |
| `presentation_umap_v5.csv` | The fixed three-dimensional site UMAP (`V1`, `V2`, `V3`) for each sample, with its relative-abundance input. The workflow reads this embedding rather than recomputing it. |
| `assumed_detection_limits.csv` | Assumed method detection limit (`MDL`) and reporting limit (`RL`) for each analyte, the lowest detected value, the number of non-detects and the basis for each value. Replace with laboratory values where available. |

## Analytes by family

| Family | Analytes |
| --- | --- |
| PFCA | PFBA, PFPeA, PFHxA, PFHpA, PFOA, PFNA, PFDA, PFUnDA, PFDoDA, PFTrDA, PFTeDA |
| PFSA | PFBS, PFPeS, PFHxS, PFHpS, PFOS, PFNS, PFDS |
| Fluorotelomer sulfonates | 4:2, 6:2, 8:2 and 10:2 FtS |
| ECF precursors | FOSA, N-MeFOSA, N-EtFOSA, N-MeFOSE, N-EtFOSE, MeFOSAA, EtFOSAA |
| FTCA / FTUCA | 4:2, 6:2 and 8:2 FTCA; 6:2, 8:2 and 10:2 FTUCA |
| Replacements | HFPO-DA, PFMPA, PFMBA, DONA, 9Cl-PF3ONS, 11Cl-PF3OUdS, PFECHS, ADONA |
