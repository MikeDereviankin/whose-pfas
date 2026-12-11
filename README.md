# Whose PFAS?

**A comparison of dimensionality reduction and a convolutional neural network for PFAS source attribution at an AFFF fire-training site**

![R](https://img.shields.io/badge/R-%E2%89%A5%204.3-276DC3?logo=r&logoColor=white)
![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)
![Reproducible](https://img.shields.io/badge/run__all.R-~10%20min-blue)

Mike Dereviankin, McMaster University, 2026.

---

## The question

At a site impacted by aqueous film-forming foam (AFFF), the forensic question is not how much PFAS is present but whose it is. Fate and transport change a fingerprint between source and receptor, so a single release can look like several sources. This repository compares two ways of answering the question on 328 groundwater and surface-water samples (43 PFAS, nine sampling areas):

1. **Unsupervised:** multiple imputation, compositional normalization, UMAP (with PCA for comparison), end-member estimation and K-means, interpreted against a conceptual site model.
2. **Supervised:** a one-dimensional convolutional neural network (CNN) written in base R without machine-learning libraries, trained under labels with and without fate and transport.

The applied question is whether a disputed parcel east of the canal (the Vacant Land) is impacted by AFFF from the burn area.

<p align="center">
  <img src="figures/Fig04_site_map_csm_cartoon.png" width="85%" alt="Conceptual site model with the AFFF plume, groundwater flow and canal flow">
  <br><em>Conceptual site model: the AFFF plume runs from the Burn Building through Burn Storage to the canal.</em>
</p>

## Interactive 3D plume

<p align="center">
  <a href="https://mikedereviankin.github.io/whose-pfas/"><img src="figures/whose-pfas-tour.gif" width="85%" alt="Video tour of the 3D PFAS plume"></a>
  <br><em>Explore the plume in 3D: PFOS and PFBA contours, the plume body by depth, sample locations, flow paths and the fingerprint UMAP, with sliders for groundwater velocity and retardation. <a href="https://mikedereviankin.github.io/whose-pfas/">Open the interactive dashboard</a> (or download <a href="docs/index.html"><code>docs/index.html</code></a> and open it in a browser). The full-resolution <a href="docs/img/whose-pfas-tour.mp4">video tour</a> (35 s) is also included.</em>
</p>

## Key findings

| | Finding |
|---|---|
| **Fate and transport** | The mean share of AFFF precursors falls from 64% of summed PFAS at the Burn Building (n = 62) to 15% at Burn Storage (n = 47); short-chain PFCA rise from 7% to 25%. PFBA concentration roughly doubles along the plume while summed PFAS falls. |
| **Upgradient PFOS** | Median PFOS is 134,265 in the upstream canal against 39,324 at the Burn Building: a separate PFOS source lies upgradient of the site. |
| **UMAP versus PCA** | UMAP lays out the plume as one trajectory from source to canal, with the canal samples between their two end-members. PCA gives separate, partly overlapping clusters. |
| **End-members** | Raiche scree tests support four end-members; K-means recovers fresh AFFF, transported AFFF, upgradient industrial sources and a short-chain background. |
| **CNN and labels** | With transport-aware labels the CNNs reach balanced accuracy 0.95 to 0.97. With the Burn Building as the only AFFF class, they call 2 to 15% of Burn Storage AFFF, where the correct answer is close to 100%, and nothing in the output flags the error. |
| **CNN errors** | Even with expert labels the CNN assigns AFFF to upgradient Retention Pond samples, which have no AFFF release: it classifies by fingerprint resemblance, not by pathway. |
| **Canal samples** | CNN probabilities sit at 0 or 1 for 51 to 88% of canal samples: class membership, not source shares. |
| **Vacant Land** | Not AFFF-impacted. It clusters with the upgradient background, its nearest chemical neighbours are background samples, AFFF markers are at background level, and it lies across the canal from the plume. The CNN agrees (0 of 49 samples called AFFF) but supplies no reason. |

<p align="center">
  <img src="figures/Fig04_pca_vs_umap.png" width="90%" alt="PCA versus UMAP">
  <br><em>PCA (left) separates the areas; the UMAP (right) shows the transport and mixing pathways between them.</em>
</p>

<p align="center">
  <img src="figures/Fig13_naive_vs_expert_labels.png" width="90%" alt="CNN AFFF calls under expert and naive labels">
  <br><em>A CNN learns the labels it is given: transport-aware (expert) against point-source (naive) labels.</em>
</p>

## Workflow

<p align="center">
  <img src="figures/Fig02b_study_design.png" width="90%" alt="Study design">
</p>

| Step | Script | What it does |
| --- | --- | --- |
| 0 | `R/08_site_and_design.R` | PFAS primer, study design and CNN architecture figures |
| 1 | `R/01_impute.R` | Non-detects (47% of results) imputed by MICE with assumed detection limits (`data/assumed_detection_limits.csv`) and three site covariates |
| 2 | `R/02_normalize.R` | Seven transformations compared by Shapiro-Wilk; the centred log-ratio (CLR) is the most normal |
| 3 | `R/03_dimred.R` | PCA versus the site UMAP (fixed 3-D embedding, plotted as UMAP 3 by UMAP 2); 90-setting UMAP sensitivity grid |
| 4-5 | `R/04_clusters.R` | Raiche non-graphical scree tests; K-means; agreement with sampling area (ARI) |
| 6 | `R/05_fate_transport.R`, `R/08_site_and_design.R` | Change in the AFFF fingerprint with distance from the Burn Building; upgradient contribution to the canal; Vacant Land transport check |
| 7 | `R/cnn.R`, `R/06_cnn.R` | 1-D CNN in base R (three architectures); expert versus naive labels; cross-validation stratified by area and label |
| 8-9 | `R/07_mixtures_vacant.R` | Downgradient canal samples on the UMAP and in the CNNs; Vacant Land lines of evidence |

Every sample is treated as a field sample of unknown composition: no information on which samples are mixtures, or in what proportions, is used anywhere in the workflow.

### The CNN

<p align="center">
  <img src="figures/Fig06b_cnn_architecture.png" width="85%" alt="CNN architecture">
</p>

The network is written from matrix operations in base R (`R/cnn.R`): convolution kernels along the 43-analyte CLR fingerprint, ReLU, max-pooling, a dense layer and a two-class softmax, trained by gradient descent on cross-entropy loss with early stopping on a 20% validation split. Three architectures (2,770 to 11,698 weights) are compared.

## Repository structure

```
whose-pfas/
├── run_all.R                 # runs the whole workflow, raw data to every table and figure
├── R/
│   ├── 00_setup.R            # paths, analyte families, palettes, plotting theme
│   ├── 01_impute.R           # MICE imputation of non-detects
│   ├── 02_normalize.R        # Shapiro-Wilk comparison of transformations
│   ├── 03_dimred.R           # PCA, site UMAP, UMAP sensitivity grid
│   ├── 04_clusters.R         # Raiche scree tests and K-means
│   ├── 05_fate_transport.R   # fingerprint change along the flow path
│   ├── cnn.R                 # the CNN: forward pass, back-propagation, gradient descent
│   ├── 06_cnn.R              # CNN experiments: expert and naive labels
│   ├── 07_mixtures_vacant.R  # canal samples and the Vacant Land
│   └── 08_site_and_design.R  # primer, study design, CNN diagram, site questions
├── data/                     # input data (see data/README.md)
├── results/                  # CSV outputs, key_numbers.json, run_log.txt, sessionInfo.txt
├── figures/                  # PNG figures (light theme); figures/dark for slides
└── docs/                     # interactive 3D plume dashboard (index.html) and video tour
```

## Reproduce

Install R (4.3 or later) and the packages:

```r
install.packages(c("mice", "uwot", "cluster", "nFactors", "vegan", "FNN", "mclust",
                   "ggplot2", "patchwork", "ggrepel", "jsonlite"))
```

Then, from the repository root:

```bash
Rscript run_all.R      # about 10 minutes; writes results/ and figures/
```

Seeds are fixed, so a rerun reproduces every number in `results/key_numbers.json`. The two site illustrations (`Fig04_site_map_csm_cartoon.png` and `Fig11a_plume_3d_from_presentation.png`) are the author's drawings and are not generated by the code.

## Outputs

| Output | File |
| --- | --- |
| Every number quoted in the report | `results/key_numbers.json` |
| Run log and package versions | `results/run_log.txt`, `results/sessionInfo.txt` |
| Fate and transport along the flow path | `results/07_flow_path_stations.csv`, `results/07_fate_transport_spearman.csv` |
| End-members and clusters | `results/05_raiche_endmembers.csv`, `results/06_kmeans_by_area.csv` |
| CNN performance and AFFF calls | `results/08_cnn_cv_expert.csv`, `results/09_naive_labels_flow_path_called_afff.csv`, `results/10_heldout_called_afff_by_group.csv` |
| Vacant Land | `results/12_vacant_land_cnn_verdict.csv` |

## Citation

If you use this code, please cite it as described in [`CITATION.cff`](CITATION.cff):

> Dereviankin, M. (2026). *Whose PFAS? A comparison of dimensionality reduction and a convolutional neural network for PFAS source attribution at an AFFF fire-training site* (Version 1.0). McMaster University.

## License

Code is released under the [MIT License](LICENSE).

## Contact

Mike Dereviankin, School of Earth, Environment & Society, McMaster University.
