# Local Side-Chain Packing Beats Global Spectral Graph Operators in Zero-Shot Protein Fitness Prediction

**Author:** Andrés Sebastián Pirolo (Independent Researcher, Buenos Aires, Argentina)  
**ORCID:** [0009-0004-3899-1222](https://orcid.org/0009-0004-3899-1222)  
**Version:** 4.0 (December 5, 2026)  
**Concept DOI:** [10.5281/zenodo.24881771](https://doi.org/10.5281/zenodo.24881771)  
**Contact:** `andrespirolo@gmail.com`

## Overview
This archival package accompanies the manuscript *"Local Side-Chain Packing Beats Global Spectral Graph Operators in Zero-Shot Protein Fitness Prediction: A 2.47-Million-Variant Biophysical Audit of ProteinGym v1.3"*.

### Key Findings (217/217 ProteinGym v1.3 Assays, 2,465,767 Variants, 186 Unique UniProts)
- **Global spectral audit (688,906 single mutants):** Inverse Moore--Penrose Laplacian diagonal (`1/L+_ii` / GNM stiffness) underperforms local `WCN_CA_12A` (`+0.3004` vs `+0.3166`, `p = 3.29e-5`) and contributes `0.0000` incremental gain (`p = 0.303`) when added to local packing + pLDDT + BLOSUM62.
- **Untrained local biophysical baseline (`BurB62`):**
  ```
  S(m) = sum_{k in m} WCN_{Cbeta, 12A}(i_k) * (BLOSUM62(wt_k, mt_k) - c)
  ```
  - Runs all **2,465,767 variants in 85.8 s on a single CPU** (0 neural weights, 0 MSA, 0 GPU, 0 NaNs).
  - **Leave-One-UniProt-Out CV (186/186 folds select `c=6`):** `Official_PG = +0.4100` (`RawMean = +0.4270`), outperforming LOUO-optimized weighted additive (`+0.4018`) on `131/186` proteins (`p_Uni = 6.90e-12`).
  - **Leaderboard audit (98 official models):** Fixed `c=4` (`+0.4047`; ROC-AUC `0.7261`) beats `46/98` models (`CB_BurRaw_Eq12 = +0.4063` beats `49/98`), significantly outperforming ProteinMPNN (`p_Uni = 9.25e-13`) and MIF (`p_Uni = 1.29e-3`), and matching ESM-1b (`p_Uni = 0.351`), EVmutation (`p_Uni = 0.509`), and MIF-ST (`p_Uni = 0.755`) within 95% UniProt-cluster bootstrap CIs.
  - **Tier-0 pre-filter recall (217/217 single-mutant assays, `c=6`):** Discarding the bottom 50% retains **67.9%** of experimental top-20% variants (raw 67.5%; vs 50% random) and **66.1%** of top-10% variants; keeping top 30% retains **45.9%** of top-20% (1.53x enrichment).
  - **Universal Complementarity Booster (v4.0, 12/12 official models, strictly single mutants `d=1`, 186 UniProts LOUO):** Adding `BurB62_c6` significantly boosts all 12/12 models across every paradigm: `ESM-2 650M` (`+0.413 -> +0.479`), `GEMME` (`+0.439 -> +0.480`), `SaProt 650M AF2` (`+0.456 -> +0.502`), `ProSST-20` (`+0.444 -> +0.507`), and #1 `VenusREM` (`+0.526 -> +0.547`, `p_Uni = 6.06e-5` vs `+Add`, `p_Uni = 7.36e-3` vs `+WCN`).
  - **Documented limitations:** Strong on single mutants (`0.3985`) and Stability (`0.492-0.495`), degrades on epistatic double mutants (`0.2865`) and monomeric Binding (`0.344`).

## Quick Reproduction
```bash
pip install numpy scipy pandas scikit-learn
python3 score_proteingym_v13.py --cutoff 12.0 --offset 6.0
```

## Licensing
- **Manuscript (`Pirolo2026_Local_Packing_ProteinGym_v4.0.pdf`, `.tex`, figures):** Licensed under **Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0)**.
- **Source Code & Scripts (`.py`):** Distributed as *source-available, free for noncommercial academic and educational use* under the **PolyForm Noncommercial License 1.0.0** (`LICENSE_POLYFORM_NONCOMMERCIAL_1.0.0.txt`).
- **Academic Courtesy:** Researchers citing or extending this work are warmly invited (strictly as an academic courtesy, not a legal restriction) to notify `andrespirolo@gmail.com`.
