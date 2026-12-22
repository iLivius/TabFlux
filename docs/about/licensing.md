# Licensing

This page lists the licences of everything a TabFlux run uses. Only the TabPFN model
weights' licence reaches the results: non-commercial use only, including TabPFN's
predictions, probabilities and explanations in a run's output
([Prior Labs 2026](https://huggingface.co/Prior-Labs/tabpfn_3_5/blob/main/LICENSE),
sections 1c, 1d and 2d). A run without `tabpfn` in
[`methods.pick`](../reference/configuration.md#methods) needs neither the weights nor
their licence; every shipped configuration picks it. The linked licence texts bind; this summary does not.

## What each part allows

**Table 1.** Each part a run uses, how it reaches you, and what its licence allows and
asks, with the licence section.

| Part | How it reaches you | Licence | Use allowed | What it asks of you |
|---|---|---|---|---|
| TabFlux code (`R/`, `scripts/`, `analysis/`, the configs) | repository and image | Apache-2.0 (`LICENSE`, `NOTICE`) | any, commercial use included | in copies you pass on: include `LICENSE` and `NOTICE`, mark changed files (section 4) |
| Amplicon demo tables (`tests/data/metaflux_PRJNA562911/`) | repository and image | none: public INSDC data | any | cite the study and the processing ([Case study and demo data](citation.md#case-study-and-demo-data)) |
| cFMD (curated Food Metagenomic Data) v1.3.2 | downloaded from GitHub at run time (cFMD configurations: into `out/cfmd_cache/`) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | any, commercial use included | when sharing the data or tables made from them: credit cFMD ([Carlino et al. 2024](https://doi.org/10.1016/j.cell.2024.07.039)), link the licence, say what changed (section 3a) |
| TabPFN weights: 3.5 (`runtime.tabpfn.model_version: "v3.5"`, the default) or 2.5 (`"v2.5"`) | downloaded at the first TabPFN fit; 3.5 after you accept the licence on your Prior Labs account, 2.5 from Hugging Face (`Prior-Labs/tabpfn_2_5`) | TabPFN-3.5 License v1.0; TabPFN-2.5 License v1.1, same terms | non-commercial only, outputs included | Table 2 |
| Third-party software | in the image | each its own | running TabFlux | Table 3 |

Your own tables are in neither the repository nor the image: the container reads them
from a mounted folder, and git ignores your files in `input/`.

## TabFlux code

The Apache License 2.0 text is in
[`LICENSE`](https://github.com/iLivius/TabFlux/blob/main/LICENSE)
([Apache Software Foundation 2004](https://www.apache.org/licenses/LICENSE-2.0)), the
copyright line in `NOTICE`; the image holds both in `/work`. The image's `Apache-2.0`
label covers only this code.

## TabPFN weights

**Table 2.** What the TabPFN-3.5 License v1.0
([model card](https://huggingface.co/Prior-Labs/tabpfn_3_5)) allows, by use; the
TabPFN-2.5 License v1.1 has the same terms.

| Use | Allowed | Section |
|---|---|---|
| Testing, evaluation, internal benchmarking, academic research | yes | 1c |
| Commercial decisions, client deliverables, paid products or services based on the results | no: needs a commercial licence from Prior Labs | 1c, 2b, 2d |
| Outputs in production systems, business processes, commercial research services or revenue-generating work | no | 2d |
| Military, surveillance or biometric processing | no | 4a |
| Offering the model as a hosted service (API, SaaS), paid or free | no | 3d |
| Passing the downloaded weights on | only with the licence and Prior Labs' attribution notice; the recipient's rights come from Prior Labs directly | 3a–3b |

*Outputs* (section 1d) are predictions, scores, probabilities, recommendations,
explanations or other results; in a run, TabPFN's fold and test predictions,
probabilities, scores and, when it is the final model, SHAP values. Prior Labs may end
the licence at any time on notice (section 7b).

The licence is personal (section 2a): each user accepts it on their own Prior Labs
account ([how, and how to pass the key](../getting-started/installation.md#tabpfn-weights)).
Neither the image nor a run folder holds the weights: a saved TabPFN model is fitted again
when reused.

## Data

The amplicon demo tables were made with [MetaFlux](https://github.com/iLivius/MetaFlux)
from the reads of BioProject PRJNA562911; INSDC, the shared sequence archive of NCBI, ENA
and DDBJ, places no restriction on their use
([Brunak et al. 2002](https://doi.org/10.1126/science.298.5597.1333b);
[INSDC page](https://www.insdc.org/about-insdc/)). TabFlux changes the
[cFMD](https://github.com/SegataLab/cFMD) data on the way
([How TabFlux reads it](../cfmd/database.md#how-tabflux-reads-it)): when you share tables
made from them, say so (Table 1).

## Third-party software

**Table 3.** The main software in the 1.7.0 image and its licence (versions and uses:
[Package versions](citation.md#package-versions)).

| Component | Licence |
|---|---|
| R (base image rocker/r-ver, Ubuntu 24.04) | GPL-2 or GPL-3 |
| mlr3, mlr3learners, mlr3tuning, mlr3pipelines, mlr3hyperband, mlr3fselect, mlr3filters, mlr3viz, mlr3fairness, mlr3torch, paradox; from fixed commits: mlr3extralearners (the TabPFN learner), mlr3proba | LGPL-3 |
| the other mlr-org packages mlr3extralearners needs (fixed commits): ooplah, dictionar6, set6, param6, distr6, mlr3cmprsk | MIT |
| learner back-ends | ranger GPL-3; glmnet GPL-2; e1071 (SVM) GPL-2 or GPL-3; kknn GPL-2 or later; xgboost Apache-2.0; torch for R (MLP) MIT |
| reticulate (TabPFN's Python from R) | Apache-2.0 |
| other R packages | mostly GPL, MIT, LGPL or Apache-2.0; a few MPL-2.0, Artistic-2.0, BSL-1.0 or AGPL-3 |
| tabpfn 9.0.0 (Python) | Apache-2.0 |
| PyTorch, CUDA 12.9 build | BSD-3-Clause |
| NVIDIA CUDA libraries (installed with PyTorch) | [NVIDIA CUDA EULA](https://docs.nvidia.com/cuda/eula/index.html): proprietary, the only proprietary software in the image |
| other Python packages | mostly BSD-3-Clause, MIT or Apache-2.0 |
| Quarto | MIT; bundled tools such as Pandoc keep their own (`/opt/quarto/share/COPYRIGHT`) |

The TabPFN-2.5 conda environment (`conda/tabflux-tabpfn-gpu.yml`) installs `tabpfn`
6.0.6 instead, under the
[Prior Labs License v1.1](https://github.com/PriorLabs/TabPFN/blob/v6.0.6/LICENSE):
Apache-2.0 plus attribution (section 10) when you distribute or make available the
package, its weights, or a product or model built with them; internal benchmarking without external
communication is exempt.

!!! tip "Every R package's licence"

    This command lists each installed R package, its version and licence, as CSV:

    ```bash
    docker run --rm ghcr.io/ilivius/tabflux:1.7.0 Rscript -e 'ip <- installed.packages(fields = "License"); write.csv(ip[, c("Package", "Version", "License")], row.names = FALSE)'
    ```

## References

1. Apache Software Foundation (2004). Apache License, Version 2.0.
   <https://www.apache.org/licenses/LICENSE-2.0> (accessed 12 December 2026)
2. Brunak S, Danchin A, Hattori M, et al. (2002). Nucleotide sequence database
   policies. *Science* 298(5597):1333.
   <https://doi.org/10.1126/science.298.5597.1333b>
3. Carlino N, Blanco-Míguez A, Punčochář M, et al. (2024). Unexplored microbial
   diversity from 2,500 food metagenomes and links with the human microbiome. *Cell*
   187(20):5775–5795. <https://doi.org/10.1016/j.cell.2024.07.039>
4. Creative Commons (2013). Attribution 4.0 International (CC BY 4.0).
   <https://creativecommons.org/licenses/by/4.0/>; cFMD's copy:
   <https://github.com/SegataLab/cFMD/blob/v1.3.2/LICENSE.txt> (accessed 12 December 2026)
5. INSDC. About INSDC. <https://www.insdc.org/about-insdc/> (accessed 12 December 2026)
6. NVIDIA. CUDA Toolkit End User License Agreement.
   <https://docs.nvidia.com/cuda/eula/index.html> (accessed 12 December 2026)
7. Prior Labs (2025). Prior Labs License, Version 1.1.
   <https://github.com/PriorLabs/TabPFN/blob/v6.0.6/LICENSE> (accessed 12 December 2026)
8. Prior Labs (2025). TABPFN-2.5 License v1.1, last revised 9 December 2025.
   <https://huggingface.co/Prior-Labs/tabpfn_2_5/blob/main/LICENSE> (accessed
   12 December 2026)
9. Prior Labs (2026). TABPFN-3.5 License v1.0, last revised 9 September 2026.
   <https://huggingface.co/Prior-Labs/tabpfn_3_5/blob/main/LICENSE> (accessed
   13 December 2026)
