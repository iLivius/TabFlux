# Citation

This page gives the citation for TabFlux and the references for the methods, packages
and data a run builds on. Which of these a run used depends on its configuration, and
its numbers depend on the TabFlux version
([Reproducibility](whats-new.md#reproducibility)), so a software citation names the
version that produced them
([Smith et al. 2016](https://doi.org/10.7717/peerj-cs.86)).

If TabFlux is useful in your work, please cite the software:

> Antonielli, L., & Pucher, L. (2026). *TabFlux: machine-learning classification of
> microbial community profiles* (v1.6.0). Zenodo. <https://doi.org/10.5281/zenodo.23041258>

Each release gets its own version DOI: cite the one you ran. The concept DOI,
[10.5281/zenodo.23041257](https://doi.org/10.5281/zenodo.23041257), always resolves to
the newest release; it is also what GitHub's "Cite this repository" button (APA or
BibTeX, from `CITATION.cff`) gives, so replace it with the version DOI you ran.

The version is the tag of the image you ran, for example `ghcr.io/ilivius/tabflux:1.7.0`.
Cite that tag, not `latest`, which moves to each new release. For an image pulled as
`latest`, this command prints its version:

```bash
docker image inspect --format '{{index .Config.Labels "org.opencontainers.image.version"}}' ghcr.io/ilivius/tabflux:latest
```

In a clone of the repository, `git describe --tags` names the release. The "run v1" in a
report's subtitle is `dataset.version`, your own label for the run, not the TabFlux
version.

## Which references a run needs

**Table 1.** Each part of a run, the step file that does it, the setting that turns it
on, and what to cite for it; cite the rows your run used.

| Part of the run | Step | Used when (setting: default) | Cite (group) |
|---|---|---|---|
| R, the mlr3 framework, parallel workers, the report | all; wrapper | every run | R Core Team 2026; Lang et al. 2019; Binder et al. 2021; Bischl et al. 2023; Bengtsson 2021; Xie 2026; Wickham and Xie 2025; Allaire et al. 2022 (Framework) |
| Input tables in the DADA2 layout | 05 | [`input.source`](../reference/configuration.md#input): `files` (default) | Callahan et al. 2016 (Input formats) |
| SGB profiles | 05 | SGB-level input, e.g. [`input.source`](../reference/configuration.md#input): `cfmd` | Blanco-Míguez et al. 2023 (Input formats) |
| PCA and t-SNE plots | 07; 12 after selection | every run | Aitchison 1986 (Depth normalisation); Palarea-Albaladejo and Martín-Fernández 2015; van der Maaten and Hinton 2008; Krijthe 2015 (Ordination plots) |
| Depth normalisation | 08 | [`preprocessing.normalization`](../reference/configuration.md#preprocessing) other than `none` (default `tss_log`) | Gloor et al. 2017; McMurdie and Holmes 2014; Aitchison 1986 for `tss_clr` (Depth normalisation) |
| Class balancing (SMOTE, ADASYN) | 10 | [`preprocessing.smote`](../reference/configuration.md#preprocessing): `smote` or `adasyn`, a binary target, and [`evaluation.prior_correction`](../reference/configuration.md#evaluation): `false` (default `true`: no balancing) | Chawla et al. 2002; He et al. 2008; Siriseriwan 2024 (Feature selection and class balancing) |
| Feature selection | 11; again in every outer fold with `evaluation.nested: true` | [`preprocessing.selecting`](../reference/configuration.md#preprocessing): `true` (default) | Guyon et al. 2002; Breiman et al. 1984; Zawadzki and Kosinski 2024; Becker et al. 2026a (Feature selection and class balancing) |
| Ensemble feature selection | 11 | 10 training samples or fewer | Saeys et al. 2008; Bommert and Lang 2021; Zobolas 2026 (Feature selection and class balancing) |
| Tuning, every learner | 13; 14 when nested | every run; the rule: [`execution.tuning_selection`](../reference/configuration.md#execution): `one_se` (default) | Becker et al. 2026b (Tuning); with `one_se`: Breiman et al. 1984 (Feature selection and class balancing) |
| Random forest | 13–14 | `ranger` in [`methods.pick`](../reference/configuration.md#methods) (template default) | Breiman 2001; Wright and Ziegler 2017 (Learners); Hyperband: Li et al. 2018 (Tuning) |
| TabPFN | 13–14 | `tabpfn` in `methods.pick` (template default) | Hollmann et al. 2025; Fischer et al. 2025; with `runtime.tabpfn.model_version: v3.5` (default): Jäger et al. 2026, Prior Labs 2026; with `v2.5`: Grinsztajn et al. 2025 (Learners); Kalinowski et al. 2026 (Framework) |
| XGBoost | 13–14 | `xgboost` in `methods.pick` | Chen and Guestrin 2016 (Learners); random search: Bergstra and Bengio 2012 (Tuning) |
| glmnet | 13–14 | `glmnet` in `methods.pick` | Friedman et al. 2010 (Learners); with `preprocessing.fast_tuning` on 500 or more samples and 25 or more taxa, successive halving: Jamieson and Talwalkar 2016 (Tuning) |
| SVM | 13–14 | `svm` in `methods.pick` | Cortes and Vapnik 1995; Chang and Lin 2011; Meyer et al. 2025 (Learners); tuning as for glmnet |
| kknn | 13–14 | `kknn` in `methods.pick` | Hechenbichler and Schliep 2004 (Learners); tuning as for glmnet |
| MLP | 13–14 | `mlp` in `methods.pick` (not together with `tabpfn`) | Fischer and Binder 2026; Falbel and Luraschi 2026 (Learners); random search: Bergstra and Bengio 2012 (Tuning) |
| Outer evaluation | 09, 14 | every run; [`evaluation.nested`](../reference/configuration.md#evaluation): `true` (default); grouped with [`dataset.group`](../reference/configuration.md#dataset) | Varma and Simon 2006; Cawley and Talbot 2010; Roberts et al. 2017; Bengio and Grandvalet 2004; Brodersen et al. 2010 (Evaluation) |
| Predicted class | 14, 15, 18 | `evaluation.prior_correction: true` (default) | Saerens et al. 2002 (Evaluation) |
| Calibration | 14 (fit), 18 (applied) | a binary target and `preprocessing.calibration: platt` (default) | Platt 1999 (Evaluation) |
| Intervals on a test set | 15, 18 | `evaluation.test_split` above 0, or an external test set | Efron and Tibshirani 1993 (Evaluation) |
| Fairness metrics | 06 (decided), 14, 15 | a binary target and `dataset.pta` set | Pfisterer et al. 2023 (Evaluation) |
| SHAP | 19 | [`importance.method`](../reference/configuration.md#importance): `shap` (default) | Štrumbelj and Kononenko 2014; Lundberg and Lee 2017; Molnar et al. 2018 (Explanation) |
| Permutation importance | 19 | `importance.method: perm` (`mlp` and `tabpfn` get SHAP instead) | Fisher et al. 2019; Molnar et al. 2018 (Explanation) |
| Amplicon demo data | - | `config_metaflux_demo.yaml` | Hossain et al. 2021; Antonielli 2026 (Case study and demo data) |
| cFMD data | 03, 05 | `input.source: cfmd` | Carlino et al. 2024; Blanco-Míguez et al. 2023 (Case study and demo data) |

Columns: *Step*: the file in `scripts/steps/`
([The 19 steps](../workflow/structure.md#the-19-steps)). *Used when*: the key and its
default; "every run" means no setting turns it off. *Cite*: the full entry is under
[References](#references), in the group in brackets; Becker et al. 2026a is mlr3fselect,
2026b mlr3tuning.

## Package versions

**Table 2.** The R packages a run calls for its methods, at the versions the 1.7.0 image
installs: CRAN packages from the snapshot of 15 September 2026, mlr3extralearners from a
fixed GitHub commit. The versions of R, PyTorch, tabpfn and Quarto are under
[What the image pins](../getting-started/installation.md#what-the-image-pins).

| Package | Version | What TabFlux uses it for |
|---|---|---|
| mlr3 | 1.8.0 | tasks, learners, resampling |
| mlr3pipelines | 0.12.0 | the graph in front of every learner |
| mlr3learners | 0.16.0 | the ranger, xgboost, glmnet, svm and kknn learners |
| mlr3extralearners | 1.7.0 (GitHub commit c512a29) | the TabPFN learner |
| mlr3filters | 0.9.1 | the unsupervised filters and the information-gain filter |
| future | 1.75.0 | worker processes |
| parallelly | 1.48.0 | how many cores a run may use (`num_threads: auto`) |
| knitr | 1.52 | lays out each step's output in the report |
| evaluate | 1.0.5 | records what each step prints and draws |
| reticulate | 1.47.0 | runs TabPFN's Python (TabPFN runs only) |
| zCompositions | 1.6.2 | zero replacement for the ordination plots |
| compositions | 2.0-9 | centred log-ratio for the ordination plots |
| Rtsne | 0.17 | t-SNE maps |
| smotefamily | 1.4.0 | SMOTE and ADASYN |
| mlr3fselect | 1.7.0 | recursive feature elimination, ensemble mode |
| FSelectorRcpp | 0.3.13 | information gain |
| rpart | 4.1.24 | the decision tree of the ensemble mode |
| stabm | 1.2.2 | stability of the selected taxa |
| fastVoteR | 0.0.3 | approval voting in the ensemble mode |
| mlr3tuning | 1.7.0 | tuning |
| mlr3hyperband | 1.1.1 | Hyperband, successive halving |
| ranger | 0.18.0 | random forest |
| xgboost | 3.2.1.1 | XGBoost |
| glmnet | 5.0 | glmnet |
| e1071 | 1.7-17 | SVM |
| kknn | 1.4.1 | kknn |
| mlr3torch | 0.3.3 | MLP |
| torch | 0.17.0 | MLP |
| mlr3fairness | 0.4.0 | fairness metrics (`dataset.pta`) |
| iml | 0.11.4 | SHAP and permutation importance |

A conda installation takes the current CRAN versions; `packageVersion("ranger")` in R
shows the one installed.

## References

Cite the components a run relied on. The groups follow the order of the step files;
Table 1 says which a run needs.

### Framework

- R Core Team (2026). R: A language and environment for statistical computing. R
  Foundation for Statistical Computing. <https://www.R-project.org/> — version 4.5.3 in
  the 1.7.0 image.
- Lang M, Binder M, Richter J, Schratz P, Pfisterer F, Coors S, Au Q, Casalicchio G,
  Kotthoff L, Bischl B (2019). mlr3: A modern object-oriented machine learning framework
  in R. *Journal of Open Source Software* 4(44):1903.
  <https://doi.org/10.21105/joss.01903>
- Binder M, Pfisterer F, Lang M, Schneider L, Kotthoff L, Bischl B (2021). mlr3pipelines
  – flexible machine learning pipelines in R. *Journal of Machine Learning Research*
  22(184):1–7. <https://jmlr.org/papers/v22/21-0281.html>
- Bischl B, Sonabend R, Kotthoff L, Lang M, eds. (2023). *Applied Machine Learning Using
  mlr3 in R.* CRC Press. <https://doi.org/10.1201/9781003402848>
- Bengtsson H (2021). A unifying framework for parallel and distributed processing in R
  using futures. *The R Journal* 13(2):208–227. <https://doi.org/10.32614/RJ-2021-048>
- Allaire JJ, Teague C, Xie Y, Dervieux C (2022). Quarto. Zenodo.
  <https://doi.org/10.5281/zenodo.5960048> — version 1.8.27 in the 1.7.0 image.
- Xie Y (2026). knitr: A General-Purpose Package for Dynamic Report Generation in R. R
  package version 1.52. <https://yihui.org/knitr/>
- Wickham H, Xie Y (2025). evaluate: Parsing and Evaluation Tools that Provide More
  Details than the Default. R package version 1.0.5. <https://evaluate.r-lib.org/> — the
  step runner records each step's output with evaluate, and the report lays it out with
  knitr.
- Kalinowski T, Ushey K, Allaire JJ, Tang Y (2026). reticulate: Interface to 'Python'. R
  package version 1.47.0. <https://rstudio.github.io/reticulate/> — TabPFN runs only.

### Input formats

- Callahan BJ, McMurdie PJ, Rosen MJ, Han AW, Johnson AJA, Holmes SP (2016). DADA2:
  high-resolution sample inference from Illumina amplicon data. *Nature Methods*
  13:581–583. <https://doi.org/10.1038/nmeth.3869> — the three-file layout mirrors its
  output.
- Blanco-Míguez A, Beghini F, Cumbo F, et al. (2023). Extending and improving
  metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4.
  *Nature Biotechnology* 41:1633–1644. <https://doi.org/10.1038/s41587-023-01688-w> —
  the profiles behind the SGB level.

### Ordination plots

The PCA and t-SNE plots of steps 07 and 12, made in every run. The centred log-ratio
behind them: Aitchison 1986, under Depth normalisation.

- Palarea-Albaladejo J, Martín-Fernández JA (2015). zCompositions — R package for
  multivariate imputation of left-censored data under a compositional approach.
  *Chemometrics and Intelligent Laboratory Systems* 143:85–96.
  <https://doi.org/10.1016/j.chemolab.2015.02.019> — zero replacement before the
  log-ratio.
- van der Maaten L, Hinton G (2008). Visualizing data using t-SNE. *Journal of Machine
  Learning Research* 9:2579–2605. <https://jmlr.org/papers/v9/vandermaaten08a.html>
- Krijthe JH (2015). Rtsne: T-Distributed Stochastic Neighbor Embedding using Barnes-Hut
  Implementation. R package version 0.17. <https://github.com/jkrijthe/Rtsne>

### Depth normalisation

- Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ (2017). Microbiome datasets are
  compositional: and this is not optional. *Frontiers in Microbiology* 8:2224.
  <https://doi.org/10.3389/fmicb.2017.02224>
- Aitchison J (1986). *The Statistical Analysis of Compositional Data.* Chapman & Hall.
  <https://doi.org/10.1007/978-94-009-4109-0> — the centred log-ratio: the ordination
  plots of every run, and `normalization: tss_clr`.
- McMurdie PJ, Holmes S (2014). Waste not, want not: why rarefying microbiome data is
  inadmissible. *PLoS Computational Biology* 10(4):e1003531.
  <https://doi.org/10.1371/journal.pcbi.1003531> — why TabFlux scales counts to
  proportions and never rarefies.

### Feature selection and class balancing

- Guyon I, Weston J, Barnhill S, Vapnik V (2002). Gene selection for cancer
  classification using support vector machines. *Machine Learning* 46:389–422.
  <https://doi.org/10.1023/A:1012487302797> — recursive feature elimination.
- Breiman L, Friedman JH, Olshen RA, Stone CJ (1984). *Classification and Regression
  Trees.* Wadsworth. — the one-standard-error rule, for the subset size and, by default,
  the tuned setting (`execution.tuning_selection: one_se`); the decision tree of the
  ensemble mode.
- Zawadzki Z, Kosinski M (2024). FSelectorRcpp: 'Rcpp' implementation of 'FSelector'
  entropy-based feature selection algorithms with a sparse matrix support. R package
  version 0.3.13. — the information-gain prefilter of feature selection, and
  `filtering: infogain`.
- Becker M, Schratz P, Lang M, Bischl B, Zobolas J (2026a). mlr3fselect: Feature
  Selection for mlr3. R package version 1.7.0. Zenodo.
  <https://doi.org/10.5281/zenodo.16673301> — recursive feature elimination and the
  ensemble mode.
- Saeys Y, Abeel T, Van de Peer Y (2008). Robust feature selection using ensemble
  feature selection techniques. In: *Machine Learning and Knowledge Discovery in
  Databases* (ECML PKDD 2008), Lecture Notes in Computer Science, 313–325.
  <https://doi.org/10.1007/978-3-540-87481-2_21> — the ensemble mode, used with
  10 training samples or fewer.
- Bommert A, Lang M (2021). stabm: Stability measures for feature selection. *Journal of
  Open Source Software* 6(59):3010. <https://doi.org/10.21105/joss.03010> — 10 training
  samples or fewer.
- Zobolas J (2026). fastVoteR: Efficient Voting Methods for Committee Selection. R
  package version 0.0.3. <https://bblodfon.github.io/fastVoteR/> — approval voting, 10
  training samples or fewer.
- Chawla NV, Bowyer KW, Hall LO, Kegelmeyer WP (2002). SMOTE: synthetic minority
  over-sampling technique. *Journal of Artificial Intelligence Research* 16:321–357.
  <https://doi.org/10.1613/jair.953> — binary targets, and only with
  `evaluation.prior_correction: false`.
- He H, Bai Y, Garcia EA, Li S (2008). ADASYN: adaptive synthetic sampling approach for
  imbalanced learning. *IJCNN 2008*, 1322–1328.
  <https://doi.org/10.1109/IJCNN.2008.4633969> — `smote: adasyn`, on the same
  conditions.
- Siriseriwan W (2024). smotefamily: A Collection of Oversampling Techniques for Class
  Imbalance Problem Based on SMOTE. R package version 1.4.0.

### Learners

- Breiman L (2001). Random forests. *Machine Learning* 45:5–32.
  <https://doi.org/10.1023/A:1010933404324>
- Wright MN, Ziegler A (2017). ranger: a fast implementation of random forests for high
  dimensional data in C++ and R. *Journal of Statistical Software* 77(1):1–17.
  <https://doi.org/10.18637/jss.v077.i01>
- Hollmann N, Müller S, Purucker L, Krishnakumar A, Körfer M, Hoo SB, Schirrmeister RT,
  Hutter F (2025). Accurate predictions on small data with a tabular foundation model.
  *Nature* 637:319–326. <https://doi.org/10.1038/s41586-024-08328-6>
- Jäger B, et al. (2026). TabPFN-3.5: technical report. arXiv:2609.17895.
  <https://doi.org/10.48550/arXiv.2609.17895> — the default weights
  (`runtime.tabpfn.model_version: v3.5`).
- Prior Labs (2026). TabPFN-3.5 model card <https://huggingface.co/Prior-Labs/tabpfn_3_5>
  and TabPFN-3.5 License v1.0
  <https://huggingface.co/Prior-Labs/tabpfn_3_5/blob/main/LICENSE>, accessed
  12 December 2026. Terms: [TabPFN weights](licensing.md#tabpfn-weights).
- Grinsztajn L, et al. (2025). TabPFN-2.5: advancing the state of the art in tabular
  foundation models. arXiv:2511.08667. <https://doi.org/10.48550/arXiv.2511.08667> —
  `model_version: v2.5`.
- Fischer S, Zobolas J, Sonabend R, et al. (2025). mlr3extralearners: expanding the mlr3
  ecosystem with community-driven learner integration. *Journal of Open Source Software*
  10(115):8331. <https://doi.org/10.21105/joss.08331> — the TabPFN learner.
- Friedman J, Hastie T, Tibshirani R (2010). Regularization paths for generalized linear
  models via coordinate descent. *Journal of Statistical Software* 33(1):1–22.
  <https://doi.org/10.18637/jss.v033.i01> — `glmnet`, if picked.
- Chen T, Guestrin C (2016). XGBoost: a scalable tree boosting system. *KDD 2016*,
  785–794. <https://doi.org/10.1145/2939672.2939785> — `xgboost`, if picked.
- Cortes C, Vapnik V (1995). Support-vector networks. *Machine Learning* 20(3):273–297.
  <https://doi.org/10.1007/BF00994018> — `svm`, if picked.
- Chang C-C, Lin C-J (2011). LIBSVM: a library for support vector machines. *ACM
  Transactions on Intelligent Systems and Technology* 2(3):27.
  <https://doi.org/10.1145/1961189.1961199> — `svm`, if picked.
- Meyer D, Dimitriadou E, Hornik K, Weingessel A, Leisch F (2025). e1071: Misc Functions
  of the Department of Statistics, Probability Theory Group (Formerly: E1071), TU Wien.
  R package version 1.7-17. — `svm`, if picked.
- Hechenbichler K, Schliep K (2004). Weighted k-nearest-neighbor techniques and ordinal
  classification. Discussion Paper 399, SFB 386, Ludwig-Maximilians-Universität
  München. <https://doi.org/10.5282/ubm/epub.1769> — `kknn`, if picked.
- Fischer S, Binder M (2026). mlr3torch: Deep Learning with 'mlr3'. R package version
  0.3.3. <https://mlr3torch.mlr-org.com/> — `mlp`, if picked.
- Falbel D, Luraschi J (2026). torch: Tensors and Neural Networks with 'GPU'
  Acceleration. R package version 0.17.0. <https://torch.mlverse.org/docs> — `mlp`, if
  picked.

### Tuning

- Becker M, Lang M, Richter J, Bischl B (2026b). mlr3tuning: Hyperparameter
  Optimization for mlr3. R package version 1.7.0. Zenodo.
  <https://doi.org/10.5281/zenodo.15852621> — the tuning of every learner.
- Bergstra J, Bengio Y (2012). Random search for hyper-parameter optimization. *Journal
  of Machine Learning Research* 13:281–305.
  <https://jmlr.org/papers/v13/bergstra12a.html> — random search: `xgboost`, `mlp`.
- Li L, Jamieson K, DeSalvo G, Rostamizadeh A, Talwalkar A (2018). Hyperband: a novel
  bandit-based approach to hyperparameter optimization. *Journal of Machine Learning
  Research* 18(185):1–52. <https://jmlr.org/papers/v18/16-558.html> — `ranger`.
- Jamieson K, Talwalkar A (2016). Non-stochastic best arm identification and
  hyperparameter optimization. *AISTATS 2016*, PMLR 51:240–248.
  <https://proceedings.mlr.press/v51/jamieson16.html> — successive halving: `glmnet`,
  `kknn` and `svm` with `fast_tuning` on 500 or more samples and 25 or more taxa; grid
  search otherwise.

### Evaluation

- Varma S, Simon R (2006). Bias in error estimation when using cross-validation for
  model selection. *BMC Bioinformatics* 7:91. <https://doi.org/10.1186/1471-2105-7-91>
- Cawley GC, Talbot NLC (2010). On over-fitting in model selection and subsequent
  selection bias in performance evaluation. *Journal of Machine Learning Research*
  11:2079–2107. <https://jmlr.org/papers/v11/cawley10a.html>
- Roberts DR, Bahn V, Ciuti S, et al. (2017). Cross-validation strategies for data with
  temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*
  40(8):913–929. <https://doi.org/10.1111/ecog.02881> — grouped outer folds
  (`dataset.group`, `evaluation.outer: lodo`).
- Bengio Y, Grandvalet Y (2004). No unbiased estimator of the variance of K-fold
  cross-validation. *Journal of Machine Learning Research* 5:1089–1105.
  <https://jmlr.org/papers/v5/grandvalet04a.html>
- Brodersen KH, Ong CS, Stephan KE, Buhmann JM (2010). The balanced accuracy and its
  posterior distribution. *ICPR 2010*, 3121–3124. <https://doi.org/10.1109/ICPR.2010.764>
- Saerens M, Latinne P, Decaestecker C (2002). Adjusting the outputs of a classifier to
  new a priori probabilities: a simple procedure. *Neural Computation* 14(1):21–41.
  <https://doi.org/10.1162/089976602753284446> — the predicted class: each probability
  divided by the class's share of the training samples
  (`evaluation.prior_correction: true`).
- Platt J (1999). Probabilistic outputs for support vector machines and comparisons to
  regularized likelihood methods. In: *Advances in Large Margin Classifiers*, MIT Press,
  61–74. — binary targets, `preprocessing.calibration: platt` (default); fitted in
  step 14, applied to the external test set.
- Efron B, Tibshirani RJ (1993). *An Introduction to the Bootstrap.* Chapman & Hall.
  <https://doi.org/10.1007/978-1-4899-4541-9> — 1,000 bootstrap resamples of an
  internal or external test set.
- Pfisterer F, Wei S, Vollmer S, Lang M, Bischl B (2023). Fairness audits and debiasing
  using mlr3fairness. *The R Journal* 15(1):234–253.
  <https://doi.org/10.32614/RJ-2023-034> — binary targets with `dataset.pta` set:
  differences between its groups.

### Explanation

- Štrumbelj E, Kononenko I (2014). Explaining prediction models and individual
  predictions with feature contributions. *Knowledge and Information Systems*
  41:647–665. <https://doi.org/10.1007/s10115-013-0679-x>
- Lundberg SM, Lee S-I (2017). A unified approach to interpreting model predictions.
  *NeurIPS 30.* <https://doi.org/10.48550/arXiv.1705.07874>
- Fisher A, Rudin C, Dominici F (2019). All models are wrong, but many are useful:
  learning a variable's importance by studying an entire class of prediction models
  simultaneously. *Journal of Machine Learning Research* 20(177):1–81.
  <https://jmlr.org/papers/v20/18-760.html> — `importance.method: perm`; `mlp` and
  `tabpfn` are explained with SHAP instead.
- Molnar C, Bischl B, Casalicchio G (2018). iml: an R package for interpretable machine
  learning. *Journal of Open Source Software* 3(26):786.
  <https://doi.org/10.21105/joss.00786> — Shapley values (SHAP) and FeatureImp
  (permutation importance).

### Case study and demo data

- Carlino N, Blanco-Míguez A, Punčochář M, et al. (2024). Unexplored microbial diversity
  from 2,500 food metagenomes and links with the human microbiome. *Cell*
  187(20):5775–5795. <https://doi.org/10.1016/j.cell.2024.07.039> — the curated Food
  Metagenomic Data (cFMD); release v1.3.2, the one the cFMD configurations download
  (`input.cfmd.ref`): <https://github.com/SegataLab/cFMD>
- Hossain Z, Hubbard M, Gan Y, Bainard LD (2021). Root rot alters the root-associated
  microbiome of field pea in commercial crop production systems. *Plant and Soil*
  460:593–607. <https://doi.org/10.1007/s11104-020-04779-8> — the study behind
  [the amplicon demo](../getting-started/quick-start.md#the-amplicon-demo)
  (`config_metaflux_demo.yaml`); its reads are BioProject PRJNA562911.
- Antonielli L (2026). MetaFlux: a unified short-read multi-marker amplicon and shotgun
  taxonomic profiling workflow, v2.7.0. Zenodo.
  <https://doi.org/10.5281/zenodo.24714663> — made the amplicon demo's count table from
  those reads; the tools and reference database it used are listed in
  `tests/data/metaflux_PRJNA562911/PROVENANCE.md`.

## Acknowledgements

TabFlux grew out of the **MICROSUPPRESS** project (*The role of wheat microbiomes in
stress suppressiveness*) at the AIT Austrian Institute of Technology, funded by the
Austrian Science Fund (FWF), project
[P 36288](https://www.fwf.ac.at/en/research-radar/10.55776/P36288).

Much of the road from a single notebook to v1.7.0 — the nested evaluation, the
container, the cFMD module, the step files and this documentation — was travelled with
[Claude Code](https://claude.com/claude-code). Anthropic provided six months of Claude
Max through their Open Source programme. Every line was reviewed by the authors.
