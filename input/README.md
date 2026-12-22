# input/

Your own input tables go here. The template config (`config.yaml`) reads these
three files from this folder; to keep them elsewhere, change
`input.counts_path`, `input.taxa_path` and `input.meta_path`.

| File | One row per | Columns |
|---|---|---|
| `counts.csv.gz` | feature | `feature_id`, then one raw-count column per sample |
| `taxa.csv.gz` | feature | `feature_id`, then rank columns (`Kingdom` … `Species`) and/or a `taxonomy` string |
| `meta.csv` | sample | sample IDs first (matching the count columns), the target column, grouping columns |

Plain `.csv` works as well as gzipped `.csv.gz`, but each path in `config.yaml`
must name the file exactly as saved: a plain `counts.csv` needs
`counts_path: "input/counts.csv"`. Details: *Getting started → Your own data*
in the documentation (`docs/getting-started/your-data.md`).

- Git tracks only this README here, so your data never enter the repository;
  the image build leaves the folder out too (`.dockerignore`).
- Keep the folder, even when empty: TabFlux looks for `config.yaml`, `R/` and
  `input/` to recognise the project root.
- In the container, mount this folder at `/work/input` (see the run command at
  the top of `config.yaml`).
- With `input.source: "cfmd"`, the cFMD downloads are cached in
  `input/cfmd_cache/` unless `input.cfmd.cache_dir` names another folder.
