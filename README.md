## Note
This tool is currently under development. 


12/6/2026

GRM has been fixed in version 0.2.5.9.

10/15/2026

The inflation bias has been fixed in version 0.2.5.9, under the exact same docker with tag Latest.

10/11/2026


We've noticed a potential inflation while beta G and beta C are very large, we are investigating the issue and will update the software as soon as possible. 

CASTIE is an R package developed with Rcpp for scalable and accurate
context-dependent eQTL mapping for single-cell studies.

Please see [https://yijia0802.github.io/CASTIE_doc/](https://yijia0802.github.io/CASTIE_doc/) for how to run CASTIE.

## Installation

### 1. Docker or Singularity/Apptainer (recommended)

Pull the Docker image:

```bash
docker pull yijia0802/castie:Latest
```

On an Apple Silicon Mac, run it with `--platform linux/amd64`. Intel/AMD Linux
machines generally do not need that option.

On an HPC system, create a Singularity/Apptainer image directly from Docker
Hub:

```bash
apptainer pull CASTIE.sif docker://yijia0802/castie:Latest
```

Use `singularity pull` instead if your system provides Singularity rather than
Apptainer. The image contains CASTIE, all dependencies, command-line scripts,
and the simulated tutorial.

### 2. Install from source with Pixi

Install [Pixi](https://pixi.sh/), then clone and build CASTIE:

```bash
git clone https://github.com/ZhouLabGenetics/CASTIE.git
cd CASTIE
pixi install
pixi run build
pixi run test
```

Use a current Pixi release. If an older installation reports `expected a
string, found table` while reading `platforms`, update it with `pixi
self-update` and retry.

Run CASTIE scripts from the source tree with `pixi run Rscript`, for example:

```bash
pixi run Rscript extdata/step1_fitNULLGLMM_qtl.R --help
```

Alternatively, activate the environment once. The CASTIE Step scripts are
added to `PATH` automatically:

```bash
pixi shell
step1_fitNULLGLMM_qtl.R --help
```

## Quick tutorial

A deterministic simulated-data tutorial runs Steps 1–4. With Docker:

```bash
bash tutorial/run_tutorial.sh
```

With a Pixi source installation:

```bash
bash tutorial/run_tutorial_with_pixi.sh
```

The tutorial generates a small cell-level count phenotype and PLINK genotype
dataset, then runs CASTIE Steps 1–4. Results are written to `tutorial/output/`.
See [`tutorial/`](tutorial/README.md) for Docker and Singularity/Apptainer
instructions that do not require cloning the repository.

## Version Updates

### Full and sparse GRM fits: exact, batched G×context tests

For a repeated-cell count model fit with a sparse genetic relationship matrix,
use `--useGRMtoFitNULL=TRUE` and `--useSparseGRMtoFitNULL=TRUE` together with
the GRM and its sample ID file. The default `--tauInit=0,0` now initializes the
required number of components automatically. Step 1 uses a GRM-aware PCG
solve, not the independent-donor SMW shortcut. No manual solver flag is
needed. For repeated-cell G×context tests, Step 2 now uses the fitted
covariance to condition on the genotype main effect **with or without a GRM**.
It uses the same Step 1 per-context sandwich flags in either case: model-based
variance if off, donor-clustered HC1 if on. G×context variance ratios are not
used; the separate static genotype test has not changed.

New Step 1 models save the donor kernel. For GRM G×context scans, set
`--LOCO=FALSE` explicitly in both steps; no extra engine flag is required.
For an older sparse-GRM model
that records GRM use but lacks the kernel, provide the original GRM, its
sample-ID file and the original relatedness cutoff. Do not substitute
`spSigma` or a thresholded GRM for a full-GRM fit. Missing fit provenance,
unsupported covariance models and GRM-LOCO interaction testing produce errors, not
approximate results. A dense full donor GRM can require substantial memory;
the independent-donor scan's speedup does not imply the same speed with related donors.

For eligible GRM fits, Step 2 now solves for the genotype and its context
interactions together, once per variant. Existing compatible Step 1 outputs
can be reused. To run the scalar reference instead, set
`CASTIE_GXC_GRM_BATCH=0` in the environment. The per-context sandwich decisions
and the conditional test are unchanged. See the [engine notes](docs/gxe_donor_aggregation.md)
for when batching is used.

For a static Poisson scan (omit `--dynamicCovarColList`), a full PLINK GRM
supports `--LOCO=TRUE` or `FALSE`. Match the setting in Step 2. With
`--isLowMemLOCO=TRUE`, use `<prefix>_chrN.rda` for chromosome N, or
`<prefix>_noLOCO.rda` for a non-LOCO scan. The static test retains its
Step 1 variance-ratio file.

To validate a build, run these from the source root with the patched package
installed:

```bash
pixi run Rscript --vanilla tests/sparse-grm-step1.R
pixi run Rscript --vanilla tests/exact-grm-gxc.R
pixi run Rscript --vanilla tests/static-full-grm-kernel.R
pixi run Rscript --vanilla tutorial/validate_sparse_grm_step1.R
pixi run Rscript --vanilla tutorial/validate_exact_grm_gxc.R
pixi run Rscript --vanilla tutorial/validate_static_full_grm.R
```

### Version 0.2.5.9

- Fixed inflation of the dynamic (GxE) test conditioned on the marginal
  genotype effect when both the genotype and context main effects are strong.
  `Var(T_G)`, `Cov(T_GE, T_G)`, and `Var(T_GE)` are now calculated exactly
  from the fitted null-model covariance instead of using the previous
  variance-ratio approximation.
- Added a donor-aggregate engine that evaluates the same exact statistic from
  donor-level sufficient statistics, avoiding repeated cell-level covariance
  solves in Step 2.
- Existing Step 1 model files can be reused. The main-effect test and its
  variance ratio are unchanged.
- Added Step 2 options `--gxe_conditioning=model|varratio` and
  `--gxe_modelcond_engine=donor|cell`. Exact model conditioning and the donor
  engine are the defaults; unsupported models fall back to the legacy
  variance-ratio path with a warning.
- Fixed the legacy variance-ratio indexing path and ensured single-variant
  text results are flushed before Parquet conversion.

See [`docs/gxe_donor_aggregation.md`](docs/gxe_donor_aggregation.md) for the
mathematical details and validation commands.

### Version 0.2.5.8

- fixed beta

### Version 0.2.5.7

**Step 1 (`step1_fitNULLGLMM_qtl.R`) — new flags:**

| Flag | Type | Default | Description |
|------|------|---------|-------------|
| `--smwCacheMemLimitMB` | numeric | NA | Skip the SMW cache and fall back to per-vector Sigma solves when estimated cache size exceeds this many MB. Useful to bound peak memory on large datasets |
| `--isWriteReport` | logical | FALSE | Save a fitting report (solver used, convergence, offset flag) to a `report/` subdirectory next to `outputPrefix` |

**Step 2 (`step2_tests_qtl.R`) — new flags:**

| Flag | Type | Default | Description |
|------|------|---------|-------------|
| `--output_format` | character | parquet | Output format for association results: `parquet` or `txt` |

**Usage examples:**
```bash
# Step 1 with memory-bounded SMW cache and fitting report
step1_fitNULLGLMM_qtl.R --smwCacheMemLimitMB=8000 --isWriteReport=TRUE ...

# Step 2 writing plain text output instead of parquet
step2_tests_qtl.R --output_format=txt ...
```
### Version 0.2.5.2

- Updated to pixi installation
