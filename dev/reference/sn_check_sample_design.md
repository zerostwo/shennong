# Check the sample design before a replicated comparison

Inspect retained sample-by-condition profiles for each cell type or
program, their pairing, model rank, residual degrees of freedom and the
directed contrast. No expression, neighborhood or program model is
fitted.

## Usage

``` r
sn_check_sample_design(
  object,
  sample_by,
  condition_by,
  contrast,
  workflow = c("pseudobulk", "abundance", "program"),
  subset_by = NULL,
  min_cells = NULL,
  design = NULL,
  method = NULL,
  assay = "RNA",
  layer = "counts",
  source_result_id = NULL
)
```

## Arguments

- object:

  A Seurat object or cell-level metadata data frame. With a Seurat
  object, pseudobulk checks use cells in the selected assay layer.

- sample_by:

  Sample or donor identifier column. For pseudobulk and program
  comparisons, the same ID on both sides denotes a repeated unit.
  Abundance requires a separate sample identifier for each condition.

- condition_by:

  Condition column.

- contrast:

  Two distinct condition labels ordered as case, control.

- workflow:

  One of `"pseudobulk"`, `"abundance"` and `"program"`.

- subset_by:

  Optional cell-type or stratum column. For abundance, supply the same
  cell-type column as in
  [`sn_test_abundance()`](https://zerostwo.github.io/shennong/dev/reference/sn_test_abundance.md)
  to include every sample in each type, including observed zeros.

- min_cells:

  Pseudobulk minimum cells per sample-condition profile in each stratum,
  equivalent to `min_cells_per_sample`. Defaults to 10.

- design:

  Optional pseudobulk fixed-effects formula or an abundance design
  accepted by the selected method.

- method:

  Workflow method. Defaults to `"DESeq2"`, `"propeller"`, or `"wilcox"`,
  respectively. The scCODA adapter supplies its own model.

- assay, layer:

  Assay and layer for pseudobulk on a Seurat object. The defaults match
  [`sn_find_de()`](https://zerostwo.github.io/shennong/dev/reference/sn_find_de.md)
  (`"RNA"` and `"counts"`).

- source_result_id:

  Optional stored cell-level program scoring result. Supply it to check
  each program's actual score coverage. Without scores a program check
  reports only the potential sample design from metadata.

## Value

A list with `summary` (one row per stratum/program), `profiles` (cell
counts, inclusion decisions and matrix row IDs), and lists named
`matrices`, `contrasts` and `formulas` aligned to summary row number.
`n_input_cells` and `n_incomplete_cells` refer to the selected source.
Sample and pair counts ending in `_before` precede the stratum and
score-coverage filters. For a valid scCODA sample layout, `estimable` is
missing until the external adapter specifies a model. For Wilcoxon and
permutation tests, the matrix describes the grouping. The result
assesses sample design only. Gene dispersion, variation in scores,
neighborhood counts and externally supplied models affect the fit.

## Examples

``` r
meta <- expand.grid(donor = c("S1", "S2", "S3"), condition = c("pre", "post"),
                    type = c("T", "B"), cell = 1:3, stringsAsFactors = FALSE)
check <- sn_check_sample_design(meta, "donor", "condition", c("post", "pre"),
                                subset_by = "type", min_cells = 2)
check$summary
#>   stratum program case control n_case_before n_control_before n_pairs_before
#> 1       T    <NA> post     pre             3                3              3
#> 2       B    <NA> post     pre             3                3              3
#>   n_case n_control n_pairs pairing rank coefficients residual_df estimable
#> 1      3         3       3  paired    4            4           2      TRUE
#> 2      3         3       3  paired    4            4           2      TRUE
#>                    reason
#> 1 sample design estimable
#> 2 sample design estimable
check$contrasts[[1]]
#>   (Intercept)  .pb_sampleS2  .pb_sampleS3 .pb_grouppost 
#>             0             0             0             1 
```
