# Retrieve measured-cell coverage of features in physical assay layers

Measurements and denominators refer to each physical layer
independently. Values count as nonzero when finite and different from
zero, including negative values in transformed layers. Sparse implicit
zeros are measured when their row and column both belong to the layer.
Missing or infinite entries, absent features, and cells outside the
layer are unmeasured.

## Usage

``` r
sn_get_feature_coverage(
  object,
  features,
  assay = NULL,
  layer = NULL,
  sample_by = NULL,
  group_by = NULL
)
```

## Arguments

- object:

  A Seurat object.

- features:

  Unique, non-empty row names to look up, in the requested order.

- assay:

  One assay name. Defaults to the active assay.

- layer:

  One or more exact physical layer names, or NULL for every layer.

- sample_by, group_by:

  Optional single metadata column names for reporting coverage within
  each observed sample/group combination. Missing group labels form
  their own strata. With no grouping, all object cells are pooled.

## Value

A tibble with one row per layer, stratum and requested feature.
`feature_present` indicates physical row membership. `n_cells` counts
object cells in the stratum and `n_layer_cells` counts those with a
column in this layer. `n_measured` counts finite measurements, including
zero. `fraction_measured` is `n_measured / n_cells`. `n_nonzero` and
`fraction_nonzero` (denominator `n_measured`) are NA for zero measured
cells. A cell in multiple layers contributes once to each layer's own
row.

## Examples

``` r
if (requireNamespace("SeuratObject", quietly = TRUE)) {
  counts <- matrix(c(0, 4, 2, 0), 2,
                   dimnames = list(c("CD3D", "NKG7"), c("cell1", "cell2")))
  obj <- SeuratObject::CreateSeuratObject(counts)
  sn_get_feature_coverage(obj, c("CD3D", "MISSING"), layer = "counts")
}
#> Warning: Data is of class matrix. Coercing to dgCMatrix.
#> # A tibble: 2 × 12
#>   assay layer  sample group feature feature_present n_cells n_layer_cells
#>   <chr> <chr>  <chr>  <chr> <chr>   <lgl>             <int>         <int>
#> 1 RNA   counts all    all   CD3D    TRUE                  2             2
#> 2 RNA   counts all    all   MISSING FALSE                 2             2
#> # ℹ 4 more variables: n_measured <int>, n_nonzero <int>,
#> #   fraction_measured <dbl>, fraction_nonzero <dbl>
```
