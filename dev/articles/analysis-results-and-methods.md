# Manage stored results and backend availability

This guide covers backend discovery, result validation, storage, export,
and migration. For a first analysis, use [Get
started](https://zerostwo.github.io/shennong/dev/articles/get-started.md).

Shennong separates method discovery from method execution. The registry
shows the preferred backend, its requirements, whether the adapter has
been implemented, and whether the current machine can run it. A method
can therefore remain visible in the roadmap without being misrepresented
as available.

## Discover methods before running a workflow

``` r

library(Shennong)

method_table <- sn_list_methods("trajectory")[, c(
  "name", "default", "implemented", "available", "runtime", "package"
)]
knitr::kable(method_table)
```

| name      | default | implemented | available | runtime | package   |
|:----------|:--------|:------------|:----------|:--------|:----------|
| slingshot | TRUE    | TRUE        | FALSE     | r       | slingshot |
| monocle3  | FALSE   | TRUE        | FALSE     | r       | monocle3  |
| palantir  | FALSE   | TRUE        | FALSE     | pixi    | Shennong  |

``` r


sn_get_method_status("slingshot", task = "trajectory")
#> $method
#> [1] "slingshot"
#> 
#> $task
#> [1] "trajectory"
#> 
#> $available
#> [1] FALSE
#> 
#> $runnable
#> [1] FALSE
#> 
#> $implemented
#> [1] TRUE
#> 
#> $conformance_status
#> [1] "unassessed"
#> 
#> $reason
#> [1] "Optional R package 'slingshot' is not installed."
#> 
#> $runtime
#> [1] "r"
#> 
#> $package
#> [1] "slingshot"
#> 
#> $environment
#> [1] NA
#> 
#> $default
#> [1] TRUE
#> 
#> $install_action
#> [1] "BiocManager::install('slingshot')"
#> 
#> $input_requirements
#> $input_requirements[[1]]
#> [1] "reduced dimensions"
#> 
#> $input_requirements[[2]]
#> [1] "cluster labels"
#> 
#> $input_requirements[[3]]
#> [1] "optional start/end states"
#> 
#> 
#> $outputs
#> $outputs[[1]]
#> [1] "pseudotime"
#> 
#> $outputs[[2]]
#> [1] "lineage weights"
#> 
#> $outputs[[3]]
#> [1] "principal curves"
#> 
#> $outputs[[4]]
#> [1] "diagnostics"
#> 
#> 
#> $supports
#> $supports$branching
#> [1] TRUE
#> 
#> $supports$large_data
#> [1] TRUE
#> 
#> 
#> $cpu_gpu
#> [1] "CPU"
#> 
#> $citation
#> [1] "Street et al. BMC Genomics 2018"
```

Use `implemented` to distinguish a shipped Shennong adapter from a
roadmap entry. Use `available` to determine whether its optional R
package, executable, or pixi runtime is present in the current
environment. Installation is always explicit; discovery never installs
software.

## Inspect the complete result

New workflows store results with one versioned contract. This example
runs QC assessment on the bundled PBMC example, stores the result on a
Seurat object, and validates the stored envelope. No local fixture is
required. Tables, embeddings, graphs, models, diagnostics, warnings,
parameters, input summaries, and provenance have stable locations.

``` r

data("pbmc_small", package = "SeuratObject")
object <- pbmc_small
object <- sn_assess_qc(
  object,
  result_id = "example_qc",
  return_object = TRUE,
  verbose = FALSE
)

result <- sn_get_result(object, "qc_assessment", "example_qc")
sn_validate_result(result, error = FALSE)
#> $valid
#> [1] TRUE
#> 
#> $errors
#> character(0)
#> 
#> $warnings
#> character(0)
#> 
#> attr(,"class")
#> [1] "sn_result_validation" "list"
result[c("schema_version", "analysis_type", "result_id")]
#> $schema_version
#> [1] "2.0.0"
#> 
#> $analysis_type
#> [1] "qc_assessment"
#> 
#> $result_id
#> [1] "example_qc"
result$tables$primary |> head()
#>          sample n_cells median_nCount median_nFeature median_percent_mt
#> 1 SeuratProject      80           180            51.5                NA
#>   failed_qc_fraction doublet_fraction zero_count_fraction library_score
#> 1                 NA               NA                  NA             0
#>   stress_score qc_score qc_label
#> 1           NA        0     poor
result$tables$overall
#>   n_samples n_cells qc_score qc_label retention_fraction
#> 1         1      80        0     poor                 NA
#>   low_quality_removed_fraction doublet_removed_fraction
#> 1                           NA                       NA
```

For schema 2, `schema_version`, `analysis_type`, and `result_id` are
part of the result’s identity rather than descriptive labels.
[`sn_get_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_result.md)
checks that the embedded type and ID agree with the physical keys under
which the result is stored. The canonical `tables$primary` must also be
a data frame with at least one column and no duplicate column names. All
33 built-in analysis types register their own minimum primary-table
semantics: identity columns, keys, data types, finite/range checks, and
relevant cross-row rules such as fate probabilities summing to one. A
copied or hand-edited payload whose identity, table shape, or scientific
invariants no longer match its storage location therefore fails closed
instead of being returned under the wrong name.

## Store, discover, and retrieve from Seurat

For return flags, table filtering, ID selection, and intentional
replacement, start with [Parameters and
results](https://zerostwo.github.io/shennong/dev/articles/parameters-and-results.md).
The example below copies one validated result under a new ID, retrieves
it, then deletes the copy. It leaves the original analysis in place.

``` r

object <- sn_store_result(
  object,
  type = "qc_assessment",
  result = result,
  result_id = "qc_copy"
)

sn_list_results(object)
#> # A tibble: 2 × 8
#>   collection       type       result_id analysis method created_at n_rows source
#>   <chr>            <chr>      <chr>     <chr>    <chr>  <chr>       <int> <chr> 
#> 1 shennong.results qc_assess… example_… qc_asse… unkno… 2026-12-0…      1 NA    
#> 2 shennong.results qc_assess… qc_copy   qc_asse… unkno… 2026-12-0…      1 NA
sn_list_results(object, type = "qc_assessment")
#> # A tibble: 2 × 8
#>   collection       type       result_id analysis method created_at n_rows source
#>   <chr>            <chr>      <chr>     <chr>    <chr>  <chr>       <int> <chr> 
#> 1 shennong.results qc_assess… example_… qc_asse… unkno… 2026-12-0…      1 NA    
#> 2 shennong.results qc_assess… qc_copy   qc_asse… unkno… 2026-12-0…      1 NA
sn_list_results(object, include_artifacts = TRUE)
#> # A tibble: 2 × 8
#>   collection       type       result_id analysis method created_at n_rows source
#>   <chr>            <chr>      <chr>     <chr>    <chr>  <chr>       <int> <chr> 
#> 1 shennong.results qc_assess… example_… qc_asse… unkno… 2026-12-0…      1 NA    
#> 2 shennong.results qc_assess… qc_copy   qc_asse… unkno… 2026-12-0…      1 NA

qc_copy <- sn_get_result(
  object,
  type = "qc_assessment",
  result_id = "qc_copy"
)

qc_copy$tables$primary |> head()
#>          sample n_cells median_nCount median_nFeature median_percent_mt
#> 1 SeuratProject      80           180            51.5                NA
#>   failed_qc_fraction doublet_fraction zero_count_fraction library_score
#> 1                 NA               NA                  NA             0
#>   stress_score qc_score qc_label
#> 1           NA        0     poor
qc_copy$provenance
#> $package_versions
#> $package_versions$Shennong
#> [1] "0.3.0.9000"
#> 
#> 
#> $timestamp
#> [1] "2026-12-01 21:43:38 UTC"
#> 
#> $random_seed
#> [1] NA
#> 
#> $result_id
#> [1] "qc_copy"
#> 
#> $analysis_type
#> [1] "qc_assessment"

object <- sn_delete_result(
  object,
  type = "qc_assessment",
  result_id = "qc_copy"
)

sn_list_results(object)
#> # A tibble: 1 × 8
#>   collection       type       result_id analysis method created_at n_rows source
#>   <chr>            <chr>      <chr>     <chr>    <chr>  <chr>       <int> <chr> 
#> 1 shennong.results qc_assess… example_… qc_asse… unkno… 2026-12-0…      1 NA
```

Prefer these APIs over direct `object@misc` access. Stable result IDs
and explicit provenance make stored results discoverable by scripts,
reports, and future agent integrations without allowing an LLM to
overwrite computational output.

## Export a service-neutral Result Bundle

[`sn_build_result_bundle()`](https://zerostwo.github.io/shennong/dev/reference/result_bundle.md)
turns one retrieved canonical result into the package-owned JSON handoff
contract `shennong.dev/analysis-result-bundle/v1`. The bundle may
reference immutable inputs and candidate output artifacts, but it never
connects to ShennongDB, calls an orchestrator, or carries credentials.
An authorized external service must independently verify the referenced
digests before promoting output bytes.

``` r

# Discover and retrieve the exact stored result first.
sn_list_results(object, type = "qc_assessment")
#> # A tibble: 1 × 8
#>   collection       type       result_id analysis method created_at n_rows source
#>   <chr>            <chr>      <chr>     <chr>    <chr>  <chr>       <int> <chr> 
#> 1 shennong.results qc_assess… example_… qc_asse… unkno… 2026-12-0…      1 NA
qc_result <- sn_get_result(
  object,
  type = "qc_assessment",
  result_id = "example_qc"
)

bundle <- sn_build_result_bundle(
  qc_result,
  inputs = list(list(
    role = "expression",
    resource_id = "bundled-pbmc-example",
    revision = "replace-with-immutable-revision",
    digest = list(
      algorithm = "sha256",
      value = paste(rep("0", 64L), collapse = "")
    )
  )),
  execution = list(runtime = "interactive-r")
)

sn_validate_result_bundle(bundle, error = FALSE)
#> $valid
#> [1] TRUE
#> 
#> $errors
#> character(0)
#> 
#> $warnings
#> character(0)
#> 
#> attr(,"class")
#> [1] "sn_result_bundle_validation" "list"
bundle_path <- tempfile(fileext = ".json")
handoff <- sn_export_result_bundle(bundle, bundle_path)
handoff[c("size_bytes", "digest")]
#> $size_bytes
#> [1] 12931
#> 
#> $digest
#> $digest$algorithm
#> [1] "sha256"
#> 
#> $digest$value
#> [1] "bc520e9637d743f6e252a6c501bb977235f42d1c942d9e05177c2b2ec2ffef2b"
restored <- sn_read_result_bundle(bundle_path, expected_sha256 = handoff$digest$value)
restored$result$tables$primary
#>          sample n_cells median_nCount median_nFeature median_percent_mt
#> 1 SeuratProject      80           180            51.5                NA
#>   failed_qc_fraction doublet_fraction zero_count_fraction library_score
#> 1                 NA               NA                  NA             0
#>   stress_score qc_score qc_label
#> 1           NA        0     poor
unlink(bundle_path)
```

Replace the placeholder revision and digest with the exact values
supplied by the data owner. Artifact paths, when present, must be
bundle-relative. The export return value includes the JSON file’s
SHA-256 digest for the next trusted boundary to verify.

The exported JSON includes array dimensions, storage types and axis
labels in `serialization` (`shennong.dev/r-array-metadata/v1`). The
optional top-level `r_structure` extension
(`shennong.dev/r-structure/v1`) records the R types, names and order
needed to read tables, list entries, empty vectors and missing values.
Array values remain at their established paths. Data-frame columns use
unique nonempty names. The installed JSON schemas are in `contracts/`.

For example, bulk QC returns a PCA matrix indexed by sample and a vector
of centering values indexed by gene. Both identities are available in R
after reading the JSON file.

``` r

counts <- matrix(c(10, 20, 30, 8, 11, 19, 27, 12, 8, 25, 24, 14, 14, 16, 31, 9),
  nrow = 4, dimnames = list(paste0("gene", 1:4), paste0("sample", 1:4)))
bulk_qc <- sn_assess_bulk_qc(counts, top_variable = 4)
path <- tempfile(fileext = ".json")
receipt <- sn_export_result_bundle(sn_build_result_bundle(bulk_qc), path)
qc <- sn_read_result_bundle(path, expected_sha256 = receipt$digest$value)$result
stopifnot(isTRUE(all.equal(qc$embeddings$pca, bulk_qc$embeddings$pca)))
stopifnot(identical(names(qc$models$pca$center), names(bulk_qc$models$pca$center)))
unlink(path)
```

Reading older v1 JSON emits a warning. The reader restores recorded
array axes and reconstructs populated result tables from their rows.
Older writers omitted plain vector names, type information for empty
vectors and column definitions for empty tables. Some such files lack
enough information to validate against the current analysis-result
contract. Use the original R result for a complete new export in that
case.

## Audit and upgrade existing objects

[`sn_audit_results()`](https://zerostwo.github.io/shennong/dev/reference/sn_audit_results.md)
checks the canonical result store and every other populated top-level
`object@misc` entry without changing the object. Canonical results
report `valid`, normalizable malformed envelopes report `repairable`,
runtime/cache payloads report `artifact`, and unknown payloads report
`unregistered` rather than being silently omitted or misclassified as
analysis results. Every analytical result uses
`schema_version = "2.0.0"` and a canonical `tables$primary`; additional
named tables carry analysis-specific outputs. Legacy analytical
envelopes with a supported older schema are upgraded only when their
identity and primary table can be reconstructed unambiguously. Malformed
payloads and unknown future schema versions are reported for manual
review rather than guessed into the current contract.

``` r

audit <- sn_audit_results(object)
audit[, c(
  "type", "result_id", "contract_scope", "status", "schema_version",
  "primary_rows", "errors"
)]
#> # A tibble: 1 × 7
#>   type        result_id contract_scope status schema_version primary_rows errors
#>   <chr>       <chr>     <chr>          <chr>  <chr>                 <int> <chr> 
#> 1 qc_assessm… example_… analysis_resu… valid  2.0.0                     1 ""

# Normalize only analytical results. Artifacts and unregistered
# payloads are left untouched.
object <- sn_upgrade_results(object)
stopifnot(all(
  sn_audit_results(object, include_artifacts = FALSE)$status == "valid"
))

sn_audit_results(object, include_artifacts = FALSE)
#> # A tibble: 1 × 14
#>   collection type  result_id contract_scope schema_version target_schema_version
#>   <chr>      <chr> <chr>     <chr>          <chr>          <chr>                
#> 1 shennong.… qc_a… example_… analysis_resu… 2.0.0          2.0.0                
#> # ℹ 8 more variables: status <chr>, unified <lgl>, valid <lgl>,
#> #   repairable <lgl>, primary_rows <int>, errors <chr>, upgrade_errors <chr>,
#> #   warnings <chr>
```

Upgrading a legacy result keeps its recorded generation date and package
version. Missing historical package versions remain absent, and a
missing creation date is recorded as `"unknown"`. Explicit schema
upgrades record the migration version and time separately in
`provenance$migration`.

Analytical results and legacy runtime/cache artifacts have different
deletion APIs.
[`sn_delete_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_delete_result.md)
removes one exact `(type, result_id)` entry from the canonical store. A
registered artifact may still live in a historical top-level
`object@misc` collection whose name alone does not prove ownership, so
[`sn_delete_artifact()`](https://zerostwo.github.io/shennong/dev/reference/sn_delete_artifact.md)
always requires explicit confirmation—even when an `artifact_id` is
supplied:

``` r

sn_list_results(object, include_artifacts = TRUE)

object <- sn_delete_artifact(
  object,
  artifact_type = "integration_comparison",
  artifact_id = "pbmc_grid",
  confirm = TRUE
)

# Omitting artifact_id deletes the whole registered collection and still
# requires confirm = TRUE.
object <- sn_delete_artifact(
  object,
  artifact_type = "label_transfer",
  confirm = TRUE
)
```

Unknown artifact types fail closed, and unregistered `object@misc`
payloads are never deletion targets for this API.

Table-returning helpers such as
[`sn_get_de_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_de_result.md)
expose the same canonical primary table. Use
[`sn_get_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_result.md)
when the full envelope, diagnostics, or provenance is required.

## Use optional ShennongOpt acceleration

On Seurat 5.6 and later, including 6.0, Shennong uses Seurat’s native
variable feature selection, PCA, nearest-neighbor and clustering
kernels. Normalization, marker testing and scaling without regression
also call Seurat directly. Set the native thread budget in your R
session with `Seurat::setThreads(4)` and inspect it with
[`Seurat::getThreads()`](https://satijalab.org/seurat/reference/getThreads.html).

ShennongOpt provides a separate sparse scaling kernel for one numeric
regression covariate. Other eligible patches include SeuratObject merge
and layer joining, scran, decontX, scDblFinder, Coralysis, UCell, LISI
and Rogue.
[`sn_check_acceleration()`](https://zerostwo.github.io/shennong/dev/reference/sn_check_acceleration.md)
reports the companion registry, including any patches activated directly
in the session.

``` r

sn_check_acceleration()
#> named character(0)
```

``` r

# Temporarily enable the single-covariate regression patch.
scaled <- sn_with_acceleration(
  Seurat::ScaleData(object, vars.to.regress = "nCount_RNA"),
  name = "seurat_scaledata"
)

# Disable automatic companion patches for subsequent workflows.
options(shennong.acceleration = FALSE)
```

[`sn_enable_acceleration()`](https://zerostwo.github.io/shennong/dev/reference/sn_enable_acceleration.md)
skips the four superseded patches when the native kernels are available.
An explicit request for one of them returns FALSE. On earlier Seurat
releases, workflows request the companion patch for the individual
operation. Set `shennong.opt.threads` or `SHENNONG_OPT_THREADS` to limit
threads used by ShennongOpt. Native Seurat kernels use Seurat’s own
thread setting.

## Give agents a read-only discovery surface

Install the packaged Shennong Agent Skills and register the bundled
stdio MCP server with an MCP-capable client:

``` r

sn_install_codex_skill(
  path = "~/.agents/skills",
  type = "package_skills"
)

sn_get_mcp_server_config()
```

The MCP server exposes `list_methods`, `method_status`, `function_help`,
`workflow_guide`, and `package_info`. These tools only read installed
package metadata and documentation. Analysis execution remains explicit
R code, and the server offers no arbitrary-code or file-mutation tool.
