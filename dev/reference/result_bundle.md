# Build, validate, export, and read a Shennong Result Bundle v1

A Result Bundle is the package-owned, JSON-compatible handoff boundary
between a validated Shennong analysis result and an external
orchestrator. It contains no service calls or credentials. Input records
identify exact immutable revisions and SHA-256 digests; artifact records
describe candidate outputs that an authorized external service may
verify and promote.

## Usage

``` r
sn_build_result_bundle(
  result,
  inputs = list(),
  execution = list(),
  artifacts = list(),
  created_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
)

sn_validate_result_bundle(bundle, error = TRUE)

sn_export_result_bundle(bundle, path, pretty = TRUE, overwrite = FALSE)

sn_read_result_bundle(path, expected_sha256 = NULL)
```

## Arguments

- result:

  A canonical Shennong analysis result accepted by
  [`sn_validate_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_validate_result.md).

- inputs:

  A list of immutable input-reference records. Each record requires
  `role`, `revision`, at least one of `resource_id` or `artifact_id`,
  and
  `digest = list(algorithm = "sha256", value = "<64 hex characters>")`.
  Optional fields are `media_type`, `size_bytes`, and `metadata`.

- execution:

  A JSON-compatible list of execution provenance such as job, runtime,
  image, environment-lock, or source revision identifiers. Credentials
  are rejected.

- artifacts:

  A list of candidate output-artifact records. Each record requires
  `role` and a SHA-256 `digest`. Optional fields are `artifact_id`,
  bundle-relative `path`, `media_type`, `size_bytes`, and `metadata`.

- created_at:

  RFC 3339 UTC creation timestamp ending in `Z`. By default the current
  UTC time is used.

- bundle:

  A Result Bundle to validate or export.

- error:

  If `TRUE`, stop for an invalid bundle. If `FALSE`, return a validation
  report.

- path:

  Local JSON file to read or write.

- pretty:

  Write indented JSON.

- overwrite:

  Replace an existing destination file.

- expected_sha256:

  Optional expected 64-character SHA-256 digest for the exact JSON file
  bytes, for example the export receipt's `digest$value`.

## Value

`sn_build_result_bundle()` and `sn_read_result_bundle()` return a
validated `sn_result_bundle` list. `sn_validate_result_bundle()` returns
a report with `valid`, `errors`, and `warnings`.
`sn_export_result_bundle()` invisibly returns the normalized file path,
byte size, and SHA-256 digest of the exported JSON.

## Details

Exported JSON retains numeric array values at their existing paths and
adds `serialization` with schema `shennong.dev/r-array-metadata/v1`. Its
`arrays` records preserve each R array's `path`, `storage_type`, `dim`,
`dimnames`, and `axis_names`, including singleton and empty dimensions.
Paths are lists of R indexing selectors: names for named entries and
one-based indices for unnamed entries; data frames are traversed by
column before row serialization. Data-frame columns must have non-empty,
unique names. Ordinary lists may mix named and unnamed entries when
their resulting JSON field keys are unique. Consumers restoring array
identities must use these records. Only atomic arrays are supported;
convert list arrays to lists of atomic arrays first. The top-level
`r_structure` extension (`shennong.dev/r-structure/v1`) records vector
types and labels, table columns and row names, and list structure.
`sn_read_result_bundle()` uses both extensions to restore and validate
the JSON-compatible result. Legacy files emit a warning. The reader
restores recorded array axes and values and infers table columns from
their rows; vector names and types omitted by legacy writers cannot be
recovered. Duplicate JSON field keys and disagreements between the
result and bundle copies of its package versions, random seed and
timestamp are rejected.

## Examples

``` r
result <- list(
  schema_version = "2.0.0", analysis_type = "demo", result_id = "example",
  method = "mean", backend = "base", input = list(), parameters = list(),
  tables = list(primary = data.frame(feature = "gene1", value = 1)),
  embeddings = list(), graphs = list(), models = list(), diagnostics = list(),
  warnings = character(),
  provenance = list(
    package_versions = list(Shennong = "0.2.0"),
    random_seed = 1L,
    timestamp = "2026-01-01 UTC"
  )
)
bundle <- sn_build_result_bundle(result)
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
path <- tempfile(fileext = ".json")
receipt <- sn_export_result_bundle(bundle, path)
restored <- sn_read_result_bundle(path, expected_sha256 = receipt$digest$value)
restored$result$tables$primary
#>   feature value
#> 1   gene1     1
unlink(path)
```
