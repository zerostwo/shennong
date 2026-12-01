# Shennong Modernization Decisions

Last updated: 2026-12-01

## Sample design, assay coverage and R bundle readback

Three public helpers are admitted to the API baseline. `sn_check_sample_design()`
reports biological replicates, model rank and contrast direction before
fitting. `sn_get_feature_coverage()` identifies the measured denominator
from each physical assay layer. They take their inputs from the same sample
metadata and feature/cell identities available to the analysis workflows.

`sn_read_result_bundle()` restores and validates the JSON-compatible native
bundle. The optional `shennong.dev/r-structure/v1` record describes container
types, table structure and vector labels alongside the existing v1 array
extension. The public JSON result paths and array schema stay compatible
with value-only and array-aware consumers. Historical files can restore
the identities actually recorded in them. Executable R model objects remain
external artifacts. No new dependency is required.

## 2026-11-19: Preserve input identities across storage, inference and rendering

- QS2 retains the relative location and SHA-256 identity of each unique
  BPCells matrix directory. Streaming fingerprints support transformed and
  subsetted file-backed layers without materializing the assay. Legacy files
  with no recorded identity can use an explicit, operator-verified mapping.
  Storage-specific traversal and validation live in `R/data_io_bpcells.R`.
- The full pseudobulk gene matrix defines normalization and model fitting.
  A feature panel determines the testing and adjustment family. Bulk metadata
  alignment checks explicit identifiers and rejects conflicting mappings.
- A sorted cell-to-group digest freezes marker membership. A grid checkpoint
  restores a complete saved object. Its identity includes the serialized caller
  state so a change to another assay, reduction, metadata or stored result
  invalidates reuse. Marker results predating the membership digest remain
  retrievable and require recomputation before joining to current cell groups.
  The CITE-seq stage hashes its ADT input as well as the RNA input.
- SingleR raw labels and pruning evidence remain available when the reported
  label is unassigned. Annotation records the actual metadata output names.
  PDF exports use Cairo for requested font embedding when available. The
  base-device fallback reports its effective state in headless environments.
- Statistical plots expose the supplied probability and abundance measures.
  Cells missing backend measurements retain an explicit missing or unknown
  value in the relevant denominator. These corrections extend the regression
  coverage in the existing domains without adding dependencies or exports.

## Native Seurat kernels

From Seurat 5.6 onward, upstream owns sparse VST, dense PCA, Annoy/SNN graph
construction and Louvain clustering optimizations. Shennong selects by the
loaded Seurat version, including for bulk patch activation. Older versions
can still use an operation-specific companion patch. The SeuratObject merge
and JoinLayers patches target a separate package. The sparse single-numeric-
covariate regression patch also has a distinct input contract. Seurat's
fused scaling path requires absent regression covariates. Native thread
settings belong to the caller. Clustering records both upstream versions
in its stage metadata and checkpoint key so previously patched outputs
are recomputed when an older or unversioned object is reused. [Seurat 5.6 release](https://github.com/satijalab/seurat/releases/tag/v5.6.0)

## 2026-11-05: Preserve identities, effective seeds and bounded count processing

- Keep the outer Result Bundle v1 and existing JSON value paths. Add the
  versioned `shennong.dev/r-array-metadata/v1` serialization extension, with
  an installed schema, so matrices/arrays retain dimensions, axis labels and
  storage types. Paths address the native R structure; dataframe columns
  precede their row serialization. Metadata is derived on export rather than
  duplicated in the mutable native bundle. Native validation/provenance must
  be present; ambiguous JSON field names and empty data-frame column names
  fail before writing. Consumers must
  use the extension for identity-aware readback; value-only consumers retain
  their existing paths. This does not claim service deployment compatibility.
- Generate scran chunk membership from immutable original clusters and reserve
  all original/generated labels. Encode composition internal keys with lengths
  so punctuation cannot merge groups and keys stay stable across filtering;
  escape pipes/backslashes only in multi-column RoE display labels.
- Apply trajectory seeds over computation and restore caller RNG state.
  Resolve top-level seed, then backend control, then the established 717L
  default; zero is valid. The former implicit ambient-RNG behavior is replaced
  by the documented reproducibility contract. Monocle3 receives the effective
  clustering seed and checks partitions against the actual graph policy.
- Validate the full BPCells count layer in bounded sparse blocks, then subset
  and aggregate selected data in blocks of at most 1,024 cells/5 million
  matrix elements. Preserve error detection outside the selected subset. The
  final feature-by-profile aggregate remains in memory. No runtime speedup or
  whole-atlas memory benchmark is claimed.
- Test computed values, identity-preserving readback, ambient-RNG independence
  and built plot scales. Keep ordinary full tests in the coverage job while
  exercising portable IO/result contracts on all R-CMD-check platforms. Retry
  the identical documentation publication commit without force pushes.
- Admit the focused growth in existing domain owners through the updated
  source-size baseline. No public exports or package dependencies are added.

## 2026-10-02: Atlas figure styles and supplied-value renderers

- Admit `sn_list_plot_styles`, `sn_plot_matrix`, and `sn_plot_network`. Shared
  `atlas`, `atlas_outline`, and `atlas_module` presets change presentation only;
  native scores, sample units, thresholds and input coordinates remain intact.
  Named discrete palettes retain their category names instead of discarding
  them and depending on factor order.
  Existing classic/3D/Sankey defaults are retained. The supplied-value renderers
  are visualization utilities, not implemented analysis methods or CoVarNet
  backends, and are classified accordingly in runtime coverage.
- Keep shared styling in `visualization_theme.R` and generic quantitative
  geometries in `plot_association.R`; no dependency or source-size baseline
  growth is needed. Matrix sizes require aligned dimnames; missing entries
  remain missing. Network duplicates require explicit upstream resolution.
- Preserve matrix and network source tables in figure bundles. Atlas dot
  styles reject Seurat split-color semantics and atlas heatmaps require the
  ggplot2 backend. `sn_plot_dim(combine = FALSE)` now styles each returned
  plot separately instead of applying ggplot operators to a plain list.
- The installed six-paper/38-main-figure catalog records verification limits.
  Science T-cell figures are caption-only, specialized modalities/composites
  remain explicit external routes, and presets do not claim pixel identity.
  The reproducible smoke script reads Nature Fig 2c's public workbook, parses
  scientific-notation text, and verifies all 408 values after CSV export.

## 2026-10-02: Spatial map presentation

- Keep spatial presentation in `R/plot_spatial.R`, with one shared map builder
  for coordinates, features, stored domains, and deconvolution. Reuse palette,
  theme, rasterization, and figure-spec helpers without changing analysis
  backends or result schemas. No exports or dependencies are added; source
  growth remains below the existing admission limit.
- Preserve positional arguments and `point_size`; `pt_size` is an exclusive
  alias. Native Seurat centroids supplement metadata coordinates; image names
  and stored sample boundaries define separate panels. No histology, polygon
  rendering, registration, invented spatial depth, or unit conversion occurs.
- Intentional compatibility break: spatial feature plots must honor the exact
  assay/layer and cannot use the annotation helper's counts fallback. Missing
  genes warn, numeric metadata is supported, and color limits never overwrite
  values in source-data exports. This is also documented in NEWS and user guides.

## 2026-09-23

- The development-stage API cleanup (#17–#27) intentionally breaks unsuitable
  signatures without compatibility aliases, as explicitly requested. Analysis
  functions return objects or unified results; table getters only select
  tables, and `sn_get_result()` retrieves complete metadata. Multi-database
  enrichment returns one envelope with a database-tagged primary table and
  per-database results, while object mode retains separate discoverable IDs.
- Result-ID inference is unique-only, never latest/default guessing. Writers
  reject collisions unless replacement is explicit. Scoring creates distinct
  default runs and reconciles only its owned metadata on intentional updates.
- DE selection thresholds belong in getters, independently of testing-stage
  filters. DE/enrichment top-N scope is explicit and defaults to each group.
  Program aggregation must name the order: expression-before-scoring or
  scores-after-scoring. Computational seeds are top-level controls and must
  affect the computation whose provenance records them.
- Common public selectors/controls use `batch_by`, `backend_control`, and
  `n_workers`; backend-native Python/R parameter names stay at the boundary.
  scPoli's public convenience function now shares the scVI/scANVI clustering
  path; the older object/runtime bridge is internal. Core clustering input and
  dimension selectors are visible formals, while advanced tail controls must
  be named. Result and backend artifact IDs remain distinct concepts.
- Existing enrichment mapping and automatic-ID work is included as a required
  foundation of the reviewed writer/getter contract. Unrelated embedding and
  heatmap work remains outside this change set. No exports or dependencies are
  added; source sizes remain within the existing architecture admission limits.

- Audit fixes #8–#15 retain domain ownership and add no public parameters or
  dependencies. DE distinguishes available candidates from valid backend
  statistics before significance selection, retaining comparison-specific
  backgrounds. A private copy of the upstream FindAllMarkers function captures
  each FindMarkers result without changing Seurat namespace bindings, backend
  parameters, or marker output. Direct-upstream regressions guard this seam.
- Program comparison detects complete donor pairs from sample IDs; mixed
  paired/unpaired designs fail explicitly. Metadata column ownership is
  recorded in a result table so score-name collisions cannot overwrite user
  metadata. Native serialization bypasses rio's unconditional matrix coercion.

## 2026-09-20

- Group-averaged `sn_plot_heatmap()` preserves its compact group-by-feature
  layout while adding optional native pheatmap and ComplexHeatmap renderers.
  The pheatmap package is admitted as an optional Suggests dependency because
  it is loaded only when that backend is requested; `circlize` is also declared
  for ComplexHeatmap's continuous color mapping. ggplot2 remains the default.
  Row clustering means groups and column clustering means features.

- BPCells-backed scran normalization uses supplied cluster assignments as the
  streaming boundary. A scalar character `clusters` value names Seurat
  metadata; each scran chunk is capped by `max.cluster.size`, and the
  normalized `data` layer remains a lazy BPCells transform. Automatic
  `quickCluster()` remains the explicit whole-layer sparse-materialization
  boundary because upstream scran does not accept iterable matrices. The
  implementation lives in `preprocessing_scran.R` so the existing
  preprocessing owner does not exceed its source-size admission limit.

## 2026-09-15

- Composition panel dimensions are explicit dedicated-entrypoint formals in pt,
  applied through ggplot2 theme sizing even without catplot. C accepts scalar
  sizes and derives its coordinate ratio from both physical dimensions; this
  prevents elliptical pies. Validation inspects rendered gtable panel sizes,
  facet widths, single-dimension derivation, and physical pie diameters.
- Include the existing agent-guide split and shipped-skill reference extraction
  at stage closeout. Track `docs/agent-workflows.md` explicitly so the shortened
  repository guide remains usable after cloning.

- Admit five composition-specific plotting exports (`sn_plot_sankey`,
  `sn_plot_bar`, `sn_plot_sample_bar`, `sn_plot_sample_boxplot`,
  `sn_plot_histogram`) as string-only entry points into the same dispatcher.
  They share counting/statistical preparation and figure metadata; they are not
  independent plotting implementations. Existing `sn_plot_barplot` and
  `sn_plot_boxplot` keep their generic numeric-data semantics. No new dependency.
- Preferred composition column selectors are `*_by` string arguments, including
  strings held in variables. Legacy mappings remain supported only by the
  unified entry point; conflicting legacy/new arguments error rather than
  silently choose one. Scope is the composition family, not all visualization.
- Presets A/B/C intentionally represent three common layouts: A hierarchy,
  B bracketed source/final comparison (destination color by default), C vertical
  composition (source color; independently colored target nodes). C pies use
  retained path weights within each target and facet. C panels normalize to a
  common span; absolute counts should not be compared across those facets.

- Sankey composition rendering uses explicit per-axis coordinates and ggplot2
  polygons to preserve independent factor orders and support separated panels
  and variable whitespace. Count widths remain invariant across axes; expanded
  height is a layout effect, never count growth. Defaults intentionally change
  to borderless nodes, external labels, and first-axis fill. Existing plot data
  and figure-spec source tables remain available. No new dependency or export.

## 2026-09-06

- The object workflow and cheat sheet are generated reference artifacts, not a
  second hand-maintained API inventory. The generator queries
  `sn_list_methods()`, `sn_list_plot_methods()`, the installed namespace, and
  the package version, then validates curated workflow groups against the
  exported surface. The editable `.drawio`, SVG, PDFs, and JSON snapshot are
  committed under `output/` for direct use but excluded from the package source
  tarball; temporary fonts and page renders remain uncommitted intermediates.

## 2026-09-05

- Result visualization uses one canonical public contract without immediately
  breaking the specialized plotters used by existing scripts. New code should
  discover valid analysis/view pairs with `sn_list_plot_methods()` and call
  `sn_plot_result(object, analysis_type, result_id, view, ...)`. Direct results
  supply their own analysis type; Seurat storage selection is automatic only
  for an unambiguous type and a unique or `default` result ID. Specialized
  `sn_plot_*()` functions remain the implementation and advanced compatibility
  layer, so this convergence does not require a mass breaking removal.

- Plot names should separate statistical meaning from rendering geometry.
  QC distributions are not cell composition: the former describe numeric
  measurements and thresholds, while the latter define categorical
  denominators and proportions. `sn_plot_qc_thresholds()` therefore reuses the
  new `sn_plot_distribution()` engine instead of being folded into
  `sn_plot_composition()`. `sn_plot_distribution()` owns violin/box/histogram/
  density/ridge geometry, while `sn_plot_association()` owns numeric and
  sample-level correlation scatter plots.

- Bulk-QC results retain the selected analysis-scale expression matrix needed to audit
  sample correlations as feature-level scatter plots. This additive
  `tables$expression` field is limited to `top_variable` features rather than
  embedding the complete source matrix. The existing correlation heatmap stays
  the default; the scatter view requires an explicit sample pair unless the
  first two samples are intentionally accepted.

## 2026-09-03

- Result identity is explicit and uniform across public analysis writers.
  `result_id` is the preferred parameter and overrides the historical
  `result_id`, `name`, or label-transfer `prediction_prefix` spellings without
  breaking existing calls. Physical storage keys, canonical `name`, and the
  additive `result_id` envelope field are synchronized so discovery and
  retrieval cannot disagree. `sn_list_results()` exposes both `result_id` and
  `name`; schema 1.0.0 remains readable because `result_id` is additive rather
  than newly required for legacy payload validation.

- Cell-cycle scoring makes its expression source explicit. The public
  `sn_score_cell_cycle()` API resolves `assay = NULL` to the current default
  assay and keeps `layer = "data"` as the backward-compatible default. Because
  Seurat's `CellCycleScoring()` exposes only the legacy `slot` route, Shennong
  temporarily aliases a selected custom or split layer to the corresponding
  standard layer and restores both that layer and `DefaultAssay()` after
  scoring. Marker overlap is evaluated against the selected assay.

- Composition visualization is metadata-driven rather than restricted to an
  already summarized table. `sn_plot_composition()` accepts Seurat objects and
  retains the old table/bar path while adding distinct descriptive bar,
  sample-replicate summary, cohort-distribution, and alluvial modes. Sample
  summaries calculate within sample, complete absent cell types with zero, and
  reject condition labels that vary within a sample so plots do not imply
  cell-level replication. `unit_by` explicitly deduplicates donor metadata
  repeated on cells. Static alluvial rendering uses optional `ggalluvial`, now
  approved in the dependency baseline; ordinary bars and sample summaries do
  not require it. The expanded implementation lives in `plot_composition.R`
  instead of growing the already-large visualization orchestrator.

## 2026-08-31

- Full-suite verification of 933fce6 exposed one remaining consumer of the
  removed Scrublet helper in test_clustering.R. Route it through the shared
  runtime requirement and verify the real-backend and absent-backend cases.
  Its R-CMD-check also caught an undeclared yaml namespace in the new workflow
  assertions; use base-R text checks rather than adding a parser dependency.
  Revalidate with --as-cran (including test dependency scanning), keep the
  existing strict Python job and scientific tests, and rerun all four remote
  workflows for the follow-up commit.

## 2026-08-30

- Close the remaining aefa2c4 CI failures: coverage run 33362836701 and backend
  run 33362836674 fail on hard-coded PopV runtime paths; strict registry checks
  additionally treat Python distributions as R packages. Resolve environment
  paths through the same configured runtime as the candidate/oracle and query
  version metadata by declared language. Provision both Python conformance
  environments with recorded versions in the strict job, while ordinary
  coverage retains optional-environment skips. Missing strict environments
  still fail; no scientific comparator, tier, tolerance, or test selection is
  weakened. Reproduce both an empty configured runtime and real strict C1/C2
  execution locally before pushing. User-facing runtime manifests are unchanged.

- Retire legacy qs at the user's explicit request: remove both exported rio
  adapters, custom dispatch, dependency mapping, and the GitHub installer.
  The public API baseline shrinks by two exports without deprecation shims
  because continued qs support was explicitly rejected. Both inferred and
  explicit formats fail before dependency installation, output creation, or
  URL download, so rio cannot silently revive support. Use qs2 in active
  workflows, assets, and benchmark producers/consumers. Historical benchmark
  results and archived decisions retain their real paths; no data is deleted
  or relabeled as converted. This supersedes earlier optional-qs policies.
  Validation: 267 focused IO/QC/API assertions and 4,461 full-suite assertions
  pass (full suite: 8 warnings, 1 skip, no failures). Installed-package qs2 IO
  preserves a 2,000-cell PBMC Seurat object's metadata and both raw/corrected
  count layers exactly. The rebuilt site documents qs2 migration. Source build
  and the GitHub-profile local check pass with 0 ERRORs, 0 WARNINGs, and 2
  local NOTEs (remote clock verification unavailable, optional dependency
  log directory); warning-as-failure policy remains enabled.

- CI run 33341641744 at b43c7d5 failed in `check-r-package` because the
  scdesign3 compatibility help linked a full function call as a topic name.
  Link the real `sn_simulate` topic and show the method argument as code.
  Explicit annotation bindings and wrapped roxygen example lines remove the
  accompanying NOTES without changing analysis behavior. Keep GitHub's
  warning policy; make local pre-push checks reject warning summaries rather
  than treating R CMD check's zero exit status as sufficient evidence.
  The new `--as-cran` flag enables the same additional checks locally. A
  temporary package with an intentionally invalid Rd link verifies that a
  warning-only check now fails the script instead of reporting success.
  A stricter local pass also detected an undeclared legacy serializer in
  tests; those branches are removed with qs support rather than adding it
  back to DESCRIPTION.
  Final package validation uses the exact logged GitHub rcmdcheck arguments
  and its `_R_CHECK_CRAN_INCOMING_=false` setting, without relaxing
  `error_on = "warning"`.

- QC suffix selection now defaults to NULL (automatic), reserving every
  explicit string for the caller. `decontaminated_counts` and its
  dot-separated split layers use `_corrected`; all other layers keep
  the previous unsuffixed behavior. In particular `suffix = ""` still
  explicitly overwrites original columns. No assay or expression layer is
  selected automatically; only output naming changes. Command records store
  the resolved suffix. Tests cover preserved raw QC, explicit overrides,
  split/individual layers, and similar names that must not trigger detection.
  Validation: 47 QC assertions, 217 targeted assertions, and 4,451 full-suite
  assertions pass (full suite: 8 warnings, 1 unavailable-fixture skip, no
  failures). The installed helper matches direct sums exactly on 2,000 real
  PBMC cells; the rebuilt reference and article show the corrected names.

- Admit `sn_add_qc_metrics()` as a metadata-writing preprocessing helper, not
  an `sn_calculate_*` metric-value return or `sn_assess_qc()` QC report. It
  extracts initialization's species-specific percentages and preserves gene
  signatures and hemoglobin regexes. Explicit assay/layer selection and a
  suffix support recalculation after count correction without recreating a
  Seurat object. Denominators must come from current layer column sums:
  Seurat's `PercentageFeatureSet()` uses possibly stale `nCount_*` metadata.
  Process disjoint split layers separately, prefer exact names, reject cell
  overlap, preserve sparse/BPCells storage, and leave library-size metadata
  and expression layers unchanged. No new dependency or method backend is
  admitted. Tests compare ordinary initialization with upstream percentages
  and cover replaced counts, alternate assays/layers, zero totals, missing
  markers, split cells, and BPCells storage. Validation: focused tests 157
  passed; full suite 4,436 passed, 8 warnings, 1 unavailable-fixture skip,
  zero failures. A 2,000-cell real PBMC count perturbation matched direct
  sums exactly; installed-package smoke and incremental pkgdown builds passed.
  Source build and pre-push checks completed; R CMD check retains an unrelated
  scdesign3 documentation-link warning and an annotation global-binding note.

## 2026-08-26
## 2026-08-26

- The new ShennongOpt granular patches integrate without new hook sites:
  Shennong's clustering/de/communication workflows already wrap every Seurat
  stage in `.sn_with_default_seurat_acceleration("seurat", ...)` scopes, and
  the umbrella-key prefix expansion picks up `seurat_findvariablefeatures`,
  `seurat_findneighbors`, and `seurat_findclusters` automatically with their
  own opt-side guards deciding per call. Legacy autozyme-era scope keys
  `seurat_merge` / `seurat_joinlayers` map to `seuratobject_*` so explicit
  requests stay reachable; they deliberately have NO automatic hook site
  because broad merge()/JoinLayers() activation carries a known peak-RSS
  regression history and needs its own guarded contract before any workflow
  adopts it. Equivalence evidence: 240-cell synthetic clustering parity
  (identical HVF/clusters, aligned PCA diff ~3e-4) recorded in NEWS.


- The 13 environment-specific `sn_call_*()` pixi aliases
  (`sn_call_scvi` through `sn_call_stlearn`) are deprecated behind
  `.Deprecated("sn_call_pixi_environment", ...)` forwarding shims per the
  staged deprecation lifecycle. Rationale: each alias was a one-line forwarder
  with zero callers inside the package and no test coverage — pure
  backend-specific public surface that grows linearly with environment count,
  contrary to the task-centric API rule. `sn_call_pixi_environment()` itself
  stays public and supported as the single backend-agnostic runtime primitive:
  it is load-bearing inside clustering/python-bridge/popv conformance paths,
  and removing the only escape hatch for custom managed-Python commands would
  remove real capability rather than accidental surface. The one internal
  caller of an alias (`.sn_execute_infercnvpy_pixi`) now calls the primitive
  directly so production runs stay warning-free. Shipped Codex skills teach
  only the primitive; NEWS records the deprecation.

## 2026-08-26

- The four remaining oversized modules were decomposed via pure moves with
  byte-identical function blocks, verified per-block against R parser spans
  and by whole-package definition-multiset comparison:
  `analysis_metrics.R` (4046 → 2233) into `analysis_integration_metrics.R`,
  `analysis_composition.R`, and `analysis_rogue.R`; `interpretation.R`
  (4034 → 1596) into `interpretation_evidence.R` and
  `interpretation_backend.R`; `package_tools.R` (2750 → 730) into
  `pixi_runtime.R`, `python_bridge.R`, and `codex_project.R`;
  `visualization.R` (2842 → 2000) into `visualization_theme.R`,
  `visualization_palette.R`, and `visualization_density.R`. Cross-domain
  helpers stayed inside their owning family files rather than moving to
  `utils.R`, keeping the change set collision-free. NAMESPACE is unchanged;
  regenerated man/ differs only in source-file comments. The full suite
  result is identical before and after
  (`FAIL 0 | WARN 8 | SKIP 1 | PASS 4379`).

## 2026-08-25

- `analysis_clustering.R` was decomposed without behavior change: the
  integration backend adapters (batch/Harmony/MMOCHI/Coralysis/seurat-layer/
  scVI/scPoli/BBKNN plus their pixi runtime plumbing and the
  scArches/scPoli object-method wrappers) moved to
  `analysis_integration_backends.R`, and the rare-cell detection subsystem
  behind `sn_detect_rare_cells()` moved to `analysis_rare_cells.R`
  (5841 → 3499 lines). Four helpers shared across domains
  (`.sn_shennong_runtime_dir`, `.sn_current_pixi_platform`,
  `.sn_write_json_file`, `.sn_merge_control_args`) moved to `utils.R`.
  Pure moves only; every definition body is unchanged.
- The three redundant internal-helper pairs named by the redundancy audit
  are consolidated: `.sn_default_scvi_run_dir` folded into a single shared
  `.sn_default_python_run_dir` (now in `utils.R`),
  `.sn_validate_result_object` call sites now call
  `.sn_validate_seurat_object` directly, and the identical spatial/dynamics
  plot-result resolvers merged into one `.sn_resolve_result_input` in
  `analysis_result.R`. Internal names only; no public contract changed.
- Four accidentally duplicated function definitions were removed
  (`sn_run_scarches`/`sn_run_scpoli` defined twice with identical bodies in
  the clustering module; `sn_run_cellphonedb` twice in communication;
  `sn_run_infercnvpy` twice in CNV). In each case the later shadowing
  definition was byte-identical to the first, so deleting the redundant copy
  cannot change behavior. The duplication likely entered with the earlier
  module relocations and postdates the 2026-08-21 no-duplicates audit.
- Standalone-script argument-parser deduplication is declined on purpose:
  the per-script helpers differ in name and presence, and unifying ten
  operational gates around an indirection layer would violate the governance
  principle that small controlled duplication beats a confusing framework.

- The fourteen `.import.rio_*` / `.export.rio_*` transport functions stay
  exported. Rationale: they are the documented `rio` third-party-format
  extension contract — plain `rio::import()`/`rio::export()` discovers them
  only as exports from an attached package, and the shipped package skills
  document them as the package-level IO hooks behind `sn_read()` /
  `sn_write()`. Internalizing them would silently remove single-cell formats
  from plain-`rio` interop for no maintenance gain; the naming-gate whitelist
  in `test-architecture-gates.R` records them as intentional instead of
  accidental surface.
- Maintainer documentation is now current-state-only: `Status.md` was rewritten
  as a snapshot (validation verdicts, architecture state, open boundaries) and
  its append-only history moved to
  `archive/Status-history-through-2026-08-25.md`; the completed
  `ComprehensiveAudit-2026-08-24.md` and executed
  `RedundancyAudit-2026-08-21.md` audits moved to `archive/`. Git history is
  the historical record; active documents describe what is true now.
- Architecture gates are automated in `tests/testthat/test-architecture-gates.R`
  with committed baselines under `inst/architecture/`: export growth, export
  naming (`sn_verb_noun` plus the whitelisted rio hooks), dependency growth,
  a `docs/codex/` active-document allowlist, and source-file size limits
  (grandfathered large modules may not grow substantially; new files stay
  below 1500 lines). Intentional architecture changes update the baseline in
  the same change set with rationale recorded here.

- Comprehensive-audit renames ship behind `.Deprecated()` forwarding shims
  instead of hard removals: `sn_enrich()` → `sn_run_enrichment()`,
  `sn_deconvolve_bulk()` → `sn_run_bulk_deconvolution()`, the noun-first
  getters (`sn_metabolic_signatures()`, `sn_method_status()`,
  `sn_figure_spec()`, `sn_integration_control_template()`, `sn_pixi_paths()`,
  `sn_pixi_config_path()`, `sn_mcp_server_config()`) → their `sn_get_*`
  forms, and `sn_mcp_server()` → `sn_run_mcp_server()`. Rationale: the
  exported surface is the public contract; shims keep every existing script
  working with a visible warning while documentation, vignettes, and shipped
  Codex skills teach only the new names. The shims are registered as
  `deprecated_alias` exclusions in the runtime-coverage inventory so the
  coverage gate stays exact. Removal is deferred to a future major version.
- `sn_simulate_scdesign3()` is demoted from the primary API to a deprecated
  shim over `sn_simulate(method = "scdesign3")`; the implementation is now
  internal (`.sn_simulate_scdesign3`). One simulation entry point keeps the
  method-registry pattern coherent.
- The backend-conformance parameter schema now admits `unsupported`,
  `fallback`, and `waived` parameter roles, and `parameter_map` is reserved
  for the dots formal. The first gate run caught three real catch-all sweeps
  (`assay`/`layer` in annotation-popv, `backend_control` in bulk-de-edger);
  they were reclassified to their precise roles rather than weakening the
  rule.

## 2026-08-24

- Seurat command logging for wrapper APIs must not depend on stack inspection
  inside a shared helper. For ambient correction, the public entry point owns
  the call and resolved-parameter record. Large matrix inputs are represented
  by source/class/dimension metadata rather than copied into `@commands`; exact
  cluster vectors and method-specific scalar controls remain stored. The
  ShennongOpt bridge resolves current `sn_*` exports first and uses legacy
  `sno_*` aliases only when an older installed build exposes no current name.
- The self-written consensus algorithm left `sn_run_annotation()`. With PopV
  admitted as a full multi-algorithm voting backend, Shennong no longer needs a
  second, non-equivalent vote definition; marker scoring could not label
  pbmc3k reliably (59% coarse accuracy) while every reference backend exceeds
  93%. Annotation results are now backend labels plus descriptive cluster
  summaries (modal label + agreement share); hierarchy comes from the bundled
  marker-atlas parent lookup and ontology mapping stays.
- AutoZyme was replaced by ShennongOpt (`../shennong-opt`) because the project
  needs an acceleration engine it owns. Wrapper names were neutralized to
  `*acceleration*`, patch keys map onto ShennongOpt's registry
  (seurat/scran/decontx/scdblfinder/coralysis/ucell/lisi/rogue), and hot paths
  without counterparts deliberately run upstream rather than keeping a second
  accelerator installed. Python pixi runners lost their autozyme dependency;
  manifests no longer carry patch evidence.

- PopV enters as a full `sn_run_annotation(method = "popv")` backend rather than
  a native ensemble of the existing R backends. The upstream package owns the
  voting population (SVM, XGBoost, CellTypist, scVI/scANVI/bbknn/harmony kNN,
  optional OnClass), so re-implementing vote aggregation locally would create a
  second, non-equivalent consensus definition. The wrapper keeps PopV's
  scientific payload untouched and adds only standardization: agreement counts
  normalized by the number of run algorithms become `prediction_score`,
  consensus labels are stored under the unified annotation result schema, and
  cells dropped by the upstream min-count filter keep NA labels instead of
  invented ones. `hvg` passes through with upstream semantics; NULL means all
  shared features because small references otherwise lose every gene to the
  upstream `min_cells = 200` HVG support filter.
- scmap's output orientation changed across releases. The adapter must detect
  which axis matches the query cells rather than assume a fixed layout, and
  rejected assignments (upstream NA) map to an explicit `"unassigned"` label
  with score zero: silent NA rows crash downstream consensus validation, while
  fabricated labels would corrupt traceability.

## 2026-08-23

- Strict backend-conformance CI must install the exact upstream versions named
  by its executable contracts. An unversioned Bioconductor dependency is not a
  floating compatibility test: it makes a reproducible contract fail whenever
  the repository publishes a newer patch release. Version expansion requires a
  separate comparison and contract update, not relaxation of the strict gate.

## 2026-08-22

- CellTypist's Seurat dependency is input-specific. Seurat objects require the
  Seurat package and are exported as sparse MatrixMarket bundles; existing file
  paths are passed directly to the CLI and return a prediction table without
  requiring Seurat. For path input, `transpose_input` controls only the CLI
  flag and must match the orientation already stored on disk. The unified
  annotation backend defaults independently to count-like `counts`; it must not
  inherit the generic log-normalized `data` layer because CellTypist normalizes
  MatrixMarket/CSV inputs internally. Output parsing follows the files and
  columns CellTypist actually produced rather than assuming that a requested
  majority vote always yields three CSV columns. Temporary-directory ownership
  is recorded when the directory is created; cleanup must never infer ownership
  from a user path's basename. Known normalized/scaled Seurat layers fail closed
  rather than merely warning and continuing with a scientifically different
  input transformation. Unified annotation uses selected-label probability
  when the upstream probability matrix is present; absent confidence maps to a
  conservative zero/low-confidence state, never an invented score of one.
- Core real-data documentation must remain invariant to optional packages that
  happen to be installed on the builder. Slingshot/tradeSeq execution therefore
  requires the explicit extended profile as well as the packages themselves.
- Unreleased work uses the package development suffix and a pkgdown-recognized
  development NEWS heading so the website cannot silently omit current release
  notes.

## 2026-08-21

- Sparse external-tool interchange is the default when the downstream public
  API supports it. CellTypist accepts MatrixMarket with gene/cell sidecars, so
  Shennong must not materialize a genes-by-cells data frame merely to write CSV.
  Orientation is part of the adapter contract and is tested in both directions.
- Repository cleanup is whitelist-based and dry-run-first. Generated checks,
  tarballs, logs, bytecode and optional site output may be removed only after
  proving that no target contains a tracked file. Real fixtures, research
  outputs, user history/settings, CodeGraph state, Git state and benchmark
  inputs without a governed reconstruction source are never inferred to be
  disposable.
- Documentation overlap is resolved through navigation and narrative entry
  points, not by deleting executable module articles. The pkgdown home and
  workflow map begin with the scientific question and biological replicate,
  while detailed articles remain the source of check-safe code and real-data
  visual evidence.
- A core real-data article cannot silently depend on an install or download.
  Dependency-free Shennong implementations are used for core examples where
  available (for example abundance permutation and Louvain); network-backed
  resources are frozen locally; and genuinely optional backends such as
  HGNChelper or Slingshot/tradeSeq are classified as extended. Runtime coverage
  must trace both the source namespace and its attached export bindings.
- The documentation site must be usable without third-party runtime assets.
  Bootstrap/bslib styling, CSS, navigation and sidebars are package-local;
  external analytics, font downloads and CDN scripts are not part of the
  rendered site contract. Light/dark contrast, keyboard focus, reduced motion,
  responsive layouts and print output are explicit theme requirements.

- Usage research is all-public-API by default, not analysis-only. Plot,
  get/list, store, IO, validation, installation and backend-adapter calls are
  classified alongside analysis entrypoints; usage-control APIs are excluded
  from ordinary wrappers to avoid recursion. Root calls are research
  entrypoints and nested public calls are components, so inclusive elapsed time
  is not summed twice. The current namespace-binding implementation explicitly
  does not claim references saved before tracking was enabled.
- Public-API and method parameter matrices are static admission artifacts. They
  must cover current formals, selector values, dispatch cells, pairwise axes and
  named high-risk cases, but `runtime_classified` and a fresh matrix do not
  assert execution or success. Clustering and enrichment have dedicated
  matrices because their selectors encode scientifically distinct backends.
  Only a contract runner with an independent upstream oracle can produce
  backend-conformance evidence.
- Remote research uses a local SQLite outbox and explicit delivery, never a
  network write inside a scientific function. `remote_research` consent binds a
  policy/version, purposes, data categories, expiry and optional cohort label
  into a stable, tamper-checked receipt; no participant/installation identifier
  is generated. A flush selects only sessions carrying the exact receipt and
  applies its field-level category projection, leaving other receipts pending.
  A fresh DBI connection factory stays in memory, credentials are never
  serialized, remote PID/error text is omitted, and failed delivery remains
  retryable locally. Shennong-created remote tables enforce unique session/run
  IDs; administrator-created tables must do the same. Direct DBI is for managed
  deployments; public desktop studies require an ingestion service.
- Base R/data.table replacement is profile-gated. Public tibble boundaries and
  small interpretation/result tables retain their tidyverse semantics. The
  million-row composition/ROE contingency core moves to base R because it was
  faster than both dplyr and data.table under an executable differential test;
  grouped QC remains dplyr because data.table was slower in the measured case.
- AutoZyme automatic admission is operation-specific. Only validated owned
  intersections remain automatic: `cellchat`, `clusterprofiler`, `lisi`,
  `nichenetr`, `scdblfinder`, `seurat`, `seurat_merge`, `soupx`, and `ucell`.
  This decision supersedes the broader historical automatic-set entries below.
  Coralysis, standalone decontX, broad Seurat targets, JoinLayers, tradeSeq and
  WGCNA are explicit-only until their guards match Shennong's scientific
  defaults. RPCA/CCA integration and default JoinLayers fail closed against a
  manually active broad patch; scDblFinder is automatic only for its strict
  all-default sparse envelope.
- Workflow observability is explicit infrastructure rather than implicit
  telemetry. Loading Shennong performs no tracking IO or remote connection. A
  caller selects a local outbox and one of development, production, test, or
  benchmark; production is never inferred. The process-local registry retains
  nested parent/root identities and restores original bindings on disable.
- Usage parameters follow an allow-and-summarize privacy boundary. Short
  literals such as method names, seeds, dimensions, and thresholds may be
  retained; objects, matrices, gene/signature/cell/sample/patient values,
  paths, endpoints, credentials, prompts, responses, and free text are never
  stored. Local mode has no remote path; managed remote delivery requires a
  separate consent receipt and explicit flush. No installation identifier is
  generated, and SQLite IDs must not consume the analytical R RNG.
- AutoZyme source trust and upstream-version strictness are separate gates.
  The pinned AutoZyme revision or exact trusted vendored patch source is always
  required. `strict = FALSE` may admit an upstream version-label drift behind
  the patch's runtime guards, but cannot admit an unverified AutoZyme build.
- Acceleration performance evidence uses three fresh-process arms: direct
  upstream, Shennong with AutoZyme disabled, and Shennong with it enabled.
  Eligibility, scoped activation, target intersection, output parity, and an
  internal fast-path hit are distinct claims. Until AutoZyme exposes per-call
  hit counters, a benchmark may provide strong empirical speed/parity evidence
  but must leave `fast_path_hit` unknown.
- `sn_enrich()` follows a joint clusterProfiler/enrichit contract rather than a
  Shennong-only raw-p filter. ORA forwards its explicit universe, raw/adjusted
  cutoff, adjustment method, q-value cutoff, and gene-set-size bounds. GSEA
  forwards the common supported controls; its exact cutoff and overlap behavior
  is versioned because enrichit 0.2.1 and later releases differ. The conformance
  profile therefore gates both clusterProfiler 4.20.0 and enrichit 0.2.1.
- A two-variable numeric enrichment formula is ambiguous: it may be a GSEA rank
  or a numeric-coded ORA group. Such calls now require explicit `analysis`.
  Grouped ORA remains `gene ~ group`; current global GSEA remains
  `gene ~ statistic`; clusterProfiler's three-variable grouped-GSEA formula is
  explicitly outside the current envelope.
- GSEA rank identifiers must be unique and finite. Silent `max()` collapse is
  removed; callers must opt into `max_abs`, `max`, or `mean`, with `max_abs`
  retaining the direction of the largest-magnitude statistic. clusterProfiler
  4.20 accepts but does not forward `seed`/`eps` through its dots, so Shennong
  does not expose those controls as false no-ops; reproducibility uses the same
  caller-side `set.seed()` convention as the direct upstream call.
- `sn_enrich()` on clusterProfiler 4.20 enters enrichit rather than fgsea. Only
  the exact clusterProfiler annotation-cache patch belongs to that workflow
  scope; the separately registered fgsea patch cannot be used as evidence for
  this call path. Serious backend warnings remain visible, and the outer
  provenance context survives until optional result storage.
- The first `sn_run_cluster()` reference subject is the explicit no-batch
  Seurat policy pipeline with blocked/rare features disabled and reuse off.
  NormalizeData, HVGs, ScaleData, PCA, NN/SNN graphs, the fixed-seed partition,
  and single-thread UMAP must all match stage by stage. `HGNChelper` is required
  only for custom blocked-symbol validation, not an ordinary Seurat run.
- A clustering reuse or checkpoint signature is an input-content contract, not
  a parameter-only cache key. It binds a blockwise digest of the selected layer,
  cell/feature identity, and the values of metadata used for batching, grouped
  HVGs, regression, supervision, or integration. This intentionally pays one
  bounded streaming read when reuse is enabled rather than returning stale
  scientific state after same-shaped input mutation.
- Graph and reduction ownership must be explicit. Clustering uses the SNN graph
  named by the current `FindNeighbors()` call even when same-named graphs were
  overwritten in place; CCA/RPCA propagate the actual `new.reduction` selected
  by `backend_control`. Temporary joined analysis layers are restored to
  the original split-layer topology and payload after integration.

## 2026-08-20

- Backend correctness is a three-arm contract. The base scientific comparison
  is a direct upstream public API/reference pipeline versus the same Shennong
  call with AutoZyme disabled; an accelerated Shennong arm is additional patch
  evidence and cannot substitute for wrapper-to-upstream parity.
- Conformance claims are parameter-envelope and output-field specific. Every
  public formal is classified in a machine-readable installed contract, and
  scientific payload, wrapper mutation/storage, input immutability, conditions,
  seeds, threads, fixtures, and dependency identity are separate evidence.
  Correlation alone is never sufficient for a non-exact numerical result.
- The 64 methods already marked implemented form a frozen, explicitly
  unverified migration backlog. A new method may not extend that list; it must
  reach `admitted` status with a direct oracle, hashed tiny and real fixtures,
  fresh-process C2 evidence, zero unexpected skips, and any risk-required C3
  matrix. The first Seurat normalization, silhouette, and edgeR contracts remain
  `pilot`, so their passing same-process tests do not overstate release
  conformance.
- Missing optional dependencies remain acceptable in the ordinary broad package
  suite, but a dedicated conformance profile owns a fixed dependency shard and
  treats a missing declared backend as failure. Correctness gates use one thread
  unless the contract explicitly validates additional thread counts.

## 2026-08-15

- scran does not support BPCells `IterableMatrix` inputs through
  `quickCluster()` and `computeSumFactors()`. Shennong therefore materializes
  the selected scran input directly as a sparse `dgCMatrix`, never through a
  dense intermediate, while leaving the Seurat object's original BPCells count
  layer unchanged.
- Persistent clustering recovery is run-granular and signature-gated. A
  parameter-grid checkpoint is written only after one complete `run_id`, using
  a same-directory partial file followed by atomic rename; the previous
  checkpoint is removed only after the new one is complete. Recovery must match
  package version, cell/feature identity, batch labels, grid, and analysis
  arguments. Runtime provenance distinguishes R heap peak from Linux backend
  process-tree RSS and does not claim GPU-memory coverage.
- `backend_control` discoverability is an executable API: the exported
  `sn_integration_control_template()` is the canonical complete list of fields
  consumed by each backend. Static help and the clustering article describe the
  same templates; Seurat CCA/RPCA remain intentionally open to extra
  `IntegrateLayers()` arguments.
- Clustering comparison identity has three levels: `preprocess_id` identifies
  normalization/HVG/PCA preparation, `embedding_id` identifies a native PCA or
  integrated latent space and its graph/projections, and `run_id` identifies a
  clustering parameter combination. Explicit vectors for scalar controls form
  a conditional Cartesian grid, while naturally vector-valued controls remain
  whole values. Resolution is deliberately excluded from `embedding_id`, so
  resolution variants reuse the graph and UMAP. Method-only calls preserve the
  historical method-keyed names. UMAP is the only default projection; t-SNE is
  opt-in through the existing `run_tsne` control.
- scIB comparison is stratified by `preprocess_id`. Every preprocessing group
  requires its own unintegrated baseline and every `embedding_id` is exported
  once; run-level rows sharing an embedding inherit the same metric values.
  Rankings are reported both within preprocessing group and across selected
  runs, and UMAP/t-SNE remain excluded from metric inputs.

- Multi-method RNA integration is one shared preprocessing run followed by
  independently named analytical branches. The uncorrected baseline retains
  the real `pca` reduction, while Harmony, Coralysis, Seurat integration, and
  learned backends retain their native corrected spaces; corrected coordinates
  must not be relabeled as method-specific PCA.
- Every comparison branch must keep its graph, cluster metadata column, UMAP,
  and t-SNE without overwriting another branch. The discoverable contract is
  `object@misc$integration_comparison$results`, which maps method names to the
  stored Seurat components and their backend parameters. The canonical baseline
  spelling is `unintegrated`; `unintergrated` remains a warning-producing alias
  for compatibility with early user code.
- Integration benchmarking uses each method's native low-dimensional reduction,
  never its UMAP or t-SNE. scib-metrics receives one shared sparse normalized
  matrix and one shared, batch-by-label-stratified cell set, with the
  unintegrated PCA as its required pre-integration baseline. Graph-only methods
  remain discoverable but are marked non-comparable in this embedding contract.
  A supervised method trained with the evaluation label is flagged as label
  leakage and must not be ranked as if it were an unsupervised method.

## 2026-08-14

- Coralysis accepts `matrix`, `data.frame`, or `dgCMatrix` inputs but not a
  BPCells `IterableMatrix`. Shennong therefore subsets to the selected
  integration features first and then performs a direct sparse coercion to
  `dgCMatrix`; it must never call `as.matrix()` or materialize the complete
  BPCells expression layer at this boundary.
- Coralysis defaults to one worker in Shennong. Its upstream `threads = 0`
  behavior can fork across the host and multiply the resident sparse matrix;
  on the 183,547-cell HILCA run this created about 20 R workers and exhausted
  91 GiB RAM plus 8 GiB swap during cluster-seed computation. Higher worker
  counts require an explicit user override and a host-memory budget.
- Integration input provenance is an executable contract: scVI-family and
  scPoli exporters must read the exact `assay`/`layer` selected by
  `sn_run_cluster()`, record that source, and be tested with values that differ
  from the ordinary `counts` layer. A Python config field alone is not evidence
  that the selected layer was exported.
- scPoli is a learned latent-space backend, so Shennong trains
  `scarches.models.scpoli.scPoli` and imports its latent representation. A PCA
  placeholder may not be labeled as scPoli integration.
- BBKNN is a graph integration method rather than an expression correction or
  latent-space method. Shennong therefore imports BBKNN connectivities, uses
  that graph for `FindClusters()` and graph-based UMAP, and does not run a
  second ordinary `FindNeighbors()` step that would erase the BBKNN result.
- Python backends must retain complete expression and protein matrices as sparse
  objects. A learned backend may create a bounded dense minibatch tensor when
  required by its neural network, and low-dimensional latent/PCA/UMAP outputs
  are dense by definition, but full-matrix `toarray()` or dense scaling is not
  an acceptable implementation path.
- Python AutoZyme activation is backend-call evidence, not environment-level
  marketing. A managed pixi template includes the pinned fork only when its
  bundled runner executes a registered patch target. The runner must activate
  before the hot call, require the validated upstream version and input scope,
  preserve upstream fallback and environment-variable opt-out, and serialize
  requested/active/inactive status. Cell2location is restricted to CPU
  full-batch training because its cached likelihood is unsafe for minibatches.
  Merely importing
  Scanpy, scVelo, Squidpy, or another patchable package is insufficient.
- AutoZyme user logs describe the operation whose acceleration scope was
  enabled, not every patch that happens to be active. Unpatched Seurat calls do
  not activate or advertise unrelated patches; guarded fast-path provenance
  remains distinct from scope activation.

## 2026-08-03

- The package pins the user's `zerostwo/autozyme` fork rather than mixing
  Shennong copies with upstream patches. UCell, LISI, scDblFinder, and SoupX
  therefore use the fork's registered implementations; only the unrelated
  SeuratObject merge/JoinLayers patches remain vendored.
- Ambient RNA correction calls the standalone `decontX::decontX()` API on
  count matrices. `method = "auto"` selects `decontX::decontPro()` for one
  detected ADT/protein/CITE assay, while `method = "decontx"` remains the
  explicit RNA path. CITE-seq correction requires explicit/provided cell
  types or Shennong clustering because decontPro does not infer them natively.
- The `decontx_standalone` AutoZyme hook is fail-closed and scoped only around
  the direct decontX call. The local AutoZyme checkout has the hook, but the
  pinned fork `main` revision currently lacks it; this source/revision gap is
  reported rather than hidden behind a bundled substitute.

## 2026-08-01

- Historical decision, superseded by the strict operation-specific 2026-08-21
  policy: clusterProfiler and fgsea used independent relaxed-version AutoZyme scopes.
  The official clusterProfiler patch targets the retired 4.16/DOSE ORA path and
  cannot register on 4.20, so Shennong vendors an exact cache-only replacement
  for `get_GO_data()` on the 4.20/enrichit path. Statistical ORA/GSEA kernels,
  p-value adjustment, and result construction remain upstream. The process
  cache key includes annotation package/version, ontology, and key type.
- Ambient and doublet backends own their default preliminary clustering.
  decontX and scDblFinder therefore use native clustering unless the caller
  selects `cluster_backend = "shennong"` or supplies assignments. SoupX is the
  exception because it has no native clustering and retains the Shennong
  default. This avoids silently paying for a full Seurat workflow before a
  backend that can construct its own groups.
- Seurat automatic AutoZyme activation is version-label tolerant but remains
  input/structure guarded and transactionally scoped. Registered patches are
  activated with relaxed upstream-version gating so compatible Seurat releases
  are not excluded solely by version metadata; guarded fast paths retain
  captured-upstream fallback. BPCells suppression remains mandatory. The
  scDblFinder patch uses exact target function fingerprints instead of a version
  equality check, so changed internals fail closed.
- CellChat and call-safe NicheNetR communication scopes also use relaxed
  upstream-version gating for the current compatibility window. Their dense/
  backend-specific input guards and captured-upstream fallbacks remain in force;
  strict version reports remain available through `sn_check_autozyme()` and
  explicit management calls.
- Performance evidence must report regressions as well as wins. AutoZyme
  comparisons therefore run baseline and accelerated conditions in fresh
  workers, require exact output fingerprints and rollback, summarize medians
  across alternating-order repetitions, and distinguish operation elapsed time
  from complete-worker peak RSS. A patch may be presented as a speed win
  without being presented as a universal memory win.
- Successful lazy AutoZyme activation is user-visible through one INFO log per
  automatic scope, emitted after state verification and before analysis. The
  log reports enabled patch names rather than claiming fast-path execution,
  because individual guarded patches may still fall back for unsupported input.
- Shennong temporarily vendors AutoZyme's finalized `seurat_merge` and
  `seurat_joinlayers` patches because the pinned official AutoZyme revision
  does not yet register them. The integration retains the one-method target
  boundary, exact source fingerprints, captured-upstream fallback, and scoped
  activation/rollback. The broad legacy `seurat` patch remains disabled on
  BPCells-backed calls, while the narrow JoinLayers path may use its separately
  validated public BPCells fast route. Shennong additionally admits released
  SeuratObject 5.4.0 after local exact-parity tests, alongside AutoZyme's
  original 5.4.0.9001 development target.
- The former Shennong-local scDblFinder patch was removed on 2026-08-03 after
  the user's AutoZyme fork `main` shipped the refreshed direct provider set.
  The 1--33,000-cell, exact-`dgCMatrix` and default-call boundaries remain
  AutoZyme's runtime contract; grouped/BPCells and non-default calls remain
  upstream behavior.
- Automatic AutoZyme acceleration is a lazy workflow boundary, not a
  package-load side effect. The exact non-approximate Shennong integration set
  is CellChat, clusterProfiler, standalone decontX, fgsea, LISI, NicheNetR,
  Seurat, SoupX, tradeSeq, UCell, scDblFinder, and WGCNA;
  each patch requires the pinned AutoZyme build and exact validated upstream
  version, and is restored to its pre-call state after success or error.
  Missing or drifted dependencies skip acceleration instead of changing
  analytical behavior. BPCells-backed Seurat calls suspend the Seurat patch
  because its validated fast path can materialize the full counts matrix.
  Result provenance is attributed only inside the workflow scope where a
  compatible patch was active.
- SoupX acceleration is scoped only to the fractional `adjustCounts()` step.
  Shennong performs the upstream stochastic integer rounding afterward, which
  preserves the existing count-layer and seeded-RNG contract while allowing the
  exact fork AutoZyme sparse kernel to run. The old Shennong-local SoupX patch
  and compiled kernel were removed on 2026-08-03; exact AutoZyme and SoupX
  version checks remain the source boundary.
- Seurat assay/layer names describe analytical semantics, while BPCells and
  `dgCMatrix` describe storage backends. `sn_set_layer_backend()` is therefore
  the bidirectional public boundary; it changes storage without renaming
  layers. Materialization never deletes external BPCells directories, and the
  older `sn_convert_bpcells()` entry point remains a compatibility wrapper.
- Automatic BPCells integer compression is limited to count-like layers whose
  in-memory values can be proven safe for `uint32_t`. Explicit unsafe
  `uint32_t` conversion fails instead of truncating fractional or invalid
  values.
- BPCells-backed inputs remain lazy in `sn_initialize_seurat_object()`.
  Operations that intrinsically require an in-memory sparse matrix must use a
  direct sparse coercion rather than `as.matrix()`.
- `scDblFinder` currently requires `CsparseMatrix` counts. For BPCells-backed
  objects, `sn_find_doublets()` therefore requires an explicit donor/capture
  `group_by` and materializes each group independently. `n_workers = 1` is the
  memory-minimizing default; higher concurrency intentionally trades memory
  for throughput. Ungrouped BPCells input fails before materialization instead
  of silently loading the full dataset.

## 2026-07-27

- Optional packages named by tests through `library()`, `require()`, or
  `loadNamespace()` must be declared in `Suggests`, even when the call is
  guarded by `skip_if_not_installed()`. `R CMD check` performs a static
  dependency audit before it decides whether the optional test can run.

## 2026-07-26

- Result Bundle v1 separates producer claims from platform authority. A package
  can name immutable inputs, candidate output paths/digests, package versions,
  and an optional Runtime Job claim; it cannot authoritatively assert the OS
  Run, Project, Plan, actor, Runtime-assigned Artifact UUIDs, or compatibility
  lock. During promotion, OS derives those fields from its Job record and the
  Runtime manifest. Optional producer claims fail closed when they disagree,
  but fields the producer cannot know are not hidden v1 requirements.
- The supported headless R path is ShennongData -> Shennong OS -> ShennongDB.
  Personal access tokens and the canonical Project UUID terminate at OS; DB
  admin credentials never enter the R client. Projectless access is limited to
  public catalog discovery, while inspect, query, resolve, download, and
  governed Artifact operations require project scope.
- Governed Artifact promotion is complete only after OS has re-read the exact
  Runtime bytes, verified size and SHA-256, uploaded them through DB, re-read
  the exact Resource binding/Entity/Activity records, and recorded stable
  platform-derived lineage. Caller provenance is retained only as explicitly
  unverified claims and cannot inherit an `integrity_status = "verified"`
  label.
- Runtime compatibility admission binds Result Bundle schema v1, the canonical
  runtime-toolchain manifest digest, and exact Shennong/ShennongData versions
  and commits. Explicit mismatches fail before execution; a missing lock
  remains visible as legacy `unbound` rather than being silently treated as
  verified.
- DB Artifact content responses carry the canonical `X-Content-Sha256`.
  Internal OS reads explicitly request a non-redirected stream so S3 presigning
  cannot break promotion or leak the admin header across origins; user-facing
  clients still never follow a credentialed cross-origin redirect.
- Compiled R packages restored from CI caches must be load-tested after
  dependency resolution when a `LinkingTo` provider can change its native ABI.
  Pkgdown therefore uses cache epoch 2 and conditionally rebuilds `stringfish`
  from source when it cannot load against the active `RcppParallel`/TBB. The
  workflow neither pins an obsolete `RcppParallel` nor disables dependency
  caching for every run.
- `/home/duansq/dev/packages/shennong` is the maintainer coordination center
  for the five-repository ecosystem, but the repositories remain independently
  versioned and released. Cross-repository status and contracts are recorded in
  `docs/codex/Ecosystem.md`; aggregate Git operations from the non-repository
  `shennong.one` parent are not permitted.
- OS remains the user/project authorization and orchestration gateway.
  ShennongData and user-facing MCP clients must not receive a headless
  ShennongDB admin key, and Runtime workloads must not receive general DB
  credentials. Data movement will use OS-brokered, project/job/digest-bound
  grants for immutable artifacts.
- Runtime success is not analytical completion. A plan step may be completed
  only after its expected artifact bytes are verified, promoted into immutable
  ShennongDB Artifacts, linked to exact inputs and execution provenance, and
  accepted by the declared scientific/result validator.
- Ecosystem compatibility requires a versioned data bundle, analysis request,
  result bundle, and deployment compatibility lock. The lock binds all five
  commits, package and image digests, API/result schemas, Skill digests,
  environment locks, and actual backend availability.
- Modality claims are end-to-end claims. Package-level algorithms, generic file
  registration, method-registry entries, and successful arbitrary script
  execution are useful evidence but do not by themselves establish bulk,
  scRNA-seq, spatial, CITE-seq, or scATAC-seq platform compatibility.
- Shennong owns the service-neutral candidate result boundary identified by
  `shennong.dev/analysis-result-bundle/v1`. It contains the validated
  `analysis_result` envelope, immutable input
  identifier/revision/SHA-256 references, package and execution provenance, and candidate output artifact
  roles/digests. It contains no credentials and performs no DB, OS, Runtime,
  upload, authorization, or promotion calls; those remain external trust
  boundaries.
- Scissor's named phenotype alignment preserves sample identifiers after
  reordering. Downstream extraction retaining those names is contract evidence,
  not an implementation artifact to strip.

## 2026-07-15

- Dataset discovery, download, caching, and publication are owned by
  `ShennongData`, not by the analysis package. Shennong therefore removes
  `sn_load_data()`, `sn_list_datasets()`, `sn_download_zenodo()`, and
  `sn_upload_zenodo()` instead of retaining forwarding aliases; callers pass a
  materialized matrix, path, or Seurat object into the analysis API. Local real
  datasets used for validation and pkgdown are rooted at
  `SHENNONG_REAL_DATA_DIR` and excluded from source control. This supersedes the
  earlier in-package loader and Zenodo-distribution decisions retained below as
  historical context.
- Analysis fixtures and runtime reference knowledge have different ownership.
  `pbmc_small` and `pbmc_small_raw` move out with data distribution, while
  `marker_genes`, `hom_genes`, `shennong_gene_annotations`, and
  `shennong_signature_catalog` remain bundled because core annotation,
  species, filtering, and signature workflows directly depend on them.
- Real-data validation uses a small modality matrix rather than one synthetic
  object per function: Kotliarov covers PBMC/CITE-seq workflows; matched
  GSE72056 and TCGA-SKCM cover cancer single-cell, bulk, Scissor, survival, and
  deconvolution; Hermann covers trajectory and RNA velocity; two Visium
  lymph-node sections cover spatial integration. Only source declarations,
  deterministic preparation code, checksums, and coverage intent are tracked.
  Raw downloads, derived objects, rendered articles, benchmark results, and
  runtime-coverage reports stay below the ignored local data root.
- Real pkgdown builds are offline consumers of an already prepared data matrix.
  `scripts/build-pkgdown.R --real` must validate all bundles before rendering;
  it must never fetch data. The core profile is the routine real-output surface,
  while `--extended` is an explicit request to exercise installed optional
  backends. A function listed in a vignette is not considered runtime-covered
  until the tracing runner observes it during successful article evaluation.
  Core omissions fail the coverage gate; unavailable extended rows remain
  explicit `not_run` evidence rather than being simulated.
- The canonical analytical result schema is `1.0.0`, with one data-frame
  `tables$primary` plus stable named evidence tables, diagnostics, warnings, and
  provenance. Existing registered `object@misc` locations and table aliases are
  compatibility boundaries, not parallel stores. Runtime caches, large backend
  artifacts, and input manifests remain visible to audits but are not
  misrepresented as tabular analytical results. Every populated top-level
  `object@misc` entry outside those registered boundaries remains visible as
  `unregistered`; Shennong does not assume ownership or migrate it.
- Label-transfer predictions are analytical cell-level evidence and therefore
  use the canonical `annotation` result contract. The historical compact
  `object@misc$label_transfer` record remains a registered compatibility
  artifact rather than becoming a second analytical source of truth.
- Result migration is additive and explicit. Reads may normalize compatible
  legacy payloads, while `sn_audit_results()` provides a non-mutating inventory
  and `sn_upgrade_results()` performs an in-place upgrade that records the
  source schema spelling. Unsupported semantic versions and unsynchronized
  legacy/canonical tables fail validation.
- Result consumers use exact `[[...]]` lookup at contract boundaries. R's
  partial `$` matching is not acceptable for schema-bearing fields because a
  similarly named field such as `tables_backup` can otherwise masquerade as
  `tables`.
- Direct Scissor analysis is cell-first because Scissor selects phenotype-linked
  cells from bulk-to-cell correlations; state and single-cell sample summaries
  are descriptive aggregations, while the bulk sample remains the inferential
  unit. The state-priority wrapper remains for compatibility and shares the same
  backend rather than maintaining a second implementation. Scissor's `cutoff`
  is an alpha-search stopping condition, not a guaranteed selected-cell ceiling;
  a miss remains visible and the cell set is labeled exploratory.
- Survival analysis keeps samples as the inferential unit and stores enough
  evidence to audit model validity rather than only returning hazard ratios.
  Per-feature Cox failures remain explicit rows; grouping cutpoints use only
  endpoint-complete finite observations; proportional-hazards tests and scaled
  Schoenfeld residuals are retained for diagnosis and plotting.
- AutoZyme acceleration is a lazy workflow-call scope, not a package-load hook
  or persistent process mutation. The automatic set is CellChat, NicheNetR,
  clusterProfiler, fgsea, Seurat, tradeSeq, and WGCNA. Shennong requires the
  pinned AutoZyme source plus an installed, exactly validated upstream version;
  it skips absent or drifted dependencies safely, never activates approximate
  patches automatically, and restores the pre-call state after success or
  error. `options(shennong.autozyme = FALSE)`, `AUTOZYME_DISABLED`, and
  `AUTOZYME_DISABLE` block automatic scopes without deactivating manually active
  patches; explicit helpers intentionally ignore those opt-outs. BPCells-backed
  Seurat layers are excluded from the Seurat fast patch because its non-sparse
  coercion can materialize the on-disk matrix. A manually active Seurat patch is
  therefore suspended only for that call and restored afterward. Automatic
  loading also restores `future.globals.maxSize` before analysis. This is a
  Seurat-call safety boundary, not a declaration that CellChat, tradeSeq, or all
  other Shennong backends are BPCells-native.
- Backend-safe label encoding is an adapter concern. CellChat receives encoded
  factor labels when user labels are numeric or otherwise unsafe, and Shennong
  decodes source and target columns before returning evidence. Label transfer
  similarly requests Seurat's table-returning `TransferData()` contract rather
  than passing a query object and accepting the Seurat 5 object-returning form.
- Explicit assay selection must remain end to end. Plot-level value extraction,
  shared limits, and rendering all use the requested assay, so visualizing ADT
  or another non-default assay never depends on temporarily changing
  `DefaultAssay()`.
- `sn_find_de()` is the stable differential-expression entry point across
  single-cell, pseudobulk, and standalone bulk inputs. Modality auto-detection
  is based on the input contract, not an inferred biological claim;
  `sn_find_bulk_de()` remains a thin compatibility wrapper so existing scripts
  do not break.
- RegVelo shares the managed velocity environment and the existing
  `sn_run_velocity()` result schema with scVelo, but it requires an explicit
  prior GRN. Shennong normalizes supported prior formats and retains
  RegVelo-native model/latent-time evidence rather than disguising RegVelo as a
  scVelo option with equivalent assumptions.
- The package MCP server is a read-only discovery surface over stdio. Its tool
  list is intentionally limited to registry inspection, method status, exact R
  help, bundled workflow guides, and package metadata; arbitrary R execution,
  filesystem writes, and implicit dependency installation are outside this
  server's authority.
- Agent integration is shipped as package assets, not repository-only prompts.
  The dedicated MCP skill follows the same API map and workflow recipes as the
  other installed Shennong skills so agents have one package-versioned source
  of operational guidance.
- Routine push validation should avoid duplicated expensive work. Coverage
  owns the full test suite, the ordinary R CMD check job uses `--no-tests`, and
  manual dispatch can restore the full check path. Pkgdown uses lazy,
  example-free builds on pushes and reserves clean full builds for weekly,
  manual, and release validation. This changes execution frequency, not the
  release gate.
- The public `sn_run_cluster()` entry point keeps a compact formal list and
  resolves its long-standing tail controls from `...` through a fixed allowlist
  into one named argument bundle before calling the single-argument private
  implementation. This preserves named calls, positional tail calls, defaults,
  and explicit `NULL` values; unknown and duplicate tail controls fail
  explicitly. Installed-package tests must use expression-scoped namespace
  mocks so a test double cannot replace this public binding in later files.
- The completed analysis/publication roadmap is published as `v0.2.0`. This is
  a pre-1.0 minor release because it adds a broad stable workflow surface and
  includes intentional experimental API changes accumulated since `0.1.4`.
  `main` now uses `0.2.0.9000`; later features belong to the next release
  instead of extending the frozen `0.2.0` changelog.
- `README.Rmd` is the source of truth for the repository landing page, and
  `README.md` must be regenerated from it. The supported-software summary is
  organized by analysis module and names the stable Shennong entry point,
  backend software, and execution model rather than presenting optional
  dependencies as if they were bundled.
- Public documentation must distinguish method implementation from current
  machine availability. A registry entry can be implemented through a direct
  backend, managed pixi/CLI workflow, or explicit runner/result adapter;
  `sn_list_methods()` and `sn_method_status()` remain authoritative for local
  runtime and installation status.
- Development indexes must be excluded at both the root-directory and child
  path levels because `R CMD build` can preserve an empty ignored directory.
- Warning suppression remains message-specific. The `enrichit` qvalue fallback
  is benign when it explicitly returns missing q values for a tiny result, but
  other qvalue, enrichment, and mapping warnings remain visible.
- Backend-specific annotation, trajectory, and fate functions remain internal
  adapters selected by stable workflow entry points. Multimodal analysis has a
  separate public entry point because modality is a research-level workflow
  choice, not only a backend toggle.
- Monocle 3 is an optional direct R backend because its graph-learning and
  ordering API can consume the package's count and reduction contracts.
  Palantir and scCODA remain explicit runner/result adapters so Python runtime
  ownership and backend-native fitting choices stay visible and auditable.
- Registry `implemented = true` means Shennong provides either a tested direct
  backend or a tested, documented standardization boundary. It does not imply
  that every optional third-party runtime is installed in the R library.
- Publication figures remain native ggplot/patchwork/ComplexHeatmap objects;
  Shennong attaches a versioned specification attribute rather than introducing
  a composition-breaking figure class.
- Generic profiles are stable layout presets, not claims about current journal
  requirements. Automatic sizing uses auditable heuristics for points, panels,
  categories, labels, heatmaps, networks, and spatial aspect ratios, with
  explicit user overrides taking precedence.
- Figure bundles are the reproducible delivery unit: rendered formats, plotted
  source data when available, calculated spec, session, QA report, byte size,
  and MD5 checksums share one manifest.
- Standalone bulk analysis uses feature-by-sample matrices with metadata
  aligned by sample ID and returns the common analysis-result contract directly;
  it does not force bulk data into a Seurat object or hide design metadata in a
  plotting wrapper.
- Bulk DE method selection is driven by data scale and design: integer counts
  default to edgeR, continuous normalized expression to limma, and formulas
  with random effects to dream. The numerator/denominator contrast direction is
  always explicit and retained with design/filter diagnostics.
- WGCNA module-trait, Cox survival, pathway, and clinical association workflows
  keep biological samples as the inferential unit. Their plotting helpers
  consume retained result tables and do not recompute evidence.
- Spatial coordinates are first-class stored evidence, and every spatial plot
  preserves their aspect ratio. Local KNN construction is memory-bounded by
  computing one query location at a time rather than allocating an all-by-all
  distance matrix; larger projects can use the existing Squidpy backend.
- Spatially constrained communication augments a previously computed unified
  communication result with mean nearest-group distance. It filters evidence;
  it does not rerun ligand-receptor inference or claim that proximity alone is
  communication.
- BANKSY and nnSVG are direct optional Bioconductor paths. BayesSpace,
  CellCharter, stLearn domain imports, SPARK-X, and STAligner remain explicit
  runner/result adapters so package-specific objects and external runtimes are
  not silently replaced by approximate local algorithms.
- RNA velocity and fate mapping share one isolated CPU pixi environment but
  remain separate result types. scVelo consumes explicit spliced/unspliced
  layers and stores its H5AD artifact for CellRank; CellRank GPCCA consumes the
  directed transition kernel and never reconstructs fate from plotted arrows.
- Terminal-state selection remains explicit and auditable. CellRank's
  stability rule is the default; users can select `top_n` or declared terminal
  states when the stability threshold has no valid macrostate. Synthetic smoke
  tests use deterministic velocity and `top_n` only to make backend execution
  reproducible, not as universal biological defaults.
- Program discovery uses a dependency-free multi-restart NMF implementation
  with explicit dense-size guards and restart diagnostics. cNMF and Hotspot
  remain external adapters because their environments and graph construction
  should not be hidden behind an R-package dependency.
- GENIE3 is the directly runnable GRN backend. pySCENIC is the preferred full
  motif-pruned workflow through explicit runner/result adapters; deprecated R
  SCENIC is retained only for compatibility. Shennong calls its transparent
  group effect-size summary `eta_squared`, not SCENIC regulon-specificity
  score, so the two statistics cannot be confused.
- CNV malignancy calls are calibrated against user-declared normal cells, not
  an unlabeled global threshold. Backend CNV evidence remains auditable at the
  chromosome level; CopyKAT is run sample-wise, and inferCNVpy exports compact
  chromosome summaries instead of duplicating a full bin matrix in Seurat.
- Metabolic condition claims aggregate pathway scores by biological sample
  before testing. Curated UCell/GSVA scoring is the lightweight default;
  scMetabolism is optional, while scFEA and Compass enter through explicit
  runner/result adapters so their heavyweight environments are not hidden R
  dependencies.
- Communication backends retain native artifacts but expose a common primary
  schema. Multi-method consensus uses within-method percentile ranks;
  condition comparisons recompute ligand-receptor evidence within biological
  samples, never cells. MultiNicheNet delegates to its official sample-aware
  pseudobulk workflow, while the reserved `spatial_distance` field keeps the
  contract extensible without pretending that expression alone is spatial
  evidence.
- Differential abundance treats samples as replicates. Propeller is the
  cell-type default, Milo retains neighborhood-level inference, and the
  permutation backend shuffles sample labels rather than cells. Completed zero
  counts and per-sample contributions remain stored for audit.
- State priority keeps three input contracts separate: Augur-style
  separability uses state and phenotype metadata with sample-held-out folds;
  Scissor requires explicit bulk expression plus bulk phenotype; RareQ finds
  topology-supported states before sample-level phenotype association. The
  package does not silently substitute one scientific question for another.
- Slingshot is the P1 trajectory default and tradeSeq is the dynamic-gene
  backend. Shennong stores compact curves, topology, test tables, convergence,
  and fitted trends rather than duplicating full backend model objects inside
  every Seurat object. Raw counts remain sparse until the optional backend
  controls its own conversion.
- A supplied trajectory `lineages` list constrains start/end clusters and is
  audited against inferred Slingshot paths. It does not replace statistical
  inference with a user-drawn curve; mismatches remain explicit result
  warnings.
- Program scoring uses UCell as the per-cell default, retains AUCell as an
  alternative rank-based statistic, and positions GSVA/ssGSEA for aggregated
  samples or groups. Large sparse per-cell GSVA is rejected before an implicit
  dense conversion; users should aggregate or select UCell instead.
- Program differential tests aggregate cells to `sample_by` before inference.
  Cell-level testing remains possible only as an explicitly warned exploratory
  path, not as a silent substitute for biological replication.
- Annotation uses one public `sn_run_annotation()` entry point rather than one
  exported wrapper per backend. Consensus always preserves marker and reference
  evidence separately, confidence exposes the runner-up and margin, and LLM
  interpretation is downstream-only.
- The package ships a deliberately small Cell Ontology lookup snapshot with its
  release version and source. Unmapped labels remain explicit `NA` values; the
  package does not invent ontology identifiers, and projects can supply a
  larger audited mapping.
- Reference adapters retain their native prediction tables/evidence and add
  only compact model summaries to stored results. Large reference models are
  not duplicated inside every query object's result collection.
- The analysis roadmap is implemented in its declared order, beginning with a
  method registry and a versioned result contract before new analytical
  backends. Registry YAML files use the JSON subset of YAML so the imported
  `jsonlite` parser is sufficient and package installation does not gain a new
  mandatory YAML dependency.
- Registry discovery distinguishes `implemented` from `available`: planned
  methods remain discoverable without being advertised as runnable, while
  availability checks inspect optional R packages, executables, or pixi itself
  without installing anything.
- New results use one contract for tables, embeddings, graphs, models,
  diagnostics, parameters, input summaries, warnings, and provenance. Existing
  listable `object@misc` collections remain the compatibility storage boundary;
  their writes and reads are upgraded to the common contract rather than
  duplicating large payloads in a second collection.

## 2026-07-14

- CodeGraph is the first source-discovery tool for indexed R, Python, and
  workflow code, but deletion decisions must pair graph results with exact
  occurrence checks because dynamic dispatch and non-code documentation are not
  fully represented in the graph.
- Point-in-time prompts, plans, audits, and verbose validation histories belong
  under `docs/codex/archive/`; active maintainer context is limited to the
  indexed README, current status, decisions, roadmap, and consolidated
  governance note.
- Development smoke scripts must remain under `scripts/`, and all benchmark
  assets belong under the root `benchmarks/` hierarchy. Neither belongs in the
  installed package unless it implements a documented runtime feature.
- Source-package validation must reject local `.codegraph` state and generated
  plotting artifacts even if ignore rules are expected to exclude them.
- Optional rasterization must remain optional: when `ggrastr` is unavailable,
  plotting helpers should retain renderable vector point layers instead of
  forwarding an ordered-raster request that Seurat cannot satisfy.
- Shennong's data-server wrapper follows the public ShennongData 0.2 resource
  contract. Connections, resource discovery, assay/layer selection, and
  collection must use exported client functions rather than retired schema
  endpoint helpers.
- The pkgdown workflow keeps `dependencies: 'hard'` and explicitly installs
  optional packages used by executable articles. This avoids installing every
  heavyweight Suggests package while ensuring clean runners can render the
  `msigdbr`-backed feature-annotation example.
- Vignette chunks may execute only when the article constructs or loads every
  required input. Templates that depend on user-supplied multimodal objects,
  such as `pbmc_cite`, remain visible but use `eval = FALSE` in site builds.

## 2026-07-13

- Dot plots should preserve fixed coordinates for flat feature vectors, but
  grouped feature lists must defer to Seurat's free-width facet layout because
  ggplot2 does not allow free facet scales with a fixed coordinate ratio.
- Plot regression tests must build the rendered gtable when failures can occur
  during facet panel drawing; checking only the returned `ggplot` class is not
  sufficient for coordinate/facet compatibility.

## 2026-07-02

- SCTransform-based `sn_run_cluster()` should honor the same `block_genes` contract as log-normalized clustering. The final SCT HVG/PCA feature set should remove internally selected genes from bundled or custom blocklists, but explicit `hvg_features` remain user intent and may re-add a blocked gene.
- When users rely on default SCT `block_genes` but species cannot be inferred, Shennong should preserve the previous SCT behavior by skipping the default blocklist with a warning instead of failing synthetic/non-gene test objects; explicit `block_genes` still requires resolvable or supplied species.

## 2026-06-22

- Signature registry maintenance should be testable and usable without the
  optional upstream `SignatuR` runtime package. Shennong still builds its
  bundled snapshot from upstream during development, but add/update/delete
  helpers now mutate the package-owned tree representation directly so local
  tests do not require GitHub-only dependencies.
- Local CodeGraph indexes are analysis artifacts, not package source. Keep
  `.codegraph/` ignored by git and excluded from source builds while retaining
  CodeGraph audit notes under `docs/codex/`.
- Exported pixi/Python backend helpers should be discoverable on the pkgdown
  reference site. Group low-level `sn_call_*` helpers and backend-specific
  `sn_run_*` wrappers in a dedicated reference section rather than leaving them
  as undocumented reference orphans.
- Local CIBERSORTx execution should not be assembled as one shell string and
  should not persist credentials in dry-run or stored command artifacts.
  Structured `system2()` calls are safer for user-supplied paths/labels, while
  redacted display commands remain useful for auditing.
- Local package validation should avoid duplicate expensive work. The full
  `testthat::test_local()` suite is the dominant cost, especially clustering
  and DE/enrichment tests, so the pre-push helper should skip `R CMD check`
  tests after the suite already passed unless the maintainer explicitly asks
  for a maximal `--check-tests` run.
- Shared `object@misc` result collections should be registered centrally before
  they are written or retrieved. The registry intentionally distinguishes
  listable result collections from direct workflow artifacts such as clustering
  stage caches, integration manifests, BPCells layer paths, and input-source
  provenance, so malformed listable results fail early while backend artifacts
  remain documented but not exposed as analysis results.
- Dot-prefixed rio adapter exports remain exported by design because rio-style
  custom dispatch needs package-visible `.import.rio_*` / `.export.rio_*`
  symbols. Keep them documented under `sn_read()` / `sn_write()` instead of as
  independent user-facing workflows.

## 2026-06-17

- `block_genes` in `sn_run_cluster()` should be parsed per entry rather than
  requiring the whole vector to be either bundled signatures or custom genes.
  Users commonly mix signature families and explicit genes in one HVG blocklist,
  and signature leaf names such as `cellCycle.G2M` should resolve the same way
  they do through `sn_get_signatures()`. The final stored HVG set should reflect
  the filtered feature set unless users explicitly add a feature back through
  `hvg_features`.

## 2026-05-11

- SCTransform may evaluate through `future` when users have a parallel plan
  active, and the default 500 MiB global-export limit is too small for large
  Seurat objects. Shennong should raise `future.globals.maxSize` temporarily
  based on cgroup/system memory and object size for SCTransform calls, while
  restoring the user's previous option after the call.
- Current Shennong should favor one public spelling per concept over a
  compatibility-alias layer. Keep backend-local keys such as Python script
  config names only where the external backend requires them, but remove old R
  function aliases and retired public parameters from documentation, tests,
  and shipped Codex skills.

## 2026-05-10

- `sn_run_cluster()` should treat PCA as a backend requirement, not as a
  universal integration prerequisite. Harmony, Seurat CCA/RPCA, single-dataset
  RNA clustering, and CITE-seq WNN need Seurat PCA; native Coralysis,
  scVI/scANVI, totalVI, and MMoCHi produce or import their own latent
  representation and should skip redundant Seurat PCA stages.
- Coralysis support should target the native Coralysis package only for this
  release path. Coralysis2 is not part of the public Shennong API.
- Native Coralysis references should be transfer-ready by default. The trained
  Coralysis SingleCellExperiment and retained PCA model are stored under
  `object@misc$coralysis`, while users can opt out with `store_sce = FALSE` for
  clustering-only runs.
- UMAP display geometry should be tunable separately from integration and
  clustering. `sn_run_cluster()` therefore exposes `umap_control` for
  `Seurat::RunUMAP()` arguments instead of overloading Coralysis or graph
  clustering parameters when only the two-dimensional layout needs adjustment.
- Shennong wrappers should not call Seurat object-mutating functions through
  `do.call()` with the full object stored in the argument list. When dynamic
  arguments are needed, construct a symbolic `object = object` call so Seurat's
  command logger records compact call strings like direct Seurat usage.
- Grouped HVG selection is an assay-local preprocessing step. Even when the
  user object contains ADT or other assays, Shennong should subset only the
  selected assay for temporary per-group HVG calls and skip cells with missing
  grouping labels instead of letting Seurat drop unrelated assays or fail with
  no cells in the default assay.

## 2026-05-08

- CITE-seq support in `sn_run_cluster()` should be explicit via
  `modality = "cite_seq"` instead of inferred from the presence of an `ADT`
  assay. This avoids surprising RNA-only clustering calls on multimodal objects.
- CITE-seq backend selection should be explicit through `multimodal_method`.
  `wnn` remains the single-object default; `totalvi` owns joint RNA+ADT latent
  integration; and native `coralysis` runs on the ADT assay as a log-normalized
  protein matrix. This keeps protein-aware workflows discoverable without
  overloading RNA-only `integration_method` semantics.

## 2026-05-05

- The pkgdown CI workflow should deploy successful `main` builds to
  `gh-pages`, not only run `pkgdown::build_site()`. A failed site build should
  still stop before deployment and surface the tail of the pkgdown log.
- Any evaluated vignette that demonstrates a non-default clustering backend
  must have that backend's R package declared in `DESCRIPTION` and installed in
  the relevant GitHub Actions workflow. The Leiden clustering example therefore
  requires `leidenbase` in both places.
- `sn_run_cluster()` should also preflight runtime-only optional clustering
  dependencies. Leiden clustering should auto-install `leidenbase` by default
  for interactive workflows, while `auto_install = FALSE` preserves strict
  dependency checking.
- Clustering workflows should be resumable by stage when the input object
  already carries matching `sn_run_cluster()` signatures. This keeps
  resolution-only tuning at the clustering stage, integration-method changes at
  the integration stage, and HVG-control changes at feature selection, while
  `rerun_from` provides an explicit escape hatch.
- Output path preparation belongs in `sn_write()` before writer dispatch, not
  inside each format-specific writer. This keeps nested output behavior
  consistent across `rio` formats, `.qs`/`.qs2`, `.h5ad`, `.h5`, and BPCells.
- Custom writer dependencies should be installed opportunistically by
  `sn_write()` in interactive workflows, using Shennong's dependency table so
  CRAN, Bioconductor, and GitHub sources stay consistent. `.qs` can remain a
  supported serializer by attempting `qsbase/qs` from GitHub, while new
  examples should prefer `.qs2`.
- For clustering/integration entry points, `batch` is clearer than `batch_by`
  because users are naming the batch column itself, not applying a generic
  grouping operation. `sn_run_cluster()` should therefore document and accept
  `batch` only.
- `sn_run_cluster()` should expose the common `FindClusters()` controls instead
  of hard-coding Seurat defaults. Named algorithm values are preferred for user
  readability, with numeric Seurat algorithm IDs accepted because Seurat
  accepts them.

## 2026-05-04

- Public arguments that name metadata columns should use the current canonical
  Shennong names such as `group_by`, `sample_by`, `label_by`, `cluster_by`,
  `annotation_by`, `condition_by`, `reference_by`, `cell_type_by`, and
  `cell_state_by`, while `sn_run_cluster()` uses `batch`. Older public aliases
  should not be kept in the current API.
- Label transfer should expose scANVI/scArches through the existing
  `sn_transfer_labels()` contract rather than a separate public transfer API.
  The query receives imported prediction metadata and provenance under
  `object@misc$label_transfer`, matching the Seurat and Coralysis paths.
- Reusable data release should flow through a draft-first Zenodo helper instead
  of ad hoc `zen4R` scripts. `sn_upload_zenodo()` keeps the user interface
  small, does not publish by default, and always uploads a Shennong manifest
  with file checksums and dataset version metadata for later reproducibility
  checks.
- Reusable data download should be a separate public helper,
  `sn_download_zenodo()`, because public Zenodo records can be reused without
  a token while restricted/private records only need an explicit token when
  access control requires one. Example-data loading should reuse this helper
  instead of maintaining a separate download path.
- Public Shennong Zenodo collections should be indexed by
  `shennong_index.json` and exposed through sample-level APIs. `sn_load_data()`
  treats the study ZIP as the network download unit, then extracts only the
  requested sample file. `sn_list_datasets()` is the user-facing discovery
  helper, with record `20044788` as the current default public collection.
- Credentialed Zenodo validation should create an unpublished draft rather than
  publishing test data. A successful token smoke test is enough to verify
  authentication, draft deposition, DOI reservation, file upload, and manifest
  upload without making the test payload part of the public scholarly record.

## 2026-05-03

- Python single-cell methods should enter Shennong through the existing
  `sn_run_cluster()` integration-method contract rather than through a parallel
  public clustering API. scVI and scANVI therefore behave like other batch
  integration backends from the user's perspective and still return a regular
  Seurat object.
- Shennong should not make the package itself depend on Python or reticulate
  for scVI/scANVI. The R side writes simple MatrixMarket/CSV interchange files,
  pixi owns the Python environment under `~/.shennong/pixi/<family>/`, and the
  Python backend writes explicit artifacts that can be inspected or reused.
- scVI/scANVI outputs should be imported as reductions, not as a replacement
  assay. The learned latent representation is the integration product used for
  neighbors, clusters, and UMAP, while counts and normalized assay data remain
  under Seurat's existing assay/layer structure.
- Python environments should be generated under the user-level Shennong home,
  not inside the analysis project and not inside the installed R package. The
  package vendors backend scripts beside reusable pixi config templates under
  `inst/pixi/<family>/scripts/`; materialized pixi manifests, lockfiles,
  environments, runtime inputs, and outputs belong under `~/.shennong/`.
- The pixi binary is a user-level tool, but pixi runtime state should be
  isolated when Shennong launches Python backends. `sn_run_cluster()` therefore
  ensures pixi is available, then runs with a Shennong-level `PIXI_HOME` so
  mirror configuration and caches are discoverable and do not overwrite global
  user settings.
- GPU support should be opt-out and CPU fallback should remain reliable. The
  scVI/scANVI manifest defines separate CPU and CUDA environments; automatic
  selection uses CUDA only when `nvidia-smi` reports an NVIDIA GPU, while other
  systems run the CPU environment unless the caller explicitly overrides it.
- Pixi configs should represent installable environment families, not every
  user-facing method alias. `scanvi` therefore resolves to the shared `scvi`
  environment, and `scpoli` resolves to the shared `scarches` environment.
  Spatial analysis is represented by concrete tools such as `cell2location`,
  `tangram`, `squidpy`, `spatialdata`, and `stlearn`, rather than a generic
  `spatial` environment.
- Public `sn_run_*` Python method wrappers should prefer object-level
  contracts whenever Shennong can define a stable Seurat input/output schema.
  Command-mode wrappers remain available as a fallback, but user-facing
  analysis APIs such as `sn_run_infercnvpy(object = ...)` should handle export,
  pixi execution, and import back into Seurat.
- Runner scripts belong with their pixi family config under
  `inst/pixi/<family>/scripts/`, not in a separate global `inst/python/`
  directory. This keeps each installable Python family self-contained.

## 2026-03-30

- Shennong should use `ellmer`'s native structured-output surface when the
  task contract is inherently tabular. Cluster annotation now prefers
  `chat_structured()` with an explicit schema and only falls back to text JSON
  parsing when the provider does not expose structured data directly.
- Shennong should not keep temporary proxy-specific environment-variable
  branches once the backend is standardized. The LLM setup path now recognizes
  only `OPENAI_*`, leaving provider-specific gateway handling to the explicit
  `base_url` passed into `sn_make_ellmer_provider()`.
- Prompt templates should stay in files and be assembled into explicit
  markdown sections rather than one long concatenated blob. This keeps the
  interpretation layer closer to `ellmer`'s prompt-design guidance and makes
  future prompt iteration easier to review.
- Tool calling should be applied narrowly as a workflow primitive, not as a
  replacement for annotation logic. The current use is a focused
  cluster-evidence lookup step in agentic annotation before the final
  structured refinement pass.

## 2026-03-29

- When Shennong initializes a Seurat object from a recognized 10x Genomics
  `outs/` directory, it should retain that provenance on the object instead of
  treating the input as an anonymous count matrix. Storing the discovered
  filtered/raw paths and metrics summary under `Seurat::Misc(object,
  "input_source")` keeps ambient-RNA correction and downstream reporting
  ergonomic without introducing new user-facing mandatory arguments.
- The public path-discovery helper should match the dominant workflow instead
  of exposing a broad but vague directory scanner. Shennong now uses a
  10x-specific `sn_list_10x_paths()` entry point that defaults to returning
  `outs/` directories, with opt-in selection of filtered/raw/H5/metrics assets
  for downstream automation.
- Repeated enrichment support lookups should be cached within an R session.
  MSigDB term tables and SYMBOL-to-ENTREZ mappings are deterministic for a
  given input set and package state, so caching them reduces avoidable latency
  in test suites and interactive enrichment workflows without changing results.
- Annotation-oriented LLM workflows should be structured, not free-form. When
  Shennong asks a provider to annotate clusters, it should request a stable
  JSON schema, normalize returned cell-type names into one user-selected style,
  and, when possible, map the parsed cluster-level labels back onto each cell's
  metadata for downstream filtering and plotting.
- Interpretation helpers should follow the same stored-result ergonomics as
  enrichment helpers. When annotation workflows need a stored marker table and
  the caller omits `de_result_id`, Shennong should prefer the stored `default`
  result, then a single available DE result, and otherwise the most recent
  marker result rather than failing on a missing required argument.
- Cluster annotation prompts should optimize first for evidence completeness,
  then for brevity. Shennong now allows annotation prompts to include the full
  cluster_by evidence table instead of a generic eight-row preview so LLM-based
  annotation cannot silently drop later clusters in larger Seurat objects.
- Shennong should not maintain its own persistent LLM provider registry or
  request-history layer when `ellmer` already owns transport, credentials, and
  provider semantics. High-level interpretation now uses `ellmer` as the only
  supported backend and no longer depends on `~/.shennong` provider files.
- Annotation improvements should stay at the level of comparative evidence and
  canonical lineage guardrails rather than a hand-maintained subtype score
  table. The current guardrails now explicitly cover `KIT+ ILCP-like` versus
  mature `ILC3` in blood, mixed `T/NK` states, `NK/ILC3` transitional states,
  and `erythroid contamination`, but they do so through marker-program priors
  and context-sensitive prompt guidance rather than a closed manual label_by map.
- Sorted or enriched single-cell datasets need explicit annotation priors. For
  cases such as blood ILC-sorted data, Shennong now exposes
  `label_candidates` so prompts can constrain the plausible label_by space
  without forcing a hard whitelist.
- Annotation evidence should favor specificity over raw rank when possible.
  Shennong now allows marker and enrichment summaries to prefer
  cluster-restricted signals and to attach reduction-neighborhood summaries as
  supporting evidence, while keeping geometry subordinate to marker evidence.
- Annotation logic should encode an evidence-comparison workflow, not a
  hand-maintained subtype scorecard. Shennong now keeps only broad lineage
  guardrails and moves accuracy improvements into a staged `agentic`
  annotation workflow that compares clusters against each other, reuses
  canonical-marker snapshots, and asks the model to refine ambiguous clusters
  in a second pass.
- Seurat metadata should stay compact and plot-oriented. Cluster-level
  annotation evidence such as supporting markers/functions, notes, and
  recommended checks now remains in the stored interpretation table by
  default, while metadata only receives the core fields needed for grouping
  and visualization.
- 10x path-discovery helpers should return workflow-ready sample labels instead
  of anonymous path vectors. Shennong now infers sample names from the
  directory structure and carries those names into Seurat initialization when
  `sample_name = NULL`, reducing repetitive manual sample annotation in common
  multi-sample 10x workflows.
- Embedding-style plots should optimize first for readability on small
  datasets. `sn_plot_dim()` and `sn_plot_feature()` now hide coordinate axes by
  default and use shared automatic point sizes unless the caller overrides
  `pt_size`, while `sn_plot_dot()` uses a more opinionated legend layout and
  colorbar styling tuned for publication-oriented defaults.

## 2026-03-25

- Default collaboration for this repository should stop at local commits unless
  the user explicitly asks to push to GitHub. Do not push after a successful
  fix or refactor by default; wait for an explicit "push"/"submit to GitHub"
  instruction.
- `NEWS.md` updates belong under an unreleased section while work is still in
  progress. Once a version is marked as released, treat that section as frozen
  and record subsequent changes in the current unreleased section instead of
  appending to the released version.
- Pre-push validation should be encoded in one repository-local command rather
  than left to memory. Shennong now ships `scripts/check-prepush.R` so the
  standard maintainer path can run documentation, tests, build, and check in a
  predictable order before code reaches GitHub Actions.
- QC reporting should be recomputable from merged Seurat metadata rather than
  depend on fragile per-object history alone. `sn_assess_qc()` therefore uses
  sample-level metadata aggregation by default, can optionally compare against a
  pre-filter reference object for before/after judgments, and stores the
  resulting report as a convenience snapshot rather than as the sole source of
  truth.
- QC filtering should fail safe on degenerate thresholds instead of classifying
  an entire group as outliers. When MAD collapses to zero, Shennong should
  treat values exactly on the derived bound as passing, and it should validate
  the supported outlier method plus plotting dependencies at the public entry
  point rather than relying on downstream failures.
- When Shennong has to fall back to exact neighbor search, it should optimize
  for bounded memory rather than for the shortest implementation. The exact
  kNN path now computes distances blockwise so larger embeddings do not require
  an `n x n` dense distance matrix just to recover the top-k neighbors.
- Sparse grouped aggregation should stay sparse all the way through DE and
  preprocessing helpers whenever the underlying algorithm allows it. Internal
  grouped count aggregation and duplicate-feature collapsing now use matrix
  multiplication / grouped row sums instead of dense transposes or per-column
  `apply()` loops.
- Split Seurat assay layers should be merged by sparse assembly, not by
  repeated subassignment into a preallocated sparse matrix. This avoids
  unnecessary reallocations when the package needs a temporary combined layer
  for downstream workflows.
- Repeated nearest-neighbor plumbing should live in one shared helper layer.
  Annoy neighbor extraction and self-neighbor cleanup are now centralized so
  clustering and metrics use the same implementation and future tuning applies
  consistently across both workflows.
- Grouped HVG selection should reduce peak memory without changing ranking
  semantics. Shennong now iterates through one metadata group at a time rather
  than materializing all split Seurat objects up front; the ranking logic
  remains inline because it is specific to this one feature-selection path.
- Developer-facing progress notifications should use one lightweight internal
  logging surface. Shennong now routes informational messages through internal
  glue-aware wrappers so progress wording and formatting stay consistent,
  without changing `warning()` or `stop()` semantics for real runtime
  conditions.
- Integration assessment should be a first-class workflow, not an ad hoc
  collection of standalone helpers. Shennong now exposes `sn_assess_integration()`
  as the aggregate entry point while still exporting lower-level metric
  functions for users who want one score at a time.
- The default performance strategy for graph-based metrics is now:
  reuse an existing Seurat neighbor graph when available, otherwise fall back
  to Annoy-based approximate kNN through Seurat, and only then use an exact
  distance-based neighbor search. This gives a practical speed/accuracy balance
  without introducing a new heavy dependency just for nearest-neighbor search.
- Rare groups and poorly separated groups should be reported explicitly instead
  of being inferred indirectly from a single global score. The metrics layer
  therefore now includes `sn_identify_challenging_groups()` with group size,
  neighbor purity, connectivity, and silhouette-derived diagnostics.
- Integration assessment should include explicit small-population and
  within-cluster mixing diagnostics rather than relying only on global LISI or
  PCR summaries. The default workflow now includes isolated-label preservation,
  cluster purity against biological labels, and cluster entropy against batch
  labels so rare or weakly separated groups remain visible in routine reports.
- Rare-cell support should enter the workflow at two points: as a diagnostic
  layer (`sn_detect_rare_cells()`) and as a feature-selection enhancement for
  clustering/integration (`sn_run_cluster(rare_feature_method = ...)`). This is
  more controllable than replacing the main HVG logic with a single opaque
  rare-cell algorithm.
- Bulk RNA-seq deconvolution should be exposed as a first-class Shennong
  workflow rather than as scattered export scripts. The package now uses a
  single `sn_deconvolve_bulk()` entry point with backend-specific behavior:
  BayesPrism runs locally through its R API, while CIBERSORTx is handled as a
  local container workflow with explicit credentials and reproducible commands
  instead of a manual website-upload step.
- User-facing documentation should be organized by analysis stage rather than
  by source-file boundaries. The primary taxonomy is now:
  preprocessing/QC; clustering/integration; diagnostics/benchmarking;
  annotation/markers/pathways; composition/comparative analysis; and
  interpretation/reporting. pkgdown reference groups and articles should follow
  that workflow-oriented structure.
- Because Shennong is still explicitly experimental, current refactors do not
  need to preserve backward compatibility with earlier 0.x interfaces. Legacy
  wrappers, deprecated aliases, and "backwards-compatible" transitional
  arguments should be removed rather than carried forward.
- `sn_enrich()` should prefer one primary input contract over parallel
  `x`/`object`/formula entry points. `x` is the primary data input and
  `mapping` is the neutral formula contract for ORA and GSEA;
  stored-result enrichment on Seurat objects should flow through `x` plus
  `source_de_result_id`, while direct enrichment of vectors/data frames returns raw
  results and can be stored later with `sn_store_enrichment()`.
- Enrichment intent should be inferred from the formula RHS whenever practical:
  categorical/grouping RHS values mean grouped ORA, while numeric RHS values
  mean ranked GSEA. This keeps `sn_enrich()` aligned with the user's table
  shape instead of forcing separate argument vocabularies.
- Grouped ranked enrichment uses `mapping = gene ~ score | group`; Shennong
  constructs and validates one named ranking per group before calling the
  upstream grouped GSEA backend. Stored IDs default to
  `<source>.<analysis>.<database>` so lineage is readable without replacing
  structured provenance.
- Multi-database enrichment is part of the public workflow, not a caller-side
  loop. `sn_enrich()` should therefore accept a vectorized `database` argument
  spanning GO, KEGG, and MSigDB collection strings in one call, with
  per-database storage/output names generated deterministically.
- Upstream `clusterProfiler` p-value cutoffs should not define the final user
  contract for Shennong enrichment. Shennong now runs enrichment with permissive
  upstream cutoffs and applies its own raw p-value filtering afterward so the
  exported `pvalue_cutoff` argument has the intended semantics.
- Dataset documentation should be centralized in one `R/data.R` source rather
  than split across multiple small `data_*.R` files. Small built-in PBMC
  example assets should be packaged from sampled `pbmc1k`/`pbmc3k` data so
  README and examples can avoid network downloads.

## 2026-03-24

- Gene-annotation filtering should be driven by bundled package data built from
  local GENCODE GTF sources rather than ad hoc runtime imports. `sn_filter_genes()`
  now accepts a coarse `gene_class` selector and exact `gene_type` values, with
  species-aware matching against either gene symbols or GENCODE gene IDs.
  The packaged annotation snapshot should retain enough genome context to stay
  useful outside simple biotype filtering, so it now keeps seqname/source,
  coordinates, strand, gene status/source, level, and version-stripped IDs.
- Shennong should not maintain a second independent implementation of
  signature-registry editing when `SignatuR` already provides the authoritative
  mutation API. Signature add/update/delete helpers now bridge into a transient
  `SignatuR` object, call the upstream functions, and then serialize back to
  Shennong's packaged snapshot.
- Harmony integration should track the upstream `immunogenomics/harmony`
  `harmony2` developer branch explicitly in package metadata and CI, rather
  than implicitly relying on the CRAN release line. The runtime namespace
  remains `harmony`, so the clustering implementation can stay on
  `harmony::RunHarmony()` while installation sources are pinned to the intended
  development branch.

## 2026-03-21

- The package root must remain a standard R package repository. Analysis-project governance directories such as `memory/`, `runs/`, `results/`, and raw/processed project data directories belong only in initialized user projects, not in the package root.
- Initialized-project governance is now shipped under `inst/codex/project-template/`. Package-usage skills are now shipped under `inst/codex/package-skills/`. Maintainership docs remain under `docs/codex/`.
- The shipped project template should expose one canonical initializer:
  `sn_initialize_project()`.
- Empty directories inside the shipped project template should be created from an explicit manifest (`inst/codex/project-template/directories.txt`), not hidden `.gitkeep` placeholders. This keeps the scaffold maintainable while avoiding hidden-file notes in `R CMD check`.
- Coverage expansion should prioritize durable, stateful behavior over superficial line hits. For this pass, the preferred targets were Seurat layer/state helpers, stored-result contracts in `object@misc`, packaged project scaffolding, IO dispatch paths, and external-tool integration seams such as CellTypist.
- Signature retrieval should not depend on an optional upstream package at runtime. Shennong now ships a meaningful `shennong_signature_catalog` dataset under `data/`, rebuilt directly from the upstream `SignatuR` dataset during development, and user-facing docs should describe bundled signature paths rather than `SignatuR` installation requirements.

## 2026-03-18

- The package will be modernized in small, validated milestones rather than a repo-wide rewrite.
- The current exported API in `NAMESPACE`, plus documented datasets, is the default compatibility boundary until tests or documentation justify a change.
- `sn_quick_cluster()` is currently treated as a documented-but-not-exported inconsistency that requires explicit handling in a later milestone rather than an immediate behavior change.
- `docs/codex/` is the canonical project memory location for this effort; these files remain outside package builds through the existing `^docs$` rule in `.Rbuildignore`.
- Pre-existing working tree changes in `.Rprofile`, `NAMESPACE`, and removed legacy files are considered user state and will not be reverted.
- The first technical modernization slice after scaffolding will prioritize additional tests and metadata alignment because they reduce risk for every later refactor.
- For `sn_calculate_composition()`, the documented behavior was treated as the compatibility source of truth: inconsistent `additional_cols` values now trigger a warning while still using the first value per group.
- The repository-level `docs` ignore rule was narrowed so `docs/codex/` can be versioned while generated pkgdown output under `docs/` remains ignored.
- For the current task, `sn_load_data()` will become the primary public
  example-data loader. The old `sn_load_pbmc()` wrapper should not remain part
  of the current public API.
- `sn_quick_cluster()` will no longer remain as a separate clustering implementation; its non-integration workflow should be absorbed by `sn_run_cluster()`.
- `sn_load_pbmc()` was removed after `sn_load_data()` became the generalized
  example-data loader.
- `sn_run_cluster()` now owns both single-dataset clustering and Harmony integration. The integration path was simplified to a shared HVG/PCA workflow before Harmony instead of the previous split/join-plus-`SelectIntegrationFeatures5()` path because the simpler flow validated reliably on real PBMC data.
- `sn_remove_ambient_contamination()` now uses a common API for SoupX and decontX: shared input coercion, shared optional cluster_by injection, SoupX-specific `raw` requirement, and Seurat-object round-tripping only when the caller actually supplied a Seurat object.
- `DESCRIPTION` was updated to reflect the packages touched in this task, and the minimum R version was raised to `R (>= 4.1.0)` because the package already uses base pipe syntax.
- The package README is now maintained through `README.Rmd` and rendered to `README.md`; examples are shown but not executed during README rendering to keep the build stable.
- The clustering vignette is now guarded by the `SHENNONG_RUN_VIGNETTES` environment variable so package checks remain deterministic while preserving the documented workflow.
- `sn_read()` and `sn_write()` were moved off `rio:::` internals. Custom format handling now uses explicit dispatch helpers around public `rio::import()` and `rio::export()` calls.
- `sn_add_data_from_anndata()` now uses a CSV-specific fallback reader for AnnData-exported metadata and embedding tables because `rio::import()` does not preserve row names reliably for one-column CSV metadata.
- `sn_run_celltypist()` now resolves its executable path from an explicit argument first, then `getOption("shennong.celltypist_path")`, then `Sys.which("celltypist")`, removing the hidden dependency on a deleted global path object.
- Seurat workflows that conceptually analyze a count matrix should expose `assay` and `layer` when practical instead of silently assuming `RNA/counts`. This was applied to clustering, doublet detection, gene filtering, scran normalization, CellTypist export, and ROGUE scoring.
- For merged Seurat v5 objects that store split layers such as `counts.sample1` and `counts.sample2`, Shennong now combines matching layers internally before downstream analysis rather than rejecting the object or only using the first split layer.
- `sn_run_cluster()` preserves the original `counts` layer even when the analysis is driven by a different layer. The selected layer is copied into a temporary `counts` layer only for the duration of the workflow and restored before returning the Seurat object.
- GitHub-only optional backends should not be added to the baseline CI dependency solve unless the corresponding examples, tests, or pkgdown builds actually execute them. Some upstream repos are missing, unsolved on current Bioconductor stacks, or depend on unavailable packages, so the safer policy is to keep them in `Suggests` and install them only in targeted environments.
- Explicit `methods::slot` and `slot<-` imports are required for the Seurat command-logging pattern used throughout the package; relying on implicit availability leaves a persistent `R CMD check` note.
- decontX correction should not invent synthetic counts to rescue cells that round to zero. The safer compatibility policy is to preserve the original counts for those cells by default, emit a warning with the affected cell count, and offer an explicit `remove_zero_count_cells` switch for callers who prefer to discard them.
- When ambient-contamination correction returns a Seurat object, the corrected per-cell totals should be surfaced explicitly in metadata as assay-scoped `nCount_*_corrected` and `nFeature_*_corrected` columns so downstream QC decisions remain inspectable.
- The old `pipeline` argument on `sn_run_cluster()` was too implementation-specific and ambiguous. Public APIs should instead describe the normalization strategy directly with `normalization_method`, using the same vocabulary across `sn_run_cluster()` and `sn_normalize_data()`.
- `sn_initialize_seurat_object()` should not infer study/sample metadata from `project`; explicit `sample_name` and `study` parameters are clearer and keep metadata creation opt-in.
- Cell-cycle scoring is treated as an opportunistic clustering enhancement, not a hard requirement. If the selected assay lacks sufficient marker overlap for the requested species, the workflow should warn and continue instead of failing inside Seurat.
- Shennong should expose package-maintenance helpers for users directly in the API. `sn_check_version()` reports whether the installed package is current relative to CRAN or GitHub, and `sn_install_shennong()` provides an explicit installation entry point for either channel.
- pkgdown output must not reuse `docs/`, because this repository uses `docs/codex/` for persistent modernization memory. The generated site now writes to `site/`, which is ignored in git and excluded from package builds.
- GitHub Actions should avoid generic installation of all Suggests when that pulls in GitHub-only or non-standard packages such as `BPCells`. CI now installs hard dependencies plus an explicit, validated subset of optional packages instead of relying on `pak` to solve every Suggests entry.
- Automatically installing missing GitHub packages at runtime is an unsafe side effect for an analysis package. `check_installed_github()` now fails with a clear `remotes::install_github()` instruction instead of modifying the user library implicitly.
- Seurat command logging should be centralized in one internal helper, but the recorded command names must remain the public `sn_*` function names rather than the helper name so reproducibility metadata stays meaningful.
- Batch-aware integration should not hard-code a single HVG strategy. `sn_run_cluster()` now uses `hvg_group_by` instead of an abstract `hvg_method` enum: `NULL` means global HVGs, while any metadata column name triggers per-group HVG discovery followed by ranked merging.
- pkgdown articles should demonstrate real outputs, not code-only skeletons. The PBMC workflow article is now evaluated during pkgdown builds and uses `pbmc1k`/`pbmc3k` to show actual clustering, integration, composition, LISI, marker, and enrichment results while remaining check-safe outside pkgdown.
- The repository should not vendor the `SignatuR` R6 `Node` object as package data. It breaks lazydata installation and duplicates upstream state. Signature lookups now load the dataset from the installed `SignatuR` package at runtime instead.
- End-user Codex materials should ship inside the installed package under `inst/codex/project-template/` and `inst/codex/package-skills/`, while repository-only planning and modernization memory remain in `docs/` and `AGENTS.md`.
- Bundled Codex-skill helpers are part of the public API and therefore must also follow the package naming convention. The installed-package entry points are `sn_get_codex_skill_path()` and `sn_install_codex_skill()`.
- User-facing differential-expression workflows should converge on `sn_find_de()` instead of ad hoc Seurat calls. Stored DE results now live in `object@misc$de_results`, which makes downstream marker visualization through `sn_plot_dot(features = "top_markers")` reproducible.
- Enrichment support should include both ORA and ranked-list GSEA so marker interpretation can operate on either thresholded gene sets or full ranked tables.
- Coverage reporting should be treated as a first-class maintenance signal: the repository now exposes a Codecov badge in the README and validates `covr::package_coverage()` through a dedicated GitHub Actions workflow.
- pkgdown deployment should be validated from a clean `site/` rebuild, because stale generated files can otherwise mask removed topics or old aliases in the published site.
- Species handling should be permissive for the common human/mouse case. When `species` is omitted, Shennong now attempts to infer it from feature names using `hom_genes` and mitochondrial naming patterns; only genuinely ambiguous inputs still require an explicit species.
- Optional packages that enhance core workflows should not block the default path. `SignatuR` and `catplot` are now treated as optional enhancements rather than mandatory dependencies for initialization, clustering, and plotting.
- Stored DE results should include lightweight provenance metadata (`schema_version`, package version, timestamp, thresholds, and assay/layer context) so downstream plotting and interpretation have a stable object contract.
- Seurat v5-facing DE APIs should expose `layer`, not `slot`. Shennong now maps the requested analysis layer onto whatever Seurat backend layer name the selected method requires internally, while keeping the public interface layer-based.
- Differential-expression backends should be selected with a single `method` argument scoped by `analysis`, rather than separate parameters for Seurat tests and pseudobulk engines. This keeps the public contract smaller and avoids redundant state.
- The experimental DE API can change incompatibly before the first stable release. The package version is therefore advanced to `0.2.0` to reflect the intentional public API change to `sn_find_de()`.
- pkgdown deployment in CI should not assume the package is already installed in the runner library. The workflow now performs an explicit `R CMD INSTALL .` before `pkgdown::deploy_to_branch()`.
- The first LLM integration should be a thin interpretation layer, not a statistical-analysis layer. Shennong now treats DE, enrichment, and clustering outputs as upstream evidence and builds prompts or narrative summaries on top of them.
- LLM features must remain provider-agnostic at the package boundary. The public API returns prompt bundles by default and only calls a model when the user supplies a provider function explicitly.
- Interpretation artifacts should be stored alongside other analysis products inside `object@misc`, using dedicated collections such as `enrichment_results` and `interpretation_results` instead of inventing a parallel state system.
- The `R/` directory should now be organized by durable workflow domains rather than by a mix of historical implementation slices. Preprocessing-related public APIs and helpers are co-located in `preprocessing.R`; analysis code is split into `analysis_clustering.R`, `analysis_de.R`, `analysis_enrichment.R`, and `analysis_metrics.R`; example data, IO, signatures, and package-management helpers each have dedicated modules.
- User-facing analysis features are not considered complete until their usage is discoverable. Any new or changed public workflow must update both pkgdown articles and the shipped Codex skill references in the same change set, especially when stored-result schemas or retrieval helpers change.
- pkgdown is part of the delivery surface, not just a derived artifact. After changing user-facing functionality, the site must be rebuilt locally to verify that the rendered reference and articles reflect the new behavior before the task is considered complete.
- Release notes are also part of the delivery contract. Any user-facing feature change must update `NEWS.md` in the same change set as the code, tests, pkgdown articles, and shipped skill references.
- Signature retrieval should be runtime-stable. Shennong now ships its own internal signature snapshot generated directly from `SignatuR` during development, and `sn_get_signatures()` reads that bundled data instead of the user's installed `SignatuR` package.
- End-user projects need a package-level way to bootstrap a governed analysis
  repository from packaged assets. Shennong exposes
  `sn_initialize_project()` as that entry point.
- Package examples must be check-safe even when they exercise credentialed integrations. The `sn_deconvolve_bulk(method = "cibersortx", cibersortx_dry_run = TRUE)` example now passes explicit placeholder credentials so dry-run validation stays local and deterministic.
- CI should install only the validated optional packages that are actually exercised in that workflow. Generic check and coverage jobs should not attempt to solve rare-cell or deconvolution backends that are only runtime-optional and are guarded by `check_installed()` / `check_installed_github()`.
- `sn_install_shennong(channel = "github")` should default to a conservative install path (`dependencies = FALSE`, `upgrade = "never"`) so end users can install the package even when some runtime-optional GitHub backends are temporarily unavailable upstream.
- The optional rare-cell backends `FiRE`, `CellSIUS`, and `EDGE` should be removed entirely rather than kept as nominally supported integrations. Their upstream installation paths add maintenance risk without being required for the default Shennong workflow, while `gini`, `gapclust`, `sca`, and `challenging_groups` still cover the rare-cell API surface.
- Composition summaries should preserve the source metadata's factor levels by default. Users often rely on those levels for plotting and reporting, so `sn_calculate_composition()` should not silently coerce grouped categorical columns to character unless a workflow truly requires it.
- Composition plotting is a common enough package workflow to justify a dedicated helper. `sn_plot_composition()` now covers stacked/dodged bar charts for proportions and counts instead of requiring each vignette and user script to rebuild the same `ggplot2` scaffolding.
- Composition significance should be computed on sample-level proportions, not pooled cell counts. Shennong now treats `sn_compare_composition()` as the correct API for group-wise composition fold changes and tests, avoiding pseudo-replication from per-cell tests.
- Neighborhood differential abundance should be exposed as a separate workflow from global composition. Shennong now wraps miloR through `sn_run_milo()` for local abundance shifts, while `sn_compare_composition()` remains the sample-level global proportion interface.
- Discrete color handling should be centralized rather than letting each plotting helper interpret palette names on its own. Shennong now resolves named palettes through a shared helper, with `Paired` as the default discrete palette and automatic interpolation when category counts exceed the base palette size.
- Palette management should be usable both interactively and programmatically. Printing helpers such as `show_all_palettes()` remain for discovery, but scripts should use `sn_list_palettes()` and `sn_get_palette()` as the stable API surface.
- Discrete and continuous palette resolution should follow one registry and one direction convention. Shennong now treats `sn_get_palette()` as the common palette API and keeps plot helpers thin wrappers around shared palette resolvers instead of mixing manual/discrete and distiller/continuous code paths.
- `sn_plot_barplot()` should cover the common statistical bar-chart use case directly instead of forcing users to drop down to raw `ggplot2` for every sample-level summary. Automatic replicate summarization plus optional error bars and raw-point overlays are now part of that helper's intended scope.
- Observed-over-expected enrichment belongs beside composition summaries rather than as a plotting-only helper. `sn_calculate_roe()` uses the same `group_by` / `variable` contract as `sn_calculate_composition()`, fills absent combinations with zero observed counts, and returns a long audit table by default with matrix output only as an opt-in convenience.
- Batch-effect diagnostics need a variable-ranking API, not only one-batch-at-a-time PCR scoring. `sn_calculate_variance_explained()` therefore reports weighted embedding variance explained for multiple metadata variables and keeps partial multi-variable scoring explicit because nested variables such as study and platform can be confounded.
- The pkgdown GitHub Actions workflow should install the optional packages that are actually exercised by evaluated articles. The data IO article runs real `sn_write()` / `sn_read()` examples, so `qs2` and `rio` remain website dependencies. The former Zenodo dry-run path and `zen4R` dependency are removed with the data-distribution layer.
- MMoCHi should enter `sn_run_cluster()` as a CITE-seq protein backend, not as
  a generic RNA batch-integration method. Its user-independent piece is ADT
  landmark registration, so Shennong exposes `multimodal_method = "mmochi"` for
  batch-aware ADT correction and clustering on a protein-derived reduction. The
  full MMoCHi hierarchy classifier remains outside the default wrapper because
  it requires a user-specified `MMoCHi.Hierarchy` contract that cannot be
  inferred safely from a Seurat object.
- Single-sample CITE-seq is a valid MMoCHi use case even though the Python
  landmark-registration API expects a `batch_key`. When users call
  `sn_run_cluster(multimodal_method = "mmochi", batch_by = NULL)`, Shennong should
  pass a constant internal backend batch key rather than requiring users to
  create artificial batch labels or derive a pseudo batch from biological
  annotations.
- Marker-class prioritization should be a lightweight annotation layer on top
  of marker/DE tables, not a replacement for DE or TF-activity inference.
  `sn_annotate_de_features()` therefore stores an annotated copy of an existing
  DE result under `object@misc$de_results` and keeps `sn_run_regulatory_activity()`
  as the API for footprint-style TF activity.

## 2026-08-23

- Coverage CI must explicitly install optional packages used by unskipped
  executable contracts. Declaring a package in Suggests is insufficient when
  the workflow intentionally installs only hard dependencies plus an allowlist;
  MSigDB enrichment coverage therefore admits `msigdbr` in that allowlist.
- Automatic installation may recover from simultaneous CRAN and GitHub version
  lookup failures by using the current working directory, but only after
  validating that its DESCRIPTION `Package` field matches the requested
  package. Explicit `cran` and `github` channels remain strict and do not fall
  back silently. An explicit local `source` with `channel = "auto"` selects the
  local path immediately and avoids unnecessary network probes.

## 2026-03-28

- Project scaffolding should present one clear public entry point:
  `sn_initialize_project()`.
- Initialized analysis repositories should feel ready for immediate GitHub and RStudio use. The scaffold now includes a generated `<project>.Rproj` file plus a repository `.gitignore` alongside the existing governance template.
- Dependency discovery and installation should be package-driven rather than
  buried in `DESCRIPTION` or scattered across workflow docs. Shennong now
  exposes `sn_list_dependencies()` for inspection and
  `sn_install_dependencies()` for one-click installation of missing CRAN,
  Bioconductor, and GitHub dependencies.
- Legacy `.qs` IO support should not force `qs` into the modern dependency
  installer. The upstream `qs` package is archived/deprecated and currently
  fails to compile on R 4.6, so Shennong keeps `.qs` read/write support only
  when `qs` is already installed and uses `qs2` as the installable serializer.
- `sn_install_dependencies()` should verify the post-install state instead of
  relying on installer warnings alone. If a CRAN, Bioconductor, or GitHub
  installer returns after a non-zero package status, Shennong should report the
  remaining missing package names directly.

- Default workflow remains local commit only; for installer ergonomics,
  `sn_install_shennong()` should use unified `source` / `ref` arguments.

- Composition filtering and composition comparison need separate thresholds: `sn_calculate_composition()` should filter returned categories by count, while `sn_compare_composition()` should keep `min_cells` as a sample-level replicate filter and expose a simple ordered direction label_by derived from `log2_fc`.
- Any new exported function must update `_pkgdown.yml` in the same change set. Pkgdown reference-index omissions are now a known recurring failure mode, so local pre-push validation should include `pkgdown::build_reference_index()`.
- IO helpers should honor their documented contracts across supported custom formats. Named `row_names`, detected 10x spatial directories, existing `SingleCellExperiment` h5ad exports, and current `qs2` save signatures are maintained as regression-tested behavior.
- `sn_run_celltypist()` has two return modes by input type: Seurat inputs are updated with prediction metadata, while path inputs return the parsed prediction table because there is no Seurat object available for metadata writeback.
- Pkgdown articles should use PBMC3k as the main teaching dataset and explain the reasoning behind each Shennong call before showing code. Heavy analysis, external providers, and credentialed/containerized backends should be opt-in with `SHENNONG_RUN_VIGNETTES=true` so routine website builds remain fast.
- Visualization is a first-class Shennong feature and should have a dedicated article that demonstrates `sn_plot_*()` wrappers, palette APIs, stored-marker dot plots, and composition plots rather than leaving plotting examples scattered only across analysis articles.
- `sn_run_cluster()` should allow user feature priors through `hvg_features` rather than forcing all PCA features to come from internal HVG discovery. User-supplied features are validated against the object, recorded in `object@misc$hvg_selection`, and merged after blocked-gene filtering so intentional rare-population markers are not silently removed.
- SCTransform is a valid normalization path for Harmony integration in `sn_run_cluster()`; only scran remains single-dataset-only for now.
- Gene-symbol standardization should never produce `NA` feature names. When `HGNChelper` cannot provide a clean unambiguous replacement but the original symbol is present, preserve the original symbol and only drop truly missing or empty names.
- Rare-aware feature discovery in `sn_run_cluster()` should stay small and understandable. The clustering wrapper now keeps `gini` for expression-sparsity discovery and `local_markers` for rare-group marker discovery, while removing less common `local_hvg` and PCA-dependent `ciara` modes from this path.
- Manual and automatic feature priors should meet at one PCA feature set. `hvg_features` remains the explicit user prior, while `rare_feature_method` supplies automatic additions; both are merged with internal HVGs before scaling and PCA.
- Reference label_by projection is common enough to deserve a Shennong wrapper. `sn_transfer_labels()` keeps the standard Seurat anchor workflow, uses the query object as the first argument for pipe-friendly calls, and records metadata/provenance in one reproducible call.
- Coralysis reference mapping belongs in `sn_transfer_labels()` rather than a separate public function. The same query-first API now selects `method = "coralysis"` and expects a native Coralysis-trained reference stored in `reference@misc$coralysis`, preserving the object-priority style while using the real Coralysis mapping backend.
- Simulation should be method-based because scDesign3 is not the only possible backend. `sn_simulate(method = "scdesign3")` is the public entry point, while `sn_simulate_scdesign3()` remains the backend-specific implementation wrapper.
- Label readability in `sn_plot_dim()` should be controllable. The white label_by halo/background is now optional through `label_halo`, and repel labels should remain repel-aware instead of being converted to fixed-position shadow text.
- Focused marker heatmaps are a first-class visualization helper. `sn_plot_heatmap()` is intentionally gene-list driven and validates/scales the selected features instead of trying to infer markers automatically. It supports both cell-level inspection and group-averaged summaries because users need both raw heterogeneity and compact marker-panel comparisons.
- Rasterized feature plots should preserve the ordinary ggplot point-size contract. `sn_plot_feature(raster = TRUE)` therefore prefers `ggrastr` post-rasterization when available instead of Seurat's `scattermore` branch, whose `pointsize` units do not match regular `geom_point(size = ...)` closely enough for tiny values such as `pt_size = 0.01`.
- Optional rasterization must not make feature plotting unavailable. Shennong
  builds the vector layer first and applies `ggrastr` only when installed, so
  `raster = TRUE` retains a valid fallback in minimal CI and user environments.
- Communication inference must delegate to real backends rather than improvised ligand-receptor joins. `sn_run_cell_communication()` wraps CellChat, NicheNet, and LIANA, and the NicheNet path requires explicit prior resources so provenance remains clear.
- Fast regulatory inference should use footprint-style resources rather than SCENIC-style GRN reconstruction. `sn_run_regulatory_activity()` uses decoupleR ULM with DoRothEA for TF activity and PROGENy for pathway activity, with optional group averaging for routine Seurat reports.
- Batch integration in `sn_run_cluster()` should be explicit rather than inferred as Harmony forever. `integration_method` now selects Harmony, Coralysis, Seurat CCA, or Seurat RPCA. Coralysis is restricted to log-normalized workflows because its public API expects a SingleCellExperiment with `logcounts`, while SCTransform integration remains Harmony-only for now.

## 2026-08-24 comprehensive-audit repair milestone

- Audit findings are closed in bounded, independently validated milestones;
  broad alias-first signature convergence and large module moves are not mixed
  into the P0 correctness change set.
- Registered artifacts remain distinct from unified analytical results. They
  are discoverable through `sn_list_results(include_artifacts = TRUE)`, but
  `sn_store_result()` rejects their reserved type names so a generic result
  cannot shadow a runtime/cache namespace.
- Analysis-result identity has one canonical spelling and one physical store.
  Public writers, stores, getters, plots, and interpretation selectors use
  `result_id`; references to an upstream result use a qualified form such as
  `source_result_id` or `de_result_id`. The result envelope repeats
  `result_id` and `analysis_type` in provenance and lives at
  `object@misc$shennong$results[[analysis_type]][[result_id]]`. Backend/runtime
  payloads are artifacts and use `artifact_id`, so they cannot be confused
  with validated analysis results. Because the package is experimental, the
  previous `name`, `store_name`, and selector aliases are removed rather than
  maintained as a parallel compatibility vocabulary.
- WGCNA execution must not attach its package to the search path. Because the
  installed WGCNA implementation resolves its extended `cor()` dynamically,
  Shennong runs `blockwiseModules()` through a guarded namespace-safe wrapper
  that resolves the selected correlation function with `getExportedValue()` and
  leaves the user's search path unchanged.
- Strict backend-conformance versions must agree across the executable contract
  and the CI dependency specification. The workflow regression test derives the
  edgeR pin from `bulk-de-edger.json`, leaving that contract as the single
  version authority while still failing when CI installation resolves a
  different upstream build.

## 2026-09-06 package-wide correctness and runtime hardening

- Statistical convenience must never obscure the inferential unit or expression
  scale. Count-model backends require explicitly count-like input, sample-level
  comparisons retain samples/pairs as replicates, normalized association layers
  are selected separately from raw backend layers, and unsupported designs fail
  before an upstream package can reinterpret them silently.
- Missing, non-finite, incomplete, or identity-mismatched backend evidence is not
  negative evidence. Annotation confidence, pseudotime, CNV calls, embeddings,
  graphs, and imported Python tables preserve missingness or fail closed instead
  of recycling rows, dropping extra cells, or fabricating a default value.
- A reproducibility seed is scoped state, not global state. Public top-level
  seeds override stage controls, including every branch of a multi-method run,
  while helper execution restores the caller's RNG state and records the
  effective seed in result provenance.
- User paths are never implicitly owned by Shennong. Cleanup may recursively
  delete only a unique directory created and marked by the package; an explicit
  output path is otherwise a parent or a retained artifact. Cleanup success must
  be checked before provenance can claim that sensitive inputs were removed.
- Managed Python execution is defined by an exact Pixi binary version, a
  committed lockfile, exact direct dependency pins, a method-specific result
  contract, and bounded imports. Mutable installers, unlocked solves, arbitrary
  manifest paths, and optimistic registry capability flags are rejected.
- The schema-v2 result identity is the physical `(analysis_type, result_id)`
  storage key. Read-time migration may repair only unambiguous legacy structure;
  future schemas, conflicting identifiers, untyped zero-column primary tables,
  and destructive artifact deletion without confirmation fail closed.

## 2026-09-07 audit repair completion contracts

- A schema version is meaningful only when every package-owned analysis type
  has a minimum semantic contract. The 33 built-in result types therefore share
  one exhaustive registry for required identities, keys, value types, numerical
  bounds, paired missingness, and cross-row scientific invariants. Extension
  types may retain the generic envelope, but adding a new built-in type without
  a registry entry is a test failure.
- A categorical bulk-DE contrast denotes one estimand independent of backend.
  edgeR, DESeq2, limma, and dream construct the same numerator-minus-denominator
  model-matrix profile; numeric nuisance covariates are fixed at their median
  and categorical nuisance covariates at their first declared factor level.
  Diagnostics retain both profiles and the policy so interaction terms cannot
  be reinterpreted silently by a backend.
- Managed backend cleanup follows artifact dependency, not a blanket temporary
  directory rule. PopV, Scrublet, and CIBERSORTx clean successful temporary runs
  by default and sanitize failures. Velocity retains its package-owned H5AD by
  default because CellRank consumes it, while `keep_run_dir = FALSE` performs
  verified cleanup for velocity-only work. User-supplied paths are parents or
  retained locations and are never recursively claimed.
- Backend expression scale is part of the scientific contract. BayesPrism and
  count-model Python backends require integer-like raw counts; CIBERSORTx accepts
  matched raw-count or non-log linear inputs; CellPhoneDB and infercnvpy require
  normalized log-transformed layers. The selected scale and source layer are
  recorded rather than inferred again during interpretation.
- Cross-platform check setup must provision Pandoc before
  `setup-r-dependencies`. On macOS runners without a preinstalled Pandoc, the
  action's fallback probe asks pak to resolve all dependencies, including
  intentionally unavailable Suggests, before the requested hard-dependency
  policy can take effect.
- Publication PDF export uses base R's `pdf()` device rather than
  `cairo_pdf()`. The package contract requires a valid vector PDF, while a hard
  Cairo/XQuartz dependency makes that contract fail on otherwise supported
  headless macOS installations. SVG requires the optional `svglite` package;
  an installation without it receives an early dependency error instead of
  falling through to a platform-specific X11/Cairo device and then reporting a
  missing output file. Tests of process accounting mock both runtime discovery and
  execution so platform binaries cannot leak into unit tests.
- Native paths are normalized to forward-slash form at stored-artifact and
  owned-run boundaries. Generated Python source uses JSON string literals, not
  shell quoting, because Windows backslashes are otherwise interpreted as
  Python escapes. Since `system2(env=)` maps to inline shell assignments on
  Unix but not Windows, the shared process wrapper scopes requested environment
  variables in the parent R process for the duration of a Windows child call
  and restores the previous values on exit. Tests that intentionally implement
  fake executables as POSIX shell scripts are skipped only on Windows; portable
  package behavior remains covered through process mocks and real Python tests.
- Hydrated `.pixi` directories are runtime caches, even when Pixi creates them
  beside a bundled manifest during maintainer tests. They are excluded at both
  Git and R-build boundaries; the distributable package contains only audited
  manifests, lockfiles, and runner sources, never a local solver environment.

## 2026-09-23: CI backend version refresh

Version provenance tests compare recorded versions with the installed package; the strict backend contract remains the separate exact-version admission gate. Refresh edgeR to 4.10.5 and enrichit to 0.2.4, matching the CI installation, and require the existing numerical parity cases to pass before merging. This avoids confusing a provenance-recording test with a dependency pin.

## 2026-09-23: documentation entry points

The homepage leads to a complete bundled-data workflow rather than the backend inventory. Four guides separate first use, common parameter/result patterns, differential analysis/enrichment, and backend choice. Introductory chunks execute during ordinary pkgdown builds without local fixtures; optional analyses identify their inputs and runtime requirements. Larger real-data narratives remain available from the guide index. API migration guidance lives in the shared patterns article; the result-management article focuses on validation, export, and auditing instead of duplicating basic recipes.

## 2026-09-23: publish the validated pkgdown output

Deployment copies the successful `site/dev` build to the `gh-pages` worktree instead of asking pkgdown to rebuild a second time. This preserves the removal of repository-only pages and makes the published bytes match the checked artifact. A root redirect leads users to current development documentation; older root paths remain available for existing links. Git identity is scoped to the workflow deployment step, and publication uses a normal fast-forward push.

## 2026-09-23: verify Pages hosting after branch publication

GitHub Actions token pushes do not automatically trigger legacy Pages builds. The pkgdown job therefore requests a Pages build explicitly with `pages: write` after publishing the static branch. It waits for a successful build of that exact gh-pages commit and fails on a hosting error or timeout. This retains the existing Pages source configuration while making workflow success cover both static publication and hosting.

## 2026-09-23: canonical documentation URL

The documentation canonical URL is `https://zerostwo.github.io/shennong`. The previous `songqi.org` host currently has no A/AAAA address records, while the configured GitHub Pages endpoint is reachable. Package metadata, README, pkgdown canonical/search links, and shipped guide links use the same working address. This does not change personal author URLs or DNS configuration.

## 2026-09-23: Verify the published Pages commit across superseded builds

The Pages build requested by pkgdown can be superseded by another build of the
same gh-pages commit. Run 35934932431 followed the first build ID and failed,
while replacement build 1235337174 published that exact commit successfully.
The verifier now polls the latest build within its existing ten-minute bound
and succeeds only when both the built status and expected commit match. A
transient errored/cancelled record may be replaced; timeout still fails and
prints the final build diagnostic. This changes deployment verification only.

## 2026-09-22: Shared 3D embedding scene and transferable camera

Admit `sn_get_plot_camera`, optional `htmlwidgets` and `misc3d` dependencies.
The former provides a local JS widget lifecycle; the latter supplies maintained
marching-cubes geometry, avoiding a bespoke isosurface implementation. KDE uses
a bounded separable grid and all selected cells. Existing ggrastr handles a
single combined surface/point grob at physical-size-aware 600 dpi. Canvas and R
share orthographic azimuth/elevation/roll, zoom and pan, with 96 depth slices.
This favors reproducible view transfer and no CDN/GPU requirement over a WebGL
shader-only implementation. Raster antialiasing and text can differ. Browser
camera changes return explicitly via downloaded JSON or copied R code; reading
a widget in R returns its initial camera. New style controls are appended to
existing signatures, retaining classic defaults. Three real dimensions are
required; no implicit UMAP recomputation or fabricated Z coordinate is allowed.
Static multipanel rendering is supported; interactive mode is single-panel.
Density surfaces are visualization aids and do not represent tissue boundaries.

## 2026-09-22: Replace flat embedding painter with one WebGL renderer

Visual comparison with both supplied videos rejected the first Canvas/96-bin
implementation: flat colored faces did not reproduce translucent membranes,
continuous rim lighting or fine point clouds. This supersedes the earlier
Canvas export decision. Ship dependency-free local WebGL shaders, interpolate
shared-vertex normals per fragment, and add soft particle and bloom passes.
The static grid grob calls the same renderer through local headless Chromium
at its draw-time physical size times raster_dpi; labels remain vector. Admit
optional chromote/png dependencies. Export uses SwiftShader without reserving
a GPU; missing Chromium/WebGL produces an explicit error, never a silent
approximation or upsampled 512-pixel image. Cache captures by physical pixel
size on the plot, close browser sessions and remove temporary files on exit.

A 6,288-cell real fixture also exposed global-SD KDE bandwidth inflation across
separated islands. Use an isotropic local-neighbor scale estimated by up to
128 deterministic probes against all group cells, with a grid-resolution
floor. Every cell still enters both the density grid and point buffer. Do not
add particles to imply measured cells that are not present.


### Planar embedding styles

Default `dims = c(1, 2)` now draws 2D KDE contours in the same local WebGL
renderer. Grid vertices and cells have zero depth; density is a shading
attribute, never a synthetic coordinate. A front-facing orthographic camera
preserves both selected coordinates. Explicit `dims = 1:3` retains real 3D
envelopes. The planar helper lives with the shared export geometry utilities;
no dependency or public API names are added.

## 2026-09-23: Consolidate the remaining embedding branch

Merge the three embedding-style commits into the current main history while
retaining the unified analysis controls, canonical documentation URL and Pages
verification fixes. Resolve concurrent documentation additions by retaining
both sets of guidance, and regenerate API parameter metadata from the merged
namespace. Clean up merged development branches after their commits are
reachable from main; retain gh-pages as the publication branch. Uncommitted
work in the original checkout is outside this merge.

## 2026-10-02: Preserve DE identity and empty-result semantics

Normalize backend gene columns through one internal helper and attach subset
labels through a second helper shared by cell-level and pseudobulk DE. A
subset column must never overwrite a gene ID, comparison, or backend statistic.
Conflicting metadata names fail with instructions to create an explicit alias;
no automatic renaming changes the user's selected metadata meaning. Missing
and blank subset labels fail before dispatch, including when subset_levels is
supplied. Callers must select their intended cells or supply explicit labels.

Zero reported rows are valid analytical output. Combine non-empty subset
tables in backend column order and retain each subset's tested background
independently of reporting thresholds. Empty result selection validates its
arguments and returns zero rows even when no ranking/statistic column exists;
it never fabricates p-values or effect sizes. The shared selection helpers
apply this rule to DE and enrichment. No exports, dependencies, schemas, or
architecture baseline limits change. Compatibility forwarding aliases remain
in place; they are not duplicate algorithm implementations.

Remove the unexported `.sn_extract_scmetabolism_scores()` and
`.sn_extract_openai_response_text()` helpers after confirming no calls or
registrations in sources, tests, shipped assets, or scripts. Metabolism uses
the shared signature scorer and ellmer owns response transport/parsing. These
obsolete extraction paths no longer describe executable workflows.

Keep the mean scorer's entity-by-program shape explicit before transposition:
base vapply otherwise drops the entity dimension for one cell or one group.
Validate signature-table columns before indexing the first match. Qualify the
Sankey helper's `utils::head()` call to eliminate the existing namespace NOTE
without changing its geometry.


## 2026-10-02: Separate atlas structure from shared themes

The initial three atlas presets only described shared appearance. Paper-panel
replication also requires explicit geometry contracts. Admit 23 structural
styles scoped to their owning functions and distinguish them from themes in
`sn_list_plot_styles()`. Preserve original defaults and append optional
parameters. Add only two exports, `sn_plot_effect()` and `sn_plot_overlap()`,
for previously absent supplied-interval and set-intersection data contracts;
admit both as visualization utilities, without analysis-backend claims.

Extract the existing matrix and network renderers from plot_association.R into
plot_matrix.R and plot_network.R before expanding their layouts. Numeric
association/distribution/effect/set geometries remain in the existing owner.
No dependencies or source-size thresholds increase. Existing Seurat average
heatmap and violin APIs delegate to those owners. The installed layout CSV
records panel provenance, exact inputs and the raincloud adaptation boundary.

Paired styles reject incomplete/duplicate subject/group observations; ratios
use a one reference on a log axis; coefficient forests use zero. Tree layout
uses supplied root/edges/optional lengths. Ribbon widths use non-negative
weights. Rewiring uses shared coordinates and scales. Matrix masks and
annotation reordering preserve original input tables. Dendrogram order is
explicitly recomputed, not attributed to unpublished source trees. Flat
patchwork grids and matched axis expansion align annotation/summary tracks.

## Feature-map drawing order (2026-10-27)

Expose `sn_plot_feature(order = FALSE)` and pass it directly to Seurat's
`FeaturePlot()` for classic/atlas expression maps. The default intentionally
changes from high-expression-last sorting to preserving cell drawing order;
`order = TRUE` restores the previous behavior. Append the formal before `...`
to preserve existing positional arguments. Density and nebula/glass rendering
are unaffected. Validate default, explicit FALSE, and explicit TRUE ordering
with both vector and raster requests in `test-feature-order.R`; retain the
explicit ordered small-point regression in `test-feature-point-size.R`.

## Reliability fixes (2026-11-04)

Marker DE retains the genes actually tested before applying the reporting
threshold, using Seurat's public API across its fast and ordinary paths.
Program comparisons group by complete identities, including labels containing
punctuation. A non-estimable Wilcoxon probability is recorded as NA; other
comparisons remain available.

AnnData metadata and embeddings must contain exactly the Seurat cell set;
imports align by cell ID and never implicitly subset the object. Use
`metadata_path` and `umap_path` with `sn_add_data_from_anndata()`.
Python artifacts require a new `artifact_id` for each run. Existing metadata
and reduction names are preserved; new output receives unique names recorded
in the artifact's `imported_metadata` and `imported_reductions` fields.
For example, inspect `object@misc$cell2location[["run2"]]$imported_metadata`
and retrieve those columns with `object[[columns]]`.

Feature plots retain shared per-feature scales across splits, preserve blend
colors and requested layouts, and map `keep_scale = "none"` to independent
scales. Dimensional plots honor `cols` and label the requested dimensions.
Density mode rejects `split_by`; subset the requested cells explicitly.

These fixes retain the public API and add no dependencies. Strict AnnData
identity matching and rejection of duplicate Python artifact IDs intentionally
replace unsafe implicit subsetting/overwriting. Conformance admission for PopV
is limited to the three tested algorithms; no full-default C3 claim is made.
Candidate/oracle cell sets must match exactly. R conformance now separates
validated direct dependency versions from latest-version compatibility.
Updated version records require a fresh direct-parity run before closeout.

Source-size baselines for the five repaired domain modules are refreshed to
the reviewed sizes. Growth is limited to identity checks and result isolation;
no new public API or runtime dependency is admitted.

Validation: `testthat::test_local()`; strict `backend-conformance` (582 passes);
`ci-workflows|architecture-gates|backend-conformance-registry` (590 passes after
the final CI-text correction); source build and R CMD check --no-manual
--no-tests (Status: OK); `Rscript scripts/build-pkgdown.R --full` (success).
The full run's only failure was the subsequently corrected CI-text assertion;
its 288 warnings and missing local-fixture skip are retained, not suppressed.
