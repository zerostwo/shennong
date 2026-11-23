# Inspect Shennong pixi runtime paths

Returns the user-level paths used for optional pixi-managed Python
environments. Shennong follows the same convention as downloaded example
data: runtime files are generated under `~/.shennong/` by default, not
under the current analysis project and not inside the installed R
package.

## Usage

``` r
sn_get_pixi_paths(environment = NULL, runtime_dir = NULL)
```

## Arguments

- environment:

  Python environment name. Use
  [`sn_list_pixi_environments()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_pixi_environments.md)
  to see bundled configs.

- runtime_dir:

  Optional explicit Shennong runtime directory. Defaults to
  `getOption("shennong.runtime_dir")`, `SHENNONG_RUNTIME_DIR`,
  `SHENNONG_HOME`, then `"~/.shennong"`.

## Value

A named list of runtime paths.

## Examples

``` r
sn_get_pixi_paths("scvi", runtime_dir = tempfile("shennong-home-"))
#> $environment
#> [1] "scvi"
#> 
#> $family
#> [1] "scvi"
#> 
#> $runtime_dir
#> [1] "/tmp/Rtmpt6O5GU/shennong-home-1a7924b9fe17"
#> 
#> $pixi_root
#> [1] "/tmp/Rtmpt6O5GU/shennong-home-1a7924b9fe17/pixi"
#> 
#> $pixi_home
#> [1] "/tmp/Rtmpt6O5GU/shennong-home-1a7924b9fe17/pixi/home"
#> 
#> $project_dir
#> [1] "/tmp/Rtmpt6O5GU/shennong-home-1a7924b9fe17/pixi/scvi"
#> 
#> $source_config_path
#> [1] "/tmp/RtmpaJw1cs/temp_libpath1a1f2d0f8702/Shennong/pixi/scvi/pixi.toml"
#> 
#> $manifest_path
#> [1] "/tmp/Rtmpt6O5GU/shennong-home-1a7924b9fe17/pixi/scvi/pixi.toml"
#> 
#> $workspace_env_dir
#> [1] "/tmp/Rtmpt6O5GU/shennong-home-1a7924b9fe17/pixi/scvi/.pixi/envs"
#> 
#> $runs_dir
#> [1] "/tmp/Rtmpt6O5GU/shennong-home-1a7924b9fe17/runs"
#> 
```
