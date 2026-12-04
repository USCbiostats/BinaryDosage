## Changes in this version

* `vcftobd()` now converts VCF files that have the `DS` field but no `GP`
  field. The genotype probabilities are stored as missing.

## Test environments

* Windows 11, R 4.5.3 (local), `R CMD check --as-cran`
* win-builder, Windows, R-devel (2026-11-17 r90926)
* R-hub, Linux, R-devel (2026-12-03 r91024)
* R-hub, macOS arm64, R-devel (2026-12-03 r91024)
* GitHub Actions, Ubuntu, macOS and Windows, R release

## R CMD check results

0 errors | 0 warnings | 0 notes
