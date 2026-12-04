## Changes in this version

* `vcftobd()` now converts VCF files that have the `DS` field but no `GP`
  field. The genotype probabilities are stored as missing.

## Test environments

* Windows 11, R 4.5.3 (local), `R CMD check --as-cran`

## R CMD check results

0 errors | 0 warnings | 0 notes
