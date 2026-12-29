# rdpower 3.0.2

* Conventional power, sample size and minimum detectable effects now use the
  right bias contribution minus the left. Supply the two bias constants in
  left, right order with their original signs.
* For clustered samples, planning counts each cluster once per side where
  observed. The new `n.clusters` field counts distinct IDs in the eligible
  sample. Estimated variances now account for the derivative order and
  `scalepar`.
* In `rdmde()`, `se.rbc` and `se.conv` report design standard errors.
  The previous unnormalized quantities are available as `scale.rbc` and
  `scale.conv`.
* Estimation, sample counts, and default effects use the same eligible
  observations. The functions reject invalid designs and empty windows.
* Corrected the size distortion reported by `rdsampsi()`, rounding at
  integer sample sizes, and plots for small effects and supplied designs.

# rdpower 3.0.1

* Use supplied variance constants for both methods and calculate size
  distortion under the null hypothesis.
* Invert conventional power on the treatment effect scale. Bound the
  numerical searches and report missing sample sizes for unattainable
  targets.
