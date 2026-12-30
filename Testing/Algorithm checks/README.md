# Checking the sampler implementation

Run these scripts from the project root using the [same R packages and compiler as the worked example](../../README.md#fitting-the-example). Each check constructs its own inputs. Start with the data and initialization check, then compile and fit the two-species model with the default settings.

```sh
Rscript "Testing/Algorithm checks/check data.R"
Rscript "Testing/Algorithm checks/check defaults.R"
```

## Regression tests

| Script | What it tests |
|---|---|
| [check defaults.R](check%20defaults.R) | Compile a two-species model with `prepMSOcc(y)`. Verify 8,000 finite draws after burn-in, positive movement in both directions and per-species acceptances for collapsed slopes, covariance and interweaving. |
| [check models.R](check%20models.R) | Fit intercept-only counts with conjugate beta detection, visit-level covariates with probit detection and site counts with logit detection. |
| [check data.R](check%20data.R) | Check simulation, design matrices, site indexing and initialization from observations. |
| [check density cache.R](check%20density%20cache.R) | Compare skipped and full latent densities with the same seeds for both detection links and both sampler settings. Check the initial zero-length run, continuation without a full density refresh and reset. |
| [check combined.R](check%20combined.R) | Compare the combined occupancy update with the [separate steps](separate%20samplers.R), including scale changes and adaptation. |

## Individual updates

Run [check combined.R](check%20combined.R), [check collapsed.R](check%20collapsed.R), [check interweaving.R](check%20interweaving.R) and [check species covariance.R](check%20species%20covariance.R) once in R and once with the argument `compiled`. For example, the following pair compares interweaving against a full-density calculation.

```
Rscript "Testing/Algorithm checks/check interweaving.R"
Rscript "Testing/Algorithm checks/check interweaving.R" compiled
```

For the default collapsed slope proposal, run `Rscript "Testing/Algorithm checks/check collapsed.R" slopes`. Use `Rscript "Testing/Algorithm checks/check collapsed.R" variance` to compare the joint slope and variance proposal with direct covariance reconstruction, inverse-Wishart and lognormal densities and the same random draws. Add `compiled` for the compiled probit check.

The remaining checks cover [the Gibbs sweep and extreme tails](check%20w%20samplers.R), [the block coefficient draw](check%20B%20samplers.R), [directional interval probabilities](check%20directional.R), [scale invariance](check%20rescaling.R) and [matrix inversion safeguards](check%20scaled%20inverse.R).
