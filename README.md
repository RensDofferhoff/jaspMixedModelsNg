# jaspMixedModelsNg

NEO JASP Mixed Models Module (R NG SDK) — built on the NEO JASP R Next-Generation SDK ([`RensDofferhoff/jaspNg`](https://github.com/RensDofferhoff/jaspNg) + [`RensDofferhoff/jaspGraphsNg`](https://github.com/RensDofferhoff/jaspGraphsNg)).

Complete R Next-Generation port of jaspMixedModels (Linear Mixed Models, Generalized Linear Mixed Models, Bayesian Linear Mixed Models, and Bayesian Generalized Linear Mixed Models) with automatic content-addressed step caching, statistical parity via afex/lme4/lmerTest/emmeans/rstanarm/stanova/loo, and native Vega-Lite v6 plots via jaspGraphsNg.

## Analyses Included
- `MixedModelsLMM`
- `MixedModelsGLMM`
- `MixedModelsBLMM`
- `MixedModelsBGLMM`

## Installation & Testing

```r
remotes::install_github("RensDofferhoff/jaspNg")
remotes::install_github("RensDofferhoff/jaspGraphsNg")
remotes::install_github("RensDofferhoff/jaspMixedModelsNg")

# Run full test suite (includes strict QML check & Classic parity oracle)
testthat::test_local(".")
```
