#' Module descriptor for `jaspMixedModelsNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name = "jaspMixedModelsNg",
  version = "0.1.0",
  analyses = list(
    MixedModelsLMM   = MixedModelsLMM,
    MixedModelsGLMM  = MixedModelsGLMM,
    MixedModelsBLMM  = MixedModelsBLMM,
    MixedModelsBGLMM = MixedModelsBGLMM
  )
)
