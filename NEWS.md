# radar.raman 0.1.1

* The Description field in DESCRIPTION now cites the method reference,
  Sjöberg et al. (2025) <doi:10.1002/adom.202500736>.
* `COMPONENTS` and `ORIGINAL_LR_VALUES` document their return values.
* The architectures vignette saves and restores the user's graphical
  parameters instead of leaving `par()` modified.

# radar.raman 0.1.0

* Integrates the full test suite with testthat and RStudio Test Package.

* Standalone R implementation of spectral decomposition, synthetic generation,
  automatic differentiation, Adam training and evaluation.
* Includes pretrained standard and ensemble models as native R objects.
* Spectral file readers and writers, map operations and an Rscript interface.
* Comprehensive vignette with executable R examples and API reference.
