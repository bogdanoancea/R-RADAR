## Resubmission

This is a resubmission. In response to the CRAN review:

* Added a reference describing the methods to the Description field of
  DESCRIPTION, in the requested form: Sjöberg et al. (2025)
  <doi:10.1002/adom.202500736>.

* Added \value to the two .Rd files that lacked it, documenting the class of
  the object and what it means:
    * `COMPONENTS.Rd`: a character vector of length four, the component names
      in their canonical order.
    * `ORIGINAL_LR_VALUES.Rd`: a numeric vector of length 12, the
      learning-rate levels of the original training schedule.

* `vignettes/architectures.Rmd` now saves the user's graphical parameters
  before changing them and restores them afterwards, so the code in
  `inst/doc/architectures.R` no longer leaves `par()` modified. Each diagram
  chunk sets `par()` itself and restores the previous settings as its last
  statement.

I checked the rest of the package for the same two issues: every other .Rd
with a \usage section already documents \value, and the remaining `par()`,
`options()` and `setwd()` calls in `R/` were already guarded with `on.exit()`.

## Test environments

* local: macOS Tahoe 26.6.2 (aarch64-apple-darwin23), R 4.6.1 (2026-06-24),
  checked with --as-cran: 0 errors | 0 warnings | 0 notes
* win-builder: Windows Server 2022 x64 (build 20348), R Under development
  (unstable) (2026-11-17 r90926 ucrt): 0 errors | 0 warnings | 1 note

## R CMD check results

0 errors | 0 warnings | 1 note

## Notes

The note is the CRAN incoming feasibility note on win-builder. It reports:

    New submission

    Possibly misspelled words in DESCRIPTION:
      Raman (3:8, 12:25, 13:5)
      al (18:74)
      convolutional (13:68)
      et (18:71)
      pretrained (13:35)

"New submission" is expected: radar.raman is not yet on CRAN.

None of the words is misspelled. "Raman" is the surname of C. V. Raman, after
whom Raman spectroscopy and the Raman effect are named. "Convolutional" and
"pretrained" are standard terms in the neural network literature. "Et" and
"al" are the abbreviated Latin "et al." in the method reference that this
resubmission adds to the Description field.

## Other comments

This package is an R port of the Python package radar-raman. It contains no
compiled code.

`inst/weights` holds the two pretrained convolutional networks as native R
objects, about 3 MB in total. They are bundled deliberately: the package
performs inference out of the box, with no download step and no conversion
from another framework's format.

The regression test in `tests/testthat/test-reference.R` compares this
implementation's predictions against fixed outputs of the original
implementation, shipped in `inst/extdata/reference_outputs.rds`. Agreement is
at float32 rounding level, and the 1e-5 tolerance matches the one used by the
Python package, so both ports are held to the same bar.

Examples and tests depend only on the hard dependencies. The optional packages
in Suggests enable additional spectral file formats, and both the examples and
the test suite narrow their scope when those packages are absent rather than
failing or skipping wholesale.
