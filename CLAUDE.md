# enmSdmX

R package for species distribution modeling, on CRAN. Coding conventions are in the file below and apply to all R code:

@.github/copilot-instructions.md

## Branches
- `daisywheel` is the working branch. Base changes on it, not on `master`.
- `master` is updated by pull request from `daisywheel`.

## Documentation
- `man/*.Rd` and `NAMESPACE` are generated. Edit the `roxygen2` comments in `R/`, then run `devtools::document()`.
- Longer examples are in `man/examples/` and are pulled in with `@example`.
- Add each new exported function to `_pkgdown.yml`, or the website build fails. Also list it in `R/enmSdmX.r`.
- Record user-visible changes at the top of `NEWS.md`.

## Checks
- There is no unit test suite. `R CMD check`, which runs the examples, is the test.
- Run it with `devtools::check()`, or from the folder above the repository with `R CMD build enmSdmX` and then `R CMD check --as-cran` on the resulting `.tar.gz`.
- GitHub Actions runs the check on macOS, Windows, and Linux for each pull request.
- Files that do not belong in the CRAN package, including this one, need a line in `.Rbuildignore`.
