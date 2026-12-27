# Changelog

All notable changes to this project are documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).


## [1.1.6] – 2026-12-28

### Changed

- A new cover image with a symbol and the name of the package: `resources/mtmpinvi.png` for the README, the `.mltbx` and File Exchange and `doc/mtmpinvi.png` (small) for GNU Octave. It replaces `resources/screenshot.png`, and `resources/extensions.json` names it for the Add-On Manager of MATLAB. The estimator and tests are unchanged from 1.1.4.

## [1.1.4] – 2026-12-16

### Fixed

- Restore the cover image and nine File Exchange keywords in the MATLAB toolbox. The image, preview settings and keywords are now stored in `resources/`.
- Distribute the MATLAB toolbox and the GNU Octave Ridge package together, each with a detached OpenPGP signature. The estimator and tests are unchanged from 1.1.3.

## [1.1.3] – 2026-12-14

### Fixed

- In GNU Octave, `tmpinvi` now uses `tmpinvl2` for the default Ridge fit when `tmpinv` is absent. The Octave package requires only `mtmpinvl2` and its dependency `mclspl2`. It rejects requests for α other than 1.

## [1.1.2] – 2026-12-07

The code and the results are unchanged.

### Changed

- The `.mltbx` of the GitHub release carries the File Exchange metadata: tags, a cover image and the Optimization Toolbox as a required product, which is needed only for a fit at α < 1.
- The version references in the README name 1.1.2.
- The documentation and the package metadata name mclsp, mclspl2, mtmpinv and mtmpinvl2 1.1.2 as the dependencies.


## [1.1.1] – 2026-12-07

The code and the results are unchanged.

### Added

- The MATLAB package definition `resources/mpackage.json`: name, version, identifier (that of the `.mltbx`), release compatibility (R2016b or later) and the dependencies on mclsp, mclspl2, mtmpinv and mtmpinvl2 1.1.1 or later, for MATLAB Central File Exchange and the MATLAB Package Manager (`mpminstall`).
- A File Exchange badge and the installation from File Exchange, the `.mltbx` of the GitHub release and conda in the README.

### Changed

- The version references in the README name 1.1.1.
- The documentation and the package metadata name mclsp, mclspl2, mtmpinv and mtmpinvl2 1.1.1 as the dependencies.


## [1.1.0] – 2026-12-07

Version 1.0.0 republished under a new number for MATLAB Central File Exchange, which does not accept a version twice. The code and the results are unchanged.

### Changed

- The version references in the help text, README and test headers name 1.1.0.
- The documentation and the package metadata (MATLAB toolbox, conda) name mclsp, mclspl2, mtmpinv and mtmpinvl2 1.1.0 as the dependency.


## [1.0.0] – 2026-12-06

The amended first release follows rtmpinvi 3.1.0 and pytmpinvi 5.1.0. The full backend is mtmpinv 1.0.0 (every α with Optimization Toolbox); mtmpinvl2 1.0.0 (α = 1) requires no toolboxes and supports GNU Octave 11.3. The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

### Added

- `tmpinvi`: prior cell values (`ival`, `NaN` for missing cells), static and callable bounds (`ibounds`), pre- and post-estimation hooks and completed data (`update`). Either `'l2', true` or an explicit numeric `'alpha', 1` selects `tmpinvl2`.
- `converged` and `check` from the last sweep of a reduced fit. Full models and older backends without these diagnostics return `[]`. `check.change` measures settling; `check.residual` measures agreement with the totals and known cells and becomes `NaN` after a replacement.
- Tests cover both backends, stored observations, mirrored replacements, hook validation and order, grouped dimensions, CLSP pass-through and mixed-scale stopping.

### Changed

- Reduced tables use the backend's cellwise stopping tolerances, rounding floor and contraction adjustment. A settled fit can warn about a total or known value despite agreement of the grand totals. An inconsistent pair of grand totals is reported in the check without that warning.
- The trade panel uses the design pseudoinverse for upper confidence limits of fitted means. It reports `x` and `data` separately, compares the fitted tables of both passes cell by cell and reports R² over all cells, initially missing cells and initially missing off-diagonal cells.

### Fixed

- A matrix returned by `preestimation` with the shape of `ival` is validated before it reaches `ibounds`. Hook arity is checked where MATLAB supplies it and errors inside hooks keep their identifiers.
- `ival` accepts logical as well as real numeric matrices and checks the lengths of both totals and positive whole grouping factors. A logical `alpha` no longer routes the call to the Ridge backend.
