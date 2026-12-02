# Changelog

All notable changes to this project are documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).


## [Unreleased]

### Fixed

- Documentation of the trade panel (Example 1): the upper bounds are normal-approximation confidence limits of a mean (illustrative caps); the fitted tables of the two passes are compared cell by cell; the returned `data` keeps the observed values, which may lie above their caps; R² refers to all cells; the reduced model supports `r` = 1 only with more than one block (from TMPinv 5.0.1 and its ports).

## [1.0.0] – 2026-11-29

The first release: the MATLAB implementation of pytmpinvi 5.0.0 and rtmpinvi 3.0.0 on mtmpinv 1.0.0 (every α, Optimization Toolbox) or mtmpinvl2 1.0.0 (α = 1, no toolboxes, also GNU Octave, tested with 11.3), after Stata's tmpinvi 2.0.0. The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

### Added

- `tmpinvi`: prior cell values (`ival`, NaN for missing cells), static and function-valued bounds (`ibounds`), `preestimation` (a returned matrix replaces `ival`) and `postestimation` hooks, `update`, and the `l2` option (the `tmpinvl2` backend, also selected by `alpha` 1; a backend that is not on the path is an `mtmpinvi:input` error).
- Test suite `tests/test_mtmpinvi.m` (23 tests; a reference of pytmpinvi 5.0.0).
