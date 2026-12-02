# mtmpinvi — Interactive Tabular Matrix Problems via Pseudoinverse Estimation for MATLAB

**Interactive Tabular Matrix Problems via Pseudoinverse Estimation (TMPinvi)** provides an interactive wrapper for the `tmpinv` function of the [mtmpinv](https://github.com/econcz/mtmpinv "Tabular Matrix Problems via Pseudoinverse Estimation") package (every α, Optimization Toolbox) or, with `'l2'` (or `'alpha'` 1), of `tmpinvl2` of [mtmpinvl2](https://github.com/econcz/mtmpinvl2) (α = 1, no toolboxes), like Stata's `tmpinvi`, with options extending its functionality to pre- and post-estimation processing and streamlined incorporation of prior cell information. Tabular Matrix Problems via Pseudoinverse Estimation (TMPinv) is a two-step estimation method that reformulates structured table-based systems — such as allocation problems, transaction matrices and input–output tables — as structured least-squares problems. Based on the [Convex Least Squares Programming (CLSP)](https://github.com/econcz/mclsp "Convex Least Squares Programming") framework, TMPinv solves systems with row and column constraints, block structure and optionally reduced dimensionality by (1) constructing a canonical constraint form and applying a pseudoinverse-based projection, followed by (2) a convex-programming correction stage that selects, among the equally well-fitting solutions, the one closest to the pseudoinverse estimate in a Lasso, Ridge or Elastic Net sense. Bounds on the cells (e.g. non-negativity, upper limits or fixed cells) are enforced exactly by CLSP; the totals and the known cell values are fitted in least squares (see [How TMPinvi Works](#how-tmpinvi-works) and [Limitations](#limitations)). All calculations use double precision.

The method is described in Bolotov (2025), see [Bibliography](#bibliography). Version 1.0.0 of mtmpinvi implements the methodology of version 5.0.0 of the Python package [pytmpinvi](https://github.com/econcz/pytmpinvi) and version 3.0.0 of the R package [rtmpinvi](https://cran.r-project.org/package=rtmpinvi) (and, through mtmpinv/mtmpinvl2 1.0.0 and mclsp/mclspl2 1.0.0, of pytmpinv 5.0.0 and pyclsp 5.0.0); with `'l2'`, it also runs in GNU Octave (tested with 11.3; Octave 7 is not supported, see [mclspl2](https://github.com/econcz/mclspl2)). The [MATLAB-specific differences](#matlab-specific-differences) are listed below. Changes between versions are listed in [CHANGELOG.md](CHANGELOG.md).

## Contents

- [Installation](#installation)
- [How TMPinvi Works](#how-tmpinvi-works): [What TMPinvi Adds](#what-tmpinvi-adds), [The Order of Operations](#the-order-of-operations), [Prior Cell Information (`'ival'`)](#prior-cell-information-ival), [Dynamic Bounds (`'ibounds'`)](#dynamic-bounds-ibounds), [Pre- and Post-Estimation Hooks](#pre--and-post-estimation-hooks), [`'update'`, `'replace_value'` and `replaced`](#update-replace_value-and-replaced)
- [Examples](#examples):
  [1. Completing a Panel of Trade Matrices](#1-quick-example-completing-a-panel-of-trade-matrices),
  [2. Prior Cell Information and `'update'`](#2-prior-cell-information-and-update),
  [3. Static, Programmatic and Callable Bounds](#3-static-programmatic-and-callable-bounds),
  [4. Pre- and Post-Estimation Hooks](#4-pre--and-post-estimation-hooks),
  [5. `'replace_value'`, `replaced` and `'update'`](#5-replace_value-replaced-and-update),
  [6. Reduced (Block-Wise) Models](#6-reduced-block-wise-models)
- [User Reference](#user-reference): [TMPinvi Options](#tmpinvi-options), [TMPinv Options](#tmpinv-options), [CLSP Options](#clsp-options), [Value](#value)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Limitations](#limitations)
- [MATLAB-Specific Differences](#matlab-specific-differences)
- [What's New in 1.0.0](#whats-new-in-100)
- [Citing](#citing)
- [Acknowledgements](#acknowledgements) · [Bibliography](#bibliography) · [License](#license)

## Installation

```matlab
addpath('path/to/mclsp')        % full backend (Optimization Toolbox)
addpath('path/to/mtmpinv')
addpath('path/to/mclspl2')      % L2 backend (no toolboxes)
addpath('path/to/mtmpinvl2')
addpath('path/to/mtmpinvi')
```

mtmpinvi requires MATLAB R2016b or later; only the backend that is used must be on the path.

## How TMPinvi Works

### What TMPinvi Adds

`tmpinvi` estimates the same model as `tmpinv` of mtmpinv (or `tmpinvl2` of mtmpinvl2) — an allocation problem, AP (TM), of CLSP with row and column totals, optional known values, bounds, a zero diagonal, symmetry or reduced blocks — and adds four options for interactive and repeated use, e.g. in loops over years, regions or iterations of a data-completion workflow:

- **Prior cell information** (`'ival'`): an m × p matrix of known cell values with `NaN` for the missing cells, instead of a model matrix `'M'` and a vector `'b_val'`.
- **Dynamic bounds** (`'ibounds'`): cell-value bounds that can be computed from the data, or supplied as a function handle `ibounds(ival)`.
- **Hooks** (`'preestimation'`, `'postestimation'`): function handles called before and after the estimation, e.g. to prepare the inputs or to record the diagnostics of every fit.
- **Updating** (`'update'`): the matrix `ival` with its missing cells filled by the estimate, returned as `result.data`.

The backend is `tmpinv` (every α, Optimization Toolbox) or, with `'l2'` or `'alpha'` 1, `tmpinvl2` (α = 1, no toolboxes), like the `l2` option of Stata's `tmpinvi`. All other options (`'b_row'`, `'b_col'`, `'S'`, `'i'`, `'j'`, `'zero_diagonal'`, `'reduced'`, `'sweep_limit'`, `'symmetric'`, `'replace_value'`, `'tolerance'`, `'iteration_limit'`, `'cond_tolerance'`, `'slack_sign'`, `'r'`, `'final'`, `'alpha'`, `'solver'`) are passed to the backend (`'alpha'` and `'solver'` are not passed to `tmpinvl2`). For the estimator itself — the canonical form, the exact enforcement of the bounds by bounded-variable least squares, Step 2, the zero diagonal, symmetry and the reduced models — see the documentation of [mtmpinv](https://github.com/econcz/mtmpinv "Tabular Matrix Problems via Pseudoinverse Estimation") and [mclsp](https://github.com/econcz/mclsp "Convex Least Squares Programming").

### The Order of Operations

A call of `tmpinvi` performs the following steps:

1. `ival` is checked (a real numeric 2-D array, no `Inf`, the dimensions of the table (m, p) = (`numel(b_row)`·`i`, `numel(b_col)`·`j`)); if `'ival'` is supplied, `'M'` and `'b_val'` are discarded.
2. `preestimation(ival)` is called. MATLAB arrays are values, so a hook cannot change `ival` in place: if it returns a matrix with the dimensions of `ival`, the matrix replaces `ival` (and is checked again); any other return value is ignored.
3. The known cells of `ival` (row-major, i.e. in the order of `reshape(ival', [], 1)`) become the model rows: `M` is the corresponding row subset of the identity matrix and `b_val` their values. If all cells are missing, no model rows are passed.
4. `'ibounds'` is used as the bounds: if it is not empty, `'bounds'` is discarded; if it is a function handle, it is called as `ibounds(ival)` after `preestimation`, and its return value is used.
5. `tmpinv('bounds', ibounds, 'M', M, 'b_val', b_val, ...)` (or `tmpinvl2`) is solved: the backend normalizes the bounds, builds the CLSP problem(s) and applies `'symmetric'` and `'replace_value'`.
6. `postestimation(model)` is called with the CLSP model of the full model, or `postestimation(model{i}, i)` for each block fit (i = 1, 2, …) of the last sweep of the reduced model.
7. `result.data` is built: `ival` with the missing cells filled from `result.x` (`'update', true`), or `result.x`.

### Prior Cell Information (`'ival'`)

The known cells of `ival` are model rows of CLSP, i.e. *least-squares rows* like the totals: if they are consistent with the totals and the bounds, they are reproduced exactly (up to rounding, Example 2); otherwise, they are traded off against the totals (Example 3). To impose a known value exactly, fix the cell through its bounds, low = high, e.g. with a function `ibounds` that returns `[v v]` for the known cells (Example 3 (c)). In the reduced model, the known cells are mapped to the blocks (`M` is a row subset of the identity matrix, as required by `tmpinv`) and fitted together with the totals by the block sweeps.

### Dynamic Bounds (`'ibounds'`)

`'ibounds'` accepts every form of the backend's `'bounds'`: a single pair `[low high]` for all cells or an (m·p) × 2 matrix (row-major). `NaN` and ±`Inf` denote an unbounded side, so that columns with missing bounds can be passed directly (`[lb, ub]`, Example 1), and low = high fixes a cell. The bounds are enforced exactly by CLSP in both steps, also in the reduced model; malformed bounds raise an `mtmpinv:input` (or `mtmpinvl2:input`) error. "Dynamic" bounds can be supplied in three ways (Example 3):

- **static**: a pair or matrix computed before the call, e.g. from a regression (Example 1);
- **programmatic**: bounds that `preestimation` computes and stores in a handle object (e.g. a `containers.Map`), read by a function handle `ibounds` after the hook (MATLAB has no in-place modification of arrays);
- **callable**: a function handle `ibounds(ival)` that returns the bounds; it is called after `preestimation` and receives the same `ival` (`[]` if no `ival` is supplied). A return value of `[]` leaves the cells unbounded.

### Pre- and Post-Estimation Hooks

`preestimation(ival)` is called once before the estimation; `postestimation(model)` is called after it with the fitted CLSP model (`result.model`), or `postestimation(model{i}, i)` for each block `i` of a reduced model (the block fits of the last sweep). The return value of `postestimation` is ignored, and that of `preestimation` too, unless it is a matrix with the dimensions of `ival` (see [The Order of Operations](#the-order-of-operations)). The model struct holds the outcome of the fit (mclsp 1.0.0 or mclspl2 1.0.0), e.g. `model.status` (`step1`, `final`, `solver`, …), `model.rho` (the smallest residual attainable under the bounds), `model.residual`, `model.fixed` (the components at a bound at the end of Step 1), `model.zhat0`, `model.rank` and the goodness-of-fit statistics, so that a postestimation hook can log or check every fit (Example 4); since anonymous functions cannot assign variables, results are collected in a handle object (e.g. a `containers.Map`) by a local function. `model.x` is the CLSP estimate before the symmetrization and the replacement of the backend.

### `'update'`, `'replace_value'` and `replaced`

With `'update', true`, `result.data` is `ival` with its missing cells replaced by the corresponding cells of `result.x`; the known cells keep their values from `ival`, even if the estimate differs from them (soft rows) or is symmetrized. Without `ival` or with `'update', false`, `result.data` is `result.x`.

`'replace_value'` (`NaN` by default) applies only to the cells of a (full or block) model whose bounded Step 1 did not converge (`model.status.step1` starting with *'not converged'*) and to the cells that violate their bounds after the symmetrization (`'symmetric', true` with asymmetric bounds), together with their mirror cells (so that the table stays symmetric); `[]` keeps the estimate. The replaced cells are reported in the logical matrix `result.replaced` (copied from the result of the backend), and they are carried into `result.data` only where `ival` is missing (Example 5). A replaced cell in `result.data` therefore marks a missing cell that could not be estimated reliably.

## Examples

Each example below is self-contained; the output shown was produced by running it with mtmpinvi 1.0.0, mtmpinv 1.0.0 and mclsp 1.0.0 (and, for `'alpha', 1`, mtmpinvl2 1.0.0 and mclspl2 1.0.0; MATLAB R2026b with the Optimization Toolbox, macOS arm64; the last digits of solver-dependent values may differ across platforms and solver versions). The random tables are drawn with MATLAB's `rng` and differ from those of the pytmpinvi, rtmpinvi and TMPinvi.jl examples. Local functions at the end of a script require MATLAB R2016b or later.

### 1. Quick Example: Completing a Panel of Trade Matrices

```matlab
% Reproducibility
rng(123456789);

iso2   = {'CN', 'DE', 'JP', 'NL', 'US'};
T      = 10;
year   = (2016:2016 + T - 1)';
m      = numel(iso2);

% Construct a panel: one row per (year, iso2), columns EX_CN ... EX_US, EX, IM
panel_year = repelem(year, m);
panel_iso2 = repmat((1:m)', T, 1);                  % index into iso2
EXc    = NaN(T * m, m);                             % EX_CN ... EX_US
EX     = NaN(T * m, 1);
IM     = NaN(T * m, 1);

X_true = cell(T, 1);

% Generate true transaction matrices and incomplete observations
for t = 1:T
    scale = 1000 * 1.05^(t - 1);

    X = scale * rand(m, m);
    X(logical(eye(m))) = 0;

    X_true{t} = X;

    rows = panel_year == year(t);
    EX(rows) = sum(X, 2);
    IM(rows) = sum(X, 1)';

    X_obs = X;
    X_obs(rand(m, m) > 0.5) = NaN;

    EXc(rows, :) = X_obs;
end

% Construct upper bounds using linear models (EX_c ~ year * iso2, OLS)
cv     = sqrt(2) * erfinv(0.95);                    % 97.5% quantile of N(0, 1)
dummy  = double(panel_iso2 == 2:m);                 % iso2 dummies (CN: base)
D      = [ones(T * m, 1), panel_year, dummy, panel_year .* dummy];  % design of year * iso2
LB     = zeros(T * m, m);
UB     = NaN(T * m, m);
for c = 1:m
    obs  = ~isnan(EXc(:, c));
    Do   = D(obs, :);
    G    = pinv(Do' * Do);
    beta = G * Do' * EXc(obs, c);
    s2   = sum((EXc(obs, c) - Do * beta).^2) / (nnz(obs) - rank(Do));
    se   = sqrt(s2 * sum((D * G) .* D, 2));
    ub   = D * beta + cv * se;
    ub(ub < 0) = NaN;                               % NaN: no upper bound
    UB(:, c) = ub;
end

EX_out = EXc;

% Iterative completion/refinement
fits   = containers.Map();

for step = 1:2
    for t = 1:T
        idx  = panel_year == year(t);

        ival = EX_out(idx, :);

        lb   = reshape(LB(idx, :)', [], 1);         % row-major
        ub   = reshape(UB(idx, :)', [], 1);

        fit  = tmpinvi( ...
            'ival',           ival, ...
            'ibounds',        [lb, ub], ...         % (m * m) x 2, NaN = unbounded
            'b_row',          EX(idx), ...
            'b_col',          IM(idx), ...
            'zero_diagonal',  'exact', ...          % x_kk = 0 via bounds
            'alpha',          1, ...
            'update',         true, ...
            'postestimation', @(model) log_fit(fits, sprintf('%d %d', step, year(t)), model));

        EX_out(idx, :) = fit.data;
    end
end

% results
cols   = strcat('EX_', iso2);
fprintf(' year iso2%s%8s%8s\n', sprintf('%8s', cols{:}), 'EX', 'IM');
for r = find(panel_year == year(end))'
    fprintf(' %d   %s%s\n', panel_year(r), iso2{panel_iso2(r)}, ...
            sprintf('%8.1f', [EX_out(r, :), EX(r), IM(r)]));
end
fprintf('missing cells left: %d\n', nnz(isnan(EX_out)));
X_hat  = arrayfun(@(y) EX_out(panel_year == y, :), year, 'UniformOutput', false);
fprintf('max |row sums - EX|: %.2e\n', max(cellfun(@(A, B) max(abs(sum(A, 2) - sum(B, 2))), X_hat, X_true)));
fprintf('max |col sums - IM|: %.2e\n', max(cellfun(@(A, B) max(abs(sum(A, 1) - sum(B, 1))), X_hat, X_true)));
fprintf('min(X_hat): %g  max |diag(X_hat)|: %g\n', min(cellfun(@(A) min(A(:)), X_hat)), ...
        max(cellfun(@(A) max(abs(diag(A))), X_hat)));
v      = values(fits);
fprintf('step 1 status: %s\n', strjoin(unique(cellfun(@(e) e{1}, v, 'UniformOutput', false)), ', '));
for step = 1:2
    fprintf('rho, pass %d: %s\n', step, strjoin(arrayfun(@(y) sprintf('%.1f', ...
            subsref(fits(sprintf('%d %d', step, y)), substruct('{}', {2}))), year', ...
            'UniformOutput', false), ' '));
end

x_true = cell2mat(cellfun(@(A) reshape(A', [], 1), X_true, 'UniformOutput', false));
x_hat  = cell2mat(cellfun(@(A) reshape(A', [], 1), X_hat,  'UniformOutput', false));
fprintf('R2_user_defined: %.4f\n', 1 - sum((x_true - x_hat).^2) / sum((x_true - mean(x_true)).^2));

function log_fit(fits, key, model)                  % fits is a handle (containers.Map)
fits(key) = {model.status.step1, model.rho};
end
```

Output:

```text
 year iso2   EX_CN   EX_DE   EX_JP   EX_NL   EX_US      EX      IM
 2025   CN     0.0     0.0   662.4  1049.2  1267.6  2982.8  2519.6
 2025   DE   248.2     0.0   768.5  1611.0   146.8  2815.9  2216.3
 2025   JP   634.3  1349.9     0.0   810.1     0.0  2772.3  3201.0
 2025   NL   476.7   371.5  1075.9     0.0   159.4  1916.5  4883.7
 2025   US  1050.8   639.0   715.9  1417.0     0.0  3865.6  1532.5
missing cells left: 0
max |row sums - EX|: 3.38e+02
max |col sums - IM|: 7.11e+02
min(X_hat): 0  max |diag(X_hat)|: 0
step 1 status: converged
rho, pass 1: 23.5 43.5 556.8 679.4 326.9 568.3 283.8 0.0 215.2 130.0
rho, pass 2: 23.5 43.5 556.8 679.4 326.9 568.3 283.8 0.0 215.2 130.0
R2_user_defined: 0.8618
```

The panel contains ten 5 × 5 export matrices with a zero diagonal, of which about half of the cells are observed, together with the exports (`EX`, row totals) and imports (`IM`, column totals) of every country. The upper bounds of the cells are normal-approximation upper limits of 95% confidence intervals of the fitted means (the fitted mean plus 1.96 standard errors; the t-based limits of these regressions are somewhat wider) of a linear model by country and year (estimated by least squares on the observed cells, without the Statistics Toolbox; negative limits are set to `NaN`, i.e. no upper bound), and the lower bounds are 0; they are passed as an (m·m) × 2 matrix with `NaN` sides. With `'alpha', 1`, `tmpinvi` uses the toolbox-free backend `tmpinvl2`. These caps are upper confidence limits of a mean, not 95% upper limits of individual flows, and serve as illustrative assumptions. All missing cells are filled, and the fitted tables respect the bounds and the exact zero diagonal; the returned `data` keeps the observed values, which may lie above their upper bounds. In all years but one, however, the totals, the observed cells and the bounds cannot all be met (the totals and the bounds alone may still be compatible): the bounds are kept, and the totals and the observed cells are fitted in least squares with the smallest attainable residual ρ > 0 (recorded by the postestimation hook in a `containers.Map`, a handle object), so that the row and column sums deviate from `EX` and `IM`. In the second pass, all cells are known: `'update', true` leaves `data` unchanged, and refitting the completed tables reproduces the fitted tables of the first pass: compared cell by cell, the two passes agree up to rounding (checked with GNU Octave, whose random numbers give other data); the equal values of ρ alone would not show this. R² refers to all cells, including the observed ones, so that it does not measure the accuracy of the imputed cells alone.

### 2. Prior Cell Information and `'update'`

```matlab
% AP (TM) 4x5 table with known row and column sums, known cells (ival) and x >= 0

rng(41);

% sample (dataset)
m      = 4; p = 5;                                  % matrix dimensions (m x p)
X_true = round(10 * rand(m, p), 1);                 % non-negative X_true
X_true(rand(m, p) < 0.4) = 0;                       % empty cells
ival   = X_true;                                    % prior cell information
ival(rand(m, p) < 0.6) = NaN;                       % missing cells (NaN)

% model
result = tmpinvi( ...
             'ival',    ival, ...                   % known cells -> M, b_val
             'ibounds', [0 Inf], ...                % x >= 0, enforced exactly
             'b_row',   sum(X_true, 2), 'b_col', sum(X_true, 1), ...
             'update',  true);                      % fill the missing cells
free   = tmpinvi('ival', ival, 'b_row', sum(X_true, 2), ...  % the same model without bounds
                 'b_col', sum(X_true, 1));

% results
disp('true X:'); disp(X_true);
disp('ival:');   disp(ival);
disp('result.data (ival with the missing cells filled):'); disp(round(result.data, 4));
known  = ~isnan(ival);
fprintf('known cells: %d  model rows: %d  cells at 0 in Step 1: %d\n', nnz(known), ...
        size(result.model.A, 1) - result.model.C_idx(1), nnz(result.model.fixed));
fprintf('min(X_hat)             : %g\n', min(result.x(:)));
fprintf('min(X_hat), unbounded  : %.4f\n', min(free.x(:)));
fprintf('max |X_hat - X_true|   : %.2e\n', max(abs(result.data(:) - X_true(:))));
fprintf('max |known - ival|     : %.2e\n', max(abs(result.x(known) - ival(known))));
fprintf('max |row sums - b_row| : %.2e\n', max(abs(sum(result.data, 2) - sum(X_true, 2))));
fprintf('max |col sums - b_col| : %.2e\n', max(abs(sum(result.data, 1) - sum(X_true, 1))));
fprintf('status: %s / %s, rho = %.2e, replaced = %d\n', result.model.status.step1, ...
        result.model.status.final, result.model.rho, nnz(result.replaced));
```

Output:

```text
true X:
    2.5000         0         0         0    7.0000
    0.5000    6.0000    4.2000    3.2000    3.1000
    6.8000         0         0    4.8000    7.5000
         0    6.7000         0         0         0

ival:
       NaN       NaN       NaN         0       NaN
    0.5000       NaN       NaN    3.2000    3.1000
       NaN         0       NaN       NaN    7.5000
       NaN    6.7000         0       NaN         0

result.data (ival with the missing cells filled):
    2.5000         0         0         0    7.0000
    0.5000    6.0000    4.2000    3.2000    3.1000
    6.8000         0         0    4.8000    7.5000
         0    6.7000         0         0         0

known cells: 9  model rows: 9  cells at 0 in Step 1: 3
min(X_hat)             : 0
min(X_hat), unbounded  : -1.1679
max |X_hat - X_true|   : 3.11e-14
max |known - ival|     : 1.82e-14
max |row sums - b_row| : 3.55e-14
max |col sums - b_col| : 3.20e-14
status: converged / optimal, rho = 8.41e-14, replaced = 0
```

The 9 known cells of `ival` become 9 model rows (a row subset of the identity matrix). Without bounds, the minimum-norm estimate has negative cells (−1.1679); with `'ibounds', [0 Inf]`, 3 cells are at the bound 0 in Step 1, and the totals and the known cells, which are consistent, are reproduced up to rounding (ρ ≈ 0). Here, the totals, the known cells and x ≥ 0 identify the table: `result.data`, i.e. `ival` with the 11 missing cells filled, equals the true table up to rounding.

### 3. Static, Programmatic and Callable Bounds

```matlab
% AP (TM) 4x4 table with known totals and a noisy prior for the first row (ival):
% static, programmatic and callable bounds (ibounds)

rng(3);

% sample (dataset)
m      = 4; p = 4;                                  % matrix dimensions (m x p)
X_true = round(1 + 8 * rand(m, p), 1);              % positive X_true
ival   = NaN(m, p);
ival(1, :) = round(X_true(1, :) .* (0.7 + 0.6 * rand(1, p)), 1);   % noisy prior, first row
b_row  = sum(X_true, 2);                            % row sums (length m)
b_col  = sum(X_true, 1);                            % column sums (length p)
known  = ~isnan(ival);
fprintf('first row: true = %s, prior = %s, b_row(1) = %.1f, sum(prior) = %.1f\n', ...
        mat2str(X_true(1, :)), mat2str(ival(1, :)), b_row(1), sum(ival(1, :)));

% (a) static bounds: an (m * p) x 2 matrix, NaN = unbounded side
lohi   = [zeros(m * p, 1), NaN(m * p, 1)];
res_a  = tmpinvi('ival', ival, 'ibounds', lohi, 'b_row', b_row, 'b_col', b_col);
report('(a) static, x >= 0             ', res_a, b_row);

% (b) programmatic bounds: a handle object (containers.Map) filled by
%     preestimation(ival) and read by ibounds(ival) after it
store  = containers.Map();
res_b  = tmpinvi('ival', ival, 'preestimation', @(v) build_bounds(store, v), ...
                 'ibounds', @(v) store('bounds'), 'b_row', b_row, 'b_col', b_col);
report('(b) store, prior +- 1%         ', res_b, b_row);

% (c) callable bounds: ibounds(ival) is called after preestimation()
res_c  = tmpinvi('ival', ival, 'ibounds', @fixed_bounds, ...     % prior cells fixed
                 'b_row', b_row, 'b_col', b_col);
report('(c) callable, prior cells fixed', res_c, b_row);
fprintf('    prior cells reproduced exactly: %d\n', all(res_c.x(known) == ival(known)));

function report(label, result, b_row)
fprintf('%s: rho = %.4f, fixed = %d\n', label, result.model.rho, nnz(result.model.fixed));
fprintf('    first row: %s  row sums - b_row: %s\n', mat2str(round(result.x(1, :), 4)), ...
        mat2str(round(sum(result.x, 2)' - b_row', 4)));
end

function B = fixed_bounds(v)                        % prior cells: lo = hi, missing: [0, NaN]
w = reshape(v', [], 1);
B = [w, w];
B(isnan(w), 1) = 0;
end

function v = build_bounds(store, v)                 % prior +- 1%, missing cells: [0, NaN]
w = reshape(v', [], 1);
B = [0.99 * w, 1.01 * w];
B(isnan(w), 1) = 0;
store('bounds') = B;
end
```

Output:

```text
first row: true = [5.4 8.1 1.4 6.2], prior = [3.9 8.4 1.2 5.9], b_row(1) = 21.1, sum(prior) = 19.4
(a) static, x >= 0             : rho = 0.7699, fixed = 0
    first row: [4.2487 8.7487 1.5487 6.2487]  row sums - b_row: [-0.3051 0.0436 0.0436 0.0436]
(b) store, prior +- 1%         : rho = 1.6138, fixed = 4
    first row: [3.939 8.484 1.212 5.959]  row sums - b_row: [-1.506 0.2151 0.2151 0.2151]
(c) callable, prior cells fixed: rho = 1.8174, fixed = 4
    first row: [3.9 8.4 1.2 5.9]  row sums - b_row: [-1.7 0.2429 0.2429 0.2429]
    prior cells reproduced exactly: 1
```

The prior values of the first row sum to 19.4, whereas the row total is 21.1, so that the known values and the totals are inconsistent. (a) With x ≥ 0 only (a matrix with `NaN` upper bounds), the prior cells are least-squares rows like the totals and are traded off against them (ρ = 0.7699). (b) MATLAB arrays are values, so a hook cannot fill a matrix in place: `preestimation` stores the bounds (a band of ±1% around the prior values) in a `containers.Map`, a handle object, and the function `ibounds` reads them after the hook; the four cells end at the upper ends of their bands (`fixed` = 4), and ρ = 1.6138. (c) The function `ibounds(ival)` fixes the prior cells through low = high: they are reproduced exactly, and the misfit is carried by the totals alone (ρ = 1.8174, the first row sum falls short of its total by 1.7).

### 4. Pre- and Post-Estimation Hooks

```matlab
% Three 5x5 tables with incomplete prior information (ival), estimated in a loop: the
% hooks log the share of missing cells and the outcome of each CLSP fit

rng(42);
log = containers.Map('KeyType', 'double', 'ValueType', 'any');

for t = 0:2
    X_true = 5 * rand(5, 5) .* (rand(5, 5) > 0.3);
    ival   = X_true;
    ival(rand(5, 5) >= 0.4) = NaN;
    result = tmpinvi('ival', ival, 'ibounds', [0 Inf], ...
                     'preestimation', @(v) pre(log, v), ...
                     'postestimation', @(model) post(log, model), 'update', true, ...
                     'b_row', sum(X_true, 2), ...
                     'b_col', sum(X_true, 1) * (1 + 0.02 * t));   % inconsistent for t > 0
end

for t = 1:log.Count
    e = log(t);
    fprintf(['t = %d: missing = %.2f, step1 = %s, final = %s (%s), rho = %.4f, ', ...
             'residual = %.4f, fixed = %d\n'], t - 1, e.missing, e.step1, e.final, ...
            e.solver, e.rho, e.residual, e.fixed);
end
clsp_summary(result.model)

function v = pre(log, v)                            % called as preestimation(ival)
log(log.Count + 1) = struct('missing', mean(isnan(v(:))));
end

function post(log, model)                           % called as postestimation(model)
e = log(log.Count);
e.step1 = model.status.step1; e.final = model.status.final;
e.solver = model.status.solver; e.rho = model.rho;
e.residual = model.residual; e.fixed = nnz(model.fixed);
log(log.Count) = e;
end
```

Output:

```text
t = 0: missing = 0.52, step1 = converged, final = optimal (QUADPROG), rho = 0.0000, residual = 0.0000, fixed = 3
t = 1: missing = 0.52, step1 = converged, final = optimal (QUADPROG), rho = 0.2513, residual = 0.2513, fixed = 1
t = 2: missing = 0.52, step1 = converged, final = optimal (none (anchor feasible)), rho = 0.4744, residual = 0.4744, fixed = 0
Estimator Configuration:
  Generalized inverse:    Moore-Penrose
  Iterations (r):                    1
  Tolerance:                 1.490e-08
  Final correction:               true
  Regularization (alpha):            1
  Bounds (x):                 [0, Inf]
  Slack sign (S >= 0):           false
  Column scaling:                false
  Fixed variables:                   0

Numerical Stability:
  kappaC:                       1.4142
  kappaB:                       1.0736
  kappaA:                      10.6415
  rank:                             21

Goodness of Fit:
  r2_partial:                        1
  nrmse:                        0.0279
  nrmse_partial:             1.633e-14
  z_lower:        min=         0  max=    3.1468  mean=    1.2328  sd=    0.7959
  z_upper:        min=         0  max=    4.6659  mean=    1.8278  sd=    1.1801
  x_lower:        min=         0  max=    3.1468  mean=    1.2328  sd=    0.7959
  x_upper:        min=         0  max=    4.6659  mean=    1.8278  sd=    1.1801
  y_lower:        min=       NaN  max=       NaN  mean=       NaN  sd=       NaN
  y_upper:        min=       NaN  max=       NaN  mean=       NaN  sd=       NaN
```

The preestimation hook records the share of missing cells of each table, and the postestimation hook the outcome of each CLSP fit: the status of both steps and the solver of Step 2 (`quadprog` here; *'none (anchor feasible)'* when the unbounded anchor already satisfies the bounds, so that no solver is needed, as for the third table), ρ, the residual and the number of cells at the bound 0 in Step 1. The hooks write to a `containers.Map` (a handle object); `preestimation` returns `ival` unchanged. The first table is consistent (ρ ≈ 0); the column totals of the second and third tables are scaled by 1.02 and 1.04, so that ρ > 0. `clsp_summary` shows the configuration and the diagnostics of the last fit: the known cells are reproduced (`r2_partial` = 1, `nrmse_partial` ≈ 0), and the misfit is carried by the totals.

### 5. `'replace_value'`, `replaced` and `'update'`

```matlab
% AP (TM) 3x3 symmetric table with an asymmetric cell-specific bound and a known cell:
% replace_value, replaced and update

X_true    = [0 2 1;
             2 0 3;
             1 3 0];
ival      = NaN(3, 3);
ival(2, 1) = 2;                                     % a known cell (x_21)
lohi      = repmat([0 Inf], 9, 1);                  % x >= 0
lohi(2, :) = [0 0.1];                               % x_12 <= 0.1, but not x_21
for replace_value = {NaN, []}
    result = tmpinvi('ival', ival, 'ibounds', lohi, 'update', true, 'symmetric', true, ...
                     'replace_value', replace_value{1}, ...
                     'b_row', sum(X_true, 2), 'b_col', sum(X_true, 1));
    [r, c] = find(result.replaced);                 % replaced cells
    rc     = sortrows([r, c]);
    if isempty(rc), cells = 'none';
    else, cells = strjoin(arrayfun(@(k) sprintf('(%d, %d)', rc(k, 1), rc(k, 2)), ...
                                   1:size(rc, 1), 'UniformOutput', false), ' ');
    end
    fprintf('replace_value = %s: replaced cells = %s\n', mat2str(replace_value{1}), cells);
    disp('result.x:');    disp(round(result.x, 4));
    disp('result.data:'); disp(round(result.data, 4));
end
disp('CLSP estimate before the symmetrization (x_12 <= 0.1 holds):');
disp(round(result.model.x, 4));
```

Output:

```text
replace_value = NaN: replaced cells = (1, 2) (2, 1)
result.x:
    0.8933       NaN    1.0567
       NaN    2.2267    1.7233
    1.0567    1.7233    1.2200

result.data:
    0.8933       NaN    1.0567
    2.0000    2.2267    1.7233
    1.0567    1.7233    1.2200

replace_value = []: replaced cells = none
result.x:
    0.8933    1.0500    1.0567
    1.0500    2.2267    1.7233
    1.0567    1.7233    1.2200

result.data:
    0.8933    1.0500    1.0567
    2.0000    2.2267    1.7233
    1.0567    1.7233    1.2200

CLSP estimate before the symmetrization (x_12 <= 0.1 holds):
    0.8933    0.1000    2.0067
    2.0000    2.2267    0.7733
    0.1067    2.6733    1.2200
```

The bound x_12 ≤ 0.1 holds in the CLSP estimate (`result.model.x`), but not after the symmetrization, since the mirror cell x_21 is not bounded: the average 1.05 violates the bound. With the default `'replace_value', NaN`, both cells are replaced in `result.x` and marked in `result.replaced`. In `result.data`, only the missing cell x_12 carries the replacement, while the known cell x_21 keeps its value 2 from `ival`; with `'replace_value', []`, the symmetric estimate is kept, and `result.data` is not symmetric, since the known cell keeps its prior value. Symmetric bounds (equal bounds for x_12 and x_21) avoid the conflict.

### 6. Reduced (Block-Wise) Models

```matlab
% AP (TM) 12x12 trade matrix with a zero diagonal and 30% of known cells (ival),
% estimated as reduced models of (7, 7), i.e. 2x2 blocks of 6x6 cells

rng(123456789);

% sample (dataset)
m      = 12; p = 12;                                % matrix dimensions (m x p)
X_true = abs(randn(m, p)) .* (1 - eye(m));          % zero diagonal
ival   = X_true;
ival(rand(m, p) >= 0.3) = NaN;                      % 30% known cells

% model
blocks = containers.Map('KeyType', 'double', 'ValueType', 'any');
result = tmpinvi( ...
             'ival', ival, 'ibounds', [0 Inf], 'update', true, ...
             'postestimation', @(model, i) log_block(blocks, model, i), ...   % each block i
             'b_row', sum(X_true, 2), 'b_col', sum(X_true, 1), ...
             'zero_diagonal', 'exact', ...          % x_kk = 0 via bounds
             'reduced', [7 7]);                     % reduced models of (7, 7)

% results
for i = cell2mat(keys(blocks))                      % last sweep
    e = blocks(i);
    fprintf('block %d: dim = (%d, %d), step1 = %s, residual = %.1e\n', i, e{:});
end
known  = ~isnan(ival);
fprintf('full: %d  sweeps: %d\n', result.full, result.sweeps);
fprintf('min(X_hat) = %g  max |diag(X_hat)| = %g\n', min(result.x(:)), max(abs(diag(result.x))));
fprintf('max |known - ival|: %.2e\n', max(abs(result.x(known) - ival(known))));
fprintf('max |row sums - b_row|: %.1e\n', max(abs(sum(result.x, 2) - sum(X_true, 2))));
s1     = clsp_summary(result.model{1});
fprintf('clsp_summary(result.model{1}): n_fixed = %d, rank = %d\n', s1.n_fixed, s1.rank);

full   = tmpinvi('ival', ival, 'ibounds', [0 Inf], 'zero_diagonal', 'exact', ...
                 'b_row', sum(X_true, 2), 'b_col', sum(X_true, 1));
fprintf('full model: max |row sums - b_row| = %.1e\n', max(abs(sum(full.x, 2) - sum(X_true, 2))));
fprintf('max |X_hat - X_full|: %.4f\n', max(abs(result.x(:) - full.x(:))));

function log_block(blocks, model, i)                % blocks is a handle (containers.Map)
blocks(i) = {size(model.x, 1), size(model.x, 2), model.status.step1, model.residual};
end
```

Output:

```text
block 1: dim = (6, 6), step1 = converged, residual = 7.1e-14
block 2: dim = (6, 6), step1 = converged, residual = 5.6e-14
block 3: dim = (6, 6), step1 = converged, residual = 3.1e-14
block 4: dim = (6, 6), step1 = converged, residual = 1.4e-13
full: 0  sweeps: 3
min(X_hat) = 0  max |diag(X_hat)| = 0
max |known - ival|: 2.00e-14
max |row sums - b_row|: 8.0e-14
clsp_summary(result.model{1}): n_fixed = 6, rank = 28
full model: max |row sums - b_row| = 2.7e-13
max |X_hat - X_full|: 0.6736
```

With `'reduced', [7 7]`, the 12 × 12 table is estimated as 4 blocks of 6 × 6 cells by block-coordinate sweeps (mtmpinv 1.0.0): in each sweep, every block is fitted by CLSP with the other blocks fixed, and the sweeps stop when the largest change of a cell falls below the tolerance (here, after 3 sweeps, `result.sweeps`). The postestimation hook is called once, with each block model of the last sweep and its index. Every block fit converged, the bounds (x ≥ 0 and the exact zero diagonal) hold, and both the known cells of `ival` and the totals are reproduced up to the convergence tolerance of the sweeps; `clsp_summary(result.model{1})` returns the summary of the first block. The estimate is a least-squares fit of the full problem, but not the minimum-norm one selected by the full model, so that it differs from the full-model estimate (here, by up to 0.67 per cell). Use the reduced model when the full model is too large (see [Limitations](#limitations)).

## User Reference

For comprehensive information on the estimator's capabilities, advanced configuration options, and implementation details, please refer to the [mtmpinv package](https://github.com/econcz/mtmpinv "Tabular Matrix Problems via Pseudoinverse Estimation") and the [mclsp package](https://github.com/econcz/mclsp "Convex Least Squares Programming") (or [mtmpinvl2](https://github.com/econcz/mtmpinvl2) and [mclspl2](https://github.com/econcz/mclspl2)), on which TMPinvi is based, and to `help tmpinvi`.

To ensure cross-platform reproducibility, all CLSP implementations use a modified condition number function based on singular values, with a relative cutoff equal to `cond_tolerance * the largest singular value`.

```matlab
result = tmpinvi('ival', [], 'ibounds', [], 'preestimation', [], 'postestimation', [], ...
                 'update', false, 'l2', false, ...)          % + the options of tmpinv
```

### TMPinvi Options

`'ival'` : *numeric matrix* or `[]`, default = `[]`<br>
Prior information on known cell values, an m × p matrix with `NaN` for the missing cells. If supplied and not entirely missing, `ival` is flattened (row-major) and used to construct `b_val` and the corresponding identity-subset model matrix `M` internally. If all entries of `ival` are missing, no prior information is used and `b_val` and `M` are not passed to the backend. When `'ival'` is provided, it overrides any `'b_val'` or `'M'` options. The known values are least-squares rows, like the totals (see [Prior Cell Information](#prior-cell-information-ival)). `ival` must be a real numeric 2-D array, must not contain `Inf` and, if `'b_row'` and `'b_col'` are given, must have the dimensions (`numel(b_row)`·`i`, `numel(b_col)`·`j`).

`'ibounds'` : `[]`, a pair `[low high]`, an *(m·p) × 2* matrix, or a *function handle*, default = `[]`<br>
Dynamic cell-value bounds passed to the backend as `'bounds'`. If a single pair such as `[low high]` is provided, it is applied uniformly to all cells. Alternatively, a matrix with m·p rows (row-major) and 2 columns may be supplied to specify cell-specific bounds; `NaN` and ±`Inf` denote an unbounded side, and low = high fixes a cell. If a function handle, it is called as `ibounds(ival)` after `preestimation`, and its return value is used as the bounds. The bounds are enforced exactly by CLSP. When `'ibounds'` is not empty, it overrides any `'bounds'` option. See [Dynamic Bounds](#dynamic-bounds-ibounds).

`'preestimation'` : *function handle* or `[]`, default = `[]`<br>
A function executed prior to model estimation. If supplied, it is called as `preestimation(ival)` and may perform arbitrary preparatory steps, such as constructing dynamic bounds in a handle object. A returned matrix with the dimensions of `ival` replaces `ival`; any other return value is ignored.

`'postestimation'` : *function handle* or `[]`, default = `[]`<br>
A function executed after model estimation. For a full model, it is called as `postestimation(model)`. For reduced (block-wise) models, it is called as `postestimation(model{i}, i)` for each block index `i` (1-based; the block fits of the last sweep). The model is the fitted CLSP model (with `x`, `status`, `rho`, `residual`, `fixed`, …), before the symmetrization and the replacement of the backend. The return value is ignored.

`'update'` : *logical*, default = `false`<br>
If `true` and `ival` is supplied, missing entries (`NaN`) in `ival` are replaced by the corresponding fitted values from `result.x`. The updated matrix is returned in `result.data`. If `false`, `data` contains the fitted solution matrix `result.x`. Cells set to `'replace_value'` in `result.x` are carried into `result.data` only where `ival` is missing.

`'l2'` : *logical*, default = `false`<br>
If `true`, the toolbox-free backend `tmpinvl2` (Step 2 at α = 1, mtmpinvl2 and mclspl2) is used; `'alpha'` 1 selects it as well, the other values of `'alpha'` (and `'solver'`) use `tmpinv` (Optimization Toolbox). An `'alpha'` other than 1 with `'l2'` is an error, and `'alpha'` and `'solver'` are not passed to `tmpinvl2`. The backend must be on the path.

### TMPinv Options

The following options are passed to `tmpinv` (or `tmpinvl2`); see the mtmpinv documentation for the details.

`'S'` : *numeric matrix* with `numel(b_row)` + `numel(b_col)` rows, optional<br>
A diagonal sign slack (surplus) matrix with entries in *{0, ±1}* (a zero-padded subset of ±I; zero columns may be omitted):<br>
-   *0* enforces equality (== `b_row` or `b_col`),<br>
-  *1* enforces a lower-than-or-equal (≤) condition,<br>
- *–1* enforces a greater-than-or-equal (≥) condition.

The first `numel(b_row)` rows correspond to the row totals, and the remaining `numel(b_col)` rows to the column totals. The conditions are imposed through slacks y ≥ 0 (`slack_sign`, `true` by default when `S` is supplied): a total with S_kk = ±1 is free on its feasible side and remains a least-squares row on its infeasible side. Please note that, in the reduced model, `S` is ignored (with a warning).

`'M'` : *numeric matrix* (overridden by `'ival'`) of size *k × (m·p)*, optional<br>
A model matrix with entries in *{0, 1}*. Each row defines a linear restriction on the solution matrix stored row by row (row-major; cell (r, c) is column (r − 1)·p + c). The corresponding right-hand side values must be provided in `b_val`. This block is used to encode known cell values (least-squares rows, like the totals). Please note that, in the reduced model, `M` must consist of rows of an identity matrix (known cells; a cell may repeat).

`'b_row'` : *numeric vector*<br>
Right-hand side vector of row totals (of row groups if `i` > 1). Please note that both `b_row` and `b_col` must be provided, with at least 2 finite entries each.

`'b_col'` : *numeric vector*<br>
Right-hand side vector of column totals (of column groups if `j` > 1). A vector (also a matrix of one row or column) is accepted.

`'b_val'` : *numeric vector* of length *k*<br>
Right-hand side vector of known cell values (finite).

`'i'` : *integer*, default = *1*<br>
Number of rows in a row group: each entry of `b_row` is the sum of `i` consecutive rows, and the table has m = `numel(b_row)` · `i` rows. Not supported in the reduced model.

`'j'` : *integer*, default = *1*<br>
Number of columns in a column group: each entry of `b_col` is the sum of `j` consecutive columns, and the table has p = `numel(b_col)` · `j` columns. Not supported in the reduced model.

`'zero_diagonal'` : *logical* or `'exact'`, default = `false`<br>
If `true`, adds the soft model rows x_kk = 0 for the diagonal cells (least-squares rows, traded off against the totals in an inconsistent system). If `'exact'`, sets the bounds of the diagonal cells to (0, 0), which makes them exactly zero; their bounds in `bounds` must admit 0.

`'reduced'` : a pair of *integer*s, optional<br>
Dimensions of the reduced problem. If specified, the problem is estimated by block-coordinate sweeps over contiguous submatrices of the original table. For example, `'reduced', [6 6]` implies *5×5* data blocks (edge blocks may be smaller). Each dimension must be at least 3. See [Reduced Models](https://github.com/econcz/mtmpinv#reduced-block-wise-models).

`'sweep_limit'` : *integer*, default = *100*<br>
Maximum number of block sweeps in the reduced model (ignored in the full model). The sweeps stop when the largest change of a cell between two sweeps is below `tolerance` · max |x| (`tolerance` for a zero table); if this is not reached within `sweep_limit` sweeps, a warning is issued and the last table is returned. The number of sweeps performed is `result.sweeps`.

`'symmetric'` : *logical*, default = `false`<br>
If `true`, enforces symmetry of the estimated solution matrix as x = 0.5 · (x + x'), which requires m = p. Applies to `result.x` only (after the sweeps in the reduced model). For symmetry of `result.model`, add explicit symmetry constraints to `M` in a full-model solve instead.

`'bounds'` (overridden by `'ibounds'`) : `[]`, a pair `[low high]` or an *(m·p) × 2* matrix, default = `[]`<br>
Bounds on cell values. If a single pair `[low high]` is given, it is applied to all m·p cells. Example: `[0 Inf]`. A matrix with m·p rows (row-major) and 2 columns gives one pair per cell. `NaN` and ±`Inf` denote an unbounded side, low = high fixes a cell, and low ≤ high is required. The bounds are enforced exactly by CLSP (see [Bounds](https://github.com/econcz/mtmpinv#bounds)); in the reduced model, they are mapped to the blocks.

`'replace_value'` : *numeric*, `NaN` or `[]`, default = `NaN`<br>
Replacement value for the cells of a full or block model whose bounded first step did not converge (`model.status.step1` starting with *"not converged"*), and for the cells that violate their bounds by more than `tolerance` after the symmetrization, together with their mirror cells (so that the table stays symmetric). If `[]`, no cell is replaced. The replaced cells are marked in `result.replaced`. See [`replace_value`](https://github.com/econcz/mtmpinv#replace_value).

`'tolerance'` : *numeric*, default = `sqrt(eps)`<br>
Tolerance passed to CLSP (the bound and KKT tolerances of the bounded first step, the convergence of the refinement for `r` > 1, the bound tolerance of the second-step verification sqrt(`tolerance`)·s_u, s_u = ‖zhat‖_∞ (else ‖zhat0‖_∞)), the tolerance of the bound check of `replace_value`, and the convergence tolerance of the sweeps of the reduced model.

`'iteration_limit'` : *integer*, default = *50*<br>
Maximum number of passes of the bounded first step (after which the `lsqlin` fallback is used) and of iterations of the refinement loop (`r` > 1) in CLSP.

`'slack_sign'` : *logical* or `[]`, default = `[]`<br>
If `true`, the slacks of `S` must be ≥ 0. If `[]`, `true` if `S` is supplied, `false` otherwise. Ignored in the reduced model.

`'cond_tolerance'` : *numeric* or `[]`, default = `[]`<br>
Singular-value cutoff for the custom condition number function. If `[]`, the implementation uses an internal relative cutoff of `1e-14`.

### CLSP Options

The following options are passed to `clsp` of mclsp (of every block fit in the reduced model); see the mclsp documentation for the details.

`'r'` : *integer*, default = *1*<br>
Number of refinement iterations for the pseudoinverse-based estimator (used only with model rows `M`). For `r` > 1, the misfit of the model rows is moved into residual slacks, which changes the estimator. In the reduced model with more than one block, only `r` = 1 is supported (an input error otherwise).

`'final'` : *logical* or `[]`, default = `[]` (`true`)<br>
If `true`, Step 2 (the convex correction) is solved; if `false`, `x` is the Step 1 estimate.

`'alpha'` : *numeric* or `[]`, default = `[]` (not passed to `tmpinvl2`; `'alpha'` 1 selects it)<br>
Regularization parameter (weight) of Step 2, a single value in [0, 1]:<br>
- `α = 0`: Lasso (L1 norm), solved with `linprog`<br>
- `α = 1`: Tikhonov Regularization/Ridge (L2 norm), solved with `quadprog` (retried with the exact dual Newton method if needed)<br>
- `0 < α < 1`: Elastic Net, solved with `quadprog`; its effect depends on the units of the table (e.g. thousands instead of units; see the limitations of mclsp)<br>
If `[]`, α = 1. A vector, `NaN`, `Inf` and values outside [0, 1] raise an `mclsp:input` error (the selection of α by NRMSE was removed in pyclsp 5.0.0; use `clsp_cv_alpha(result.model)`).

`'solver'` : *char* or `[]`, default = `[]`<br>
Solver of Step 2 (*'quadprog'*, *'linprog'* for α = 0 or *'dual newton'* for α = 1), passed to `clsp`.

The options `'Z'`, `'rcond'` and `'scale'` of `clsp` are not passed by `tmpinv`; `'solver'` is not passed to `tmpinvl2`.

### Value

The struct of the backend (`tmpinv` or `tmpinvl2`) with the field `data` added:

`full` : *logical*<br>
`true` if this result comes from the full (non-reduced) model.

`model` : *struct* or *cell array* of structs<br>
A single CLSP model in the full model, or a cell array of models for each reduced block in the reduced model (row-block by row-block; the fits of the last sweep). Each model holds the CLSP results, e.g. `status`, `rho`, `residual`, `zhat`, `zhat0`, `rank`, `fixed`, the condition numbers and the goodness-of-fit statistics, and can be passed to `clsp_summary`, `clsp_corr`, `clsp_ttest` and `clsp_cv_alpha` (or the `clspl2_` functions of mclspl2 for the `tmpinvl2` backend).

`x` : *numeric matrix*<br>
Final estimated solution matrix of size *m × p* (symmetrized with `'symmetric', true`, with `'replace_value'` in the replaced cells).

`data` : *numeric matrix*<br>
Processed output matrix of size *m × p*. With `'update', true` and `'ival'`, `data` contains `ival` with missing entries replaced by fitted values from `x`. Otherwise, `data` contains the fitted solution matrix `x`.

`replaced` : *logical matrix*<br>
Matrix of size *m × p* of the cells of `x` set to `'replace_value'` in the backend (all `false` if none).

`sweeps` : *integer* or `[]`<br>
Number of block sweeps in the reduced model (`[]` in the full model), copied from the result of the backend.

A fit is usable as intended if `model.status.step1` is *'converged'* or *'bvls fallback'* and `model.status.final` does not start with *'fallback'*.

## Warnings and Troubleshooting

Invalid inputs of `tmpinvi` raise an error with the identifier `mtmpinvi:input` (the counterpart of *TMPinviInputError* in pytmpinvi and `tmpinviError` in rtmpinvi); invalid options of the backend (e.g. `'ibounds'`, `'zero_diagonal'`, the totals) raise an `mtmpinv:input` (or `mtmpinvl2:input`) error, and invalid options of CLSP (e.g. `'alpha'`) an `mclsp:input` (or `mclspl2:input`) error. A numerical step that does not reach its target issues a warning, and the result is still returned; the outcome is recorded in `model.status` (Example 4).

| Message | Cause and remedy |
|---|---|
| *mtmpinvi:input*: ival must be a 2D numeric array. / ival must be a 2D array. / ival must not contain inf. | `ival` must be a real numeric m × p matrix with `NaN` for the missing cells. |
| *mtmpinvi:input*: Dimensions of ival and the table (b_row, b_col, i, j) do not match. / Dimensions of ival and result.x do not match. | `ival` must have the dimensions (`numel(b_row)`·`i`, `numel(b_col)`·`j`). |
| *mtmpinvi:input*: preestimation must be a function handle. (likewise `postestimation`, `ibounds` given as a function) / update must be true or false. / l2 must be true or false. | A hook that is not a function handle, or an invalid flag; an error raised inside a hook is passed on unchanged. |
| *mtmpinvi:input*: tmpinvl2 solves Step 2 at alpha = 1; set l2 to false for other values of alpha. | `'l2'` together with an `'alpha'` other than 1. |
| *mtmpinvi:input*: tmpinv is not on the path; add mtmpinv (and mclsp). / tmpinvl2 is not on the path; add mtmpinvl2 (and mclspl2). | The selected backend is not on the MATLAB path (see [Installation](#installation)). |
| *mtmpinvi:input*: tmpinvi: options must be name-value pairs. | Malformed name-value arguments. |
| *mtmpinv:input* (or *mtmpinvl2:input*): i must be a positive whole number. / j must be a positive whole number. | `'i'` or `'j'` is fractional (e.g. 1.9), ≤ 0, `NaN`, infinite or non-numeric. |
| *mtmpinv:input* (or *mtmpinvl2:input*): Both b_row and b_col must be provided. / Minimum length for b_row and b_col is 2. / b_row and b_col must not contain inf or NaN. | Missing, too short or non-finite totals. |
| *mtmpinv:input* (or *mtmpinvl2:input*): b_row must be a numeric vector. (likewise `b_col`, `b_val`) | Non-numeric (e.g. `char`, `cell`) or complex data, or a matrix that is not a vector. |
| *mtmpinv:input* (or *mtmpinvl2:input*): Bounds length … does not match number of variables …. / bounds must be empty, a [low high] pair, or an (m*p) x 2 matrix of [low high] pairs. / bounds must satisfy low <= high. | Malformed `'bounds'`: one pair or one row per cell (m·p rows). |
| *mtmpinv:input* (or *mtmpinvl2:input*): zero_diagonal must be true, false or 'exact'. / zero_diagonal = 'exact' requires bounds that admit 0 on the diagonal. | Invalid `'zero_diagonal'`, or bounds of a diagonal cell that exclude 0. |
| *mtmpinv:input* (or *mtmpinvl2:input*): S must have … rows. / S must be a zero-padded subset of +-I. | `'S'` must have one row per total (`numel(b_row)` + `numel(b_col)`) and entries in {0, ±1}, at most one nonzero per row and column. |
| *mtmpinv:input* (or *mtmpinvl2:input*): Both M and b_val must be defined. / M must have exactly … columns. / b_val must not contain inf or NaN. / M and b_val must have the same number of rows: … vs …. | Inconsistent known values. |
| *mtmpinv:input* (or *mtmpinvl2:input*): reduced must be a pair of whole numbers (rows, columns), each >= 3. / Each reduced block must be at least (3, 3), i.e. 2x2 data blocks. / Grouped totals (i, j > 1) are not supported in the reduced model. / r > 1 (the residual-sign refinement) is not supported in the reduced model with more than one block; …. / M must consist of rows of the identity matrix in the reduced model. / sweep_limit must be a positive whole number. | Unsupported reduced-model inputs; `'sweep_limit'` is checked in the reduced model only. |
| *mtmpinv:input* (or *mtmpinvl2:input*): symmetric = true requires a square matrix (m == p). / symmetric must be true or false. | `'symmetric'` for a non-square table, or a non-logical flag. |
| *mtmpinv:input* (or *mtmpinvl2:input*): replace_value must be empty, NaN or a number. | An invalid `'replace_value'`. |
| *mtmpinv:input* (or *mtmpinvl2:input*): tmpinv: options must be name-value pairs. / tmpinv: unknown option '…'. | Malformed name-value arguments (the prefix is *tmpinv* in both packages). |
| *mclsp:input*: alpha must be a single value in [0, 1] …. / tolerance must be a finite positive number. | An invalid `'alpha'` or `'tolerance'`, also in the reduced model. |
| Warning (`mtmpinv:warn` or `mtmpinvl2:warn`): User-provided S is ignored in the reduced model. | `'S'` together with `'reduced'`. |
| Warning (`mtmpinv:warn` or `mtmpinvl2:warn`): Reduced model: the block sweeps did not converge in … sweeps (…); increase sweep_limit. | The last table is returned; it may not reproduce the totals. Increase `'sweep_limit'` or use larger blocks. |
| Warning (`mclsp:warn` or `mclspl2:warn`): Bounded least-squares active set did not converge (…); using lsqlin BVLS | The result is a verified bounded least-squares solution (`status.step1` = *'bvls fallback'*); usually nothing to do. |
| Warning (`mclsp:warn` or `mclspl2:warn`): Bounded least-squares active set did not converge (…); the last feasible estimate is kept | Not a verified least-squares solution: the cells of this (block) model are set to `'replace_value'`. Try a larger `'iteration_limit'`. |
| Warning (`mclsp:warn` or `mclspl2:warn`): Step 2 failed (…); falling back to zhat | The Step 1 estimate (a bounded least-squares solution) is returned; try another solver (`'solver'`, *'dual newton'* at α = 1, or *'quadprog'*). |

## Limitations

TMPinvi inherits the limitations of mtmpinv and mclsp (or mtmpinvl2 and mclspl2):

- **Soft totals and known values.** The totals, the known values and the rows of `'zero_diagonal', true` are least-squares rows: in an inconsistent system, they are traded off against each other and are not met exactly (Examples 1, 3 and 4). Exact restrictions are available only as `bounds` (non-negativity, upper limits, fixed cells, `'zero_diagonal', 'exact'`); `S` with signed slacks makes a total an inequality only on its feasible side.
- **Reduced model.** The sweeps of a reduced model converge toward a least-squares fit of the full problem, but not necessarily the minimum-norm (Step 2) solution of the full model, so that the estimate differs from the full-model estimate when the least-squares solution is not unique (Example 6). The convergence is linear and can be slow (several dozen sweeps of one CLSP fit per block); a sweep limit reached issues a warning. `M` (i.e. the known cells of `ival`) must select cells, `r` > 1 (with more than one block), `S` and grouped totals are not supported, and `result.model` holds the block fits of the last sweep only.
- **Symmetrization after the fit.** `'symmetric', true` averages the estimate with its transpose after the fit: asymmetric bounds can then be violated (the cells are set to `replace_value`, Example 5), and known cells are preserved only if their mirror cells are known with the same values.
- **Step 2 needs active bounds.** Without bounds (and signed slacks), Step 2 returns the Step 1 estimate for every α.
- **Heuristic diagnostics.** The t-tests, the sensitivity bands and the correlogram of mclsp are heuristic diagnostics without statistical coverage (see the mclsp documentation).
- **Hooks are not sandboxed.** `preestimation`, a function handle `ibounds` and `postestimation` run arbitrary user code, e.g. changes of handle objects.
- **Dense matrices.** All matrices are dense, and the number of unknowns is m·p: the canonical matrix of a full model has (m + p + k) × m·p entries, and mclsp computes its SVD and stores a (m·p) × (m·p) projector `Z`. A 40 × 40 table has 1600 unknowns in the full model (Example 5 of the mtmpinv README); much larger tables require the reduced model or another method (in rtmpinv's stress test, the full model exceeded 1 GB of memory from a 64 × 64 table on, while the reduced model completed 128 × 128 in about 200 MB).

## MATLAB-Specific Differences

mtmpinvi 1.0.0 follows pytmpinvi 5.0.0 in its algorithm, defaults, results, statuses and errors. The differences are those of [mtmpinv](https://github.com/econcz/mtmpinv#matlab-specific-differences) (or [mtmpinvl2](https://github.com/econcz/mtmpinvl2#matlab-specific-differences)) and the following:

- **Backends.** `'l2'` (or `'alpha'` 1) selects the toolbox-free backend `tmpinvl2`, which replaces the separate L2 command of Stata (`tmpinvi ..., l2`); the other values of `'alpha'` use `tmpinv` (Optimization Toolbox).
- **Hooks.** MATLAB arrays are values: as in rtmpinvi, a matrix with the dimensions of `ival` returned by `preestimation` replaces `ival`, and dynamic bounds are computed by a function handle `ibounds(ival)` (or stored by `preestimation` in a handle object, Example 3); anonymous functions cannot assign variables, so hooks that collect results use a local function and a handle object such as a `containers.Map` (Examples 1, 4 and 6).
- **Indexing.** The block index passed to `postestimation` is 1-based (as in rtmpinvi); `result.model` is a cell array in the reduced model, and there is no `summary` method of the result.
- **Errors.** Errors have the identifier `mtmpinvi:input` (pytmpinvi: `TMPinviInputError`, rtmpinvi: `tmpinviError`), `mtmpinv:input`/`mtmpinvl2:input` or `mclsp:input`/`mclspl2:input`, with the messages of pytmpinvi.

`tests/test_mtmpinvi.m` (23 tests) checks prior information, `'update'`, static and function-valued bounds, the hooks, both backends and the errors (mclsp, mtmpinv, mclspl2 and mtmpinvl2 are found as sibling folders). On 40 random tables (full and reduced models, 50% missing prior cells; 20 at α = 0 and 20 at α = 1), mtmpinvi (MATLAB R2026b) and pytmpinvi 5.0.0 gave the same sweeps and the same x and `data` within 2.2·10⁻¹³ (for α = 0, the same table or an alternative Lasso table with the same objective and fit, 2 tables); with `'l2'`, the 20 tables at α = 1 agreed within 1.5·10⁻¹³. In GNU Octave 11.3 (without the toolbox), all 23 tests pass and the 20 tables at α = 1 agree within 9.7·10⁻¹⁴ with either backend.

```matlab
addpath('path/to/mtmpinvi/tests'); test_mtmpinvi
```

## What's New in 1.0.0

Version 1.0.0 is the first release: the MATLAB implementation of pytmpinvi 5.0.0 and rtmpinvi 3.0.0 on mtmpinv 1.0.0 (Optimization Toolbox) or, with `'l2'`, mtmpinvl2 1.0.0, after Stata's tmpinvi 2.0.0; the full list is in [CHANGELOG.md](CHANGELOG.md).

- `tmpinvi`: a wrapper of `tmpinv` or `tmpinvl2` with prior cell values (`'ival'`), dynamic bounds (`'ibounds'`, a matrix or a function handle), pre- and post-estimation hooks and the update of the prior table with the estimates (`'update'`, `data`).
- `'l2'`: the toolbox-free backend at α = 1 (also selected by `'alpha'` 1).
- Errors with the identifier `mtmpinvi:input` and the messages of pytmpinvi.
- Test suite `tests/test_mtmpinvi.m` (23 tests).

## Citing

If you use TMPinvi in your work, please cite the method:

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used:

mtmpinvi, version 1.0.0: Interactive Tabular Matrix Problems via Pseudoinverse Estimation [MATLAB package]. [https://github.com/econcz/mtmpinvi](https://github.com/econcz/mtmpinvi)

```bibtex
@article{bolotov2025clsp,
  author  = {Bolotov, I.},
  title   = {{CLSP}: Linear Algebra Foundations of a Modular Two-Step Convex
             Optimization-Based Estimator for Ill-Posed Problems},
  journal = {Mathematics},
  year    = {2025},
  volume  = {13},
  number  = {21},
  pages   = {3476},
  doi     = {10.3390/math13213476}
}

@manual{mtmpinvi,
  title   = {{mtmpinvi}: Interactive Tabular Matrix Problems via Pseudoinverse
             Estimation},
  note    = {MATLAB package version 1.0.0},
  url     = {https://github.com/econcz/mtmpinvi}
}
```

## Acknowledgements

The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

## Bibliography
Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

## License
MIT License — see the [LICENSE](LICENSE) file.
