function result = tmpinvi(varargin)
%TMPINVI Interactive Tabular Matrix Problems via Pseudoinverse Estimation.
%     result = tmpinvi('ival', [], 'ibounds', [], 'preestimation', [], 'postestimation', [], ...
%                      'update', false, 'l2', false, ...)          % + the options of tmpinv
%
%   TMPinvi Options:
%
%     'ival' : numeric matrix or [], default = []
%       Prior information on known cell values, an m x p matrix with NaN for
%       the missing cells. If supplied and not entirely missing, ival is
%       flattened (row-major) and used to construct b_val and the
%       corresponding identity-subset model matrix M internally. If all
%       entries of ival are missing, no prior information is used and b_val
%       and M are not passed to the backend. When 'ival' is provided, it
%       overrides any 'b_val' or 'M' options. The known values are
%       least-squares rows, like the totals (see Prior Cell Information).
%       ival must be a real numeric 2-D array, must not contain Inf and, if
%       'b_row' and 'b_col' are given, must have the dimensions
%       (numel(b_row)*i, numel(b_col)*j).
%
%     'ibounds' : [], a pair [low high], an (m*p) x 2 matrix, or a function
%       handle, default = []
%       Dynamic cell-value bounds passed to the backend as 'bounds'. If a
%       single pair such as [low high] is provided, it is applied uniformly
%       to all cells. Alternatively, a matrix with m*p rows (row-major) and
%       2 columns may be supplied to specify cell-specific bounds; NaN and
%       +-Inf denote an unbounded side, and low = high fixes a cell. If a
%       function handle, it is called as ibounds(ival) after preestimation,
%       and its return value is used as the bounds. The bounds are enforced
%       exactly by CLSP. When 'ibounds' is not empty, it overrides any
%       'bounds' option. See Dynamic Bounds.
%
%     'preestimation' : function handle or [], default = []
%       A function executed prior to model estimation. If supplied, it is
%       called as preestimation(ival) and may perform arbitrary preparatory
%       steps, such as constructing dynamic bounds in a handle object. A
%       returned matrix with the dimensions of ival replaces ival; any other
%       return value is ignored.
%
%     'postestimation' : function handle or [], default = []
%       A function executed after model estimation. For a full model, it is
%       called as postestimation(model). For reduced (block-wise) models, it
%       is called as postestimation(model{i}, i) for each block index i
%       (1-based; the block fits of the last sweep). The model is the fitted
%       CLSP model (with x, status, rho, residual, fixed, ...), before the
%       symmetrization and the replacement of the backend. The return value
%       is ignored.
%
%     'update' : logical, default = false
%       If true and ival is supplied, missing entries (NaN) in ival are
%       replaced by the corresponding fitted values from result.x. The
%       updated matrix is returned in result.data. If false, data contains
%       the fitted solution matrix result.x. Cells set to 'replace_value' in
%       result.x are carried into result.data only where ival is missing.
%
%     'l2' : logical, default = false
%       If true, the toolbox-free backend tmpinvl2 (Step 2 at alpha = 1,
%       mtmpinvl2 and mclspl2) is used; 'alpha' 1 selects it as well, the
%       other values of 'alpha' (and 'solver') use tmpinv (Optimization
%       Toolbox). An 'alpha' other than 1 with 'l2' is an error, and 'alpha'
%       and 'solver' are not passed to tmpinvl2. The backend must be on the
%       path.
%
%   TMPinv Options:
%
%   The following options are passed to tmpinv (or tmpinvl2); see the
%   mtmpinv documentation for the details.
%
%     'S' : numeric matrix with numel(b_row) + numel(b_col) rows, optional
%       A diagonal sign slack (surplus) matrix with entries in {0, +-1} (a
%       zero-padded subset of +-I; zero columns may be omitted):
%       - 0 enforces equality (== b_row or b_col),
%       - 1 enforces a lower-than-or-equal (<=) condition,
%       - -1 enforces a greater-than-or-equal (>=) condition.
%
%   The first numel(b_row) rows correspond to the row totals, and the
%   remaining numel(b_col) rows to the column totals. The conditions are
%   imposed through slacks y >= 0 (slack_sign, true by default when S is
%   supplied): a total with S_kk = +-1 is free on its feasible side and
%   remains a least-squares row on its infeasible side. Please note that, in
%   the reduced model, S is ignored (with a warning).
%
%     'M' : numeric matrix (overridden by 'ival') of size k x (m*p),
%       optional
%       A model matrix with entries in {0, 1}. Each row defines a linear
%       restriction on the solution matrix stored row by row (row-major;
%       cell (r, c) is column (r - 1)*p + c). The corresponding right-hand
%       side values must be provided in b_val. This block is used to encode
%       known cell values (least-squares rows, like the totals). Please note
%       that, in the reduced model, M must consist of rows of an identity
%       matrix (known cells; a cell may repeat).
%
%     'b_row' : numeric vector
%       Right-hand side vector of row totals (of row groups if i > 1).
%       Please note that both b_row and b_col must be provided, with at
%       least 2 finite entries each.
%
%     'b_col' : numeric vector
%       Right-hand side vector of column totals (of column groups if j > 1).
%       A vector (also a matrix of one row or column) is accepted.
%
%     'b_val' : numeric vector of length k
%       Right-hand side vector of known cell values (finite).
%
%     'i' : integer, default = 1
%       Number of rows in a row group: each entry of b_row is the sum of i
%       consecutive rows, and the table has m = numel(b_row) * i rows. Not
%       supported in the reduced model.
%
%     'j' : integer, default = 1
%       Number of columns in a column group: each entry of b_col is the sum
%       of j consecutive columns, and the table has p = numel(b_col) * j
%       columns. Not supported in the reduced model.
%
%     'zero_diagonal' : logical or 'exact', default = false
%       If true, adds the soft model rows x_kk = 0 for the diagonal cells
%       (least-squares rows, traded off against the totals in an
%       inconsistent system). If 'exact', sets the bounds of the diagonal
%       cells to (0, 0), which makes them exactly zero; their bounds in
%       bounds must admit 0.
%
%     'reduced' : a pair of *integer*s, optional
%       Dimensions of the reduced problem. If specified, the problem is
%       estimated by block-coordinate sweeps over contiguous submatrices of
%       the original table. For example, 'reduced', [6 6] implies 5x5 data
%       blocks (edge blocks may be smaller). Each dimension must be at least
%       3. See Reduced Models
%       (https://github.com/econcz/mtmpinv#reduced-block-wise-models).
%
%     'sweep_limit' : integer, default = 100
%       Maximum number of block sweeps in the reduced model (ignored in the
%       full model). The sweeps stop when the largest change of a cell
%       between two sweeps is below tolerance * max |x| (tolerance for a
%       zero table); if this is not reached within sweep_limit sweeps, a warning is issued and the
%       last table is returned. The number of sweeps performed is
%       result.sweeps.
%
%     'symmetric' : logical, default = false
%       If true, enforces symmetry of the estimated solution matrix as x =
%       0.5 * (x + x'), which requires m = p. Applies to result.x only
%       (after the sweeps in the reduced model). For symmetry of
%       result.model, add explicit symmetry constraints to M in a full-model
%       solve instead.
%
%     'bounds' (overridden by 'ibounds') : [], a pair [low high] or an (m*p)
%       x 2 matrix, default = []
%       Bounds on cell values. If a single pair [low high] is given, it is
%       applied to all m*p cells. Example: [0 Inf]. A matrix with m*p rows
%       (row-major) and 2 columns gives one pair per cell. NaN and +-Inf
%       denote an unbounded side, low = high fixes a cell, and low <= high
%       is required. The bounds are enforced exactly by CLSP (see Bounds
%       (https://github.com/econcz/mtmpinv#bounds)); in the reduced model,
%       they are mapped to the blocks.
%
%     'replace_value' : numeric, NaN or [], default = NaN
%       Replacement value for the cells of a full or block model whose
%       bounded first step did not converge (model.status.step1 starting
%       with "not converged"), and for the cells that violate their bounds
%       by more than tolerance after the symmetrization, together with their
%       mirror cells (so that the table stays symmetric). If [], no cell is
%       replaced. The replaced cells are marked in result.replaced. See
%       replace_value (https://github.com/econcz/mtmpinv#replace_value).
%
%     'tolerance' : numeric, default = sqrt(eps)
%       Tolerance passed to CLSP (the bound and KKT tolerances of the
%       bounded first step, the convergence of the refinement for r > 1, the
%       bound tolerance of the second-step verification sqrt(tolerance)*s_u,
%       s_u = ||zhat||_Inf (else ||zhat0||_Inf)), the tolerance of the bound
%       check of replace_value, and the convergence tolerance of the sweeps
%       of the reduced model.
%
%     'iteration_limit' : integer, default = 50
%       Maximum number of passes of the bounded first step (after which the
%       lsqlin fallback is used) and of iterations of the refinement loop (r
%       > 1) in CLSP.
%
%     'slack_sign' : logical or [], default = []
%       If true, the slacks of S must be >= 0. If [], true if S is supplied,
%       false otherwise. Ignored in the reduced model.
%
%     'cond_tolerance' : numeric or [], default = []
%       Singular-value cutoff for the custom condition number function. If
%       [], the implementation uses an internal relative cutoff of 1e-14.
%
%   CLSP Options:
%
%   The following options are passed to clsp of mclsp (of every block fit in
%   the reduced model); see the mclsp documentation for the details.
%
%     'r' : integer, default = 1
%       Number of refinement iterations for the pseudoinverse-based
%       estimator (used only with model rows M). For r > 1, the misfit of
%       the model rows is moved into residual slacks, which changes the
%       estimator.
%
%     'final' : logical or [], default = [] (true)
%       If true, Step 2 (the convex correction) is solved; if false, x is
%       the Step 1 estimate.
%
%     'alpha' : numeric or [], default = [] (not passed to tmpinvl2; 'alpha'
%       1 selects it)
%       Regularization parameter (weight) of Step 2, a single value in [0,
%       1]:
%       - alpha = 0: Lasso (L1 norm), solved with linprog
%       - alpha = 1: Tikhonov Regularization/Ridge (L2 norm), solved with
%         quadprog (retried with the exact dual Newton method if needed)
%       - 0 < alpha < 1: Elastic Net, solved with quadprog; its effect
%         depends on the units of the table (e.g. thousands instead of
%         units; see the limitations of mclsp)
%       If [], alpha = 1. A vector, NaN, Inf and values outside [0, 1] raise
%       an mclsp:input error (the selection of alpha by NRMSE was removed in
%       pyclsp 5.0.0; use clsp_cv_alpha(result.model)).
%
%     'solver' : char or [], default = []
%       Solver of Step 2 ('quadprog', 'linprog' for alpha = 0 or 'dual
%       newton' for alpha = 1), passed to clsp.
%
%   The options 'Z', 'rcond' and 'scale' of clsp are not passed by tmpinv;
%   'solver' is not passed to tmpinvl2.
%
%   Value:
%
%   The struct of the backend (tmpinv or tmpinvl2) with the field data
%   added:
%
%     full : logical
%       true if this result comes from the full (non-reduced) model.
%
%     model : struct or cell array of structs
%       A single CLSP model in the full model, or a cell array of models for
%       each reduced block in the reduced model (row-block by row-block; the
%       fits of the last sweep). Each model holds the CLSP results, e.g.
%       status, rho, residual, zhat, zhat0, rank, fixed, the condition
%       numbers and the goodness-of-fit statistics, and can be passed to
%       clsp_summary, clsp_corr, clsp_ttest and clsp_cv_alpha (or the
%       clspl2_ functions of mclspl2 for the tmpinvl2 backend).
%
%     x : numeric matrix
%       Final estimated solution matrix of size m x p (symmetrized with
%       'symmetric', true, with 'replace_value' in the replaced cells).
%
%     data : numeric matrix
%       Processed output matrix of size m x p. With 'update', true and
%       'ival', data contains ival with missing entries replaced by fitted
%       values from x. Otherwise, data contains the fitted solution matrix
%       x.
%
%     replaced : logical matrix
%       Matrix of size m x p of the cells of x set to 'replace_value' in the
%       backend (all false if none).
%
%     sweeps : integer or []
%       Number of block sweeps in the reduced model ([] in the full model),
%       copied from the result of the backend.
%
%   A fit is usable as intended if model.status.step1 is 'converged' or
%   'bvls fallback' and model.status.final does not start with 'fallback'.
%
%   Example:
%     ival = [NaN 2 NaN; 1 NaN NaN; NaN NaN 3];
%     r = tmpinvi('ival', ival, 'b_row', [6 5 6], 'b_col', [3 6 8], ...
%                 'ibounds', [0 Inf], 'update', true);
%     r.data
%
%   See also TMPINV, TMPINVL2, CLSP, CLSPL2.
own = {'ival', 'ibounds', 'preestimation', 'postestimation', 'update', 'l2'};
o = struct('ival', [], 'ibounds', [], 'preestimation', [], ...
           'postestimation', [], 'update', false, 'l2', false);
pass = {};
if mod(numel(varargin), 2) ~= 0
    error('mtmpinvi:input', 'tmpinvi: options must be name-value pairs.');
end
for k = 1:2:numel(varargin)
    hit = find(strcmp(own, varargin{k}), 1);
    if isempty(hit)
        pass = [pass, varargin(k:k + 1)];              %#ok<AGROW>
    else
        o.(own{hit}) = varargin{k + 1};
    end
end
for f = {'update', 'l2'}
    v = o.(f{1});
    if ~(isscalar(v) && (islogical(v) || (isnumeric(v) && isreal(v) && ...
            (v == 0 || v == 1))))
        error('mtmpinvi:input', '%s must be true or false.', f{1});
    end
end
% the backend: tmpinvl2 (toolbox-free, alpha = 1) with 'l2' or 'alpha' 1,
% else tmpinv (Optimization Toolbox)
alpha = get_(pass, 'alpha');
if logical(o.l2) && ~isempty(alpha) && ~isequal(alpha, 1)
    error('mtmpinvi:input', ['tmpinvl2 solves Step 2 at alpha = 1; set ' ...
          'l2 to false for other values of alpha.']);
end
use_l2 = logical(o.l2) || isequal(alpha, 1);
if use_l2
    pass = drop_(pass, {'alpha', 'solver'});
    backend = 'tmpinvl2'; folder = 'mtmpinvl2 (and mclspl2)';
else
    backend = 'tmpinv'; folder = 'mtmpinv (and mclsp)';
end
if exist(backend, 'file') ~= 2
    error('mtmpinvi:input', '%s is not on the path; add %s.', backend, folder);
end
backend = str2func(backend);
ival = o.ival;
if ~isempty(ival)
    if ~(isnumeric(ival) && isreal(ival))
        error('mtmpinvi:input', 'ival must be a 2D numeric array.');
    end
    if ndims(ival) ~= 2
        error('mtmpinvi:input', 'ival must be a 2D array.');
    end
    ival = double(ival);
    if any(isinf(ival(:)))
        error('mtmpinvi:input', 'ival must not contain inf.');
    end
    b_row = get_(pass, 'b_row'); b_col = get_(pass, 'b_col');
    if ~isempty(b_row) && ~isempty(b_col)
        ii = get_(pass, 'i'); jj = get_(pass, 'j');
        if isempty(ii), ii = 1; end
        if isempty(jj), jj = 1; end
        if ~isequal(size(ival), [numel(b_row) * ii, numel(b_col) * jj])
            error('mtmpinvi:input', ['Dimensions of ival and the table ' ...
                  '(b_row, b_col, i, j) do not match.']);
        end
    end
    pass = drop_(pass, {'b_val', 'M'});
end
if ~isempty(o.ibounds), pass = drop_(pass, {'bounds'}); end
for h = {'preestimation', 'postestimation'}
    if ~isempty(o.(h{1})) && ~isa(o.(h{1}), 'function_handle')
        error('mtmpinvi:input', '%s must be a function handle.', h{1});
    end
end
% run preestimation function
if ~isempty(o.preestimation)
    if nargout(o.preestimation) ~= 0
        out = o.preestimation(ival);
        if isnumeric(out) && isequal(size(out), size(ival)) && ~isempty(ival)
            ival = double(out);                        % the new ival
        end
    else
        o.preestimation(ival);
    end
end
% construct prior-information block
if ~isempty(ival) && ~all(isnan(ival(:)))
    b_raw = reshape(ival.', [], 1);                    % row-major
    cells = find(~isnan(b_raw));
    M = zeros(numel(cells), numel(b_raw));
    M(sub2ind(size(M), (1:numel(cells)).', cells)) = 1;
    pass = [pass, {'b_val', b_raw(cells), 'M', M}];
end
% construct dynamic bounds
ib = o.ibounds;
if isa(ib, 'function_handle'), ib = ib(ival); end
if ~isempty(ib), pass = [pass, {'bounds', ib}]; end
% perform estimation
result = backend(pass{:});
% run postestimation function
if ~isempty(o.postestimation)
    if result.full
        o.postestimation(result.model);
    else
        for q = 1:numel(result.model)
            o.postestimation(result.model{q}, q);
        end
    end
end
% generate, update, or replace data from result.x
if o.update && ~isempty(ival)
    if ~isequal(size(ival), size(result.x))
        error('mtmpinvi:input', ...
              'Dimensions of ival and result.x do not match.');
    end
    data = ival;
    data(isnan(data)) = result.x(isnan(data));
else
    data = result.x;
end
result.data = data;
end

function v = get_(args, name)
v = [];
for k = 1:2:numel(args)
    if strcmp(args{k}, name), v = args{k + 1}; end
end
end

function args = drop_(args, names)
keep = true(1, numel(args));
for k = 1:2:numel(args)
    if any(strcmp(args{k}, names)), keep(k:k + 1) = false; end
end
args = args(keep);
end
