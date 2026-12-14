function result = tmpinvi(varargin)
%TMPINVI Interactive Tabular Matrix Problems via Pseudoinverse Estimation.
%   RESULT = TMPINVI('Name', Value, ...) estimates a table with known row
%   and column totals like TMPINV and adds options for interactive and
%   repeated use: the prior cell information as a matrix with NaN for the
%   missing cells (ival), dynamic bounds (ibounds), hooks before and after
%   the fit and the input matrix with its missing cells filled (update).
%
%   Syntax:
%
%     result = tmpinvi('ival', [], 'ibounds', [], 'preestimation', [], ...
%                      'postestimation', [], 'update', false, ...
%                      'l2', false, ...)       % + the options of tmpinv
%
%   Methods:
%
%   The table is estimated by tmpinv (or tmpinvl2) as an allocation
%   problem, AP (TM), of CLSP (see TMPINV). The known cells of ival become
%   model rows: least-squares rows, like the totals, which are met exactly
%   only if they are consistent with the totals and the bounds; ibounds
%   are enforced exactly.
%
%   Remarks:
%
%   - result.x is the fitted table: every cell comes from the fit, the
%     observed cells included. result.data (with 'update', true) is ival
%     with only its missing cells filled from result.x, so that the
%     observed cells keep their observed values.
%   - A completed table that recovers a simulated truth does not show that
%     the totals, the known cells and the bounds identify the table: the
%     estimator selects one of the tables they admit.
%
%   TMPinvi Options:
%
%     'ival' : numeric or logical matrix or [], default = []
%       Prior information on known cell values, an m x p matrix with NaN
%       for the missing cells. If supplied and not entirely missing, ival
%       is flattened (row-major) and used to construct b_val and the
%       corresponding identity-subset model matrix M internally. If all
%       entries of ival are missing, no prior information is used and b_val
%       and M are not passed to the backend. When 'ival' is provided, it
%       overrides any 'b_val' or 'M' options. The known values are
%       least-squares rows, like the totals (see Prior Cell Information).
%       ival must be a real numeric or logical 2-D array without Inf. If
%       'b_row' and 'b_col' are given, it must have the dimensions
%       (numel(b_row)*i, numel(b_col)*j).
%
%     'ibounds' : [], a pair [low high], an (m*p) x 2 matrix or a function
%       handle, default = []
%       Dynamic cell-value bounds passed to the backend as 'bounds'. A
%       single pair such as [low high] applies to all cells; a matrix with
%       m*p rows (row-major) and 2 columns gives cell-specific bounds. NaN
%       and +-Inf denote an unbounded side and low = high fixes a cell. A
%       function handle is called as ibounds(ival) after preestimation, and
%       its return value is used as the bounds. The bounds are enforced
%       exactly by CLSP. When 'ibounds' is not empty, it overrides any
%       'bounds' option. See Dynamic Bounds.
%
%     'preestimation' : function handle or [], default = []
%       A function executed before the estimation. If supplied, it is
%       called as preestimation(ival) and may perform arbitrary preparatory
%       steps, such as constructing dynamic bounds in a handle object. A
%       returned matrix with the dimensions of ival is validated as a new
%       prior before ibounds is called. Other sizes are ignored.
%
%     'postestimation' : function handle or [], default = []
%       A function executed after the estimation. For a full model, it is
%       called as postestimation(model). For a reduced (block-wise) model,
%       it is called as postestimation(model{i}, i) for each block index i
%       (1-based; the block fits of the last sweep). The model is the
%       fitted CLSP model (with x, status, rho, residual, fixed, ...),
%       before the symmetrization and the replacement of the backend. The
%       return value is ignored.
%
%     'update' : logical, default = false
%       If true and ival is supplied, the missing entries (NaN) of ival are
%       replaced by the corresponding fitted values of result.x, and the
%       updated matrix is returned in result.data. If false, result.data is
%       the fitted table result.x. Cells set to 'replace_value' in result.x
%       are carried into result.data only where ival is missing.
%
%     'l2' : logical, default = true in Octave without tmpinv, false otherwise
%       If true, the toolbox-free backend tmpinvl2 (Step 2 at alpha = 1,
%       mtmpinvl2 and mclspl2) is used; 'alpha' 1 selects it as well, and
%       the other values of 'alpha' (and 'solver') use tmpinv (Optimization
%       Toolbox). An 'alpha' other than 1 with 'l2' is an error, and
%       'alpha' and 'solver' are not passed to tmpinvl2. The backend must
%       be on the path. The Octave package needs only mtmpinvl2 and its
%       dependency mclspl2; it supports alpha = 1 (Ridge).
%
%   TMPinv Options:
%
%   The following options are passed to tmpinv (or tmpinvl2); see the
%   mtmpinv documentation for the details.
%
%     'S' : numeric matrix with numel(b_row) + numel(b_col) rows, optional
%       A diagonal sign slack (surplus) matrix with entries in {0, +-1} (a
%       zero-padded subset of +-I; zero columns may be omitted):
%       - 0 enforces equality (== b_row or b_col);
%       - 1 enforces a less-than-or-equal (<=) condition;
%       - -1 enforces a greater-than-or-equal (>=) condition.
%       The first numel(b_row) rows correspond to the row totals and the
%       remaining numel(b_col) rows to the column totals. The conditions
%       are imposed through slacks y >= 0 (slack_sign, true by default when
%       S is supplied): a total with S_kk = +-1 is free on its feasible side
%       and remains a least-squares row on its infeasible side. In the
%       reduced model, S is ignored (with a warning).
%
%     'M' : numeric matrix of size k x (m*p), optional (overridden by
%       'ival')
%       A real model matrix, usually with entries in {0, 1}. Each row
%       defines a restriction on the table, stored row by row (cell (r, c)
%       is column (r - 1)*p + c). The corresponding right-hand side values
%       must be provided in b_val. This block encodes known cell values
%       (least-squares rows, like the totals). In the reduced model, M must
%       consist of rows of an identity matrix (known cells; a cell may
%       repeat).
%
%     'b_row' : numeric vector
%       Right-hand side of the row totals (of the row groups if i > 1).
%       Both b_row and b_col must be provided, with at least 2 finite
%       entries each.
%
%     'b_col' : numeric vector
%       Right-hand side of the column totals (of the column groups if
%       j > 1). A vector (also a matrix of one row or column) is accepted.
%
%     'b_val' : numeric vector of length k
%       Right-hand side of the known cell values (finite).
%
%     'i' : integer, default = 1
%       Number of rows in a row group: each entry of b_row is the sum of i
%       consecutive rows, and the table has m = numel(b_row)*i rows. Not
%       supported in the reduced model.
%
%     'j' : integer, default = 1
%       Number of columns in a column group: each entry of b_col is the sum
%       of j consecutive columns, and the table has p = numel(b_col)*j
%       columns. Not supported in the reduced model.
%
%     'zero_diagonal' : logical or 'exact', default = false
%       If true, adds the soft model rows x_kk = 0 for the diagonal cells
%       (least-squares rows, traded off against the totals in an
%       inconsistent system). If 'exact', sets the bounds of the diagonal
%       cells to (0, 0), which makes them exactly zero; their bounds in
%       bounds must admit 0.
%
%     'reduced' : a pair of integers, optional
%       Dimensions of the reduced problem. If specified, the table is
%       estimated by block-coordinate sweeps over contiguous submatrices of
%       the original table. For example, 'reduced', [6 6] implies 5 x 5
%       data blocks (edge blocks may be smaller). Each dimension must be at
%       least 3. See Reduced Models
%       (https://github.com/econcz/mtmpinv#reduced-block-wise-models).
%
%     'sweep_limit' : integer, default = 100
%       Maximum number of block sweeps in the reduced model (ignored in the
%       full model). Every cell must settle within tolerance of its own
%       scale plus a rounding floor. A slow steady contraction by q weights
%       the change by max(1, q/(1-q)); the backend can extrapolate within
%       the bounds. At the limit it warns and returns the last table.
%
%     'symmetric' : logical, default = false
%       If true, symmetrizes the estimated table as x = 0.5*(x + x'), which
%       requires m = p. Applies to result.x only (after the sweeps in the
%       reduced model). For symmetry of result.model, add explicit symmetry
%       constraints to M in a full-model solve instead.
%
%     'bounds' : [], a pair [low high] or an (m*p) x 2 matrix, default = []
%       (overridden by 'ibounds')
%       Bounds on the cell values. A single pair [low high] applies to all
%       m*p cells, e.g. [0 Inf]. A matrix with m*p rows (row-major) and 2
%       columns gives one pair per cell. NaN and +-Inf denote an unbounded
%       side and low = high fixes a cell; low <= high is required. The
%       bounds are enforced exactly by CLSP (see Bounds,
%       https://github.com/econcz/mtmpinv#bounds); in the reduced model,
%       they are mapped to the blocks.
%
%     'replace_value' : numeric, NaN or [], default = NaN
%       Replacement value for the cells of a full or block model whose
%       bounded Step 1 did not converge (model.status.step1 starting with
%       'not converged') and for the cells that violate their bounds by
%       more than tolerance after the symmetrization, together with their
%       mirror cells (so that the table stays symmetric). If [], no cell is
%       replaced. The replaced cells are marked in result.replaced. See
%       replace_value (https://github.com/econcz/mtmpinv#replace_value).
%
%     'tolerance' : numeric, default = sqrt(eps)
%       Relative tolerance for the componentwise checks of CLSP, the
%       refinement for r > 1 and the cellwise sweep test. Step 2 checks
%       rows and bounds in their own units and the solution-space error
%       against tol_v. The bound check after symmetrization uses tolerance
%       as an absolute allowance. [] selects the default.
%
%     'iteration_limit' : integer, default = 50
%       Limit for Step 1 active-set passes before a fallback and for the
%       refinement loop (r > 1). The L2 backend needs no external solver.
%
%     'slack_sign' : logical or [], default = []
%       If true, the slacks of S must be >= 0. If [], true if S is
%       supplied, false otherwise. Ignored in the reduced model.
%
%     'cond_tolerance' : numeric or [], default = []
%       Relative singular-value cutoff of the condition numbers. If [], the
%       internal cutoff of 1e-14 is used.
%
%   CLSP Options:
%
%   The following options are passed to clsp of mclsp (of every block fit
%   in the reduced model); see the mclsp documentation for the details.
%
%     'r' : integer, default = 1
%       Number of refinement iterations of Step 1 (used only with model rows
%       M). For r > 1, the misfit of the model rows is moved into residual
%       slacks, which changes the estimator. In the reduced model with more
%       than one block, only r = 1 is supported (an error otherwise).
%
%     'final' : logical or [], default = [] (true)
%       If true, Step 2 (the convex correction) is solved; if false, x is
%       the Step 1 estimate.
%
%     'alpha' : numeric or [], default = [] (not passed to tmpinvl2;
%       'alpha' 1 selects it)
%       Weight of the Step 2 objective, a single value in [0, 1]:
%       - alpha = 0: Lasso (L1 norm), solved by linprog;
%       - alpha = 1: Tikhonov regularization or Ridge (L2 norm), solved by
%         quadprog (retried with the exact dual Newton method if needed);
%       - 0 < alpha < 1: Elastic Net, solved by quadprog; its effect
%         depends on the units of the table (e.g. thousands instead of
%         units; see the limitations of mclsp).
%       If [], alpha = 1. A vector, NaN, Inf and values outside [0, 1]
%       raise an mclsp:input error (the selection of alpha by NRMSE was
%       removed in pyclsp 5.0.0; use clsp_cv_alpha(result.model)).
%
%     'solver' : char or [], default = []
%       Solver of Step 2 ('quadprog', 'linprog' for alpha = 0 or
%       'dual newton' for alpha = 1), passed to clsp.
%
%     'Z', 'rcond', 'scale' and 'C' are passed to CLSP at each fit:
%       Z is a symmetric idempotent projector ([]: identity); a diagonal
%       projector is required with scaling or bounds. rcond sets the
%       relative rank cutoff (false or []: sqrt(max(m,n)*eps) in the
%       nonzero rows of the projected design; true: tolerance; or a
%       number in [0,1)). scale enables column equilibration and changes
%       the units of the minimum-norm selection. C is forwarded subject
%       to CLSP's design and right-hand-side dimension checks. For reduced
%       models these options must suit every block. The backend sets 'm',
%       'p' and 'b' from the table.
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
%       A single CLSP model in the full model, or a cell array of models of
%       the blocks in the reduced model (row-block by row-block; the fits of
%       the last sweep). Each model holds the CLSP results, e.g. status,
%       rho, residual, zhat, zhat0, rank, fixed, the condition numbers and
%       the goodness-of-fit statistics, and can be passed to clsp_summary,
%       clsp_corr, clsp_ttest and clsp_cv_alpha (or the clspl2_ functions
%       of mclspl2 for the tmpinvl2 backend).
%
%     x : numeric matrix
%       Final estimated table of size m x p (symmetrized with 'symmetric',
%       true, with 'replace_value' in the replaced cells).
%
%     data : numeric matrix
%       Processed output matrix of size m x p. With 'update', true and
%       'ival', data contains ival with the missing entries replaced by the
%       fitted values of x. Otherwise, data contains the fitted table x.
%
%     replaced : logical matrix
%       Matrix of size m x p of the cells of x set to 'replace_value' in
%       the backend (all false if none).
%
%     sweeps : integer or []
%       Number of block sweeps in the reduced model ([] in the full model),
%       copied from the result of the backend.
%
%     converged : logical or []
%       In the reduced model, true if the sweeps settled within the limit,
%       every last-sweep block passed Step 1 and no cell was replaced.
%
%     check : struct or []
%       change: last sweep's largest cell change in units of its tolerance
%       including the contraction factor (<= 1: settled). residual: largest
%       error of a total or known value of x, after any symmetrization, in
%       units of its tolerance (<= 1: met; NaN after replacement). A settled
%       fit can have residual > 1. Both converged and check are [] for a
%       full fit or if the backend did not report them.
%
%   A fit is usable as intended if model.status.step1 is 'converged' or
%   'bvls fallback' and model.status.final does not start with 'fallback'.
%
%   Warnings and limitations:
%   - A sweep limit reached warns. A settled sweep also warns if a total
%     or known value is unmet despite agreement of the row and column
%     grand totals. Check for conflicting bounds or known values and
%     compare the full fit. Unequal grand totals are fitted in least
%     squares and reported in check.residual without this warning.
%   - With r = 1, block sweeps approach a least-squares fit if each
%     block retains the singular directions needed for its update.
%     Rank truncation is blockwise. Different partitions can select
%     different tables even when their fitted totals and known cells agree.
%   - Postestimation receives the original models; symmetrization or
%     replacement can change x. Asymmetric bounds can conflict with
%     symmetry. The t-tests and sensitivity bands are heuristic.
%   - Invalid wrapper arguments give mtmpinvi:input. Table and CLSP input
%     errors retain the backend identifier. Errors inside callbacks retain
%     their original identifier. MATLAB uses 1-based block indices.
%
%   Examples:
%     ival = [NaN 2 NaN; 1 NaN NaN; NaN NaN 3];
%     r = tmpinvi('ival', ival, 'b_row', [6 5 6], 'b_col', [3 6 8], ...
%                 'ibounds', [0 Inf], 'update', true);
%     r.data
%     clsp_summary(r.model)
%
%     % A two-year trade panel. Cap a bilateral flow below its observed
%     % value. x respects the cap; the completed data preserve observations.
%     X = [0 4 2; 3 0 1; 2 3 0]; missing = logical([0 0 1; 1 0 0; 0 1 0]);
%     truth = cat(3, X, 2*X); observed = truth;
%     observed(repmat(missing, [1 1 2])) = NaN;
%     data = observed; fitted = cell(2, 2);
%     for t = 1:2
%         T = truth(:,:,t); B = repmat([0 Inf], 9, 1);
%         B(2,2) = 3*t;                     % cell (1,2), observed at 4*t
%         for pass = 1:2
%             f = tmpinvi('ival', data(:,:,t), 'b_row', sum(T,2), ...
%                 'b_col', sum(T,1), 'ibounds', B, 'zero_diagonal', ...
%                 'exact', 'l2', true, 'update', true);
%             fitted{t,pass} = f.x; data(:,:,t) = f.data;
%         end
%     end
%     d = cat(3, fitted{:,1}) - cat(3, fitted{:,2});
%     disp(max(abs(d(:))))                   % compare both fits cellwise
%     sel = isnan(observed);                 % initially missing flows
%     v = truth(sel); e = v - data(sel);
%     disp(1 - sum(e.^2) / sum((v - mean(v)).^2))
%
%     % Fix the observed cells through equal bounds in row-major order.
%     fix_prior = @(v) repmat(reshape(v.', [], 1), 1, 2);
%     f = tmpinvi('ival', ival, 'ibounds', fix_prior, 'b_row', [6 5 6], ...
%                 'b_col', [3 6 8], 'l2', true, ...
%                 'postestimation', @(model) disp(model.rho));
%     disp(f.x)
%
%     % Compare the fitted and completed tables when both totals are 2
%     % but the known cell is 3. update preserves the observation.
%     iv = NaN(3); iv(1,1) = 3;
%     r = tmpinvi('ival', iv, 'b_row', [2 2 2], 'b_col', [2 2 2], ...
%                 'ibounds', @(v) [0 Inf], 'l2', true, 'update', true, ...
%                 'reduced', [3 3]);
%     disp([r.x(1,1) r.data(1,1)])
%     disp(r.converged); disp(r.check)
%     clspl2_summary(r.model{1})
%
%   README Example 1 estimates the caps from a ten-year panel and reports
%   R-squared over all cells and initially missing off-diagonal flows.
%
%   Reference: Bolotov (2025), "CLSP: Linear Algebra Foundations of a
%   Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed
%   Problems", Mathematics 13(21), 3476. doi:10.3390/math13213476.
%
%   See also TMPINV, TMPINVL2, CLSP, CLSPL2.
own = {'ival', 'ibounds', 'preestimation', 'postestimation', 'update', 'l2'};
% With just the Octave packages installed, Ridge uses the L2 backend.
octave_l2 = exist('OCTAVE_VERSION', 'builtin') == 5 && exist('tmpinv', 'file') ~= 2;
o = struct('ival', [], 'ibounds', [], 'preestimation', [], ...
           'postestimation', [], 'update', false, 'l2', octave_l2);
pass = {};
if mod(numel(varargin), 2) ~= 0
    error('mtmpinvi:input', 'tmpinvi: options must be name-value pairs.');
end
for k = 1:2:numel(varargin)
    if isa(varargin{k}, 'string') && isscalar(varargin{k})
        varargin{k} = char(varargin{k});
    end
    if ~ischar(varargin{k}) || size(varargin{k}, 1) ~= 1
        error('mtmpinvi:input', 'tmpinvi: option names must be strings.');
    end
    hit = find(strcmpi(own, varargin{k}), 1);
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
ridge = isnumeric(alpha) && isreal(alpha) && isscalar(alpha) && alpha == 1;
if octave_l2 && ~ridge && (~isempty(alpha) || ~o.l2)
    error('mtmpinvi:input', ['The Octave package uses tmpinvl2 and supports ' ...
          'only alpha = 1 (Ridge). Omit l2 or set it to true.']);
end
if logical(o.l2) && ~isempty(alpha) && ~ridge
    error('mtmpinvi:input', ['tmpinvl2 solves Step 2 at alpha = 1; set ' ...
          'l2 to false for other values of alpha.']);
end
use_l2 = logical(o.l2) || ridge;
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
    ival = prior_(ival);
    b_row = get_(pass, 'b_row'); b_col = get_(pass, 'b_col');
    if ~isempty(b_row) && ~isempty(b_col)
        ii = group_(pass, 'i'); jj = group_(pass, 'j');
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
if ~isempty(o.postestimation)
    if isempty(get_(pass, 'reduced'))
        accepts_(o.postestimation, 1, ...
                 'postestimation must accept one argument (model).');
    else
        accepts_(o.postestimation, 2, ['postestimation must accept two ' ...
                 'arguments (model, i) in the reduced model.']);
    end
end
% run the preestimation hook
if ~isempty(o.preestimation)
    accepts_(o.preestimation, 1, 'preestimation must accept one argument (ival).');
    try
        nout = nargout(o.preestimation);
    catch
        nout = -1;                                     % built-in function
    end
    if nout < 0
        out = optional_(o.preestimation, ival);
    elseif nout > 0
        out = o.preestimation(ival);
    else
        o.preestimation(ival);
        out = [];
    end
    if ~isempty(ival) && isequal(size(out), size(ival)), ival = prior_(out); end
end
% the known cells of ival as model rows (M, b_val)
if ~isempty(ival) && ~all(isnan(ival(:)))
    b_raw = reshape(ival.', [], 1);                    % row-major
    cells = find(~isnan(b_raw));
    M = zeros(numel(cells), numel(b_raw));
    M(sub2ind(size(M), (1:numel(cells)).', cells)) = 1;
    pass = [pass, {'b_val', b_raw(cells), 'M', M}];
end
% the dynamic bounds (a function handle is called here)
ib = o.ibounds;
if isa(ib, 'function_handle')
    accepts_(ib, 1, 'ibounds must accept one argument (ival).');
    ib = ib(ival);
end
if ~isempty(ib), pass = [pass, {'bounds', ib}]; end
% perform the estimation
result = backend(pass{:});
% run the postestimation hook
if ~isempty(o.postestimation)
    if result.full
        o.postestimation(result.model);
    else
        for q = 1:numel(result.model)
            o.postestimation(result.model{q}, q);
        end
    end
end
% result.data: ival updated from result.x, or result.x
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
% Older backends returned only the table and models. An unavailable
% diagnostic is empty, never an assertion that the sweeps converged.
if ~isfield(result, 'replaced'), result.replaced = false(size(result.x)); end
for f = {'sweeps', 'converged', 'check'}
    if ~isfield(result, f{1}), result.(f{1}) = []; end
end
end

function v = prior_(v)
if ~((isnumeric(v) || islogical(v)) && isreal(v))
    error('mtmpinvi:input', 'ival must be a 2D numeric array.');
end
if ~ismatrix(v), error('mtmpinvi:input', 'ival must be a 2D array.'); end
v = double(v);
if any(isinf(v(:))), error('mtmpinvi:input', 'ival must not contain inf.'); end
end

function v = group_(args, name)
v = get_(args, name);
if isempty(v), v = 1; return; end
if ~(isnumeric(v) && isreal(v) && isscalar(v) && isfinite(v) && ...
        v >= 1 && v == fix(v))
    error('mtmpinvi:input', '%s must be a positive whole number.', name);
end
v = double(v);
end

function accepts_(f, n, message)
try
    count = nargin(f);
catch
    return;                                            % built-in function
end
if count >= 0 && count < n, error('mtmpinvi:input', '%s', message); end
end

function out = optional_(f, v)
% An anonymous wrapper has nargout = -1 even when it calls a function
% with no output. Call it once: an implicit result goes into the local
% ans, and a side-effect-only call leaves the empty value there.
ans = [];                                              %#ok<NOANS>
f(v);
out = ans;                                             %#ok<NOANS>
end

function v = get_(args, name)
v = [];
for k = 1:2:numel(args)
    if strcmpi(args{k}, name), v = args{k + 1}; end
end
end

function args = drop_(args, names)
keep = true(1, numel(args));
for k = 1:2:numel(args)
    % 'M' is the model matrix; lower-case 'm' is the table dimension.
    if ~strcmp(args{k}, 'm') && any(strcmpi(args{k}, names))
        keep(k:k + 1) = false;
    end
end
args = args(keep);
end
