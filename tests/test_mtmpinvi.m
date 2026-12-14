function test_mtmpinvi()
%TEST_MTMPINVI Tests of mtmpinvi (MATLAB and GNU Octave): prior cells and
%   update, dynamic bounds, reduced diagnostics, the hooks, backend
%   selection and input errors. In Octave, pkg load mtmpinvi suffices.
here = fileparts(fileparts(mfilename('fullpath')));
root = fileparts(here);
addpath(here);
deps = {'mclspl2', 'mtmpinvl2'};
if ~exist('OCTAVE_VERSION', 'builtin')
    deps = [deps, {'mclsp', 'mtmpinv'}];
end
for k = 1:numel(deps)
    folder = fullfile(root, deps{k});
    if exist(folder, 'dir'), addpath(folder); end
end
only_l2 = exist('tmpinv', 'file') ~= 2;
backends = [false true];
if only_l2, backends = true; end
old = warning; restore = onCleanup(@() warning(old)); %#ok<NASGU>
warning('off', 'mclsp:warn'); warning('off', 'mtmpinv:warn');
warning('off', 'mclspl2:warn'); warning('off', 'mtmpinvl2:warn');
n = 0; fails = {};
    function check(cond, name)
        n = n + 1;
        if ~cond, fails{end + 1} = name; end
    end
    function ok = throws(f)
        ok = false;
        try, f(); catch err, ok = strncmp(err.identifier, 'mtmpinvi:', 9); end
    end
ival = [NaN 2 NaN; 1 NaN NaN; NaN NaN 3];
r = tmpinvi('ival', ival, 'b_row', [6 5 6], 'b_col', [3 6 8], ...
            'ibounds', [0 Inf], 'update', true);
x = [1.1666666666666634, 2.0000000000000004, 2.8333333333333344, ...
     0.999999999999999, 1.83333333333333, 2.166666666666666, ...
     0.8333333333333347, 2.1666666666666665, 2.999999999999998];
check(max(abs(reshape(r.x.', [], 1) - x.')) < 1e-9, 'x (pytmpinvi reference)');
check(r.data(1, 2) == 2 && r.data(2, 1) == 1 && r.data(3, 3) == 3 && ...
      r.data(1, 1) == r.x(1, 1), 'update');
u = tmpinvi('ival', ival, 'b_row', [6 5 6], 'b_col', [3 6 8], ...
            'ibounds', [0 Inf]);
check(isequal(u.data, u.x), 'data = x without update');
e = tmpinvi('ival', NaN(3), 'b_row', [6 5 6], 'b_col', [3 6 8]);
check(size(e.model.A, 1) == 6, 'no known cells');
fix = @(iv) [reshape(iv.', [], 1), reshape(iv.', [], 1)];
fixb = @(iv) subsasgn_(fix(iv), isnan(fix(iv)), [0 Inf]);
a = tmpinvi('ival', ival, 'ibounds', fixb, 'b_row', [6 5 6], 'b_col', [3 6 8]);
check(abs(a.x(1, 2) - 2) < 1e-9 && abs(a.x(2, 1) - 1) < 1e-9, ...
      'function ibounds');
p = tmpinvi('ival', ival, 'b_row', [6 5 6], 'b_col', [3 6 8], ...
            'preestimation', @(iv) nan_to_zero_(iv, 1, 3));
check(abs(p.x(1, 3)) < 0.5, 'preestimation returns a new ival');
idx = tmpinvi('b_row', [4 5 6 5], 'b_col', [5 5 5 5], 'ibounds', [0 Inf], ...
              'reduced', [3 3], ...
              'postestimation', @(m, i) assert(i >= 1 && i <= 4));
check(~idx.full && numel(idx.model) == 4, ...
      'postestimation in the reduced model');
% Default fit, explicit L2 and explicit alpha = 1.
l2 = tmpinvi('ival', ival, 'b_row', [6 5 6], 'b_col', [3 6 8], ...
             'ibounds', [0 Inf], 'l2', true);
check(max(abs(l2.x(:) - r.x(:))) < 1e-9 && ...
      ~isfield(l2.model, 'solver_args') && isfield(r.model, 'solver_args') == ~only_l2, ...
      'l2 backend');
a1 = tmpinvi('ival', ival, 'b_row', [6 5 6], 'b_col', [3 6 8], ...
             'ibounds', [0 Inf], 'alpha', 1);
check(isequaln(a1.model, l2.model), 'alpha 1 selects l2');
if only_l2
    pair = {'b_row', [2 2], 'b_col', [2 2]};
    check(isequaln(r.model, l2.model), 'default Ridge with only L2 installed');
    check(throws(@() tmpinvi(pair{:}, 'alpha', 0.5)), 'no silent Ridge substitution');
    check(throws(@() tmpinvi(pair{:}, 'l2', false)), 'missing full backend');
end
check(throws(@() tmpinvi('b_row', [6 5 6], 'b_col', [3 6 8], 'l2', true, ...
                         'alpha', 0.5)), 'l2 with alpha 0.5');
check(throws(@() tmpinvi('ival', [1 Inf; 1 1], 'b_row', [1 2], ...
                         'b_col', [1 2])), 'inf ival');
check(throws(@() tmpinvi('ival', ones(3), 'b_row', [1 2], 'b_col', [1 2])), ...
      'ival shape');
check(throws(@() tmpinvi('ival', ones(2), 'b_row', [1 2], 'b_col', [1 2], ...
                         'update', 'yes')), 'update');
check(throws(@() tmpinvi('b_row', [1 2], 'b_col', [1 2], ...
                         'preestimation', 1)), 'hook');
check(throws(@() tmpinvi('ival', ones(3), 'b_row', [6 5 6], ...
                         'b_col', [3 6 8], 'update', struct())) && ...
      throws(@() tmpinvi('ival', ones(3), 'b_row', [6 5 6], ...
                         'b_col', [3 6 8], 'l2', struct())), 'M3 update, l2');
% O2: known cells fixed by equal dynamic bounds (rank-deficient free set)
iv = [NaN 2 NaN; 1 NaN NaN; NaN NaN 3];
bv = reshape(iv.', [], 1); kv = isfinite(bv);
B9 = [zeros(9, 1) Inf(9, 1)]; B9(kv, :) = [bv(kv) bv(kv)];
ibf = @(v) B9;
X9 = [7/6 2 17/6; 1 11/6 13/6; 5/6 13/6 3];
for l2 = backends
    r = tmpinvi('ival', iv, 'b_row', [6 5 6], 'b_col', [3 6 8], ...
                'ibounds', ibf, 'l2', l2);
    check(max(abs(r.x(:) - X9(:))) < 1e-9, ...
          sprintf('O2 equal ibounds (l2 = %d)', l2));
end
% M7: a genuine small singular value of the free set (both backends)
M7 = zeros(1, 9); M7(1) = 2^-27; M7(9) = 1;
B7 = zeros(9, 2); B7([1 2 4 5], :) = repmat([-Inf Inf], 4, 1);
for l2 = backends
    r = tmpinvi('b_row', [1 0 0], 'b_col', [1 0 0], 'M', M7, 'b_val', 1, ...
                'bounds', B7, 'l2', l2);
    check(r.model.residual < 1e-5, ...
          sprintf('M7 free-set direction kept (l2 = %d)', l2));
    r = tmpinvi('b_row', [0 0], 'b_col', [0 0], 'ibounds', [0 0], ...
                'S', zeros(4, 1), 'l2', l2);
    check(all(r.x(:) == 0), sprintf('M12 zero free column (l2 = %d)', l2));
    un = 1e-12;                                        % tiny units
    r = tmpinvi('b_row', [un 0 0], 'b_col', [un 0 0], 'M', M7, 'b_val', un, ...
                'bounds', B7, 'final', false, 'l2', l2);
    check(r.model.residual / un < 1e-6, ...
          sprintf('M13 Step 1 in tiny units (l2 = %d)', l2));
end
% Wrapper validation and callback order, before either backend runs.
base = {'b_row', [2 2], 'b_col', [2; 2]};
check(throws(@() tmpinvi(base{:}, 'ival', zeros(2), 'j', 1.5)), ...
      'noninteger groups with ival');
check(throws(@() tmpinvi(base{:}, 'preestimation', @() 0)) && ...
      throws(@() tmpinvi(base{:}, 'ibounds', @() [])) && ...
      throws(@() tmpinvi(base{:}, 'reduced', [3 3], ...
                           'postestimation', @(model) model)), ...
      'wrong callback signatures');
check(throws(@() tmpinvi(base{:}, 'ival', zeros(2), ...
                         'preestimation', @(v) v + Inf)), ...
      'invalid replacement from preestimation');
try
    tmpinvi(base{:}, 'postestimation', @(v) error('user:hook', 'stop'));
    propagated = false;
catch err
    propagated = strcmp(err.identifier, 'user:hook');
end
check(propagated, 'an error inside a callback retains its identifier');
calls = [];
tmpinvi(base{:}, 'l2', true, 'preestimation', @(v) record(v, 7), ...
        'ibounds', @after_pre, 'postestimation', @(v) record(v, 8));
check(isequal(calls, [7 8]), 'anonymous zero-output hook runs exactly once');
check(throws(@() tmpinvi(base{:}, 'l2', true, 'alpha', true)), ...
      'a logical alpha must not silently select ridge');
for l2 = backends
    % A row or column of totals counts entries, not the first dimension.
    for transpose_row = [false true]
        br = [2 4];
        if transpose_row, br = br.'; end
        out = tmpinvi('ival', logical(eye(2)), 'b_row', br, ...
                      'b_col', [3; 3], 'update', true, 'l2', l2);
        check(isequal(out.data, eye(2)) && isempty(out.converged) && ...
              isempty(out.sweeps) && isempty(out.check), 'full diagnostics');
    end
    % A known unit diagonal next to 1e8 must settle on its own scale.
    target = diag([1e8 1 1 1]);
    iv = NaN(4); iv(1:5:end) = diag(target);
    totals = sum(target, 2);
    args = {'b_row', totals, 'b_col', totals, 'ival', iv, 'l2', l2, ...
            'reduced', [3 3], 'ibounds', @(v) [0 Inf], 'update', true};
    calls = [];
    out = tmpinvi(args{:}, 'postestimation', @record);
    check(isequal(calls, 1:4) && out.converged && out.check.change <= 1 ...
          && out.check.residual <= 1 && out.sweeps > 1, ...
          'reduced diagnostics and final-sweep callbacks');
    check(all(abs(diag(out.x) - totals) <= 1e-6 * totals) && ...
          isequal(diag(out.data), totals), 'mixed-scale estimation and update');
    lim = tmpinvi(args{:}, 'sweep_limit', 1);
    check(~lim.converged && lim.sweeps == 1 && lim.check.change > 1, ...
          'sweep limit is visible through the wrapper');
    args = {'ival', [NaN NaN; 3 NaN], 'b_row', [2 4], 'b_col', [4 2], ...
            'ibounds', [0 Inf; 0 0; 0 Inf; 0 Inf], 'reduced', [3 3], ...
            'symmetric', true, 'l2', l2, 'update', true};
    out = tmpinvi(args{:}, 'replace_value', -77);
    check(isequal(out.replaced, logical([0 1; 1 0])) && ...
          out.data(2, 1) == 3 && out.data(1, 2) == -77 && ...
          ~out.converged && isnan(out.check.residual), 'mirrored replacement');
    out = tmpinvi(args{:}, 'replace_value', []);
    check(~any(out.replaced(:)) && out.converged && ...
          out.check.residual > 1 && out.data(2, 1) == 3, 'replacement disabled');
    out = tmpinvi(base{:}, 'ival', NaN(2), 'M', 17, 'B_VAL', 17, ...
                  'bounds', [0 0], 'ibounds', @(v) [], 'rcond', 1e-10, ...
                  'scale', true, 'l2', l2);
    check(all(abs(out.x(:) - 1) < 1e-9) && out.model.scale && ...
          out.model.rcond == 1e-10, 'overrides and CLSP options');
end
if isempty(fails)
    fprintf('mtmpinvi: all %d tests passed\n', n);
else
    fprintf('mtmpinvi: %d of %d tests failed:\n', numel(fails), n);
    fprintf('  %s\n', fails{:});
    error('mtmpinvi:test', 'tests failed');
end
    function record(~, i)
        calls(end + 1) = i;
    end
    function b = after_pre(~)
        assert(isequal(calls, 7));
        b = [0 Inf];
    end
end

function B = subsasgn_(B, mask, lohi)
% unbounded cells for the missing prior values: [lo hi] row by row
rows = any(mask, 2);
B(rows, :) = repmat(lohi, sum(rows), 1);
end

function iv = nan_to_zero_(iv, i, j)
iv(i, j) = 0;
end
