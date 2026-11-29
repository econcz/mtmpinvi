function test_mtmpinvi()
%TEST_MTMPINVI Tests of mtmpinvi (MATLAB and GNU Octave): prior cells and
%   update (a pytmpinvi 5.0.0 reference), dynamic bounds, the hooks, both
%   backends and the input errors. Requires mclsp, mtmpinv, mclspl2 and
%   mtmpinvl2 (sibling folders are added).
here = fileparts(fileparts(mfilename('fullpath')));
root = fileparts(here);
addpath(here); addpath(fullfile(root, 'mclsp')); addpath(fullfile(root, 'mtmpinv'));
addpath(fullfile(root, 'mclspl2')); addpath(fullfile(root, 'mtmpinvl2'));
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
r = tmpinvi('ival', ival, 'b_row', [6 5 6], 'b_col', [3 6 8], 'ibounds', [0 Inf], 'update', true);
x = [1.1666666666666634, 2.0000000000000004, 2.8333333333333344, 0.999999999999999, 1.83333333333333, 2.166666666666666, 0.8333333333333347, 2.1666666666666665, 2.999999999999998];
check(max(abs(reshape(r.x.', [], 1) - x.')) < 1e-9, 'x (pytmpinvi reference)');
check(r.data(1, 2) == 2 && r.data(2, 1) == 1 && r.data(3, 3) == 3 && r.data(1, 1) == r.x(1, 1), 'update');
u = tmpinvi('ival', ival, 'b_row', [6 5 6], 'b_col', [3 6 8], 'ibounds', [0 Inf]);
check(isequal(u.data, u.x), 'data = x without update');
e = tmpinvi('ival', NaN(3), 'b_row', [6 5 6], 'b_col', [3 6 8]);
check(size(e.model.A, 1) == 6, 'no known cells');
fix = @(iv) [reshape(iv.', [], 1), reshape(iv.', [], 1)];
fixb = @(iv) subsasgn_(fix(iv), isnan(fix(iv)), [0 Inf]);
a = tmpinvi('ival', ival, 'ibounds', fixb, 'b_row', [6 5 6], 'b_col', [3 6 8]);
check(abs(a.x(1, 2) - 2) < 1e-9 && abs(a.x(2, 1) - 1) < 1e-9, 'function ibounds');
p = tmpinvi('ival', ival, 'b_row', [6 5 6], 'b_col', [3 6 8], ...
            'preestimation', @(iv) nan_to_zero_(iv, 1, 3));
check(abs(p.x(1, 3)) < 0.5, 'preestimation returns a new ival');
idx = tmpinvi('b_row', [4 5 6 5], 'b_col', [5 5 5 5], 'ibounds', [0 Inf], ...
              'reduced', [3 3], 'postestimation', @(m, i) assert(i >= 1 && i <= 4));
check(~idx.full && numel(idx.model) == 4, 'postestimation in the reduced model');
% both backends: tmpinv (default) and tmpinvl2 ('l2' or 'alpha' 1)
l2 = tmpinvi('ival', ival, 'b_row', [6 5 6], 'b_col', [3 6 8], 'ibounds', [0 Inf], 'l2', true);
% (polish is 'n/a' in tmpinvl2 and true/false in tmpinv)
check(max(abs(l2.x(:) - r.x(:))) < 1e-9 && ischar(l2.model.status.polish) ...
      && ~ischar(r.model.status.polish), 'l2 backend');
a1 = tmpinvi('ival', ival, 'b_row', [6 5 6], 'b_col', [3 6 8], 'ibounds', [0 Inf], 'alpha', 1);
check(ischar(a1.model.status.polish), 'alpha 1 selects l2');
check(throws(@() tmpinvi('b_row', [6 5 6], 'b_col', [3 6 8], 'l2', true, ...
                         'alpha', 0.5)), 'l2 with alpha 0.5');
check(throws(@() tmpinvi('ival', [1 Inf; 1 1], 'b_row', [1 2], 'b_col', [1 2])), 'inf ival');
check(throws(@() tmpinvi('ival', ones(3), 'b_row', [1 2], 'b_col', [1 2])), 'ival shape');
check(throws(@() tmpinvi('ival', ones(2), 'b_row', [1 2], 'b_col', [1 2], 'update', 'yes')), 'update');
check(throws(@() tmpinvi('b_row', [1 2], 'b_col', [1 2], 'preestimation', 1)), 'hook');
check(throws(@() tmpinvi('ival', ones(3), 'b_row', [6 5 6], 'b_col', [3 6 8], 'update', struct())) && ...
      throws(@() tmpinvi('ival', ones(3), 'b_row', [6 5 6], 'b_col', [3 6 8], 'l2', struct())), 'M3 update, l2');
% O2: known cells fixed by equal dynamic bounds (rank-deficient free set)
iv = [NaN 2 NaN; 1 NaN NaN; NaN NaN 3];
bv = reshape(iv.', [], 1); kv = isfinite(bv);
B9 = [zeros(9, 1) Inf(9, 1)]; B9(kv, :) = [bv(kv) bv(kv)];
ibf = @(v) B9;
X9 = [7/6 2 17/6; 1 11/6 13/6; 5/6 13/6 3];
for l2 = [false true]
    r = tmpinvi('ival', iv, 'b_row', [6 5 6], 'b_col', [3 6 8], 'ibounds', ibf, 'l2', l2);
    check(max(abs(r.x(:) - X9(:))) < 1e-9, sprintf('O2 equal ibounds (l2 = %d)', l2));
end
% M7: a genuine small singular value of the free set (both backends)
M7 = zeros(1, 9); M7(1) = 2^-27; M7(9) = 1;
B7 = zeros(9, 2); B7([1 2 4 5], :) = repmat([-Inf Inf], 4, 1);
for l2 = [false true]
    r = tmpinvi('b_row', [1 0 0], 'b_col', [1 0 0], 'M', M7, 'b_val', 1, 'bounds', B7, 'l2', l2);
    check(r.model.residual < 1e-5, sprintf('M7 free-set direction kept (l2 = %d)', l2));
    r = tmpinvi('b_row', [0 0], 'b_col', [0 0], 'ibounds', [0 0], 'S', zeros(4, 1), 'l2', l2);
    check(all(r.x(:) == 0), sprintf('M12 zero free column (l2 = %d)', l2));
    un = 1e-12;                                        % tiny units
    r = tmpinvi('b_row', [un 0 0], 'b_col', [un 0 0], 'M', M7, 'b_val', un, 'bounds', B7, 'final', false, 'l2', l2);
    check(r.model.residual / un < 1e-6, sprintf('M13 Step 1 in tiny units (l2 = %d)', l2));
end
if isempty(fails)
    fprintf('mtmpinvi: all %d tests passed\n', n);
else
    fprintf('mtmpinvi: %d of %d tests failed:\n', numel(fails), n);
    fprintf('  %s\n', fails{:});
    error('mtmpinvi:test', 'tests failed');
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
