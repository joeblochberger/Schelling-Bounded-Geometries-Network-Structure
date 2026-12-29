function run_enclosure_sweep(ks, varargin)
%RUN_ENCLOSURE_SWEEP  Lock-in of one walled square region against its size
%   RUN_ENCLOSURE_SWEEP(ks, ...) places one ring of wall cells, one cell
%   thick, around a centered k x k interior for each k in ks, and records
%   when the interior becomes full and single-color for good
%   columns  k, T, seed, iters, locked, t_lock, purity
%     locked  interior full and single-color at the last frame
%     t_lock  first iteration from which the interior stays locked, NaN if never
%     purity  majority share of interior agents at the last frame
%   file     outdir/enclosure_k<k>.csv, one per size
%
%   OPTIONS (name-value)
%     'T_vals'  (0.76)
%     'seeds'   (1:30)
%     'Kmax'    (10000)
%     'N'       (50)
%     'outdir'  (<project>/results/enclosure_sweep_k10000_s30_2026-12-25)
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    p = inputParser;
    addParameter(p, 'T_vals', 0.76, @isnumeric);
    addParameter(p, 'seeds', 1:30, @isnumeric);
    addParameter(p, 'Kmax', 10000, @isscalar);
    addParameter(p, 'N', 50, @isscalar);
    addParameter(p, 'outdir', fullfile(fileparts(here), 'results', ...
        'enclosure_sweep_k10000_s30_2026-12-25'), @ischar);
    parse(p, varargin{:});
    o = p.Results;
    if ~exist(o.outdir, 'dir'), mkdir(o.outdir); end
    N = o.N;
    for k = ks(:)'
        rows = zeros(0, 7);
        a = floor((N - k) / 2) + 1;
        in = a:a + k - 1;
        mask = false(N);
        mask(a - 1:a + k, a - 1:a + k) = true;
        mask(in, in) = false;
        inner = false(N);
        inner(in, in) = true;
        for T = o.T_vals(:)'
            for s = o.seeds(:)'
                r = schelling_master('mask', mask, 'T', T, 'Kmax', o.Kmax, ...
                    'seed', s, 'N', N, 'modal', false);
                X = r.AOT(:, inner);
                locked = all(X == 1, 2) | all(X == -1, 2);
                last = find(~locked, 1, 'last');
                if isempty(last), t_lock = 0;
                elseif last == numel(locked), t_lock = NaN;
                else, t_lock = last;
                end
                xf = X(end, :);
                purity = max(nnz(xf == 1), nnz(xf == -1)) / nnz(xf);
                rows(end + 1, :) = [k, T, s, r.iters, locked(end), t_lock, purity]; %#ok<AGROW>
            end
            fprintf('k=%2d T=%.2f done\n', k, T);
        end
        M = array2table(rows, 'VariableNames', {'k', 'T', 'seed', 'iters', 'locked', 't_lock', 'purity'});
        writetable(M, fullfile(o.outdir, sprintf('enclosure_k%d.csv', k)));
    end
end
