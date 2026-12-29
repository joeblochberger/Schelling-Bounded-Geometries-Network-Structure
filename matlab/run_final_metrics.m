function M = run_final_metrics(name, mask, varargin)
%RUN_FINAL_METRICS  Final-state measures over tolerances and seeds for one mask
%   M = RUN_FINAL_METRICS(name, mask, ...), one row per tolerance and seed
%   columns  mask, T, seed, steps, unhappy, identical, then the FINAL_METRICS fields
%   file     outdir/final_<name>.csv
%
%   OPTIONS (name-value)
%     'T_vals'   ([0.20 0.30 0.40 0.50 0.60 0.70 0.75 0.76 0.80])
%     'seeds'    (1:30)
%     'repeats'  identical-seed repeats (3), identical NaN below 2
%     'Kmax'     (1000)
%     'outdir'   (<project>/results)
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    p = inputParser;
    addParameter(p, 'T_vals', [0.20 0.30 0.40 0.50 0.60 0.70 0.75 0.76 0.80], @isnumeric);
    addParameter(p, 'seeds', 1:30, @isnumeric);
    addParameter(p, 'repeats', 3, @isscalar);
    addParameter(p, 'Kmax', 1000, @isscalar);
    addParameter(p, 'outdir', fullfile(fileparts(here), 'results'), @ischar);
    parse(p, varargin{:});
    o = p.Results;
    o.outdir = to_abs(o.outdir);
    if ~exist(o.outdir, 'dir'), mkdir(o.outdir); end
    mask = logical(mask);
    Gc = cell_graph(mask);
    rows = []; k = 0;
    for T = o.T_vals(:)'
        for s = o.seeds(:)'
            args = {'mask', mask, 'T', T, 'Kmax', o.Kmax, 'seed', s, 'modal', false};
            r = schelling_master(args{:});
            same = true;
            for j = 2:o.repeats
                r2 = schelling_master(args{:});
                same = same && isequal(r.AOT, r2.AOT);
            end
            if o.repeats < 2, same = NaN; end
            F = final_metrics(reshape(r.AOT(end, :, :), Gc.N, Gc.N), Gc, s);
            k = k + 1;
            rows(k, :) = [T, s, r.iters, r.unh, same, cell2mat(struct2cell(F))'];  %#ok<AGROW>
        end
        fprintf('%-12s T=%.2f  %d seeds done\n', name, T, numel(o.seeds));
    end
    M = array2table(rows, 'VariableNames', [{'T', 'seed', 'steps', 'unhappy', 'identical'}, fieldnames(F)']);
    M = [table(repmat({name}, k, 1), 'VariableNames', {'mask'}), M];
    writetable(M, fullfile(o.outdir, sprintf('final_%s.csv', name)));
end
