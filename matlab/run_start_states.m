function run_start_states(varargin)
%RUN_START_STATES  Measures of the random initial placement on the sweep and replicate masks
%   RUN_START_STATES(...) writes start_sweeps.csv (15 saved sweep masks,
%   seeds 1 to 30) and start_replicates.csv (5 arrangements, mask seeds 1 to
%   20, seeds 1 to 10), columns mask, m, seed, lcc, interface
%
%   OPTIONS (name-value)
%     'outdir'  (<project>/results/start_states_2026-12-25)
    here = fileparts(mfilename('fullpath'));
    addpath(here);
    res = fullfile(fileparts(here), 'results');
    p = inputParser;
    addParameter(p, 'outdir', fullfile(res, 'start_states_2026-12-25'), @ischar);
    parse(p, varargin{:});
    o = p.Results;
    if ~exist(o.outdir, 'dir'), mkdir(o.outdir); end
    S = load(fullfile(res, 'sweeps_k1000_s30_2026-11-03', 'masks.mat'), 'masks', 'names');
    rows = {};
    for i = 1:numel(S.names)
        rows = [rows; start_rows(S.names{i}, 1, S.masks{i}, 1:30)]; %#ok<AGROW>
    end
    write_rows(rows, fullfile(o.outdir, 'start_sweeps.csv'));
    kinds = {'random', 'clustered', 'lined', 'fractal', 'biased'};
    rows = {};
    for ms = 1:20
        for k = 1:numel(kinds)
            mask = sweep_mask(kinds{k}, 832, ms);
            rows = [rows; start_rows(kinds{k}, ms, mask, 1:10)]; %#ok<AGROW>
        end
    end
    write_rows(rows, fullfile(o.outdir, 'start_replicates.csv'));
end

function rows = start_rows(name, m, mask, seeds)
    mask = logical(mask);
    Gc = cell_graph(mask);
    N = size(mask, 1);
    rows = cell(numel(seeds), 5);
    for j = 1:numel(seeds)
        s = seeds(j);
        r = schelling_master('mask', mask, 'T', 0.50, 'Kmax', 1, 'seed', s, 'modal', false);
        F = final_metrics(reshape(r.AOT(1, :, :), N, N), Gc, s);
        rows(j, :) = {name, m, s, (F.lcc_R + F.lcc_G) / 2, F.interface};
    end
end

function write_rows(rows, file)
    writetable(cell2table(rows, 'VariableNames', {'mask', 'm', 'seed', 'lcc', 'interface'}), file);
end
