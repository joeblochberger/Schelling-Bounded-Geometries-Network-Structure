function [pass, R] = check_replicate_masks()
%CHECK_REPLICATE_MASKS  Verification of the replicate masks of P2
%   [pass, R] = CHECK_REPLICATE_MASKS()
%     R1  832 immovable cells in each of 100 masks, 20 seeds by 5 arrangements
%     R2  100 distinct masks
%     R3  mask seed 1 equal to the published mask of each arrangement in
%         results/sweeps_k1000_s30_2026-11-03/masks.mat
%   R       table of check and result
    here = fileparts(mfilename('fullpath')); addpath(here);
    kinds = {'random', 'clustered', 'lined', 'fractal', 'biased'};
    pub = load(fullfile(fileparts(here), 'results', 'sweeps_k1000_s30_2026-11-03', 'masks.mat'), 'masks', 'names');
    ok = true(1, 3);
    all_masks = false(50 * 50, 0);
    for k = 1:numel(kinds)
        for ms = 1:20
            [m, info] = sweep_mask(kinds{k}, 832, ms);
            ok(1) = ok(1) && info.count == 832;
            all_masks(:, end + 1) = m(:); %#ok<AGROW>
            if ms == 1
                ok(3) = ok(3) && isequal(m, pub.masks{strcmp(pub.names, kinds{k})});
            end
        end
    end
    ok(2) = size(unique(all_masks', 'rows'), 1) == 100;
    names = arrayfun(@(k) sprintf('R%d', k), 1:3, 'UniformOutput', false);
    res = repmat({'pass'}, 1, 3); res(~ok) = {'FAIL'};
    R = table(names', res', 'VariableNames', {'check', 'result'});
    disp(R);
    pass = all(ok);
end
