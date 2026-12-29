function Tb = agent_table(ag, N, bc_mask)
%AGENT_TABLE  One row per agent, attributes and summary outcomes
%   Tb = AGENT_TABLE(ag, N, bc_mask), ag from SCHELLING_MASTER('track_agents', true)
%   columns
%     id, type (+1 red, -1 green), label, tier, income, wealth0, wealth_final
%     wealth_q      initial-wealth quartile 1..4
%     n_moves, first_move, last_move   step numbers, NaN for non-movers
%     frac_unhappy  share of snapshots spent unhappy
%     same0, same_final   same-type neighbor fraction, start and stop
%     row0, col0, row_final, col_final
%     mask_dist0    toroidal Chebyshev distance, start cell to nearest
%                   immovable cell, Inf without a mask
%     edge0         start cell adjacent to an immovable cell
    if nargin < 3 || isempty(bc_mask), bc_mask = false(N, N); end
    nA = numel(ag.id);
    Tlen = size(ag.pos, 2);
    [has, f] = max(ag.moved, [], 2);
    [~, l]   = max(fliplr(ag.moved), [], 2);
    first = f - 1;       first(~has) = NaN;
    last  = Tlen - l;    last(~has)  = NaN;
    [~, ord] = sort(ag.wealth0);
    rk = zeros(nA, 1); rk(ord) = 1:nA;
    [r0, c0] = ind2sub([N N], double(ag.pos(:, 1)));
    [r1, c1] = ind2sub([N N], double(ag.pos(:, end)));
    [mr, mc] = find(bc_mask);
    if isempty(mr)
        md = inf(nA, 1);
    else
        dr = abs(r0 - mr'); dr = min(dr, N - dr);
        dc = abs(c0 - mc'); dc = min(dc, N - dc);
        md = min(max(dr, dc), [], 2);
    end
    Tb = table(ag.id, ag.type, ag.label(:), ag.tier, ag.income, ag.wealth0, ...
        ag.wealth(:, end), ceil(4 * rk / nA), sum(ag.moved, 2), first, last, ...
        mean(ag.unhappy, 2), double(ag.same(:, 1)), double(ag.same(:, end)), ...
        r0, c0, r1, c1, md, md == 1, ...
        'VariableNames', {'id','type','label','tier','income','wealth0', ...
        'wealth_final','wealth_q','n_moves','first_move','last_move', ...
        'frac_unhappy','same0','same_final','row0','col0','row_final', ...
        'col_final','mask_dist0','edge0'});
end
