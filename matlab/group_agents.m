function [G, g] = group_agents(Tb, keys, vars)
%GROUP_AGENTS  Group-level summary of an agent table
%   [G, g] = GROUP_AGENTS(Tb, keys, vars)
%   keys  grouping columns of Tb (see AGENT_TABLE), char or cellstr
%   vars  summarized columns, default n_moves, frac_unhappy, same0,
%         same_final, wealth0, wealth_final
%   G     one row per group: key values, n, <var>_mean, <var>_sd, NaN omitted
%   g     group row per agent, for ACCUMARRAY over the (nA x Tlen) histories
%
%   Example
%     G = group_agents(Tb, {'label','tier'});
%     G = group_agents(Tb, {'label','edge0'}, {'n_moves','same_final'});
    if ischar(keys), keys = {keys}; end
    if nargin < 3 || isempty(vars)
        vars = {'n_moves','frac_unhappy','same0','same_final','wealth0','wealth_final'};
    end
    [G, ~, g] = unique(Tb(:, keys));
    nG = height(G);
    G.n = accumarray(g, 1, [nG 1]);
    for k = 1:numel(vars)
        x = double(Tb.(vars{k}));
        ok = ~isnan(x);
        G.([vars{k} '_mean']) = accumarray(g(ok), x(ok), [nG 1], @mean, NaN);
        G.([vars{k} '_sd'])   = accumarray(g(ok), x(ok), [nG 1], @std, NaN);
    end
end
