function [ag, ids] = init_agents(grid, seed, ap)
%INIT_AGENTS  Agent IDs, labels, and per-agent stocks for a Schelling lattice
%   [ag, ids] = INIT_AGENTS(grid, seed, ap)
%   ids   NxN agent ID per occupied cell, IDs 1..nA in column-major cell order
%   ag    per-agent columns by ID: id, type (+1 red, -1 green), label
%         ('red'/'green'), tier, income (wealth gain per step), wealth0
%   seed  seed of a private mrg32k3a stream, global lattice stream untouched
%
%   ap fields, default in parentheses
%     wealth_mu, wealth_sigma  lognormal initial wealth (0, 0.5)
%     green_wealth_ratio       multiplier on green initial wealth (1)
%     tier_p                   income-tier probabilities ([1 1 1]/3)
%     income                   wealth gain per step by tier ([.005 .01 .02])
%     move_cost                wealth spent per relocation (0.25)
%     couple                   moves gated by wealth >= move_cost (false)
%   wealth units arbitrary, uncalibrated
    if nargin < 3 || isempty(ap), ap = struct(); end
    ap = default_agent_params(ap);
    occ = find(abs(grid) == 1);
    nA  = numel(occ);
    ids = zeros(size(grid));
    ids(occ) = 1:nA;
    rs = RandStream('mrg32k3a', 'Seed', seed);
    ag = struct();
    ag.id    = (1:nA)';
    ag.type  = grid(occ);
    lab = {'green', 'red'};
    ag.label = lab((ag.type > 0) + 1)';
    cp = cumsum(ap.tier_p(:)') / sum(ap.tier_p);
    u  = rand(rs, nA, 1);
    ag.tier = 1 + sum(u > cp(1:end-1), 2);
    ag.income = reshape(ap.income(ag.tier), [], 1);
    w = exp(ap.wealth_mu + ap.wealth_sigma * randn(rs, nA, 1));
    w(ag.type < 0) = w(ag.type < 0) * ap.green_wealth_ratio;
    ag.wealth0 = w;
    ag.params = ap;
end

function ap = default_agent_params(ap)
    d = struct('wealth_mu', 0, 'wealth_sigma', 0.5, 'green_wealth_ratio', 1, ...
        'tier_p', [1 1 1] / 3, 'income', [0.005 0.010 0.020], ...
        'move_cost', 0.25, 'couple', false);
    f = fieldnames(d);
    for k = 1:numel(f)
        if ~isfield(ap, f{k}), ap.(f{k}) = d.(f{k}); end
    end
    if numel(ap.income) ~= numel(ap.tier_p)
        error('init_agents:tiers', 'income and tier_p must have the same length.');
    end
end
