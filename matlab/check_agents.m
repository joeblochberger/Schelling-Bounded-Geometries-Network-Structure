function [pass, R] = check_agents(seeds, Kmax)
%CHECK_AGENTS  Verification of agent tracking in SCHELLING_MASTER
%   [pass, R] = CHECK_AGENTS(seeds, Kmax)
%   runs  every boundary case, T = 0.30, 0.50, 0.70, each seed (default 1:3),
%         50 x 50 lattice, Kmax steps (default 300)
%     A1  lattice with tracking bit-identical to lattice without
%     A2  every agent on a distinct occupied cell, each snapshot
%     A3  agent color equal to the lattice value at its cell, each snapshot
%     A4  movers into snapshot t+1 identical to agents unhappy at t (uncoupled)
%     A5  per-agent unhappy counts equal to unh_ts and COUNT_UNHAPPY
%     A6  same-type fractions equal to a direct loop over Moore neighbors
%     A7  wealth equal to wealth0 + steps*income - move_cost*cumulative moves
%     A8  coupled rule: no mover below move_cost, some unhappy agents held
%     A9  lattice unchanged by other attribute parameters
%     A10 group counts sum to nA, group means equal direct means, labels
%         consistent with colors
%     A11 repeat run with the same seed identical
%   R     table of check, n_runs, n_fail
%   pass  true when every check passes
    if nargin < 1 || isempty(seeds), seeds = 1:3; end
    if nargin < 2 || isempty(Kmax), Kmax = 300; end
    here = fileparts(mfilename('fullpath')); addpath(here);
    names = arrayfun(@(k) sprintf('A%d', k), 1:11, 'UniformOutput', false);
    nrun = 0; nfail = zeros(1, 11);
    N = 50;
    for c = {'baltimore', 'donut', 'shapes', 'cells'}
        for T = [0.30 0.50 0.70]
            for s = seeds(:)'
                args = {'case', c{1}, 'T', T, 'N', N, 'Kmax', Kmax, 'seed', s, 'modal', false};
                r0 = schelling_master(args{:});
                r1 = schelling_master(args{:}, 'track_agents', true);
                ag = r1.agents; Tlen = size(r1.AOT, 1); nA = numel(ag.id);
                snap = reshape(permute(r1.AOT, [2 3 1]), N*N, Tlen);
                bc = logical(r1.bc_mask);
                ok = false(1, 11);

                ok(1) = isequal(r0.AOT, r1.AOT) && isequal(r0.unh_ts, r1.unh_ts);
                pos = double(ag.pos);
                ok(2) = all(all(diff(sort(pos, 1), 1, 1) > 0)) && nnz(abs(snap) == 1) == nA * Tlen;
                ok(3) = isequal(snap(pos + (0:Tlen-1) * N*N), repmat(ag.type, 1, Tlen));
                ok(4) = isequal(ag.moved(:, 2:end), ag.unhappy(:, 1:end-1)) && ~any(ag.moved(:, 1));
                ok(5) = isequal(sum(ag.unhappy(:, 1:end-1), 1), r1.unh_ts(2:end)) && ...
                    sum(ag.unhappy(:, 1)) == r1.unh_ts(1) && ...
                    sum(ag.unhappy(:, end)) == count_unhappy(reshape(snap(:, end), N, N), T, bc, N);
                ok(6) = local_same_ok(snap, ag, N, unique([1, ceil(Tlen/2), Tlen]));
                cost = ag.params.move_cost;
                Wx = ag.wealth0 + (0:Tlen-1) .* ag.income - cost * cumsum(ag.moved, 2);
                ok(7) = max(abs(Wx(:) - ag.wealth(:))) < 1e-9;

                r2 = schelling_master(args{:}, 'track_agents', true, ...
                    'agent_params', struct('couple', true, 'move_cost', 1.2));
                a2 = r2.agents; c2 = a2.params.move_cost;
                ok(8) = all(all(~a2.moved(:, 2:end) | a2.wealth(:, 1:end-1) >= c2)) && ...
                    any(any(a2.unhappy(:, 1:end-1) & ~a2.moved(:, 2:end))) && min(a2.wealth(:)) > 0;

                r3 = schelling_master(args{:}, 'track_agents', true, 'agent_params', ...
                    struct('tier_p', [0.6 0.3 0.1], 'wealth_sigma', 1, 'green_wealth_ratio', 0.5));
                ok(9) = isequal(r3.AOT, r1.AOT) && ~isequal(r3.agents.wealth0, ag.wealth0);

                Tb = agent_table(ag, N, bc);
                [G, g] = group_agents(Tb, {'label', 'tier'});
                d = arrayfun(@(k) abs(mean(Tb.n_moves(g == k)) - G.n_moves_mean(k)), 1:height(G));
                ok(10) = sum(G.n) == nA && max(d) < 1e-12 && ...
                    isequal(strcmp(Tb.label, 'red'), Tb.type == 1);

                r4 = schelling_master(args{:}, 'track_agents', true);
                ok(11) = isequal(r4.AOT, r1.AOT) && isequaln(r4.agents, ag);

                nrun = nrun + 1; nfail = nfail + ~ok;
                if ~all(ok)
                    fprintf('FAIL %s T=%.2f seed %d: %s\n', c{1}, T, s, strjoin(names(~ok), ' '));
                end
            end
        end
    end
    R = table(names', repmat(nrun, 11, 1), nfail', 'VariableNames', {'check', 'n_runs', 'n_fail'});
    pass = all(nfail == 0);
    disp(R);
    fprintf('check_agents: %d of %d checks pass\n', nnz(nfail == 0), numel(nfail));
end

function ok = local_same_ok(snap, ag, N, tlist)
    ok = true;
    for t = tlist
        g = reshape(snap(:, t), N, N);
        for i = 1:numel(ag.id)
            [r, c] = ind2sub([N N], double(ag.pos(i, t)));
            nb = g(mod(r-2:r, N) + 1, mod(c-2:c, N) + 1); nb(2, 2) = 0;
            tot = sum(abs(nb(:)) == 1);
            if tot == 0
                ok = ok && isnan(ag.same(i, t));
            else
                ok = ok && abs(double(ag.same(i, t)) - sum(nb(:) == g(r, c)) / tot) < 1e-6;
            end
        end
    end
end
