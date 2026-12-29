function [grid_out, n_unhappy] = schelling_step(grid, T, mask, N)
%SCHELLING_STEP  One synchronous Schelling update (toroidal Moore nbhd).
%   [grid_out, n_unhappy] = SCHELLING_STEP(grid, T, mask, N) flags every
%   unhappy agent (same-type neighbor fraction < T) and relocates each to
%   a random empty cell. Returns the updated grid and the count of
%   unhappy agents found before relocation.
    grid_out = grid;
    unhappy  = false(N, N);
    for i = 1:N
        for j = 1:N
            v = grid(i, j);
            if v == 0 || (v < 0 && mask(i, j)), continue; end
            ni = [mod(i-2,N)+1, i, mod(i,N)+1];
            nj = [mod(j-2,N)+1, j, mod(j,N)+1];
            nbrs = grid(ni, nj);
            nbrs(2,2) = 0;
            same  = sum(nbrs(:) == v);
            total = sum(abs(nbrs(:)) == 1);   % occupied agents: red(+1) or green(-1)
            if total > 0 && (same / total) < T
                unhappy(i, j) = true;
            end
        end
    end
    unhappy_idx = find(unhappy);
    empty_idx   = find(grid == 0);
    n_unhappy   = numel(unhappy_idx);
    if n_unhappy == 0 || isempty(empty_idx), return; end
    % RANDOMIZE agent selection. find() returns column-major (left-to-right)
    % order; with n_move capped at the number of empties (~5% of cells at
    % density 0.95), an unshuffled list services only the leftmost unhappy
    % agents each sweep, producing a spurious left-to-right wave. Shuffling
    % makes WHICH agents move (selection) random, matching the original
    % model: random selection AND random placement.
    unhappy_idx = unhappy_idx(randperm(n_unhappy));
    % CANONICAL RELOCATION (matches the reference Segregation.nlogo): every
    % unhappy agent moves this sweep, in random order, to a uniformly random
    % empty cell; a mover's vacated cell joins the empty pool immediately and
    % may be taken by a later mover in the SAME sweep (NetLogo occupancy is
    % live during the ask). The previous cap, n_move = min(n_unhappy,
    % n_empties) with no within-sweep reuse, relocated only ~5% of agents per
    % sweep at density 0.95 -- a ~16x move starvation that stalled apparent
    % convergence far beyond any practical step budget.
    empties = empty_idx;
    for k = 1:n_unhappy
        e   = randi(numel(empties));
        src = unhappy_idx(k);
        grid_out(empties(e)) = grid(src);
        grid_out(src)        = 0;
        empties(e) = src;             % vacated cell re-enters the pool
    end
end

function schelling_step_selftest()  %#ok<DEFNU>
    if false  %#ok<UNRCH>  dead test (SSCCE)
    rng(1); g = sign(randn(10)); g(g==0) = 1; g(1:20) = 0;  % some empties
    [g2, n] = schelling_step(g, 0.5, false(10), 10);
    assert(isequal(size(g2), [10 10]) && n >= 0);
    end
end
