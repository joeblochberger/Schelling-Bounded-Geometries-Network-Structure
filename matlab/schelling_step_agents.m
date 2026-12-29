function [grid_out, id_out, n_unhappy, unhappy, same] = schelling_step_agents(grid, ids, T, N, can_move)
%SCHELLING_STEP_AGENTS  SCHELLING_STEP with agent IDs carried by each mover
%   [grid_out, id_out, n_unhappy, unhappy, same] = SCHELLING_STEP_AGENTS(grid, ids, T, N, can_move)
%   ids        NxN agent ID per occupied cell, 0 elsewhere
%   unhappy    NxN, state of GRID before relocation (see AGENT_HAPPINESS)
%   same       NxN, same-type fraction before relocation
%   n_unhappy  unhappy count before relocation
%   can_move   optional logical vector by agent ID, mover filter applied
%              after the shuffle
%   without can_move, random draws identical in number and order to
%   SCHELLING_STEP, grid_out bit-identical (CHECK_AGENTS A1)
    [unhappy, same] = agent_happiness(grid, T, N);
    grid_out = grid;
    id_out   = ids;
    unhappy_idx = find(unhappy);
    empty_idx   = find(grid == 0);
    n_unhappy   = numel(unhappy_idx);
    if n_unhappy == 0 || isempty(empty_idx), return; end
    unhappy_idx = unhappy_idx(randperm(n_unhappy));
    if nargin >= 5 && ~isempty(can_move)
        unhappy_idx = unhappy_idx(can_move(ids(unhappy_idx)));
    end
    empties = empty_idx;
    for k = 1:numel(unhappy_idx)
        e   = randi(numel(empties));
        src = unhappy_idx(k);
        dst = empties(e);
        grid_out(dst) = grid(src);
        id_out(dst)   = ids(src);
        grid_out(src) = 0;
        id_out(src)   = 0;
        empties(e) = src;             % vacated cell re-enters the pool
    end
end
