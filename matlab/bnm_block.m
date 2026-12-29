function B = bnm_block(snap, N, bc_mask, rows, cols)
%BNM_BLOCK  Red and green density trajectories inside one lattice block
%   B = BNM_BLOCK(snap, N, bc_mask, rows, cols)
%   snap       N*N x Tlen lattice snapshots
%   rows,cols  block indices, toroidal windows from TORUS_WINDOW
%   B.rhoR     1 x Tlen red share of the block cells
%   B.rhoG     1 x Tlen green share
%   B.rho_max  mobile fraction of the block, largest attainable rhoR + rhoG
%   whole-lattice densities fixed by the dynamics, hence a block
    if isempty(bc_mask), bc_mask = false(N, N); end
    blk = false(N, N);
    blk(rows, cols) = true;
    nBlk = nnz(blk);
    S = snap(blk(:), :);
    B = struct('rhoR', sum(S == 1, 1) / nBlk, 'rhoG', sum(S == -1, 1) / nBlk, ...
        'rho_max', nnz(blk & ~logical(bc_mask)) / nBlk);
end
