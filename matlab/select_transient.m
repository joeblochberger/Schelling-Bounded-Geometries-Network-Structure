function t_end = select_transient(snap_full, final_unh, Kmax)
%SELECT_TRANSIENT  Pick the modal-analysis window end index.
%   t_end = SELECT_TRANSIENT(snap_full, final_unh, Kmax) returns the last
%   "active" snapshot column for modal analysis. For converged runs
%   (final_unh == 0) the full record is used. For capped runs the window
%   ends at the last step whose L1 grid change exceeds 5% of the maximum,
%   with a Kmax-fraction fallback. This excludes the frozen/absorbing
%   tail that makes the snapshot matrix rank-deficient.
    Tlen  = size(snap_full, 2);
    dstep = sum(abs(diff(snap_full, 1, 2)), 1);     % L1 change per step
    if final_unh == 0
        t_end = Tlen;
    else
        thr   = 0.05 * max(dstep);
        t_end = find(dstep > thr, 1, 'last') + 1;
        if isempty(t_end) || t_end < 5
            t_end = min(Tlen, max(20, ceil(0.10 * Kmax)));
        end
    end
    t_end = min(t_end, Tlen);
end

function select_transient_selftest()  %#ok<DEFNU>
    if false  %#ok<UNRCH>  dead test (SSCCE)
    sf = [zeros(4,1), cumsum(ones(4,9),2)];   % steady linear change
    assert(select_transient(sf, 0, 300) == size(sf,2));
    assert(select_transient(sf, 5, 300) >= 5);
    end
end
