function idx = frame_indices(Tlen, maxFrames)
%FRAME_INDICES  Evenly spaced frame indices for movie subsampling.
%   idx = FRAME_INDICES(Tlen, maxFrames) returns up to maxFrames unique
%   integer indices in [1, Tlen], evenly spaced, always including the
%   first and last frame. If Tlen <= maxFrames, returns 1:Tlen.
    if nargin < 2 || isempty(maxFrames), maxFrames = 100; end
    if Tlen <= maxFrames
        idx = 1:Tlen;
    else
        idx = unique(round(linspace(1, Tlen, maxFrames)));
    end
end

function frame_indices_selftest()  %#ok<DEFNU>
    if false  %#ok<UNRCH>  dead test (SSCCE)
    assert(isequal(frame_indices(5, 100), 1:5));
    idx = frame_indices(1000, 50);
    assert(numel(idx) <= 50 && idx(1) == 1 && idx(end) == 1000);
    end
end
