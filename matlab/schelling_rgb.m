function rgb = schelling_rgb(frame)
%SCHELLING_RGB  Map a Schelling lattice frame to an RGB image.
%   rgb = SCHELLING_RGB(frame) converts an NxN lattice (encoding
%   +1=red, -1=green, 0=empty, -0.5=immovable) to an NxNx3 RGB array
%   for display or movie frames.
    cmap = [0.95 0.95 0.95;   % 1 empty     (light gray)
            0.85 0.20 0.20;   % 2 red
            0.30 0.69 0.31;   % 3 green
            0.30 0.30 0.30];  % 4 immovable (dark gray)
    idx = ones(size(frame));            % default empty
    idx(frame ==  1) = 2;
    idx(frame == -1) = 3;
    idx(frame < -0.1 & frame > -0.9) = 4;
    rgb = ind2rgb(idx, cmap);
end

function schelling_rgb_selftest()  %#ok<DEFNU>
    if false  %#ok<UNRCH>  dead test (SSCCE)
    frame = [1 -1; 0 -0.5];
    rgb = schelling_rgb(frame);
    assert(isequal(size(rgb), [2 2 3]));
    assert(all(abs(squeeze(rgb(1,1,:))' - [0.85 0.20 0.20]) < 1e-9)); % red
    assert(all(abs(squeeze(rgb(1,2,:))' - [0.30 0.69 0.31]) < 1e-9)); % green
    end
end
