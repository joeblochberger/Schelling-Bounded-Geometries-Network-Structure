function bnm_portrait_update(h, upto)
%BNM_PORTRAIT_UPDATE  Redraw a BNM_PORTRAIT trajectory through sample upto
%   BNM_PORTRAIT_UPDATE(h, upto)
%   h     handle struct from BNM_PORTRAIT, data in h.data
%   upto  last sample drawn, stop square moved there
%   per-frame update for movies, no full redraw, legend untouched
    d = h.data;
    m = max(1, min(numel(d.x), round(upto)));
    set(h.traj, 'XData', [d.x(1:m)'; NaN], 'YData', [d.y(1:m)'; NaN], 'CData', [d.t(1:m)'; NaN]);
    i = 1 + round((size(d.cmap, 1) - 1) * (d.t(m) - d.tl(1)) / (d.tl(2) - d.tl(1)));
    set(h.stop, 'XData', d.x(m), 'YData', d.y(m), ...
        'MarkerFaceColor', d.cmap(max(1, min(size(d.cmap, 1), i)), :));
end
