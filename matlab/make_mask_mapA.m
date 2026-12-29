function make_mask_mapA(png_path, out_dir)
%MAKE_MASK_MAPA  Baltimore mask from the heavy survey boundary on Map A of the 1941 survey.
%   MAKE_MASK_MAPA(png_path, out_dir) reads the native 600 dpi Map A scan written by
%   scripts/export_scan_image_p2.py, keeps the heavy lines, fills the two survey areas from
%   seeds at the labels of listed tracts, keeps the heavy line bordering the filled areas,
%   places its skeleton on the 50x50 grid of BmoreCity1941 with one uniform scale inside the
%   extent of the current outlines, and writes mask_mapA.mat and fig_mask_compare.png/.pdf.
%   Requires the Image Processing Toolbox.
N = 50;
ROI = [1630 2080 3390 3700];   % x0 y0 x1 y1, scan pixels around both survey areas
R_OPEN = 9;                    % px, drops strokes under 19 px wide
MIN_AREA = 6000;               % px, drops label fragments
MIN_BRANCH = 80;               % px, prunes skeleton spurs near 2 cells
R_EDGE = 30;                   % px, heavy-line width band next to a survey area
% ROI row, col of OCR label centers; west 17-1 17-2 18-2 19-2 16-1 21-1 23-1 22-2, east 5-2 7-4 3-2 2-3
SEEDS = [593 702; 489 602; 701 466; 745 338; 543 464; 1075 708; 1153 832; 927 776; ...
    611 1096; 437 1346; 903 1190; 955 1402];
OUTSIDE = [1103 434];          % label of tract 21-2, absent from the survey list
FRAME = [8 44 6 39];           % rows and cols of the current outlines, top line and harbor band excluded
ORANGE = [0.8500 0.3250 0.0980];
BLUE = [0 0.4470 0.7410];

scan = imread(png_path);
ink = scan(ROI(2):ROI(4), ROI(1):ROI(3)) < 128;
heavy = bwareaopen(imopen(ink, strel('disk', R_OPEN)), MIN_AREA);
area = imfill(heavy, SEEDS) & ~heavy;
assert(~area(OUTSIDE(1), OUTSIDE(2)), 'make_mask_mapA:leak', 'fill reached tract 21-2');
assert(~any([area(1, :), area(end, :), area(:, 1)', area(:, end)']), 'make_mask_mapA:leak', 'fill reached ROI edge');
edge = heavy & imdilate(area, strel('disk', R_EDGE));
[r, c] = find(bwskel(edge, 'MinBranchLength', MIN_BRANCH));
scale = min((FRAME(2) - FRAME(1)) / (max(r) - min(r)), (FRAME(4) - FRAME(3)) / (max(c) - min(c)));
gr = round((FRAME(1) + FRAME(2)) / 2 + scale * (r - (min(r) + max(r)) / 2));
gc = round((FRAME(3) + FRAME(4)) / 2 + scale * (c - (min(c) + max(c)) / 2));
assert(all(gr >= 1 & gr <= N & gc >= 1 & gc <= N), 'make_mask_mapA:offGrid', 'cell off grid');
BmoreMapA1941 = false(N);
BmoreMapA1941(sub2ind([N N], gr, gc)) = true;
current = load_case_mask('baltimore', N);

save(fullfile(out_dir, 'mask_mapA.mat'), 'BmoreMapA1941', 'ROI', 'R_OPEN', 'MIN_AREA', 'MIN_BRANCH', 'R_EDGE', 'SEEDS', 'OUTSIDE', ...
    'FRAME', 'scale', '-v7');
fprintf('cells current %d, Map A %d, shared %d, current only %d, Map A only %d\n', nnz(current), ...
    nnz(BmoreMapA1941), nnz(current & BmoreMapA1941), nnz(current & ~BmoreMapA1941), ...
    nnz(~current & BmoreMapA1941));
fprintf('skeleton %d x %d px, width/height Map A %.2f, current frame %.2f, scale %.4f cells/px\n', ...
    max(c) - min(c), max(r) - min(r), (max(c) - min(c)) / (max(r) - min(r)), ...
    (FRAME(4) - FRAME(3)) / (FRAME(2) - FRAME(1)), scale);
fprintf('Map A cells rows %d-%d, cols %d-%d\n', min(gr), max(gr), min(gc), max(gc));

fig = figure('Units', 'inches', 'Position', [1 1 7.16 2.6], 'Color', 'w', 'Visible', 'off');
t = tiledlayout(fig, 1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
rgb = repmat(1 - 0.3 * ink, 1, 1, 3);
for k = 1:3
    ch = rgb(:, :, k);
    ch(area & ~ink) = 1 - 0.25 * (1 - BLUE(k));
    ch(edge) = ORANGE(k);
    rgb(:, :, k) = ch;
end
ax = nexttile(t);
image(ax, rgb);
frame_axes(ax, 'Map A survey edge');
tile(nexttile(t), current, sprintf('Current (%d)', nnz(current)));
tile(nexttile(t), BmoreMapA1941, sprintf('Map A (%d)', nnz(BmoreMapA1941)));
ax = nexttile(t);
L = 1 + (current & BmoreMapA1941) + 2 * (current & ~BmoreMapA1941) + 3 * (~current & BmoreMapA1941);
image(ax, kron(L, ones(16)));
colormap(ax, [1 1 1; 0 0 0; ORANGE; BLUE]);
frame_axes(ax, 'Overlay');
hold(ax, 'on');
swatch = [0 0 0; ORANGE; BLUE];
names = {'Both', 'Current only', 'Map A only'};
h = gobjects(1, 3);
for k = 1:3
    h(k) = patch(ax, NaN, NaN, swatch(k, :), 'DisplayName', names{k});
end
lg = legend(ax, h, 'Orientation', 'horizontal', 'FontName', 'Helvetica', 'FontSize', 10);
lg.Layout.Tile = 'south';
exportgraphics(fig, fullfile(out_dir, 'fig_mask_compare.png'), 'Resolution', 400);
exportgraphics(fig, fullfile(out_dir, 'fig_mask_compare.pdf'), 'ContentType', 'vector');
close(fig);
end

function tile(ax, m, ttl)
image(ax, kron(double(~m), ones(16)) + 1);
colormap(ax, [0 0 0; 1 1 1]);
frame_axes(ax, ttl);
end

function frame_axes(ax, ttl)
axis(ax, 'image');
set(ax, 'XTick', [], 'YTick', [], 'Box', 'on', 'LineWidth', 0.5);
title(ax, ttl, 'FontName', 'Helvetica', 'FontSize', 11, 'FontWeight', 'bold');
end
