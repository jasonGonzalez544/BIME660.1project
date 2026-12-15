%% FWHM of point targets vs depth: focus series and aperture series
% Replicates fwhm_comparison.png (lateral FWHM vs depth, Tx focus 25/35/45/55 mm)
% and fwhm_vs_aperture.png (lateral FWHM vs depth, 6/16/32/64 active elements).
%
% Each .mat file holds one variable, aa: a log-compressed B-mode image in dB
% (0 to -60 dB), 8052 axial samples x 192 A-lines.
% Requires base MATLAB R2018a or later (movmax, legend NumColumns);
% exportgraphics needs R2020a (falls back to print otherwise).

clear; close all;

%% ---- settings -----------------------------------------------------------
dataDir  = 'C:\Users\jason\Desktop\medimageproj';                 % folder holding the .mat files
foci     = [25 35 45 55];       % mm, files *L15_<f>mm_contrast.mat
nElems   = [6 16 32 64];        % files *L15_<n>elem_contrast.mat

% Probe / acquisition parameters (from the simulation printout)
pitch_mm = 0.2618;              % element pitch = A-line spacing (192 elements / 192 lines)
f0       = 10e6;                % centre frequency (Hz)
fs       = 100e6;               % sampling frequency (Hz)
lambda_mm = pitch_mm / 1.700;   % pitch / wavelength = 1.700  ->  0.154 mm
c        = lambda_mm*1e-3 * f0; % speed of sound -> 1540 m/s
dz_mm    = c/(2*fs) * 1e3;      % axial spacing per sample (two-way) -> 7.7 um
fprintf('lambda = %.4f mm, c = %.1f m/s, dz = %.3f um/sample, dx = %.4f mm/line\n', ...
        lambda_mm, c, dz_mm*1e3, pitch_mm);

%% ---- locate the 15 point targets once, on the 35 mm focus image ---------
ref = loadImage(dataDir, sprintf('*L15_%dmm_contrast.mat', 35));
% 2-D running max: +-100 samples axially, +-4 lines laterally
mx  = movmax(movmax(ref, [100 100], 1), [4 4], 2);
pk  = (ref == mx) & (ref > -20);
pk([1:1000, 7000:end], :) = false;      % ignore near-field clutter and the deep floor
[R0, C0] = find(pk);
[R0, order] = sort(R0); C0 = C0(order);
fprintf('found %d targets\n', numel(R0));

%% ---- measure FWHM in each experiment ------------------------------------
focLat = measureSeries(dataDir, 'L15_%dmm_contrast.mat',   foci,   R0, C0);
apLat  = measureSeries(dataDir, 'L15_%delem_contrast.mat', nElems, R0, C0);

% convert to mm (row index is 1-based: sample 1 = depth 0)
focDepth = (focLat.row - 1) * dz_mm;   focFWHM = focLat.lat * pitch_mm;
apDepth  = (apLat.row  - 1) * dz_mm;   apFWHM  = apLat.lat  * pitch_mm;
focAx    = focLat.ax * dz_mm;          apAx    = apLat.ax  * dz_mm;   %#ok<NASGU> axial FWHM (mm)

%% ---- plot 1: focus series -----------------------------------------------
colsF = [hex2rgb('#440154'); hex2rgb('#31688e'); hex2rgb('#35b779'); hex2rgb('#b5a000')];
mkF   = {'o','s','^','d'};

f1 = figure('Units','inches','Position',[1 1 5.0 3.3],'Color','w');
ax1 = axes(f1); hold(ax1,'on');
for k = 1:numel(foci)
    plot(ax1, focDepth(:,k), focFWHM(:,k), ['-' mkF{k}], 'Color', colsF(k,:), ...
         'MarkerFaceColor', colsF(k,:), 'MarkerSize', 5, 'LineWidth', 1.2, ...
         'DisplayName', sprintf('%d mm', foci(k)));
end
xlim(ax1, [10 57]); ylim(ax1, [0.4 2.05]);
yl = ylim(ax1);          % call this after ylim(...) has been set
bw = 1.0;                % bar width in mm (centred on each focal depth)
for k = 1:numel(foci)    % translucent bars mark each transmit focal depth
    hb = patch(ax1, foci(k) + bw/2*[-1 1 1 -1], [yl(1) yl(1) yl(2) yl(2)], colsF(k,:), ...
               'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    uistack(hb, 'bottom');   % keep the bars behind the data lines
end
xlabel(ax1, 'Target depth (mm)'); ylabel(ax1, 'Lateral FWHM (mm)');
title(ax1, 'Lateral FWHM vs Focal Depth');
lg1 = legend(ax1, 'Location', 'northwest', 'Box', 'off');
lg1.Title.String = 'Focus Depth';
styleAxes(ax1);
saveFig(f1, 'US_focal_fwhm_comparison_matlab.png');

%% ---- plot 2: aperture series --------------------------------------------
colsA = [hex2rgb('#b5a000'); hex2rgb('#35b779'); hex2rgb('#31688e'); hex2rgb('#440154')];
mkA   = {'d','^','s','o'};

f2 = figure('Units','inches','Position',[1 1 5.0 3.3],'Color','w');
ax2 = axes(f2); hold(ax2,'on');
for k = 1:numel(nElems)
    plot(ax2, apDepth(:,k), apFWHM(:,k), ['-' mkA{k}], 'Color', colsA(k,:), ...
         'MarkerFaceColor', colsA(k,:), 'MarkerSize', 5, 'LineWidth', 1.2, ...
         'DisplayName', sprintf('%d', nElems(k)));
end
set(ax2, 'YScale', 'log', 'YMinorTick', 'off');
yt = [0.3 0.5 1 2 3 5];
set(ax2, 'YTick', yt, 'YTickLabel', arrayfun(@num2str, yt, 'UniformOutput', false));
xlim(ax2, [10 50]); ylim(ax2, [0.32 7]);
xlabel(ax2, 'Target depth (mm)'); ylabel(ax2, 'Lateral FWHM (mm)');
title(ax2, 'Lateral FWHM Vs Aperture Size');
lg2 = legend(ax2, 'Location', 'southeast', 'Box', 'off', 'NumColumns', 4);
lg2.Title.String = 'Active elements';
styleAxes(ax2);
saveFig(f2, 'us_fwhm_vs_aperture_matlab.png');

%% ---- print the tables ---------------------------------------------------
disp('Lateral FWHM (mm), focus series (rows = targets shallow->deep):');
disp(array2table(round(focFWHM,3), 'VariableNames', compose('F%dmm', foci)));
disp('Lateral FWHM (mm), aperture series:');
disp(array2table(round(apFWHM,3),  'VariableNames', compose('N%d', nElems)));

%% ======================= local functions =================================
function a = loadImage(dataDir, pattern)
    % Load variable aa from the one file matching pattern (tolerates prefixes).
    d = dir(fullfile(dataDir, pattern));
    assert(numel(d) == 1, 'Expected one file matching %s, found %d', pattern, numel(d));
    s = load(fullfile(d.folder, d.name), 'aa');
    a = double(s.aa);
end

function out = measureSeries(dataDir, nameFmt, values, R0, C0)
    % For each file in the series, refine every target peak and measure the
    % -6 dB widths along the row (lateral, lines) and column (axial, samples).
    nT = numel(R0); nV = numel(values);
    out.row = nan(nT, nV); out.col = nan(nT, nV);
    out.lat = nan(nT, nV); out.ax  = nan(nT, nV);
    for v = 1:nV
        a = loadImage(dataDir, ['*' sprintf(nameFmt, values(v))]);
        for t = 1:nT
            rr = R0(t)-60 : R0(t)+60;  cc = C0(t)-4 : C0(t)+4;
            win = a(rr, cc);
            [~, idx] = max(win(:));
            [dr, dc] = ind2sub(size(win), idx);
            r = rr(dr); c = cc(dc);
            out.row(t,v) = r;  out.col(t,v) = c;
            out.lat(t,v) = fwhm1d(a(r,:), c, -6, 60);
            out.ax(t,v)  = fwhm1d(a(:,c), r, -6, 60);
        end
    end
end

function w = fwhm1d(p, i0, thr, maxw)
    % Width (in samples) of the region around index i0 where profile p (dB)
    % stays above p(i0)+thr, with linear interpolation of both crossings.
    p = p(:) - p(i0);
    i = i0;
    while i > 1 && p(i) > thr && (i0 - i) < maxw, i = i - 1; end
    if p(i) <= thr, xl = i + (thr - p(i)) / (p(i+1) - p(i)); else, xl = NaN; end
    i = i0;
    while i < numel(p) && p(i) > thr && (i - i0) < maxw, i = i + 1; end
    if p(i) <= thr, xr = (i-1) + (thr - p(i-1)) / (p(i) - p(i-1)); else, xr = NaN; end
    w = xr - xl;
end

function rgb = hex2rgb(h)
    rgb = sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
end

function styleAxes(ax)
    set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 9, 'LineWidth', 0.8);
    ax.Title.HorizontalAlignment = 'left';
    ax.Title.Units = 'normalized';
    ax.Title.Position(1) = 0;
end

function saveFig(f, name)
    if exist('exportgraphics', 'file')
        exportgraphics(f, name, 'Resolution', 400);
    else
        print(f, name, '-dpng', '-r400');
    end
end