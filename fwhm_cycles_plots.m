%% Axial and lateral FWHM of point targets vs depth, for 1-10 excitation cycles
% Recreates fwhm_vs_cycles.png: (a) axial FWHM, (b) lateral FWHM, one line per
% excitation cycle count, plotted against target depth.
%
% Each .mat file holds one variable, aa: a log-compressed B-mode image in dB
% (0 to -60 dB), 8052 axial samples x 192 A-lines.
% Files: *L15_<C>cycles_contrast.mat with C written as 1p0, 1p5, 3p0, 7p0, 10p0.
% Requires base MATLAB R2019b or later (movmax, tiledlayout); exportgraphics needs R2020a.

clear; close all;

%% ---- settings -----------------------------------------------------------
dataDir = '.';                          % folder holding the .mat files
cycles  = [1 1.5 3 7 10];               % excitation cycles
refCyc  = 1.5;                          % series whose target depths set the x-axis

pitch_mm  = 0.2618;                     % element pitch = A-line spacing
f0        = 10e6;                       % centre frequency (Hz)
fs        = 100e6;                      % sampling frequency (Hz)
lambda_mm = pitch_mm / 1.700;           % pitch / wavelength = 1.700 -> 0.154 mm
c         = lambda_mm*1e-3 * f0;        % 1540 m/s
dz_mm     = c/(2*fs) * 1e3;             % 7.7 um per sample
fprintf('lambda = %.4f mm, c = %.1f m/s, dz = %.3f um/sample, dx = %.4f mm/line\n', ...
        lambda_mm, c, dz_mm*1e3, pitch_mm);

%% ---- find targets and measure FWHM in each image ------------------------
nC = numel(cycles);
rows = []; latF = []; axF = [];
for k = 1:nC
    a = loadImage(dataDir, sprintf('*L15_%scycles_contrast.mat', cycTag(cycles(k))));

    % targets: local maxima above -20 dB in a +-100 sample x +-4 line window
    mx = movmax(movmax(a, [100 100], 1), [4 4], 2);
    pk = (a == mx) & (a > -20);
    pk([1:1001, 7000:end], :) = false;          % ignore near-field clutter and deep floor
    [R, Cc] = find(pk);
    [R, o] = sort(R); Cc = Cc(o);
    if k == 1
        nT = numel(R);
        rows = nan(nT, nC); latF = nan(nT, nC); axF = nan(nT, nC);
    end
    assert(numel(R) == nT, 'Found %d targets for %g cycles, expected %d', numel(R), cycles(k), nT);

    for t = 1:nT
        r = R(t); cl = Cc(t);
        rows(t,k) = r;
        latF(t,k) = fwhm1d(a(r,:),  cl, -6, 200) * pitch_mm;   % lateral (mm)
        axF(t,k)  = fwhm1d(a(:,cl), r,  -6, 200) * dz_mm;      % axial (mm)
    end
end

% x-axis: target depths from the reference series (sample 1 = depth 0), so the
% series line up even though long pulses shift the peak deeper
depth = (rows(:, cycles == refCyc) - 1) * dz_mm;
shift = (rows - rows(:, cycles == refCyc)) * dz_mm;

%% ---- print summary ------------------------------------------------------
deep = depth > 29;      % targets 8-15
fprintf('\n cycles | mean axial FWHM (mm) | deep axial (lambda) | mean lateral FWHM (mm) | peak shift (mm)\n');
for k = 1:nC
    fprintf('%6.1f  | %20.3f | %19.2f | %22.3f | %15.3f\n', cycles(k), mean(axF(:,k)), ...
            mean(axF(deep,k))/lambda_mm, mean(latF(:,k)), mean(shift(:,k)));
end

%% ---- plot ---------------------------------------------------------------
cols = [hex2rgb('#b5a000'); hex2rgb('#5ec962'); hex2rgb('#21918c'); hex2rgb('#3b528b'); hex2rgb('#440154')];
mk   = {'d', '^', 's', 'v', 'o'};
msz  = [7 6 5 5 4.5];      % shrinking markers so overlapping series stay visible

f = figure('Units', 'inches', 'Position', [1 1 7.2 2.9], 'Color', 'w');
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile(tl); hold(ax1, 'on');
ax2 = nexttile(tl); hold(ax2, 'on');
for k = 1:nC
    st = {['-' mk{k}], 'Color', cols(k,:), 'MarkerFaceColor', cols(k,:), ...
          'MarkerSize', msz(k), 'LineWidth', 1.2, 'DisplayName', sprintf('%g', cycles(k))};
    plot(ax1, depth, axF(:,k),  st{:});
    plot(ax2, depth, latF(:,k), st{:});
end
ylim(ax1, [0 0.5]); ylabel(ax1, 'Axial FWHM (mm)');
title(ax1, 'Axial', 'FontWeight', 'normal');
ylim(ax2, [0 2.1]); ylabel(ax2, 'Lateral FWHM (mm)');
title(ax2, 'Lateral', 'FontWeight', 'normal');
lg = legend(ax2, 'Location', 'northwest', 'Box', 'off', 'FontSize', 7);
lg.Title.String = 'Excitation cycles';
letters = 'ab'; axs = [ax1 ax2];
for i = 1:2
    xlim(axs(i), [10 50]); xlabel(axs(i), 'Target depth (mm)');
    set(axs(i), 'Box', 'off', 'TickDir', 'out', 'FontSize', 9, 'LineWidth', 0.8);
    text(axs(i), -0.14, 1.07, letters(i), 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 11);
end
saveFig(f, 'fwhm_vs_cycles_matlab.png');

%% ---- tables -------------------------------------------------------------
vn = compose('C%s', string(arrayfun(@cycTag, cycles, 'UniformOutput', false)));
disp('Axial FWHM (mm), rows = targets shallow->deep:');   disp(array2table(round(axF, 3),  'VariableNames', vn));
disp('Lateral FWHM (mm):');                                disp(array2table(round(latF, 3), 'VariableNames', vn));

%% ======================= local functions =================================
function s = cycTag(x)
    % 1.5 -> '1p5', 10 -> '10p0' (matches the file names)
    s = strrep(sprintf('%.1f', x), '.', 'p');
end

function a = loadImage(dataDir, pattern)
    d = dir(fullfile(dataDir, pattern));
    assert(numel(d) == 1, 'Expected one file matching %s, found %d', pattern, numel(d));
    s = load(fullfile(d.folder, d.name), 'aa');
    a = double(s.aa);
end

function w = fwhm1d(p, i0, thr, maxw)
    % Width (samples) of the region around i0 where profile p (dB) stays above
    % p(i0)+thr; both crossings linearly interpolated; NaN if none within maxw.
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

function saveFig(f, name)
    if exist('exportgraphics', 'file')
        exportgraphics(f, name, 'Resolution', 400);
    else
        print(f, name, '-dpng', '-r400');
    end
end
