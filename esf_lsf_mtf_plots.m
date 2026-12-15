%% ESF / LSF / MTF from a point target, for 6, 16, 32 and 64 active elements
% Recreates esf_lsf_mtf_16mm.png as two figures:
%   Figure 1 - lateral ESF, LSF, MTF   (panels a, b, c)
%   Figure 2 - axial   ESF, LSF, MTF   (panels d, e, f)
%
% Each .mat file holds one variable, aa: a log-compressed B-mode image in dB
% (0 to -60 dB), 4286 axial samples x 128 A-lines.
% Requires base MATLAB R2019b or later (tiledlayout); exportgraphics needs R2020a.

clear; close all;

%% ---- settings -----------------------------------------------------------
dataDir = '.';                  % folder holding *elem_<N>.mat
nElems  = [6 16 32 64];

% Pixel spacing (assumed, from the earlier probe printout)
pitch_mm = 0.2618;              % A-line spacing (mm)
fs       = 100e6;               % sampling frequency (Hz)
c        = 1540;                % speed of sound (m/s)
dz_mm    = c/(2*fs) * 1e3;      % 7.7 um per sample
nyq      = 1/(2*pitch_mm);      % lateral Nyquist (cycles/mm)

% Point target used (16.5 mm depth): approximate [row col], 1-based
target  = [2143 45];
% Other targets in these images: [999 40] (7.7 mm) and [3682 49] (28.3 mm)

AXW  = 30;      % lateral LSF: sum the PSF over +-AXW samples axially
NX   = 20;      % lateral half-window (A-lines)
NZ   = 150;     % axial half-window (samples)
NPAD = 4096;    % zero-padding for the FFT

cols = [hex2rgb('#b5a000'); hex2rgb('#35b779'); hex2rgb('#31688e'); hex2rgb('#440154')];

%% ---- compute ESF / LSF / MTF for each element count ---------------------
clear L Ax                % built up as struct arrays by L(k) = ... in the loop
for k = 1:numel(nElems)
    d  = dir(fullfile(dataDir, sprintf('*elem_%d.mat', nElems(k))));
    assert(numel(d) == 1, 'Expected one file for %d elements', nElems(k));
    s  = load(fullfile(d.folder, d.name), 'aa');
    dB = double(s.aa);
    A  = 10.^(dB/20);                       % linear envelope amplitude
    nC = size(A, 2);

    % refine the peak within +-40 samples, +-4 lines
    rr = target(1)-40 : target(1)+40;
    cc = max(target(2)-4, 1) : min(target(2)+4, nC);
    [~, idx] = max(reshape(dB(rr, cc), [], 1));
    [dr, dc] = ind2sub([numel(rr) numel(cc)], idx);
    r = rr(dr);  col = cc(dc);

    cLo = max(col-NX, 1);  cHi = min(col+NX, nC);
    % speckle background: mean amplitude 100-200 samples above and below
    bg = mean([reshape(A(r-200:r-101, cLo:cHi), [], 1); ...
               reshape(A(r+100:r+199, cLo:cHi), [], 1)]);

    % lateral LSF: integrate the PSF over the axial pulse
    lsfX = sum(A(r-AXW:r+AXW, cLo:cHi), 1) - bg*(2*AXW+1);
    x    = ((cLo:cHi) - col) * pitch_mm;

    % axial LSF: integrate over the lateral -20 dB extent of the peak row
    prof = dB(r, :) - dB(r, col);
    Lc = col; while Lc > cLo && prof(Lc) > -20, Lc = Lc - 1; end
    Rc = col; while Rc < cHi && prof(Rc) > -20, Rc = Rc + 1; end
    lsfZ = sum(A(r-NZ:r+NZ, Lc:Rc), 2)' - bg*(Rc-Lc+1);
    z    = (-NZ:NZ) * dz_mm;

    L(k)  = esfLsfMtf(x, lsfX, pitch_mm, NPAD);
    Ax(k) = esfLsfMtf(z, lsfZ, dz_mm,    NPAD);
    fprintf('%2d elements: lateral FWHM %.3f mm, MTF50 %.3f cyc/mm | axial FWHM %.3f mm, MTF50 %.3f cyc/mm\n', ...
            nElems(k), L(k).fwhm, L(k).mtf50, Ax(k).fwhm, Ax(k).mtf50);
end

%% ---- Figure 1: lateral (a, b, c) ----------------------------------------
f1 = makeFigure(L, nElems, cols, 4, 2.0, 'Lateral', ...
                'Lateral', 'abc', nyq);
saveFig(f1, 'esf_lsf_mtf_lateral_matlab.png');

%% ---- Figure 2: axial (d, e, f) ------------------------------------------
f2 = makeFigure(Ax, nElems, cols, 0.6, 6, 'Axial', ...
                'Axial', 'def', []);
saveFig(f2, 'esf_lsf_mtf_axial_matlab.png');

%% ======================= local functions =================================
function out = esfLsfMtf(x, lsf, d, npad)
    % LSF (clipped at 0) -> ESF (cumulative, 0..1) and MTF (|FFT|, 1 at f = 0)
    lsf = max(lsf(:)', 0);
    esf = cumsum(lsf); esf = esf / esf(end);
    M   = abs(fft(lsf, npad)); M = M(1:npad/2+1); M = M / M(1);
    f   = (0:npad/2) / (npad*d);
    out.x = x; out.lsf = lsf / max(lsf); out.esf = esf; out.f = f; out.M = M;
    out.fwhm  = fwhmInterp(x, out.lsf);
    out.mtf50 = firstBelow(f, M, 0.5);
end

function w = fwhmInterp(x, y)
    [~, i0] = max(y);
    l = i0; while l > 1 && y(l) > 0.5, l = l - 1; end
    r = i0; while r < numel(y) && y(r) > 0.5, r = r + 1; end
    xl = x(l)   + (0.5 - y(l))   * (x(l+1) - x(l))   / (y(l+1) - y(l));
    xr = x(r-1) + (0.5 - y(r-1)) * (x(r)   - x(r-1)) / (y(r)   - y(r-1));
    w = xr - xl;
end

function f0 = firstBelow(f, M, lvl)
    i = find(M < lvl, 1);
    if isempty(i), f0 = NaN; return; end
    f0 = f(i-1) + (lvl - M(i-1)) * (f(i) - f(i-1)) / (M(i) - M(i-1));
end

function fig = makeFigure(S, nElems, cols, xl, fl, lab, head, letters, nyq)
    fig = figure('Units', 'inches', 'Position', [1 1 7.2 2.7], 'Color', 'w');
    t = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(t, head, 'FontSize', 10);
    ylabs = {'ESF', 'LSF', 'MTF'};
    for p = 1:3
        ax = nexttile(t); hold(ax, 'on');
        for k = 1:numel(nElems)
            switch p
                case 1, xx = S(k).x; yy = S(k).esf;
                case 2, xx = S(k).x; yy = S(k).lsf;
                case 3, xx = S(k).f; yy = S(k).M;
            end
            plot(ax, xx, yy, 'Color', cols(k,:), 'LineWidth', 1.3, ...
                 'DisplayName', sprintf('%d', nElems(k)));
        end
        if p < 3
            xlim(ax, [-xl xl]); xlabel(ax, sprintf('%s position (mm)', lab));
        else
            xlim(ax, [0 fl]); xlabel(ax, 'Spatial frequency (cycles/mm)');
            yline(ax, 0.5, 'Color', [0.69 0.69 0.69], 'LineWidth', 0.6, 'HandleVisibility', 'off');
            if ~isempty(nyq)
                xline(ax, nyq, '--', 'Color', [0.42 0.42 0.42], 'LineWidth', 0.8, 'HandleVisibility', 'off');
                text(ax, nyq - 0.04, 0.9, 'Nyquist', 'HorizontalAlignment', 'right', ...
                     'FontSize', 7, 'Color', [0.42 0.42 0.42]);
            end
        end
        ylim(ax, [-0.03 1.05]); ylabel(ax, ylabs{p});
        set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 8, 'LineWidth', 0.8);
        text(ax, -0.22, 1.08, letters(p), 'Units', 'normalized', ...
             'FontWeight', 'bold', 'FontSize', 10);
        if p == 1
            lg = legend(ax, 'Location', 'southeast', 'Box', 'off', 'FontSize', 7);
            lg.Title.String = 'Active elements';
        end
    end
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
