% =========================================================================
% analisis.m  --  Analisis Pengosongan Tangki (Hukum Torricelli) di MATLAB
%
% Mengulang seluruh analisis analisis.py (analitik, Euler, RK4, konvergensi,
% grid parameter, keabsahan Torricelli) lalu MEMBANDINGKAN hasilnya dengan
% keluaran Python di folder data/.
%
% Cara pakai : jalankan skrip ini dari folder proyek (yang berisi data/).
%              Python harus sudah dijalankan lebih dulu (python3 analisis.py).
% Kebutuhan  : MATLAB R2020a atau lebih baru (exportgraphics, fungsi lokal
%              di akhir skrip). Octave dapat dipakai untuk bagian numerik.
% Keluaran   : data/matlab_*.dat, data/matlab_compare.tex,
%              figures/fig8_matlab_vs_python.pdf
% =========================================================================
clear; clc; close all;

%% ------------------------------------------------------------- Parameter
g      = 9.81;            % m/s^2   gravitasi
D      = 0.50;            % m       diameter tangki
Cd     = 0.60;            % -       koefisien debit
h0     = 1.00;            % m       tinggi awal (kasus dasar)
d      = 0.010;           % m       diameter lubang (kasus dasar)
dt     = 1.0;             % s       langkah waktu (kasus dasar)
dList  = [0.005 0.010 0.020];   % m  variasi diameter lubang
hList  = [0.5 1.0 1.5];         % m  variasi tinggi awal
outDir = 'data';
figDir = 'figures';
if ~exist(outDir, 'dir'), mkdir(outDir); end
if ~exist(figDir, 'dir'), mkdir(figDir); end

%% ------------------------------------------------------------ Kasus dasar
k  = kCoeff(D, d, Cd, g, false);
te = tEmpty(D, d, h0, Cd, g, false);
n  = ceil(te / dt);
t  = dt * (0:n)';
ha = hAnalytic(t, D, d, h0, Cd, g);
he = eulerInt(k, h0, dt, n);
hr = rk4Int(k, h0, dt, n);
Qr = qOfH(hr, D, d, Cd, g);

A  = pi * D^2 / 4;
V0 = A * h0;
Vout = trapz(t, Qr);
volErrPct = 100 * abs(Vout - V0) / V0;
m = t <= 0.9 * te;
maxErrEuler = max(abs(he(m) - ha(m)));
maxErrRK4   = max(abs(hr(m) - ha(m)));

writeDat(fullfile(outDir, 'matlab_baseline.dat'), ...
    't[s] h_analitik[m] h_euler[m] h_rk4[m]', [t ha he hr]);

%% -------------------------------------------------------------- Konvergensi
tCheck = 0.5 * te;
dts = [256 128 64 32 16 8 4 2 1 0.5]';
convTab = zeros(numel(dts), 3);
for i = 1:numel(dts)
    s  = dts(i);
    ns = round(tCheck / s);
    tc = ns * s;
    hAn = hAnalytic(tc, D, d, h0, Cd, g);
    hEs = eulerInt(k, h0, s, ns);
    hRs = rk4Int(k, h0, s, ns);
    eE = abs(hEs(end) - hAn);
    eR = abs(hRs(end) - hAn);
    convTab(i, :) = [s eE max(eR, 1e-17)];
end
writeDat(fullfile(outDir, 'matlab_convergence.dat'), ...
    'dt[s] galat_euler[m] galat_rk4[m]', convTab);
pE = polyfit(log(convTab(:,1)), log(convTab(:,2)), 1);
mk = convTab(:,3) > 1e-13;
pR = polyfit(log(convTab(mk,1)), log(convTab(mk,3)), 1);
orderE = pE(1);
orderR = pR(1);

%% ------------------------------------------------------- Grid parameter 3x3
gridTe = zeros(numel(dList) * numel(hList), 3);
r = 0;
for a = 1:numel(dList)
    for b = 1:numel(hList)
        r = r + 1;
        gridTe(r, :) = [dList(a) hList(b) tEmpty(D, dList(a), hList(b), Cd, g, false)];
    end
end
writeDat(fullfile(outDir, 'matlab_grid_tempty.dat'), ...
    'd[m] h0[m] t_kosong[s]', gridTe);

%% ------------------------------------------ Keabsahan Torricelli vs Bernoulli
ratios = linspace(0.02, 0.9, 60)';
valid = zeros(numel(ratios), 4);
for i = 1:numel(ratios)
    dd = ratios(i) * D;
    tT = tEmpty(D, dd, h0, Cd, g, false);
    tB = tEmpty(D, dd, h0, Cd, g, true);
    valid(i, :) = [ratios(i) tT tB 100 * (tT - tB) / tB];
end
writeDat(fullfile(outDir, 'matlab_validity.dat'), ...
    'd_per_D t_torricelli[s] t_bernoulli[s] selisih_rel[%]', valid);

%% ------------------------------------------- Perbandingan dengan Python (.dat)
fprintf('\n=== PERBANDINGAN MATLAB vs PYTHON ===\n');
fBase = fullfile(outDir, 'baseline.dat');
fConv = fullfile(outDir, 'convergence.dat');
fGrid = fullfile(outDir, 'grid_tempty.dat');
fVal  = fullfile(outDir, 'validity.dat');
if ~all(cellfun(@(f) exist(f, 'file') == 2, {fBase, fConv, fGrid, fVal}))
    error('Berkas keluaran Python tidak ditemukan di %s. Jalankan python3 analisis.py dulu.', outDir);
end
pyB = readDat(fBase);   pyC = readDat(fConv);
pyG = readDat(fGrid);   pyV = readDat(fVal);

if size(pyB, 1) ~= numel(t)
    error('Jumlah titik waktu berbeda (Python %d, MATLAB %d). Samakan parameter.', size(pyB,1), numel(t));
end
diffEuler = max(abs(he - pyB(:,3)));
diffRK4   = max(abs(hr - pyB(:,4)));
diffAnal  = max(abs(ha - pyB(:,2)));
diffTe    = max(abs(gridTe(:,3) - pyG(:,3)));
diffValid = max(abs(valid(:,4) - pyV(:,4)));
diffConvE = max(abs(convTab(:,2) - pyC(:,2)) ./ pyC(:,2));   % relatif

fprintf('t_e dasar          : MATLAB %.2f s | Python %.2f s\n', te, tEmptyPy(pyG, d, h0));
fprintf('maks |h_anal MATLAB - Python| : %.3e m\n', diffAnal);
fprintf('maks |h_Euler MATLAB - Python|: %.3e m\n', diffEuler);
fprintf('maks |h_RK4   MATLAB - Python|: %.3e m\n', diffRK4);
fprintf('maks |t_e grid MATLAB - Python|: %.3e s\n', diffTe);
fprintf('maks |selisih Torricelli|      : %.3e %%\n', diffValid);
fprintf('maks galat relatif konvergensi Euler: %.3e\n', diffConvE);
fprintf('Orde Euler %.2f | RK4 %.2f | galat volume %.4f %%\n', orderE, orderR, volErrPct);

%% ------------------------------------------------------------ Gambar banding
fig = figure('Color', 'w', 'Position', [100 100 900 360]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile(tl);
plot(ax1, t, ha, 'k-', 'LineWidth', 2.2); hold(ax1, 'on');
plot(ax1, t, he, '-', 'LineWidth', 1.4, 'Color', [0.82 0.29 0.36]);
plot(ax1, t, hr, '-', 'LineWidth', 1.4, 'Color', [0.11 0.42 0.66]);
plot(ax1, t(1:100:end), pyB(1:100:end, 4), 's', 'MarkerSize', 5, ...
     'Color', [0.16 0.62 0.29], 'LineWidth', 1.1);
grid(ax1, 'on'); box(ax1, 'off');
xlabel(ax1, 'Waktu t (s)'); ylabel(ax1, 'Tinggi air h (m)');
title(ax1, 'Tinggi air: MATLAB dan titik Python');
lg1 = legend(ax1, {'Analitik (MATLAB)', 'Euler (MATLAB)', 'RK4 (MATLAB)', 'RK4 (Python)'}, ...
       'Location', 'northeast');

ax2 = nexttile(tl);
floorVal = 1e-17;
semilogy(ax2, t, abs(he - pyB(:,3)) + floorVal, '-', 'LineWidth', 1.6, ...
         'Color', [0.82 0.29 0.36]); hold(ax2, 'on');
semilogy(ax2, t, abs(hr - pyB(:,4)) + floorVal, '-', 'LineWidth', 1.6, ...
         'Color', [0.11 0.42 0.66]);
grid(ax2, 'on'); box(ax2, 'off');
xlabel(ax2, 'Waktu t (s)'); ylabel(ax2, '|h_{MATLAB} - h_{Python}| (m)');
title(ax2, 'Selisih MATLAB terhadap Python');
lg2 = legend(ax2, {'Euler', 'RK4'}, 'Location', 'northeast');
ylim(ax2, [1e-17 1e-6]);

% Paksa tampilan terang (tema gelap MATLAB membuat PDF berlatar hitam)
fig.Color = 'w';
for axc = {ax1, ax2}
    ax = axc{1};
    ax.Color = 'w';
    ax.XColor = 'k';  ax.YColor = 'k';
    ax.GridColor = 'k';  ax.GridAlpha = 0.15;
    ax.XMinorGrid = 'off';  ax.YMinorGrid = 'off';
    ax.Title.Color = 'k';
    ax.XLabel.Color = 'k';  ax.YLabel.Color = 'k';
    ax.Toolbar.Visible = 'off';
end
for lgc = {lg1, lg2}
    set(lgc{1}, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', [0.6 0.6 0.6]);
end
exportgraphics(fig, fullfile(figDir, 'fig8_matlab_vs_python.pdf'), ...
               'ContentType', 'vector');

%% --------------------------------------------- Makro LaTeX untuk laporan
fid = fopen(fullfile(outDir, 'matlab_compare.tex'), 'w');
mac = @(name, val) fprintf(fid, '\\renewcommand{\\%s}{%s}\n', name, val);
mac('mlTe',        dec(te, '%.0f'));
mac('mlEulerErr',  dec(maxErrEuler * 1e3, '%.2f'));
mac('mlRKErr',     sci(maxErrRK4));
mac('mlVolErr',    dec(volErrPct, '%.3f'));
mac('mlOrderE',    dec(orderE, '%.2f'));
mac('mlOrderR',    dec(orderR, '%.2f'));
mac('mlDiffEuler', sci(diffEuler));
mac('mlDiffRK',    sci(diffRK4));
mac('mlDiffTe',    sci(diffTe));
mac('mlDiffValid', sci(diffValid));
fclose(fid);
fprintf('\nSelesai. Tulis data/matlab_compare.tex dan figures/fig8_matlab_vs_python.pdf\n');

%% =========================================================================
%  Fungsi lokal (harus di akhir berkas skrip)
%% =========================================================================
function [A, a] = areas(D, d)
    A = pi * D.^2 / 4;
    a = pi * d.^2 / 4;
end

function k = kCoeff(D, d, Cd, g, fullBernoulli)
    % k pada dh/dt = -k sqrt(h)
    [A, a] = areas(D, d);
    k = Cd * (a / A) * sqrt(2 * g);
    if fullBernoulli
        k = k / sqrt(1 - (a / A)^2);
    end
end

function te = tEmpty(D, d, h0, Cd, g, fullBernoulli)
    te = 2 * sqrt(h0) / kCoeff(D, d, Cd, g, fullBernoulli);
end

function h = hAnalytic(t, D, d, h0, Cd, g)
    k = kCoeff(D, d, Cd, g, false);
    h = max(sqrt(h0) - 0.5 * k * t, 0).^2;
end

function Q = qOfH(h, D, d, Cd, g)
    [~, a] = areas(D, d);
    Q = Cd * a * sqrt(2 * g * max(h, 0));
end

function f = rhs(h, k)
    f = -k * sqrt(max(h, 0));
end

function h = eulerInt(k, h0, dt, n)
    h = zeros(n + 1, 1);
    h(1) = h0;
    for i = 1:n
        h(i + 1) = max(h(i) + dt * rhs(h(i), k), 0);
    end
end

function h = rk4Int(k, h0, dt, n)
    h = zeros(n + 1, 1);
    h(1) = h0;
    for i = 1:n
        y  = h(i);
        k1 = rhs(y, k);
        k2 = rhs(y + 0.5 * dt * k1, k);
        k3 = rhs(y + 0.5 * dt * k2, k);
        k4 = rhs(y + dt * k3, k);
        h(i + 1) = max(y + dt * (k1 + 2*k2 + 2*k3 + k4) / 6, 0);
    end
end

function writeDat(path, header, M)
    fid = fopen(path, 'w');
    fprintf(fid, '# %s\n', header);
    fmt = [repmat('%.8e ', 1, size(M, 2) - 1) '%.8e\n'];
    fprintf(fid, fmt, M');
    fclose(fid);
    fprintf('  tulis %s\n', path);
end

function M = readDat(path)
    % Baca berkas .dat numerik; baris berawalan '#' dilewati
    txt   = fileread(path);
    lines = regexp(txt, '\r?\n', 'split');
    rows  = {};
    for i = 1:numel(lines)
        s = strtrim(lines{i});
        if isempty(s) || s(1) == '#', continue; end
        rows{end + 1} = sscanf(s, '%f')'; %#ok<AGROW>
    end
    M = vertcat(rows{:});
end

function te = tEmptyPy(pyG, d, h0)
    % t_e dari tabel grid Python untuk pasangan (d, h0)
    idx = abs(pyG(:,1) - d) < 1e-12 & abs(pyG(:,2) - h0) < 1e-12;
    te = pyG(find(idx, 1), 3);
end

function s = dec(x, fmt)
    % angka dengan koma desimal ala LaTeX: 0{,}20
    s = strrep(sprintf(fmt, x), '.', '{,}');
end

function s = sci(x)
    % notasi ilmiah LaTeX: \ensuremath{1{,}4\times10^{-13}}
    if x == 0
        s = '0';
        return;
    end
    str = sprintf('%.1e', x);
    parts = strsplit(str, 'e');
    mant = strrep(parts{1}, '.', '{,}');
    ex = str2double(parts{2});
    s = sprintf('\\ensuremath{%s\\times10^{%d}}', mant, ex);
end
