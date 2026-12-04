clear; clc; close all;

%% ======================== DATA ========================
% APC:  APC's published performance file. APC computes these from its own
%       design software; they are predictions, not measurements.
% UIUC: static test-stand measurements from the UIUC Propeller Data Site.
%       CT = T / (rho n^2 D^4), CP = P / (rho n^3 D^5), n in rev/s, D in m.
PROP_NAME = '8x6E';
APC_FILE  = 'APC_8x6E.csv';     % same APC file the sweep script reads (RPM, V_mph, Thrust_N, PWR_W columns)
UIUC_FILE = '';                 % '' -> use UIUC_DATA below. Or a UIUC static .txt file
                                % (one header line, then RPM  CT  CP columns).
UIUC_DATA = [
%   RPM     CT      CP
    2534  0.1083  0.0745
    2791  0.1071  0.0722
    3050  0.1098  0.0734
    3317  0.1100  0.0737
    3631  0.1108  0.0740
    3914  0.1104  0.0732
    4188  0.1112  0.0734
    4463  0.1124  0.0738
    4754  0.1128  0.0742
    5042  0.1132  0.0748
    5305  0.1139  0.0753
    5586  0.1142  0.0758
    5882  0.1147  0.0759
    6151  0.1157  0.0763
    6417  0.1163  0.0763
    6700  0.1181  0.0760
];

%% ======================== SETTINGS ========================
PROP_DIAM_IN  = 8;
APC_K         = 150000;     % APC's RPM-limit constant for this prop's family (E = 150,000)
USE_APC_LIMIT = true;       % false -> Mach limit only
NUM_ROTORS    = 4;          % quadrotor
AUW_LB        = 6.5;        % all-up weight (lb)
TW_TARGET     = 1.05;       % thrust-to-weight the results are quoted at
MACH_LIMIT    = 0.50;       % tip-Mach ceiling
ALTITUDE_FT   = 5400;       % Boulder

% Battery. These reproduce the APC "Model Results" numbers (604 W, 27-28 A,
% 25.8-26.5 min). Change them if your pack is different.
BATT_V    = [21.6 22.2];    % pack voltage range (V); one value is fine too
BATT_AH   = 12;             % usable capacity (Ah)
DRIVE_EFF = 0.80;           % motor x ESC efficiency: battery power = shaft power / this

SAVE_PNG  = true;

% UIUC's static runs stop at 6,700 RPM. Above that, CT and CP are held at
% their last measured values (CT is still creeping up there, so this
% slightly understates UIUC thrust). The extended part is drawn dashed.

%% ======================== SETUP ========================
GRAMS_PER_N = 1000/9.80665;
G_PER_LB    = 453.59237;
D_M         = PROP_DIAM_IN * 0.0254;
AUW_G       = AUW_LB * G_PER_LB;
T_NEED_G    = TW_TARGET * AUW_G / NUM_ROTORS;   % thrust per motor at the target T/W
twTxt       = sprintf('%g', TW_TARGET);

% Air (ISA troposphere)
T_air = 288.15 - 0.0065 * ALTITUDE_FT * 0.3048;    % K
SIGMA = (T_air / 288.15)^4.2559;                   % density ratio vs. sea level
RHO   = 1.225 * SIGMA;                             % kg/m^3
A_SND = sqrt(1.4 * 287.05 * T_air);                % m/s
if ALTITUDE_FT == 0
    condTxt = 'sea level';
else
    condTxt = sprintf('%s ft', commas(ALTITUDE_FT));
end
if NUM_ROTORS == 4
    craftTxt = 'quad';
else
    craftTxt = sprintf('%d-rotor drone', NUM_ROTORS);
end

% Max safe RPM = the lower of the Mach ceiling and APC's rated limit (same prop, so same for both)
RPM_mach  = MACH_LIMIT * A_SND / (pi * D_M) * 60;
RPM_LIMIT = APC_K / PROP_DIAM_IN;
if ~USE_APC_LIMIT, RPM_LIMIT = Inf; end
if RPM_LIMIT < RPM_mach
    RPM_max = RPM_LIMIT;  limName = 'APC limit';
else
    RPM_max = RPM_mach;   limName = sprintf('Mach %.2f', MACH_LIMIT);
end

NDENSE = 4000;

%% ======================== APC CURVE ========================
H = extractHoverRows(readtable(APC_FILE));
apcTop = min(RPM_max, max(H.RPM));
if apcTop < RPM_max - 1
    warning('APC data stops at %s RPM, below max safe RPM (%s); the APC curve ends there.', ...
        commas(apcTop), commas(RPM_max));
end
A = struct();
A.rpm = linspace(min(H.RPM), apcTop, NDENSE)';
A.T   = SIGMA * interp1(H.RPM, H.Thrust_N * GRAMS_PER_N, A.rpm, 'pchip');   % g per motor
A.P   = SIGMA * interp1(H.RPM, H.PWR_W,                  A.rpm, 'pchip');   % W per motor (shaft)

%% ======================== UIUC CURVE ========================
if isempty(UIUC_FILE)
    U = UIUC_DATA;
else
    U = readmatrix(UIUC_FILE, 'FileType', 'text', 'NumHeaderLines', 1);
end
U = U(:, 1:3);
U = U(all(isfinite(U), 2), :);
U = sortrows(U, 1);
RPMd = U(:,1);  CTd = U(:,2);  CPd = U(:,3);
assert(numel(RPMd) >= 2 && all(diff(RPMd) > 0), 'UIUC data needs at least two rows with distinct RPMs.');
rpmEnd = RPMd(end);

B = struct();
B.rpm  = linspace(RPMd(1), max(RPM_max, RPMd(1) + 1), NDENSE)';
B.CT   = repmat(CTd(end), NDENSE, 1);
B.CP   = repmat(CPd(end), NDENSE, 1);
B.meas = B.rpm <= rpmEnd;                        % true = inside the measured range
B.CT(B.meas) = interp1(RPMd, CTd, B.rpm(B.meas), 'pchip');
B.CP(B.meas) = interp1(RPMd, CPd, B.rpm(B.meas), 'pchip');
nRev = B.rpm / 60;
B.T  = B.CT .* RHO .* nRev.^2 * D_M^4 * GRAMS_PER_N;   % g per motor
B.P  = B.CP .* RHO .* nRev.^3 * D_M^5;                 % W per motor (shaft)

if any(diff(A.T) <= 0) || any(diff(A.P) <= 0)
    error('APC thrust or power does not rise steadily with RPM - check the APC file.');
end
if any(diff(B.T) <= 0) || any(diff(B.P) <= 0)
    error('UIUC thrust or power does not rise steadily with RPM - check the UIUC data.');
end

%% ======================== DESIGN POINT (T/W TARGET) ========================
[A.rpmD, A.PD] = designPoint(A, T_NEED_G);
[B.rpmD, B.PD] = designPoint(B, T_NEED_G);
if isnan(A.rpmD) || isnan(B.rpmD)
    error('One of the data sets can''t reach T/W %s at %g lb within max safe RPM.', twTxt, AUW_LB);
end

% Battery side (APC in column 1, UIUC in column 2)
Pb  = NUM_ROTORS * [A.PD, B.PD] / DRIVE_EFF;     % total battery power (W)
Ilo = Pb / max(BATT_V);   Ihi = Pb / min(BATT_V); % battery current range (A)
Elo = 60 * BATT_AH ./ Ihi; Ehi = 60 * BATT_AH ./ Ilo; % endurance range (min)

dRPM = 100 * (B.rpmD / A.rpmD - 1);
dP   = 100 * (B.PD   / A.PD   - 1);              % same % for battery power and current
dE   = 100 * (Elo(2) / Elo(1) - 1);

rows = {'RPM',               commas(A.rpmD),          commas(B.rpmD),          pctTxt(dRPM);
        'Shaft W per motor', sprintf('%.0f', A.PD),   sprintf('%.0f', B.PD),   pctTxt(dP);
        'Battery W (total)', sprintf('%.0f', Pb(1)),  sprintf('%.0f', Pb(2)),  pctTxt(dP);
        'Current (A)',       rangeTxt(Ilo(1), Ihi(1)), rangeTxt(Ilo(2), Ihi(2)), pctTxt(dP);
        'Endurance (min)',   rangeTxt(Elo(1), Ehi(1)), rangeTxt(Elo(2), Ehi(2)), pctTxt(dE)};

fprintf('%s | %g lb %s | T/W %s | %s (air density %.0f%% of sea level)\n', ...
    PROP_NAME, AUW_LB, craftTxt, twTxt, condTxt, 100*SIGMA);
fprintf('Battery: %s V, %g Ah usable, %.0f%% motor x ESC efficiency\n\n', ...
    rangeTxt(min(BATT_V), max(BATT_V)), BATT_AH, 100*DRIVE_EFF);
fprintf('%-20s %12s %12s %9s\n', '', 'APC', 'UIUC', 'Change');
for k = 1:size(rows, 1)
    fprintf('%-20s %12s %12s %9s\n', rows{k,:});
end
fprintf('\nMax safe RPM %s (%s). Max T/W there: APC %.2f, UIUC %.2f.\n', commas(RPM_max), limName, ...
    NUM_ROTORS * A.T(end) / AUW_G, NUM_ROTORS * B.T(end) / AUW_G);
fprintf('UIUC data ends at %s RPM; above that, CT and CP are held constant.\n\n', commas(rpmEnd));

%% ======================== FIGURE ========================
INK    = [0.043 0.043 0.043];   % titles, key numbers
INK2   = [0.322 0.318 0.306];   % axis text, labels
MUTED  = [0.600 0.596 0.580];   % reference lines, footnotes
GRIDC  = [0.910 0.910 0.900];   % grid
C_APC  = [0.047 0.198 0.373];   % navy (same as the APC power-sweep plot)
C_UIUC = [0.922 0.408 0.204];   % orange
FIG_POS = [60 60 1280 720];     % 16:9

TW_A = NUM_ROTORS * A.T / AUW_G;
TW_B = NUM_ROTORS * B.T / AUW_G;
xL = [0, 1.08 * max(A.P(end), B.P(end))];
yL = [0, 1.10 * max([TW_A(end), TW_B(end), TW_TARGET])];

fig = figure('Name', sprintf('%s: APC vs UIUC', PROP_NAME), 'Color', 'w', 'Position', FIG_POS);
ax = axes(fig, 'OuterPosition', [0 0 0.66 1]);  hold(ax, 'on');
set(ax, 'XLim', xL, 'YLim', yL, 'FontSize', 12, 'TickLabelInterpreter', 'tex', ...
    'XColor', INK2, 'YColor', INK2, 'Box', 'off', 'TickDir', 'out', ...
    'XGrid', 'on', 'YGrid', 'on', 'GridColor', GRIDC, 'GridAlpha', 1);

% Hover and target lines, labeled at the right where the plot is empty
xLab = xL(2) - 0.01 * diff(xL);
plot(ax, xL, [1 1], ':', 'Color', MUTED, 'LineWidth', 1.5);
plot(ax, xL, TW_TARGET*[1 1], '--', 'Color', INK, 'LineWidth', 1.25);
text(ax, xLab, TW_TARGET, sprintf('Target T/W %s', twTxt), 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', 'Color', INK, 'FontSize', 10.5, 'FontWeight', 'bold');
text(ax, xLab, 1, 'Hover (T/W 1.0)', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top', 'Color', INK2, 'FontSize', 10.5);

% Drop lines from each design point to the x axis
plot(ax, [A.PD A.PD], [0 TW_TARGET], ':', 'Color', C_APC,  'LineWidth', 1.5);
plot(ax, [B.PD B.PD], [0 TW_TARGET], ':', 'Color', C_UIUC, 'LineWidth', 1.5);

% Curves: APC solid; UIUC solid where measured, dashed where extended
kEnd = find(B.meas, 1, 'last');
plot(ax, A.P, TW_A, '-', 'Color', C_APC, 'LineWidth', 3);
plot(ax, B.P(1:kEnd),   TW_B(1:kEnd),   '-',  'Color', C_UIUC, 'LineWidth', 3);
plot(ax, B.P(kEnd:end), TW_B(kEnd:end), '--', 'Color', C_UIUC, 'LineWidth', 3);
if kEnd < NDENSE
    plot(ax, B.P(kEnd), TW_B(kEnd), 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', C_UIUC, 'LineWidth', 1.5);
    text(ax, B.P(kEnd) + 0.012*diff(xL), TW_B(kEnd), {'UIUC test data', sprintf('ends (%s RPM)', commas(rpmEnd))}, ...
        'VerticalAlignment', 'top', 'Color', INK2, 'FontSize', 10);
end

% Curve-end labels (both curves end at max safe RPM)
endLabel(ax, A.P(end), TW_A(end), 'APC', C_APC, yL);
endLabel(ax, B.P(end), TW_B(end), 'UIUC', C_UIUC, yL);

% Dimension line showing the power gap at the target T/W
x1 = min(A.PD, B.PD);  x2 = max(A.PD, B.PD);
yD = 0.06 * diff(yL);
plot(ax, [x1 x2], [yD yD], '-', 'Color', INK, 'LineWidth', 1.25);
plot(ax, x1, yD, '<', 'MarkerSize', 6, 'MarkerFaceColor', INK, 'MarkerEdgeColor', INK);
plot(ax, x2, yD, '>', 'MarkerSize', 6, 'MarkerFaceColor', INK, 'MarkerEdgeColor', INK);
text(ax, (x1 + x2)/2, yD + 0.008*diff(yL), pctTxt(dP), 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'Color', INK, 'FontSize', 13, 'FontWeight', 'bold');
text(ax, (x1 + x2)/2, yD - 0.008*diff(yL), strrep(sprintf('%+.0f W/motor', B.PD - A.PD), '-', char(8722)), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Color', INK2, 'FontSize', 10.5);

designMarker(ax, A.PD, TW_TARGET, C_APC,  INK);
designMarker(ax, B.PD, TW_TARGET, C_UIUC, INK);

% x ticks every 100 W, plus a bold, color-matched tick at each design power
xt = 0:100:xL(2);
dd = [A.PD, B.PD];
keep = arrayfun(@(v) all(abs(v - dd) > 0.06*diff(xL)), xt);
xt = sort([xt(keep), dd]);
xtl = arrayfun(@(v) sprintf('%.0f', v), xt, 'UniformOutput', false);
cc = [C_APC; C_UIUC];
for k = 1:2
    j = find(abs(xt - dd(k)) < 1e-9, 1);
    xtl{j} = sprintf('\\color[rgb]{%.3f,%.3f,%.3f}\\bf%.0f', cc(k,:), dd(k));
end
set(ax, 'XTick', xt, 'XTickLabel', xtl);
yt = 0:0.5:yL(2);
set(ax, 'YTick', yt, 'YTickLabel', arrayfun(@(v) sprintf('%.1f', v), yt, 'UniformOutput', false));
xlabel(ax, 'Shaft power per motor (W)');
ylabel(ax, 'Thrust-to-weight ratio');

if dP >= 0, word = 'more'; else, word = 'less'; end
head = sprintf('To reach T/W %s, the UIUC data needs %.0f%% %s power than APC''s', twTxt, abs(dP), word);
sub  = {sprintf('%s, %g lb %s, %s. Static thrust vs. shaft power per motor, up to max safe RPM (%s).', ...
            PROP_NAME, AUW_LB, craftTxt, condTxt, commas(RPM_max)), ...
        sprintf('Ringed dots: power needed for T/W %s. Dashed: UIUC data extended past its last test point.', twTxt)};
headline(ax, head, sub, INK, INK2);

% Right-hand comparison panel
S = struct();
S.header   = sprintf('%s at %g lb, T/W %s', PROP_NAME, AUW_LB, twTxt);
S.hero     = pctTxt(dP);
S.heroSub  = sprintf('%s shaft power with UIUC data', word);
S.rows     = rows;
S.colNames = {'APC', 'UIUC', 'Change'};
S.colColor = [C_APC; C_UIUC; INK];
S.foot     = {sprintf('Battery: %s V, %g Ah usable, %.0f%% motor+ESC eff.', ...
                  rangeTxt(min(BATT_V), max(BATT_V)), BATT_AH, 100*DRIVE_EFF), ...
              sprintf('Power, current and endurance at T/W %s.', twTxt), ...
              'APC: APC''s published (computed) performance data.', ...
              'UIUC: static test-stand measurements;', ...
              sprintf('CT, CP held constant above %s RPM.', commas(rpmEnd))};
compPanel(fig, S, INK, INK2, MUTED, GRIDC);

if SAVE_PNG
    drawnow;
    pngName = sprintf('fig_%s_APC_vs_UIUC.png', strrep(PROP_NAME, '.', 'p'));
    exportgraphics(fig, pngName, 'Resolution', 200);
    fprintf('Saved %s (200 dpi) next to the script.\n', pngName);
end

%% ======================== LOCAL FUNCTIONS ========================
function H = extractHoverRows(T)
% Pull the static/hover row (minimum V_mph, i.e. V = 0, J = 0) out of
% each RPM block of a full APC performance sweep, sorted by RPM.
    rpms = unique(T.RPM);
    H = T([],:);
    for k = 1:numel(rpms)
        sub = T(T.RPM == rpms(k), :);
        [~, idx] = min(sub.V_mph);
        H = [H; sub(idx,:)]; %#ok<AGROW>
    end
end

function [rpm, P] = designPoint(c, Tg)
% RPM and shaft power (per motor) that make Tg grams of thrust.
    rpm = interp1(c.T, c.rpm, Tg, 'linear', NaN);
    P   = interp1(c.rpm, c.P, rpm);
end

function headline(ax, head, sub, INK, INK2)
% Left-aligned takeaway title with a gray subtitle (R2020b+).
    [t, s] = title(ax, head, sub);
    set(t, 'FontSize', 16, 'FontWeight', 'bold', 'Color', INK, 'Interpreter', 'none');
    set(s, 'FontSize', 11.5, 'FontWeight', 'normal', 'Color', INK2, 'Interpreter', 'none');
    ax.TitleHorizontalAlignment = 'left';
end

function designMarker(ax, x, y, col, INK)
% Ringed dot for a design point.
    plot(ax, x, y, 'o', 'MarkerSize', 19, 'MarkerFaceColor', 'none', 'MarkerEdgeColor', INK, 'LineWidth', 1.25);
    plot(ax, x, y, 'o', 'MarkerSize', 11, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'w', 'LineWidth', 1.5);
end

function endLabel(ax, x, y, name, col, yL)
% Dot at the end of a curve with the data set's name just above it.
    plot(ax, x, y, 'o', 'MarkerSize', 7, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'w', 'LineWidth', 1.25);
    text(ax, x, y + 0.025*diff(yL), name, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
        'Color', col, 'FontSize', 13, 'FontWeight', 'bold');
end

function compPanel(fig, S, INK, INK2, MUTED, GRIDC)
% Right-hand panel: header, the headline % change, an APC / UIUC / change
% table, and a footnote.
    axI = axes(fig, 'Position', [0.675 0.12 0.31 0.76], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
    hold(axI, 'on');
    tx = @(x, y, str, varargin) text(axI, x, y, str, 'Interpreter', 'none', 'VerticalAlignment', 'top', varargin{:});
    colX = [0.40 0.64 1.00];                     % APC, UIUC (left-aligned), Change (right-aligned)
    y = 1;
    tx(0, y, S.header, 'FontSize', 13, 'FontWeight', 'bold', 'Color', INK);
    y = y - 0.075;
    tx(0, y, S.hero, 'FontSize', 48, 'FontWeight', 'bold', 'Color', INK);
    y = y - 0.165;
    tx(0, y, S.heroSub, 'FontSize', 12, 'Color', INK2);
    y = y - 0.10;
    for k = 1:3
        ha = 'left';  if k == 3, ha = 'right'; end
        tx(colX(k), y, S.colNames{k}, 'FontSize', 12, 'FontWeight', 'bold', 'Color', S.colColor(k,:), ...
            'HorizontalAlignment', ha);
    end
    y = y - 0.055;
    plot(axI, [0 1], [y y] + 0.008, '-', 'Color', GRIDC, 'LineWidth', 1);
    y = y - 0.012;
    for r = 1:size(S.rows, 1)
        tx(0,       y, S.rows{r,1}, 'FontSize', 11.5, 'Color', INK2);
        tx(colX(1), y, S.rows{r,2}, 'FontSize', 12,   'Color', INK);
        tx(colX(2), y, S.rows{r,3}, 'FontSize', 12,   'Color', INK);
        tx(colX(3), y, S.rows{r,4}, 'FontSize', 12,   'Color', INK, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'right');
        y = y - 0.065;
    end
    tx(0, 0, S.foot, 'FontSize', 10, 'Color', MUTED, 'VerticalAlignment', 'bottom');
end

function s = pctTxt(x)
% Signed percent with a true minus sign; one decimal under 10%.
    if abs(x) < 10
        s = sprintf('%+.1f%%', x);
    else
        s = sprintf('%+.0f%%', x);
    end
    s = strrep(s, '-', char(8722));
end

function s = rangeTxt(a, b)
% '27.2-28.0' with an en dash, or one number when the range is a single value.
    if abs(a - b) < 0.05
        s = sprintf('%.1f', a);
    else
        s = sprintf('%.1f%s%.1f', a, char(8211), b);
    end
end

function s = commas(x)
% 12345.6 -> '12,346'
    s = sprintf('%.0f', x);
    s = regexprep(s, '(\d)(?=(\d{3})+$)', '$1,');
end
