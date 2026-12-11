% BCS (Zimmermann finite tau) with fitted Delta vs Eliashberg (Nam), several temperatures.
% For each T the BCS gap Delta is a free parameter, fitted on the curves computed by
% eliashberg_nam (sigma_1 and sigma_2 together). Pronin data and paper curves are NOT used
% in the fit: they are only drawn, for the temperatures where they exist.
% All temperatures are drawn on the same axes (one figure for sigma_1, one for sigma_2):
% same colour = same T;  BCS: --*   Eliashberg: -o   Paper: --v   Data: squares (no line).

% ---- parameters ----------------------------------------------------------
T_list = [2 4.5 6 7.5 8 8.2];     % K
% Eliashberg files, one per temperature: EDIT if your naming is different
% (e.g. 'Nb/NbT05b.dat' for 4.5 K)
files  = arrayfun(@(T) sprintf('swave/NbT%g.dat', T), T_list, 'UniformOutput', false);
% files{3} = 'Nb/NbT05b.dat';

kB = 0.08617;    % kB in meV/K
f_pl = 9200;     % plasma freq in meV from Maksimov paper
Tc = 8.31;       % in K
gamma = 46.68/2; % [meV] (gamma_imp in the paper is defined as g_imp/2)
sigma_n = 2.4;   % [1e5 Ohm^-1 cm^-1]; exact: f_pl^2/(4*pi*2*gamma)/(6.582119569e-13*8.98755e11)/1e5
cm2meV = 1/8.065556846;
w_req = linspace(5.74551, 30, 30) * cm2meV;          % [meV]

% ---- fit settings --------------------------------------------------------
wt1 = 1;  wt2 = 1;         % weights of sigma_1 and sigma_2 in the cost (0 -> ignore that part)
Dlim  = [0.01 3.0];        % search interval for Delta [meV]
nscan = 40;                % points of the coarse scan before fminbnd

% ---- options -------------------------------------------------------------
show_exp  = true;          % draw Pronin data / paper curves where available
plot_cost = false;         % diagnostic figure: cost vs Delta for each T
save_pdf  = false;         % export the two figures as PDF

% ---- external curves (read once) -----------------------------------------
if show_exp
    raw = readtable('nb_digitized_exp_data.csv');
    s1_data = raw(raw.panel==1,:);  s2_data = raw(raw.panel==2,:);   % Pronin data
    paper_re = readtable('Nb_eliashberg_real_cond.csv');             % paper Maksimov
    paper_im = readtable('Nb_eliashberg_img_cond.csv');
end

% ---- figures: all T on the same axes ---------------------------------------
nT = numel(T_list);
if exist('turbo', 'file'), cols = turbo(nT); else, cols = jet(nT); end   % one colour per T
fig1 = figure('Name','sigma_1');  ax1 = axes(fig1);  hold(ax1, 'on');  grid(ax1, 'on')
fig2 = figure('Name','sigma_2');  ax2 = axes(fig2);  hold(ax2, 'on');  grid(ax2, 'on')
if plot_cost
    fig3 = figure('Name','cost');  tl3 = tiledlayout(2, ceil(nT/2), 'TileSpacing', 'compact');
end
has_paper = false;  has_data = false;     % to build the legend only with what is drawn

Dgrid     = linspace(Dlim(1), Dlim(2), nscan);
Delta_fit = nan(1, nT);  cost_min = nan(1, nT);  Delta_El0 = nan(1, nT);

for k = 1:nT
    T = T_list(k);  kT = kB*T;  c = cols(k,:);
    if ~isfile(files{k})
        warning('File %s not found: T = %g K skipped.', files{k}, T);  continue
    end
    [w, D, Z] = read_eliashberg_file(files{k});
    Delta_El0(k) = real(D(1));

    % ---- Eliashberg conductivity (target of the fit) ----
    [wo_El, s1_El, s2_El] = eliashberg_nam(w, D, Z, kT, gamma, f_pl, w_req);
    v1 = s1_El*1e-5;  v2 = s2_El*1e-5;               % [1e5 Ohm^-1 cm^-1]

    % ---- fit of Delta: coarse scan + fminbnd ----
    cost  = @(Dl) fit_cost(Dl, wo_El, v1, wo_El, v2, kT, 2*gamma, sigma_n, wt1, wt2);
    cgrid = arrayfun(cost, Dgrid);
    [~, im] = min(cgrid);
    lo = Dgrid(max(im-1, 1));  hi = Dgrid(min(im+1, nscan));
    [Delta_fit(k), cost_min(k)] = fminbnd(cost, lo, hi, optimset('TolX', 1e-6));
    if min(abs(Delta_fit(k) - Dlim)) < 1e-3
        warning('T = %g K: fitted Delta at the border of Dlim, enlarge the interval.', T);
    end

    % ---- BCS with the fitted gap, at the same frequencies as Eliashberg ----
    [s1_BCS, s2_BCS] = zimmermann_finite_tau(wo_El, Delta_fit(k), kT, 2*gamma);
    nu = wo_El/cm2meV;

    % ---- sigma_1 (real part) ----
    plot(ax1, nu, s1_BCS*sigma_n, '--*', 'Color', c, 'LineWidth', 1.3, 'HandleVisibility', 'on');
    plot(ax1, nu, v1,             '-o',  'Color', c, 'LineWidth', 1.3, 'MarkerFaceColor', c, 'MarkerSize', 5, 'HandleVisibility', 'on');
    % ---- sigma_2 (imaginary part) ----
    plot(ax2, nu, s2_BCS*sigma_n, '--*', 'Color', c, 'LineWidth', 1.3, 'HandleVisibility', 'off');
    plot(ax2, nu, v2,             '-o',  'Color', c, 'LineWidth', 1.3, 'MarkerFaceColor', c, 'MarkerSize', 5, 'HandleVisibility', 'on');

    % ---- paper / data, only where available for this T ----
    if show_exp
        i_p = abs(paper_re.T - T) < 1e-6;   i_d = abs(s1_data.T - T) < 1e-6;
        if any(i_p), plot(ax1, paper_re.nu(i_p), paper_re.sigma(i_p), '--v', 'Color', c, ...
                          'LineWidth', 1.3, 'MarkerSize', 7, 'HandleVisibility', 'off'); has_paper = true; end
        if any(i_d), plot(ax1, s1_data.nu(i_d), s1_data.sigma(i_d), 's', 'Color', c, ...
                          'MarkerFaceColor', c, 'MarkerSize', 8, 'HandleVisibility', 'off'); has_data = true; end
        i_p = abs(paper_im.T - T) < 1e-6;   i_d = abs(s2_data.T - T) < 1e-6;
        if any(i_p), plot(ax2, paper_im.nu(i_p), paper_im.sigma(i_p), '--v', 'Color', c, ...
                          'LineWidth', 1.3, 'MarkerSize', 7, 'HandleVisibility', 'off'); has_paper = true; end
        if any(i_d), plot(ax2, s2_data.nu(i_d), s2_data.sigma(i_d), 's', 'Color', c, ...
                          'MarkerFaceColor', c, 'MarkerSize', 8, 'HandleVisibility', 'off'); has_data = true; end
    end

    % ---- optional: cost vs Delta ----
    if plot_cost
        nexttile(tl3, k);
        plot(Dgrid, cgrid, 'o-', Delta_fit(k), cost_min(k), 'r*'); grid on
        title(sprintf('T = %g K', T)); xlabel('\Delta (meV)'); ylabel('cost')
    end
end

% ---- legends: one entry per T (colour) + black entries for the line styles --
h = gobjects(0);  lab = {};
for k = 1:nT
    if isnan(Delta_fit(k)), continue; end
    h(end+1) = plot(ax1, nan, nan, '-', 'Color', cols(k,:), 'LineWidth', 2);      %#ok<SAGROW>
    lab{end+1} = sprintf('$T=%g$ K ($\\Delta_{fit}=%.3f$ meV)', T_list(k), Delta_fit(k)); %#ok<SAGROW>
end
hs = [plot(ax1, nan, nan, '--*k', 'LineWidth', 1.3), plot(ax1, nan, nan, '-ok', 'LineWidth', 1.3)];
ls = {'BCS fit', 'Eliashberg'};
if has_paper, hs(end+1) = plot(ax1, nan, nan, '--vk', 'LineWidth', 1.3);  ls{end+1} = 'Paper'; end
if has_data,  hs(end+1) = plot(ax1, nan, nan, 'sk', 'MarkerFaceColor', 'k'); ls{end+1} = 'Data'; end
legend(ax1, [h hs], [lab ls], 'Interpreter', 'latex', 'FontSize', 11, 'Location', 'northeastoutside');

% the same entries on the sigma_2 axes
h2 = gobjects(0);
for k = 1:numel(h), h2(k) = plot(ax2, nan, nan, '-', 'Color', h(k).Color, 'LineWidth', 2); end
hs2 = [plot(ax2, nan, nan, '--*k', 'LineWidth', 1.3), plot(ax2, nan, nan, '-ok', 'LineWidth', 1.3)];
if has_paper, hs2(end+1) = plot(ax2, nan, nan, '--vk', 'LineWidth', 1.3); end
if has_data,  hs2(end+1) = plot(ax2, nan, nan, 'sk', 'MarkerFaceColor', 'k'); end
legend(ax2, [h2 hs2], [lab ls], 'Interpreter', 'latex', 'FontSize', 11, 'Location', 'northeastoutside');

for ax = [ax1 ax2], set(ax, 'FontSize', 16); xlabel(ax, 'Frequency (cm^{-1})'); end
ylabel(ax1, '\sigma_1 (10^5 \Omega^{-1} cm^{-1})');
ylabel(ax2, '\sigma_2 (10^5 \Omega^{-1} cm^{-1})');
%title(ax1, sprintf('Real part of the conductivity of Nb ($T_c=%.2f$ K)', Tc), 'Interpreter', 'latex');
%title(ax2, sprintf('Imaginary part of the conductivity of Nb ($T_c=%.2f$ K)', Tc), 'Interpreter', 'latex');

% ---- summary -------------------------------------------------------------
rms_res = 100*sqrt(cost_min/(wt1+wt2));
fprintf('\n   T (K)   Delta_fit (meV)   Re D(0) (meV)   fit/El   rms rel. residual (%%)\n');
for k = 1:nT
    fprintf('  %5.2f      %8.4f         %8.4f      %6.3f      %6.2f\n', ...
            T_list(k), Delta_fit(k), Delta_El0(k), Delta_fit(k)/Delta_El0(k), rms_res(k));
end

figure
plot(T_list, Delta_fit, 'o-b', T_list, Delta_El0, 's--r', 'LineWidth', 1.5, 'MarkerSize', 8); grid on
xlabel('T (K)'); ylabel('\Delta (meV)'); set(gca, 'FontSize', 16)
legend('BCS fit', 'Eliashberg Re\Delta(\omega=0)', 'Location', 'best')

if save_pdf
    exportgraphics(fig1, 'Comparison_BCSfit_Eliashberg_Nb_real_cond_diffT.pdf', 'ContentType', 'vector')
    exportgraphics(fig2, 'Comparison_BCSfit_Eliashberg_Nb_img_cond_diffT.pdf',  'ContentType', 'vector')
end

% =========================================================================
function c = fit_cost(Dl, hw1, t1, hw2, t2, kT, gam, sn, wt1, wt2)
% Normalised least-squares cost of the Zimmermann model vs target curves.
% hw1, hw2 : frequencies [meV] of the sigma_1, sigma_2 target points; t1, t2 : targets [1e5 Ohm^-1 cm^-1]
c = 0;
if wt1 > 0
    a1 = zimmermann_finite_tau(hw1(:), Dl, kT, gam);
    c = c + wt1 * sum((sn*real(a1(:)) - t1(:)).^2) / sum(t1(:).^2);
end
if wt2 > 0
    a2 = zimmermann_finite_tau(hw2(:), Dl, kT, gam);
    c = c + wt2 * sum((sn*imag(a2(:)) - t2(:)).^2) / sum(t2(:).^2);
end
if ~isfinite(c), c = Inf; end
end

% =========================================================================
function [w, D, Z] = read_eliashberg_file(fname)
% Reads w, D(w), Z(w) from a data file with one header line. Columns are located by
% the header names (Z1 Z2 D1 D2) when present, otherwise the order  w D1 D2 Z1 Z2  is assumed.
fid = fopen(fname);  hdr = fgetl(fid);  fclose(fid);
tok = regexp(strtrim(hdr), '\s+', 'split');
c = [find(strcmpi(tok,'D1')), find(strcmpi(tok,'D2')), find(strcmpi(tok,'Z1')), find(strcmpi(tok,'Z2'))];
if numel(c) ~= 4, c = [2 3 4 5]; end
d = readmatrix(fname, 'NumHeaderLines', 1);
w = d(:,1);
D = d(:,c(1)) + 1i*d(:,c(2));
Z = d(:,c(3)) + 1i*d(:,c(4));
end