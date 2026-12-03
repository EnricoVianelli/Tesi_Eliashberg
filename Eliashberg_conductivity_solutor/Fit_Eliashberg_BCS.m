% Comparison BCS (Zimmermann finite tau, Delta fitted) / Eliashberg (Nam) / paper / data
% The BCS gap is NOT taken from alpha = 2*D0/kB*Tc: Delta is a free parameter fitted

% ---- parameters ----------------------------------------------------------
T = 4.5;         % in K
kB = 0.08617;    % kB in meV/K
kT = kB*T;
f_pl = 9200;     % plasma freq in meV from Maksimov paper
Tc = 8.31;       % in K
gamma = 46.68/2; % [meV] (gamma_imp in the paper is defined as g_imp/2)
sigma_n = 2.4;   % [1e5 Ohm^-1 cm^-1]; exact: f_pl^2/(4*pi*2*gamma)/(6.582119569e-13*8.98755e11)/1e5
cm2meV = 1/8.065556846;

% ---- fit settings --------------------------------------------------------
fit_target = 'paper';      % 'paper' | 'hybrid' | 'data'
wt1 = 1;  wt2 = 1;         % weights of sigma_1 and sigma_2 in the cost (0 -> ignore that part)
Dlim = [0.5 3.0];          % search interval for Delta [meV]

% ---- Eliashberg solution: w grid, Z(w), D(w) -----------------------------
d = readmatrix('NbT05b.dat', 'NumHeaderLines', 1);   % w Z1 Z2 D1 D2
w = d(:,1);
Z = d(:,2) + 1i*d(:,3);
D = d(:,4) + 1i*d(:,5);
w_req = linspace(5.74551, 30, 30) * cm2meV;          % [meV]
[wo_El, s1_El, s2_El, info] = eliashberg_nam_hybrid(w, D, Z, kT, gamma, f_pl, w_req);

% ---- external curves -----------------------------------------------------
raw = readtable('nb_digitized_exp_data.csv');
s1_data = raw(raw.panel==1,:);  s2_data = raw(raw.panel==2,:); % Pronin Data
paper_re = readtable('Nb_eliashberg_real_cond.csv'); % paper Maksimov Elg
paper_im = readtable('Nb_eliashberg_img_cond.csv');
idx_exp  = abs(s1_data.T - T) < 1e-6;   idx_exp2 = abs(s2_data.T - T) < 1e-6;
idx_p1   = abs(paper_re.T - T) < 1e-6;  idx_p2   = abs(paper_im.T - T) < 1e-6;

% ---- target of the fit: common frequency vector nu_t [cm^-1] -------------
switch fit_target
    case 'paper'     % sigma_1 and sigma_2 may be digitized at different frequencies
        [nu1, i1] = sort(paper_re.nu(idx_p1));  v1 = paper_re.sigma(idx_p1);  v1 = v1(i1);
        [nu2, i2] = sort(paper_im.nu(idx_p2));  v2 = paper_im.sigma(idx_p2);  v2 = v2(i2);
    case 'hybrid'
        nu1 = wo_El/cm2meV;  v1 = s1_El*1e-5;
        nu2 = nu1;           v2 = s2_El*1e-5;
    case 'data'
        [nu1, i1] = sort(s1_data.nu(idx_exp));   v1 = s1_data.sigma(idx_exp);   v1 = v1(i1);
        [nu2, i2] = sort(s2_data.nu(idx_exp2));  v2 = s2_data.sigma(idx_exp2);  v2 = v2(i2);
    otherwise
        error('fit_target must be ''paper'', ''hybrid'' or ''data''');
end

% ---- fit of Delta: coarse scan (avoids local minima) + fminbnd (finer around min) ------------
cost  = @(Dl) fit_cost(Dl, nu1*cm2meV, v1, nu2*cm2meV, v2, kT, 2*gamma, sigma_n, wt1, wt2);
Dgrid = linspace(Dlim(1), Dlim(2), 25);
cgrid = arrayfun(cost, Dgrid);
[~, im] = min(cgrid);
lo = Dgrid(max(im-1, 1));  hi = Dgrid(min(im+1, numel(Dgrid)));
[Delta_fit, cost_min] = fminbnd(cost, lo, hi, optimset('TolX', 1e-6));

fprintf('Fitted BCS gap (target = %s): Delta = %.4f meV  (2*Delta/(kB*Tc) = %.3f)\n', ...
        fit_target, Delta_fit, 2*Delta_fit/(kB*Tc));
fprintf('Eliashberg: Re Delta(0) = %.4f meV,  min relative cost = %.2e (rms rel. residual ~ %.1f %%)\n', ...
        real(D(1)), cost_min, 100*sqrt(cost_min/(wt1+wt2)));

%-------------------- Plotting --------------------------------------------
figure                                   % diagnostic: cost vs Delta
plot(Dgrid, cgrid, 'o-', Delta_fit, cost_min, 'r*', 'LineWidth', 1.2); grid on
xlabel('\Delta (meV)'); ylabel('cost'); title('Fit of BCS gap'); set(gca, 'FontSize', 14)

% ---- BCS curves with the fitted gap (on the same w_req as Eliashberg) -----
[s1_BCS, s2_BCS] = zimmermann_finite_tau(w_req, Delta_fit, kT, 2*gamma);

% ---- Plotting real part --------------------------------------------------
file_name_real = ['Comparison_BCSfit-ElgPaper_Nb_real_cond_', num2str(T), 'K.pdf'];
figure
set(gca, 'FontSize', 18)
hold on
plot(w_req/cm2meV, s1_BCS*sigma_n, '--*', 'Color', 'b', 'LineWidth', 1.5, ...
     'DisplayName', sprintf('BCS fit ($\\Delta=%.3f$ meV)', Delta_fit));
plot(wo_El/cm2meV, s1_El*1e-5, '--*', 'Color', 'r', 'LineWidth', 1.5, 'DisplayName', 'Eliashberg');
if any(idx_p1)
    plot(paper_re.nu(idx_p1), paper_re.sigma(idx_p1), '--*', 'DisplayName', 'Paper', ...
         'Color', 'k', 'MarkerFaceColor', 'k')
end
if any(idx_exp)
    plot(s1_data.nu(idx_exp), s1_data.sigma(idx_exp), 'o', 'DisplayName', 'Data', ...
         'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 10)
end
grid on
title(sprintf('Real part Conductivity of Nb ($T_c=%.2f~$K)', Tc), 'Interpreter', 'latex')
xlabel('Frequency (cm^{-1})');
ylabel('\sigma_1(10^5\Omega^{-1}cm^{-1})')
legend('Interpreter', 'latex', 'FontSize', 18, 'Location', 'best')
exportgraphics(gcf, file_name_real, 'ContentType', 'vector')

% ---- Plotting imaginary part ---------------------------------------------
file_name_img = ['Comparison_BCSfit-ElgPaper_Nb_img_cond_', num2str(T), 'K.pdf'];
figure
hold on
plot(w_req/cm2meV, s2_BCS*sigma_n, '--*', 'Color', 'b', 'LineWidth', 1.5, ...
     'DisplayName', sprintf('BCS fit ($\\Delta=%.3f$ meV)', Delta_fit));
plot(wo_El/cm2meV, s2_El*1e-5, '--*', 'Color', 'r', 'LineWidth', 1.5, 'DisplayName', 'Eliashberg');
if any(idx_p2)
    plot(paper_im.nu(idx_p2), paper_im.sigma(idx_p2), '--*', 'DisplayName', 'Paper', ...
         'Color', 'k', 'MarkerFaceColor', 'k')
end
if any(idx_exp2)
    plot(s2_data.nu(idx_exp2), s2_data.sigma(idx_exp2), 'o', 'DisplayName', 'Data', ...
         'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 10)
end
grid on
title(sprintf('Imaginary part Conductivity of Nb ($T_c=%.2f~$K)', Tc), 'Interpreter', 'latex')
xlabel('Frequency (cm^{-1})');
ylabel('\sigma_2(10^5\Omega^{-1}cm^{-1})')
set(gca, 'FontSize', 18)
legend('Interpreter', 'latex', 'FontSize', 18, 'Location', 'best')
exportgraphics(gcf, file_name_img, 'ContentType', 'vector')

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