% parameters
T_list = [2, 4.5, 6, 7.5, 8, 8.2]; % in K
kB = 0.08617;                       % kB in meV/K
f_pl = 9200;                        % plasma freq in meV from Maksimov paper
Tc = 8.31;                          % in K
gamma = 46.68/2;                    % [meV] from rho_0 in paper (Be careful gamma_imp in paper is defined as g_imp/2)
alpha = 4.1;                        % coupling 2*D0/KbTc
Delta0 = 0.5*alpha*kB*Tc;           % meV, BCS weak coupling
sigma_n = 10/4.1;                      % f_pl^2/(4*pi*2*gamma)/(6.582119569e-13*8.98755e11)/1e5;
Dl = [1.490, 1.435, 1.290, 0.965, 0.755, 0.230];
% Frequencies to evaluate sigma
w_req = linspace(5.74551, 30, 30);  % freq. to evaluate sigma in cm^-1 
w_req = w_req * 0.123984;           % conv in meV

% Extract Nb data Pronin and papers results
raw = readtable('nb_digitized_exp_data.csv');
s1_data = raw(raw.panel == 1, :);
s2_data = raw(raw.panel == 2, :);

Re = readtable('Nb_eliashberg_real_cond.csv');
Im = readtable('Nb_eliashberg_img_cond.csv');

% Palette colori: un colore distinto per ogni T
colors = lines(numel(T_list));

% Creazione delle 2 figure (Reale e Immaginaria)
fig_re = figure;
ax_re = axes(fig_re);
set(ax_re, 'FontSize', 18)
hold(ax_re, 'on')
grid(ax_re, 'on')
title(ax_re, sprintf('Real part Conductivity of Nb ($T_c = %.2f~$K)', Tc), 'Interpreter', 'latex')
xlabel(ax_re, 'Frequency (cm^{-1})');
ylabel(ax_re, '\sigma_1(10^5\Omega^{-1}cm^{-1})')

fig_im = figure;
ax_im = axes(fig_im);
set(ax_im, 'FontSize', 18)
hold(ax_im, 'on')
grid(ax_im, 'on')
title(ax_im, sprintf('Imaginary part Conductivity of Nb ($T_c = %.2f~$K)', Tc), 'Interpreter', 'latex')
xlabel(ax_im, 'Frequency (cm^{-1})');
ylabel(ax_im, '\sigma_2(10^5\Omega^{-1}cm^{-1})')

for idx_T = 1:numel(T_list)
    T = T_list(idx_T);
    c = colors(idx_T, :);
    kT = kB * T;
    Delta = Dl(idx_T);%Delta0 * tanh(1.74 * sqrt(Tc/T - 1));
    fprintf('\n=== T = %g K | Delta_BCS = %.6f meV ===\n', T, Delta);

    % Extraction of w grid, D(w) and Z(w)
    dat_file = fullfile('swave', sprintf('NbT%g.dat', T));
    if ~isfile(dat_file)
        warning('File %s non trovato. Salto T = %g K.', dat_file, T);
        continue
    end
    d = readmatrix(dat_file, 'NumHeaderLines', 0);   % w D1 D2 Z1 Z2
    w = d(:, 1);
    D = d(:, 2) + 1i * d(:, 3);
    Z = d(:, 4) + 1i * d(:, 5);

    % Call functions
    [wo_El, s1_El, s2_El] = eliashberg_nam(w, D, Z, kT, gamma, f_pl, w_req); % Nam 
    [s1_BCS, s2_BCS] = zimmermann_finite_tau(w_req, Delta, kT, 2*gamma);     % BCS

    % --- Plot Real part ---
    plot(ax_re, wo_El*8.065556846, s1_El*1e-5,    '-o',  'Color', c, 'LineWidth', 1.5, 'DisplayName', sprintf('Elbg $T=%g$K', T));
    plot(ax_re, w_req*8.065556846, s1_BCS*sigma_n, '--*', 'Color', c, 'LineWidth', 1.5, 'DisplayName', sprintf('BCS $T=%g$K', T));

    idx_paper_re = abs(Re.T - T) < 1e-6;
    if any(idx_paper_re)
       %plot(ax_re, Re.nu(idx_paper_re), Re.sigma(idx_paper_re), '--v', 'Color', c, 'MarkerFaceColor', c, 'LineWidth', 1.2, 'DisplayName', sprintf('Paper $T=%g$K', T));
    end

    idx_exp_re = abs(s1_data.T - T) < 1e-6;
    if any(idx_exp_re)
       % plot(ax_re, s1_data.nu(idx_exp_re), s1_data.sigma(idx_exp_re), 'o', 'Color', c, 'MarkerEdgeColor', c, 'MarkerFaceColor', c, 'MarkerSize', 5, 'DisplayName', sprintf('Data $T=%g$K', T));
    end

    % --- Plot Imaginary part ---
    plot(ax_im, wo_El*8.065556846, s2_El*1e-5,    '-o',  'Color', c, 'LineWidth', 1.5, 'DisplayName', sprintf('Elbg $T=%g$K', T));
    plot(ax_im, w_req*8.065556846, s2_BCS*sigma_n, '--*', 'Color', c, 'LineWidth', 1.5, 'DisplayName', sprintf('BCS $T=%g$K', T));

    idx_paper_im = abs(Im.T - T) < 1e-6;
    if any(idx_paper_im)
       %plot(ax_im, Im.nu(idx_paper_im), Im.sigma(idx_paper_im), '--v', 'Color', c, 'MarkerFaceColor', c, 'LineWidth', 1.2, 'DisplayName', sprintf('Paper $T=%g$K', T));
    end

    idx_exp_im = abs(s2_data.T - T) < 1e-6;
    if any(idx_exp_im)
       % plot(ax_im, s2_data.nu(idx_exp_im), s2_data.sigma(idx_exp_im), 'o', 'Color', c, 'MarkerEdgeColor', c, 'MarkerFaceColor', c, 'MarkerSize', 5, 'DisplayName', sprintf('Data $T=%g$K', T));
    end
end

legend(ax_re, 'Interpreter', 'latex', 'FontSize', 12, 'Location', 'best')
legend(ax_im, 'Interpreter', 'latex', 'FontSize', 12, 'Location', 'best')

exportgraphics(fig_re, 'Comparison_BCS-Elbg_Nb_real_cond_allT.pdf', 'ContentType', 'vector')
exportgraphics(fig_im, 'Comparison_BCS-Elbg_Nb_img_cond_allT.pdf', 'ContentType', 'vector')