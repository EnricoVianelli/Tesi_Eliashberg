% parameters
T = 4.5;         % in K
kB = 0.08617;    % kB in meV/K
kT = kB*T;       
f_pl = 9200;     % plasma freq in meV from Maksimov paper
Tc = 8.31;       % in K
gamma = 46.68/2; %150*0.123984;     % [meV] from rho_0 in paper (Be careful gamma_imp in paper is defined as g_imp/2)

% Extraction of w grid, Z(w) and D(w) 
d = readmatrix('NbT05b.dat', 'NumHeaderLines', 1);   % w Z1 Z2 D1 D2
w = d(:,1); 
Z = d(:,2) + 1i*d(:,3);  
D = d(:,4) + 1i*d(:,5);

% Call function
w_req = linspace(5.74551, 30, 30);              % freq. to evaluate sigma in cm^-1 
w_req = w_req * 0.123984;                       % conv in meV
[wo, s1, s2] = eliashberg_nam(w, D, Z, kT, gamma, f_pl, w_req);
[wo_v2, s1_v2, s2_v2, info] = eliashberg_nam_hybrid(w, D, Z, kT, gamma, f_pl, w_req);

% check difference
%disp(info)
%s_trap = s1 + 1i*s2;
%s_GL = s1_v2 + 1i*s2_v2;
%disp(max(abs(s_trap - s_GL)));

% extract papers results
Re = readtable('Nb_eliashberg_real_cond.csv'); Im = readtable('Nb_eliashberg_img_cond.csv');

% extract Nb data Pronin
raw = readtable('nb_digitized_exp_data.csv');
s1_data = raw(raw.panel==1,:);  s2_data = raw(raw.panel==2,:);

% Plotting real part --------------------------------------
file_name_real = ['Elbg_Nb_real_cond_', num2str(T), 'K.pdf'];
figure
set(gca, 'FontSize', 18)
hold on
plot(wo*8.065556846, s1*1e-5,'--*', 'Color', 'b', 'LineWidth', 1.5, 'DisplayName', 'My code'); % 1 meV = 8.0655 cm^-1
plot(wo_v2*8.065556846, s1_v2*1e-5,'--*', 'Color', 'r', 'LineWidth', 1.5, 'DisplayName', 'My code 2'); % 1 meV = 8.0655 cm^-1
idx_exp = abs(s1_data.T - 4.5) < 1e-6;
idx_paper = abs(Re.T - 4.5) < 1e-6;
if any(idx_exp)
    plot(Re.nu(idx_paper), Re.sigma(idx_paper), '-o', 'Displayname', 'Paper', 'Color', 'k', 'MarkerFaceColor', 'k')
    plot(s1_data.nu(idx_exp), s1_data.sigma(idx_exp), 'v', 'Displayname', 'Data', 'MarkerEdgeColor', 'r', 'MarkerFaceColor', 'r')
end
grid on
title(sprintf('Real part Conductivity of Nb ($T_c=%.2f~$K)',Tc ), 'Interpreter', 'latex')
xlabel('Frequency (cm^{-1})'); 
%ylabel('\sigma_1/\sigma_n (\omega)');
ylabel('\sigma_1(10^5\Omega^{-1}cm^{-1})')
legend('Interpreter', 'latex', 'FontSize', 18, 'Location', 'best')
%exportgraphics(gcf, file_name_real, 'ContentType', 'vector')

% Plotting imaginary part -----------------------------------
file_name_img = ['Elbg_Nb_imm_cond_', num2str(T), 'K.pdf'];
figure
hold on
plot(wo*8.065556846, s2*1e-5, '--*', 'Color', 'b', 'LineWidth', 1.5, 'DisplayName', 'My code'); % 1 meV = 8.0655 cm^-1
plot(wo_v2*8.065556846, s2_v2*1e-5,'--*', 'Color', 'r', 'LineWidth', 1.5, 'DisplayName', 'My code 2'); % 1 meV = 8.0655 cm^-1
idx_exp = abs(s2_data.T - 4.5) < 1e-6;
idx_paper = abs(Im.T - 4.5) < 1e-6;
if any(idx_exp)
    plot(Im.nu(idx_paper), Im.sigma(idx_paper), '-o', 'Displayname', 'Paper', 'Color', 'k', 'MarkerFaceColor','k')
    plot(s2_data.nu(idx_exp), s2_data.sigma(idx_exp), 'v', 'Displayname', 'Data', 'MarkerEdgeColor', 'r', 'MarkerFaceColor', 'r')
end
grid on
title(sprintf('Imaginary part Conductivity of Nb ($T_c=%.2f~$K)',Tc ), 'Interpreter', 'latex')
xlabel('Frequency (cm^{-1})'); 
%ylabel('\sigma_2/\sigma_n (\omega)');
ylabel('\sigma_2(10^5\Omega^{-1}cm^{-1})')
set(gca, 'FontSize', 18)
legend('Interpreter', 'latex', 'FontSize', 18, 'Location', 'best')
%exportgraphics(gcf, file_name_img, 'ContentType', 'vector')
