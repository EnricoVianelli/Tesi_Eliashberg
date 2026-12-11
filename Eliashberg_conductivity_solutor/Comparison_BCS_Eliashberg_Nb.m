% Compere BCS curve wuth Delta from BCS with Eliashberg curve
% parameters
T =8.2;         % in K
kB = 0.08617;    % kB in meV/K
kT = kB*T;       
f_pl = 9200;     % plasma freq in meV from Maksimov paper
Tc = 8.8;       % in K
gamma = 46.68/2; %150*0.123984;     % [meV] from rho_0 in paper (Be careful gamma_imp in paper is defined as g_imp/2)
alpha = 4.1;                           % coupling 2*D0/KbTc
Delta0 = 0.5*alpha*kB*Tc;               % meV, BCS weak coupling
Delta = Delta0*tanh(1.74*sqrt(Tc/T - 1));
display(Delta)
% Extraction of w grid, Z(w) and D(w) 
d = readmatrix('Nb/NbT8.2.dat', 'NumHeaderLines', 0);   % w Z1 Z2 D1 D2
w = d(:,1); 
D = d(:,2) + 1i*d(:,3);  
Z = d(:,4) + 1i*d(:,5);

% Call functions
w_req = linspace(5.74551, 30, 30);              % freq. to evaluate sigma in cm^-1 
w_req = w_req * 0.123984;                       % conv in meV

[wo_El, s1_El, s2_El] =  eliashberg_nam(w, D, Z, kT, gamma, f_pl, w_req);
[s1_BCS, s2_BCS] = zimmermann_finite_tau(w_req, Delta, kT, 2*gamma);
sigma_n = 10/4.1;%f_pl^2/(4*pi*2*gamma)/(6.582119569e-13*8.98755e11)/1e5;

% extract Nb data Pronin
raw = readtable('nb_digitized_exp_data.csv');
s1_data = raw(raw.panel==1,:);  s2_data = raw(raw.panel==2,:);

% extract papers results
Re = readtable('Nb_eliashberg_real_cond.csv'); Im = readtable('Nb_eliashberg_img_cond.csv');

% Plotting real part --------------------------------------
file_name_real = ['Comparison_BCS-Elbg_Nb_real_cond_', num2str(T), 'K.pdf'];
figure
set(gca, 'FontSize', 18)
hold on
plot(w_req*8.065556846, s1_BCS*sigma_n,'--*', 'Color', 'b', 'LineWidth', 1.5, 'DisplayName', 'BCS'); % 1 meV = 8.0655 cm^-1
plot(wo_El*8.065556846, s1_El*1e-5,'--*', 'Color', 'r', 'LineWidth', 1.5, 'DisplayName', 'Eliashberg'); % 1 meV = 8.0655 cm^-1
idx_exp = abs(s1_data.T - T) < 1e-6;
idx_paper = abs(Re.T - T) < 1e-6;
if any(idx_paper)
    plot(Re.nu(idx_paper), Re.sigma(idx_paper), '--*', 'Displayname', 'Paper', 'Color', 'k', 'MarkerFaceColor', 'k')
    plot(s1_data.nu(idx_exp), s1_data.sigma(idx_exp), 'o', 'Displayname', 'Data', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 10)
end
grid on
title(sprintf('Real part Conductivity of Nb ($T_c=%.2f~$K)',Tc ), 'Interpreter', 'latex')
xlabel('Frequency (cm^{-1})'); 
ylabel('\sigma_1(10^5\Omega^{-1}cm^{-1})')
legend('Interpreter', 'latex', 'FontSize', 18, 'Location', 'best')
%exportgraphics(gcf, file_name_real, 'ContentType', 'vector')

% Plotting imaginary part -----------------------------------
file_name_img = ['Comparison_BCS-Elbg_Nb_img_cond_', num2str(T), 'K.pdf'];
figure
hold on
plot(w_req*8.065556846, s2_BCS*sigma_n, '--*', 'Color', 'b', 'LineWidth', 1.5, 'DisplayName', 'BCS'); % 1 meV = 8.0655 cm^-1
plot(wo_El*8.065556846, s2_El*1e-5,'--*', 'Color', 'r', 'LineWidth', 1.5, 'DisplayName', 'Eliashberg'); % 1 meV = 8.0655 cm^-1
idx_exp = abs(s2_data.T - T) < 1e-6;
idx_paper = abs(Im.T - T) < 1e-6;
if any(idx_paper)
    plot(Im.nu(idx_paper), Im.sigma(idx_paper), '--*', 'Displayname', 'Paper', 'Color', 'k', 'MarkerFaceColor','k')
    plot(s2_data.nu(idx_exp), s2_data.sigma(idx_exp), 'o', 'Displayname', 'Data', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 10)
end
grid on
title(sprintf('Imaginary part Conductivity of Nb ($T_c=%.2f~$K)',Tc ), 'Interpreter', 'latex')
xlabel('Frequency (cm^{-1})'); 
ylabel('\sigma_2(10^5\Omega^{-1}cm^{-1})')
set(gca, 'FontSize', 18)
legend('Interpreter', 'latex', 'FontSize', 18, 'Location', 'best')
%exportgraphics(gcf, file_name_img, 'ContentType', 'vector')
