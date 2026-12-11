%% Example: generalized Mattis-Bardeen conductivity with confinement NDOS
% Define these material/geometry parameters using the values appropriate
% to the film under study. No material-specific values are assumed here.

% Material and film parameters
L_A = input('Film thickness L [Angstrom] = ');
n0_m3 = input('Carrier concentration n0 [m^-3] = ');
EFbulk_meV = input('Bulk Fermi energy EF,bulk [meV] = ');

film.L_A = L_A;
film.n0_m3 = n0_m3;
film.EFbulk_meV = EFbulk_meV;
% Optional effective mass in units of the bare electron mass:
% film.m_eff_rel = 1.0;

% Superconducting parameters
T = input('Temperature T [K] = ');
kB = 0.08617333262;   % meV/K
kT = kB*T;
Delta = input('BCS gap Delta(T) [meV] = ');

% Frequency grid
nu_cm = linspace(1,30,100);        % wavenumber [cm^-1]
hw = nu_cm/8.065543937;             % photon energy [meV]

% Numerical settings for Kramers-Kronig transform
opts.RelTol = 1e-7;
opts.AbsTol = 1e-10;
opts.KKLinearPoints = 800;
opts.KKLogPoints = 400;
% opts.KKMax_meV = ...;             % optional; must exceed max(hw)

[sigma1_ratio, sigma2_ratio, info] = ...
    mattis_bardeen_ndos(hw,Delta,kT,film,opts);

% sigma1_ratio = sigma_1s(hw)/sigma_1n(hw), Eq. (12)
% sigma2_ratio = sigma_2s(hw)/sigma_1n(0), normalization of Eq. (17)-(18)

figure;
plot(nu_cm,sigma1_ratio,'LineWidth',1.5);
grid on;
xlabel('Frequency (cm^{-1})');
ylabel('\sigma_{1s}(\omega)/\sigma_{1n}(\omega)');

figure;
plot(nu_cm,sigma2_ratio,'LineWidth',1.5);
grid on;
xlabel('Frequency (cm^{-1})');
ylabel('\sigma_{2s}(\omega)/\sigma_{1n}(0)');

% Inspect the confinement NDOS in the energy window relevant to MB.
Eplot = linspace(-info.DOS.EF_meV,info.DOS.EF_meV,2000);
[Nplot,~] = ndos_confinement(Eplot,film);
figure;
plot(Eplot,Nplot,'LineWidth',1.5);
grid on;
xlabel('Energy relative to E_F (meV)');
ylabel('N(E)/N_{bulk}(0)');
title(sprintf('Confinement NDOS: %s, L_c = %.3g A', ...
    info.DOS.regime,info.DOS.Lc_A));

% Useful convergence diagnostics:
disp(info.DOS);
disp(info.kk);
