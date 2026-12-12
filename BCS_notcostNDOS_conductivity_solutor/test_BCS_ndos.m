% Parameters
Tc     = 1.2;                           % K
Tc_film = 1.76;
kB     = 0.08617;                       % meV/K
cm2meV = 1/8.065556846;

alpha = 3.53;                           % coupling 2*D0/KbTc in BCS
Delta0 = 0.5*alpha*kB*Tc;               % meV, BCS weak coupling
L = 169;
T = 1;
kT = T*kB;
Delta  = Delta0*tanh(1.74*sqrt(Tc/T - 1));      % approx. BCS gap(T) for T near Tc
Delta_film = Delta0*tanh(1.74*sqrt(Tc_film/T-1));
% Setting up the integration
w = linspace(0.1, 7, 200);                  % Freq in cm^-1
hw = w * cm2meV;                            % Photon energies in meV
[s1, s2] = mattis_bardeen(hw, Delta, kT);
[s1_film, s2_film] = mattis_bardeen(hw, Delta_film, kT);
mat = struct('n0', 0.130e-5, 'EF_bulk', 11700, 'hbar2m', 7619.9642);
[s1_ndos, s2_ndos, ~, info] = mattis_bardeen_ndos(hw, Delta, kT,L, mat);       % Function to evaluate M-B integral conductivity
display(info);

% Plotting Real
title_text_real = ['Real part of Conductivity of Al at $T=$', num2str(T),' K'];
file_name_real = ['BCS_Pb_real_conductivity_ndos_', num2str(T), 'K.pdf'];

figure
hold on
plot(w, s1, '-k', 'Displayname','MB $\Delta_{bulk}(T_c=1.2~K)$', LineWidth=1.5)
plot(w, s1_film, '-b', 'Displayname','MB $\Delta_{film}(T_c=1.76~K)$', LineWidth=1.5)
plot(w, s1_ndos, '--r', 'Displayname','NDOS $\Delta_{bulk}$, $L_c=169$~A', LineWidth=1.5)
title(title_text_real, 'Interpreter', 'Latex')
xlabel('Frequency (cm^{-1})'); 
ylabel('\sigma_1/\sigma_n (\omega)');
legend('Interpreter', 'Latex', 'Fontsize', 16); grid on
set(gca, 'FontSize', 16) 
%exportgraphics(gcf, file_name_real, 'ContentType', 'vector');

% Plotting Img
title_text_img = ['Imaginary part of Conductivity of Al at $T=$', num2str(T),' K'];
file_name_img = ['BCS_Pb_img_conductivity_ndos_', num2str(T), 'K.pdf'];

figure
hold on
plot(w, s2, '-k', 'Displayname','MB $\Delta_{bulk}(T_c=1.2~K)$', LineWidth=1.5)
plot(w, s2_film, '-b', 'Displayname','MB $\Delta_{film}(T_c=1.76~K)$', LineWidth=1.5)
plot(w, s2_ndos, '--r', 'Displayname','NDOS $\Delta_{bulk}$, $L_c=169$~A', LineWidth=1.5)
title(title_text_img, 'Interpreter', 'Latex')
xlabel('Frequency (cm^{-1})'); 
ylabel('\sigma_2/\sigma_n (\omega)');
legend('Interpreter', 'Latex', 'Fontsize', 16); grid on
set(gca, 'FontSize', 16) 
%exportgraphics(gcf, file_name_img, 'ContentType', 'vector');