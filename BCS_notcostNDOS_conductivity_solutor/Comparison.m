% Al film, T = 1 K: effect of the confined-film DOS vs effect of the film gap.
% Al parameters: Ummarino-Zaccone, J. Phys.: Condens. Matter 37, 065703 (2025):
%   Tc,bulk = 1.20 K, E_F,bulk = 11700 meV, n0 = 0.130e25 m^-3 -> Lc = 169.1 A, Tc,max = 1.76 K at L = Lc
% Curves:
%   MB, Delta(Tc = 1.20 K)                 standard Mattis-Bardeen, bulk gap
%   NDOS, L = 169 A and 85 A, Delta(Tc = 1.20 K)   film DOS, same bulk gap
%   MB, Delta(Tc = 1.76 K)                 standard Mattis-Bardeen, gap of the film at L = Lc

% ---- parameters ---------------------------------------------------------------
kB     = 0.08617;                       % meV/K
cm2meV = 1/8.065556846;
alpha  = 3.53;                          % 2*Delta0/(kB*Tc), BCS weak coupling
T  = 1;   kT = kB*T;                    % K, meV
gapT = @(Tc) 0.5*alpha*kB*Tc*tanh(1.74*sqrt(Tc/T - 1));   % approx. BCS Delta(T)

Delta_bulk = gapT(1.20);                % meV
Delta_film = gapT(1.76);                % meV
mat    = struct('n0', 0.130e-5, 'EF_bulk', 11700, 'hbar2m', 7619.9642);   % n0 in A^-3
L_list = [169, 85];                     % A

w  = linspace(0.1, 7, 100);            % cm^-1
hw = w*cm2meV;                          % meV

% ---- curves -------------------------------------------------------------------
[s1_mb,   s2_mb  ] = mattis_bardeen(hw, Delta_bulk, kT);
[s1_film, s2_film] = mattis_bardeen(hw, Delta_film, kT);
S1 = zeros(numel(L_list), numel(hw));  S2 = S1;
for i = 1:numel(L_list)
    [S1(i,:), S2(i,:), ~, info] = mattis_bardeen_ndos(hw, Delta_bulk, kT, L_list(i), mat);
    fprintf('L = %g A: %s, E_F = %.0f meV, eps* = %.2f meV\n', L_list(i), info.regime, info.EF, info.eps_star);
end
fprintf('Delta(1 K): Tc = 1.20 K -> %.4f meV,  Tc = 1.76 K -> %.4f meV\n', Delta_bulk, Delta_film);

% ---- plots: same layout for sigma_1 and sigma_2 -------------------------------------
Y   = {s1_mb, s2_mb; s1_film, s2_film};
YL  = {S1, S2};
ylb = {'$\sigma_1/\sigma_n (\omega)$', '$\sigma_2/\sigma_n (\omega)$'};
nm  = {'Real', 'Imaginary'};
cL  = [0.85 0.33 0.10; 0.47 0.67 0.19];        % colours of the NDOS curves

for p = 1:2
    figure('Name', nm{p});  hold on;  grid on
    plot(w, Y{1,p}, '-k', 'LineWidth', 2, ...
        'DisplayName', sprintf('MB, $T_c=1.20$ K ($\\Delta=%.3f$ meV)', Delta_bulk));
    
    plot(w, YL{p}(1,:), '--', 'Color', cL(1,:), 'LineWidth', 2, ...
            'DisplayName', sprintf('NDOS, $L=%g$ \\AA, $T_c=1.20$ K', L_list(1)));
    plot(w, YL{p}(2,:), '*', 'Color', cL(2,:), ...
        'DisplayName', sprintf('NDOS, $L=%g$ \\AA, $T_c=1.20$ K', L_list(2)));

    plot(w, Y{2,p}, '-b', 'LineWidth', 2, ...
        'DisplayName', sprintf('MB, $T_c=1.76$ K ($\\Delta=%.3f$ meV)', Delta_film));
    xlabel('Frequency (cm^{-1})');  ylabel(ylb{p}, 'Interpreter', 'latex');
    title(sprintf('%s part of the conductivity of Al, $T=%g$ K', nm{p}, T), 'Interpreter', 'latex');
    if p == 2, set(gca, 'YScale', 'log'); end
    legend('Interpreter', 'latex', 'FontSize', 16, 'Location', 'best');  set(gca, 'FontSize', 18)
    exportgraphics(gcf, sprintf('MB_NDOS_Al_%s_%gK.pdf', lower(nm{p}), T), 'ContentType', 'vector');
end