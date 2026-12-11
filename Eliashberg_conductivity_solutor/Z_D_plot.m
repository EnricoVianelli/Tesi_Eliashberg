d = readmatrix('Nb/NbT8.2.dat', 'NumHeaderLines', 1);   % w Z1 Z2 D1 D2
T = 8.2;
w  = d(:,1);
D1 = d(:,2);
D2 = d(:,3);
Z1 = d(:,4);
Z2 = d(:,5);

D = D1 + 1i*D2;
x = w.^2 - D.^2;          % argomento di s(w) = sqrt(w^2 - D^2)
s = sqrt(x);
s(real(s) < 0) = -s(real(s) < 0);

tol = 1e-2;
near_zeros = abs(x) <= tol;
n_near_zeros = sum(near_zeros);

fprintf('Punti con |w^2 - D^2| <= %.1e: %d\n', tol, n_near_zeros);
fprintf('Valore minimo di |s(w)|: %.3e (a w = %.6f meV)\n', min(abs(s)), w(find(abs(s) == min(abs(s)), 1)));

xmax = max(w);
% plot --------------- Z --------------------------------------------------
file_name_Z = ['Elbg_Nb_Z_', num2str(T), 'K.pdf'];
figure
set(gca, 'FontSize', 18)
hold on
plot(w,Z1, '-', 'Color', 'r', 'DisplayName', 'Re(Z)');
plot(w,Z2, '-', 'Color', 'k', 'DisplayName', 'Im(Z)');
xlabel('\omega (meV)');
ylabel('Z(\omega)');
xlim([0 xmax]);
title('Nb T=4.5 K - Z(\omega)')
legend('Interpreter', 'latex', 'FontSize', 18, 'Location', 'best')
grid on
%exportgraphics(gcf, file_name_Z, 'ContentType', 'vector')

% plot -------------- Delta -----------------------------------------------
file_name_D = ['Elbg_Nb_D_', num2str(T), 'K.pdf'];
figure
set(gca, 'FontSize', 18)
hold on
plot(w,D1, '-', 'Color', 'r', 'DisplayName', 'Re($\Delta$)');
plot(w,D2, '-', 'Color', 'k', 'DisplayName', 'Im($\Delta$)');
xlabel('\omega (meV)');
ylabel('\Delta(\omega)');
xlim([0 xmax]);
title('Nb T=4.5 K - \Delta(\omega)')
legend('Interpreter', 'latex', 'FontSize', 18, 'Location', 'best')
grid on
%exportgraphics(gcf, file_name_D, 'ContentType', 'vector')
