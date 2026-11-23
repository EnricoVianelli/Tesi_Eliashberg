function [s1, s2] = eliashberg_nam_interp(w, D_w, Z_w, kT, gamma, f_pl)
% sigma(w) Eliashberg, formulazione di Nam (Eq. 5, Karakozov-Maksimov-Pronin 2003)
% w    : griglia di frequenze [meV], crescente, w(1) = 0 consigliato
% D_w  : gap complesso Delta(w) sulla griglia w (da Eliashberg a T fissata)
% Z_w  : funzione di rinormalizzazione Z(w) complessa sulla griglia w
% kT   : temperatura [meV];  gamma : gamma_imp [meV];  f_pl : omega_plasma [meV]

w   = w(:).';  D_w = D_w(:).';  Z_w = Z_w(:).';
opts = {'RelTol',1e-7,'AbsTol',1e-10};
wmax = w(end);
D0   = max(real(D_w));                    % bordo del gap, per i waypoints

% Fermi e tanh (T=0 gestito con la funzione segno)
if kT > 0
    th = @(x) tanh(x/(2*kT));
else
    th = @(x) sign(x);
end
fermi = @(x) 0.5*(1 - th(x));

sigma = zeros(size(w));
for i = 1:numel(w)
    om = w(i);
    if om <= 0, sigma(i) = NaN; continue; end

    % --- I1: x in [0, om/2] ---
    A1 = @(x) 0; %#ok<NASGU> (placeholder, vedi sotto)
    F1 = @(x) integrand1(x, om, D_w, Z_w, w, gamma, fermi);
    F4 = @(x) integrand4(x, om, D_w, Z_w, w, gamma, th);
    % --- I2, I3: x in [0, wmax] ---
    F2 = @(x) integrand2(x, om, D_w, Z_w, w, gamma, fermi);
    F3 = @(x) integrand3(x, om, D_w, Z_w, w, gamma, th);

    wp1 = wpts([D0, om - D0],      0, om/2);
    wp2 = wpts([D0, D0 - om],      0, wmax);

    I1 = integral(F1, 0, om/2, 'Waypoints', wp1, opts{:});
    I4 = integral(F4, 0, om/2, 'Waypoints', wp1, opts{:});
    I2 = integral(F2, 0, wmax, 'Waypoints', wp2, opts{:});
    I3 = integral(F3, 0, wmax, 'Waypoints', wp2, opts{:});

    sigma(i) = f_pl^2/(4*pi*1i*om) * (I1 + I2 - I3 - I4);   % I3, I4 con segno meno
end
sigma = sigma * 1.519267e12/8.98755e11;      % meV/hbar -> s^-1 -> (Ohm cm)^-1
if nargout < 2
    s1 = sigma;
else
    s1 = real(sigma);  s2 = imag(sigma);
end
end

% ======================= funzioni locali =======================

function wp = wpts(c, lo, hi)
wp = unique(c(c > lo & c < hi));
end

function [n, a, e] = nae(x, w, D, Z)
% n, a, eps (Eq. 6) con interpolazione di D e Z; oltre la griglia: D=0, Z=1
x  = max(x, w(1));
Dx = interp1(w, D, x, 'linear', 0);
Zx = interp1(w, Z, x, 'linear', 1);
arg = x.^2 - Dx.^2;
s   = sqrt(arg);                         % ramo: Re>0 sopra il gap, Im>0 sotto
m   = real(arg) < 0;
s(m  & imag(s) < 0) = -s(m  & imag(s) < 0);
s(~m & real(s) < 0) = -s(~m & real(s) < 0);
n = x ./ s;
a = Dx ./ s;
e = Zx .* s;
end

function y = integrand1(x, om, D, Z, w, g, fermi)
[n1,a1,e1] = nae(om - x, w, D, Z);
[n2,a2,e2] = nae(x,      w, D, Z);
A = 1 + n1.*n2        - a1.*a2;
B = 1 - n1.*conj(n2)  + a1.*conj(a2);
y = (fermi(x) - fermi(x - om)) .* ( A./(e1 + e2 + 2i*g) - B./(e1 - conj(e2) + 2i*g) );
end

function y = integrand2(x, om, D, Z, w, g, fermi)
[n1,a1,e1] = nae(om + x, w, D, Z);
[n2,a2,e2] = nae(x,      w, D, Z);
A = 1 - n1.*n2        - a1.*a2;
B = 1 + n1.*conj(n2)  + a1.*conj(a2);
y = (fermi(x) - fermi(x + om)) .* ( A./(e1 + e2 + 2i*g) - B./(e1 - conj(e2) + 2i*g) );
end

function y = integrand3(x, om, D, Z, w, g, th)   % verra' sottratto
[n1,a1,e1] = nae(om + x, w, D, Z);
[n2,a2,e2] = nae(x,      w, D, Z);
A = 1 - n1.*n2 - a1.*a2;
y = th(om + x) .* real( A./(e1 + e2 + 2i*g) );
end

function y = integrand4(x, om, D, Z, w, g, th)   % verra' sottratto
[n1,a1,e1] = nae(om - x, w, D, Z);
[n2,a2,e2] = nae(x,      w, D, Z);
B = 1 - n1.*conj(n2) + a1.*conj(a2);
y = th(om - x) .* real( B./(e1 - conj(e2) + 2i*g) );
end