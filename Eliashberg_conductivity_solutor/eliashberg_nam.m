function [w_out, s1, s2] = eliashberg_nam(w_grid, D, Z, kT, gamma, f_pl, w_req, toCGS)
% sigma(w) da Eq. 5 (Nam), Karakozov-Maksimov-Pronin 2003.
% w_grid     : grid [meV], w(k) = (k-1)*h uniform with integer k as in NbT05b.dat
% D, Z  : Delta(w), Z(w) gap and normalization fn. at fixed T from sol. of Eliashberg eqs. 
% kT    : temperature [meV];  gamma : gamma_imp [meV] scattering rate from impurities
% f_pl  : plasma freq [meV]
% w_req  : freq. at which sigma will be calculated [meV] 
% toCGS : true -> sigma in (Ohm cm)^-1; false -> meV (hbar = 1)

if nargin < 8, toCGS = true; end
w = w_grid(:); D = D(:); Z = Z(:);
N = numel(w);
h = w(end)/(N-1); % grid step
%h = w(2) - w(1);
% --- sqrt branch Re(s) >= 0 and n, a, epsilon on the grid ---
s = sqrt(w.^2 - D.^2);
%idx = real(s) < 0;
%s(idx) = -s(idx);
neg = real(s) < 0 | (abs(real(s)) <= eps*abs(s) & imag(s) < 0);
s(neg) = -s(neg);
n = w ./ s;
a = D ./ s;
e = Z .* s;

if kT > 0, th = @(x) tanh(x/(2*kT)); else, th = @(x) sign(x); end
fermi = @(x) 0.5*(1 - th(x));

m_all = max(2*round(w_req(:)/(2*h)), 2);      % find even multiple of h in w_grid ~ w_req for integ. in [0,w_req/2] (error 2*h)
w_out  = m_all*h;                             % m*h = w_req
sigma   = zeros(numel(m_all), 1);

for q = 1:numel(m_all)
    m  = m_all(q); 
    om = m*h;   
    if m >= N, sigma(q) = NaN; continue; end

    % ---- integrals on [0, om/2]: k = 0,...,m/2, (om-x) -> index m-k ----
    K  = (0:m/2).';   J = m - K;   
    x = K*h;                             % x = w' integ variable
    K1 = K+1;  J1 = J+1;                 % indices
    A  = 1 + n(J1).*n(K1) - a(J1).*a(K1);
    B  = 1 - n(J1).*conj(n(K1)) + a(J1).*conj(a(K1));
    den_p = e(J1) + e(K1) + 2i*gamma;
    den_m = e(J1) - conj(e(K1)) + 2i*gamma;
    F1 = (fermi(x) - fermi(x - om)).* (A./den_p - B./den_m);
    F4 = th(om - x).* real(B./den_m);

    % ---- integrals on [0, w(end)-om]:(om+x) -> index m+k ----
    K2 = (0:N-1-m).';  J2 = m + K2;  
    x2 = K2*h;  
    K21 = K2+1;  J21 = J2+1;
    A2 = 1 - n(J21).*n(K21)- a(J21).*a(K21);
    B2 = 1 + n(J21).*conj(n(K21)) + a(J21).*conj(a(K21));
    den_p2 = e(J21) + e(K21) + 2i*gamma;
    den_m2 = e(J21) - conj(e(K21)) + 2i*gamma;
    F2 = (fermi(x2) - fermi(x2 + om)).* (A2./den_p2 - B2./den_m2);
    F3 = th(om + x2).* real(A2./den_p2);
    
    I = h*( trapz(F1) + trapz(F2) - trapz(F3) - trapz(F4) );
    sigma(q) = f_pl^2/(4*pi*1i*om) * I;
end
%disp(max(abs(w_out - w_grid(m_all+1))))   % <= ~1e-5 

if toCGS   % meV/hbar(meV*s) -> 1s^-1 -> (Ohm cm)^-1/(8.98755e11)
    sigma = sigma/(6.582119569e-13*8.98755e11); %1.519267e12/8.98755e11;    
end
if nargout < 3
    s1 = sigma;
else
    s1 = real(sigma);  s2 = imag(sigma);
end
end