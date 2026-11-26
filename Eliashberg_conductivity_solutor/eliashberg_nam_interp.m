function [w_out, s1, s2] = eliashberg_nam_interp(w_grid, D, Z, kT, gamma, f_pl, w_req, toCGS)
% sigma(w) da Eq. 5 con interpolazione lineare di D, Z e quadratura adattiva.
% gamma: gamma_imp [meV], usata come 1i*gamma nei denominatori.
if nargin < 8, toCGS = true; end
w = w_grid(:); D = D(:); Z = Z(:);
wmax = w(end);
lim  = find(w >= 2*real(D(2)), 1);
[~, kg] = max(real(w(1:lim)./sqrt(w(1:lim).^2 - D(1:lim).^2)));
wg = w(kg);                                   % bordo del gap
if kT > 0, th = @(x) tanh(x/(2*kT)); else, th = @(x) sign(x); end
fermi = @(x) 0.5*(1 - th(x));
opts = {'RelTol',1e-7,'AbsTol',1e-10,'ArrayValued',false};

w_out = w_req(:);  sig = zeros(numel(w_out),1);
for q = 1:numel(w_out)
    om = w_out(q);
    f1 = @(x) arrayfun(@(xx) F1(xx,om), x);
    f4 = @(x) arrayfun(@(xx) F4(xx,om), x);
    f2 = @(x) arrayfun(@(xx) F2(xx,om), x);
    f3 = @(x) arrayfun(@(xx) F3(xx,om), x);
    wp1 = wpts([wg, om-wg], 0, om/2);
    wp2 = wpts([wg, wg-om], 0, wmax-om);
    I1 = integral(f1, 0, om/2,      'Waypoints', wp1, opts{1:4});
    I4 = integral(f4, 0, om/2,      'Waypoints', wp1, opts{1:4});
    I2 = integral(f2, 0, wmax-om,   'Waypoints', wp2, opts{1:4});
    I3 = integral(f3, 0, wmax-om,   'Waypoints', wp2, opts{1:4});
    sig(q) = f_pl^2/(4*pi*1i*om) * (I1 + I2 - I3 - I4);
end
if toCGS, sig = sig * 1.519267e12/8.98755e11; end
if nargout < 3, s1 = sig; else, s1 = real(sig); s2 = imag(sig); end

    function wp = wpts(c, lo, hi), wp = unique(c(c > lo & c < hi)); end
    function [n,a,e] = nae(x)
        x  = max(x, 1e-9);
        Dx = interp1(w, D, x, 'linear', 0);   Zx = interp1(w, Z, x, 'linear', 1);
        s  = sqrt(x.^2 - Dx.^2);  if real(s) < 0, s = -s; end
        n = x./s;  a = Dx./s;  e = Zx.*s;
    end
    function y = F1(x, om)
        [n1,a1,e1] = nae(om-x);  [n2,a2,e2] = nae(x);
        A = 1 + n1*n2 - a1*a2;  B = 1 - n1*conj(n2) + a1*conj(a2);
        y = (fermi(x)-fermi(x-om)) * (A/(e1+e2+1i*gamma) - B/(e1-conj(e2)+1i*gamma));
    end
    function y = F4(x, om)
        [n1,a1,e1] = nae(om-x);  [n2,a2,e2] = nae(x);
        B = 1 - n1*conj(n2) + a1*conj(a2);
        y = th(om-x) * real(B/(e1-conj(e2)+1i*gamma));
    end
    function y = F2(x, om)
        [n1,a1,e1] = nae(om+x);  [n2,a2,e2] = nae(x);
        A = 1 - n1*n2 - a1*a2;  B = 1 + n1*conj(n2) + a1*conj(a2);
        y = (fermi(x)-fermi(x+om)) * (A/(e1+e2+1i*gamma) - B/(e1-conj(e2)+1i*gamma));
    end
    function y = F3(x, om)
        [n1,a1,e1] = nae(om+x);  [n2,a2,e2] = nae(x);
        A = 1 - n1*n2 - a1*a2;
        y = th(om+x) * real(A/(e1+e2+1i*gamma));
    end
end