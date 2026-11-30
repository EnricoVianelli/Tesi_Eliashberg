function [w_out, s1, s2, info] = eliashberg_nam_v2(w_grid, D, Z, kT, gamma, f_pl, w_req, toCGS, opts)
% sigma(w) da Eq. 5 (Nam), Karakozov-Maksimov-Pronin 2003.
%
% Differences with eliashberg_nam.m:
%  * D(w), Z(w) interp with cubic-spline  -> every w_req .
%  * Integration domain is splitted in the semi-singular points where:
%       Re(sqrt(w^2-D(w)^2)) = 0
%  * In every sub-interval: Gauss-Legendre build with geometric mesh
%    (panels reducing by 1/2) towards every semi-singular point.
%
% w_grid : grid [meV]
% kT     : [meV]      gamma : gamma_imp [meV] 
% f_pl   : [meV]      w_req : frequenze [meV]
% toCGS  : true -> (Ohm cm)^-1 ; false -> meV (hbar=1)
% opts:
%   .order  = 12      Gauss-Legendre points per panel
%   .dmin   = h/4     width of the last panel near a semi-sing point
%   .dxf    = 0.1     width base panels for x < wfine [meV]
%   .dxc    = 1.0     width base panels for x > wfine [meV]
%   .wfine  = 40      [meV]
%   .nthr   = 2       threshold for |n| to find a gap edge
%   .check  = false   if true: recalculate with finer grid and reports the relative diff in info.relchange
if nargin < 8 || isempty(toCGS), toCGS = true; end

w = w_grid(:); D = D(:); Z = Z(:);
N = numel(w); wmax = w(end); h = wmax/(N-1);

if nargin < 9, opts = struct(); end
par = struct('order',12, 'dmin',h/4, 'dxf',0.1, 'dxc',1.0, 'wfine',40, 'nthr',2, 'check',false);
fn = fieldnames(opts);
for i = 1:numel(fn), par.(fn{i}) = opts.(fn{i}); end

% ---- interpolanti (parte reale/immaginaria separate) --------------------
% Im(Z) ~ 1/w per w->0 (Im(w*Z) -> costante) e Z2(w=0) nel file e' un
% segnaposto: interpolo Re(Z) e Im(w*Z), e estrapolo Im(w*Z) in w=0.
ZIw = w .* imag(Z);
ZIw(1) = 2*ZIw(2) - ZIw(3);
Pi.Dr  = griddedInterpolant(w, real(D), 'spline');
Pi.Di  = griddedInterpolant(w, imag(D), 'spline');
Pi.Zr  = griddedInterpolant(w, real(Z), 'spline');
Pi.ZIw = griddedInterpolant(w, ZIw,     'spline');

% ---- bordi del gap: massimi locali di |n| sulla griglia, raffinati ------
E = find_edges(w, D, Pi, par.nthr);

% ---- calcolo ------------------------------------------------------------
w_out = w_req(:);
sigma = nan(numel(w_out), 1);
relchange = nan(numel(w_out), 1);
[xg, wg] = gauleg(par.order);
for q = 1:numel(w_out)
    om = w_out(q);
    if om <= 0 || om >= wmax, continue; end
    sigma(q) = sigma_at(om, Pi, E, kT, gamma, f_pl, wmax, par, xg, wg);
    if par.check
        p2 = par; p2.order = 2*par.order; p2.dmin = par.dmin/4; p2.dxf = par.dxf/2;
        [xg2, wg2] = gauleg(p2.order);
        s_ref = sigma_at(om, Pi, E, kT, gamma, f_pl, wmax, p2, xg2, wg2);
        relchange(q) = abs(sigma(q)-s_ref)/abs(s_ref);
    end
end

if toCGS
    sigma = sigma/(6.582119569e-13*8.98755e11);   % meV -> s^-1 -> (Ohm cm)^-1
end
info.edges = E; info.relchange = relchange; info.par = par;
if nargout < 3
    s1 = sigma;
else
    s1 = real(sigma);  s2 = imag(sigma);
end
end

% =========================================================================
function sig = sigma_at(om, Pi, E, kT, gamma, f_pl, wmax, par, xg, wg)
if kT > 0, th = @(x) tanh(x/(2*kT)); else, th = @(x) sign(x); end
fermi = @(x) 0.5*(1 - th(x));
E = E(:);

% ---- insieme 1: x in [0, om/2]  (F1 e F4), argomenti x e om-x ------------
up1 = om/2;
P1  = unique([linspace(0, up1, max(2, ceil(up1/par.dxf)+1)).'; ...
              pick(E, 0, up1); pick(om-E, 0, up1)]);
S1  = [0; up1; E; om-E];
[x, wt] = build_nodes(P1, S1, xg, wg, par.dmin);
[nx, ax, ex] = nae(x,    Pi);
[nj, aj, ej] = nae(om-x, Pi);
A  = 1 + nj.*nx - aj.*ax;
B  = 1 - nj.*conj(nx) + aj.*conj(ax);
dp = ej + ex + 2i*gamma;
dm = ej - conj(ex) + 2i*gamma;
I1 = sum(wt .* (fermi(x) - fermi(x-om)) .* (A./dp - B./dm));
I4 = sum(wt .* th(om-x) .* real(B./dm));

% ---- insieme 2: x in [0, wmax-om]  (F2 e F3), argomenti x e om+x ---------
up2  = wmax - om;
base = [(0:par.dxf:min(par.wfine,up2)).'; (par.wfine:par.dxc:up2).'; up2];
P2   = unique([base; pick(E, 0, up2); pick(E-om, 0, up2)]);
S2   = [0; E; E-om];
[x, wt] = build_nodes(P2, S2, xg, wg, par.dmin);
[nx, ax, ex] = nae(x,    Pi);
[nj, aj, ej] = nae(om+x, Pi);
A  = 1 - nj.*nx - aj.*ax;
B  = 1 + nj.*conj(nx) + aj.*conj(ax);
dp = ej + ex + 2i*gamma;
dm = ej - conj(ex) + 2i*gamma;
I2 = sum(wt .* (fermi(x) - fermi(x+om)) .* (A./dp - B./dm));
I3 = sum(wt .* th(om+x) .* real(A./dp));

sig = f_pl^2/(4*pi*1i*om) * (I1 + I2 - I3 - I4);
end

% =========================================================================
function [n, a, e] = nae(x, Pi)
% n, a, epsilon a frequenza x (vettore colonna, x>0) dalle spline di D, Z
Dx = Pi.Dr(x) + 1i*Pi.Di(x);
Zx = Pi.Zr(x) + 1i*Pi.ZIw(x)./x;
s  = sqrt(x.^2 - Dx.^2);
neg = real(s) < 0 | (abs(real(s)) <= eps*abs(s) & imag(s) < 0);  % Re(s)>=0; Im(s)>0 sotto il gap
s(neg) = -s(neg);
n = x./s;  a = Dx./s;  e = Zx.*s;
end

% =========================================================================
function E = find_edges(w, D, Pi, nthr)
% bordi del gap = massimi locali di |n| = |w/sqrt(w^2-D^2)| sopra soglia
s = sqrt(w.^2 - D.^2);
neg = real(s) < 0 | (abs(real(s)) <= eps*abs(s) & imag(s) < 0);
s(neg) = -s(neg);
an = abs(w./s);  an(1) = 0;
k = find(an(2:end-1) > an(1:end-2) & an(2:end-1) >= an(3:end) & an(2:end-1) > nthr) + 1;
E = zeros(0,1);
for j = 1:numel(k)
    f = @(x) -abs(nae_n(x, Pi));
    E(end+1,1) = fminbnd(f, w(k(j)-1), w(k(j)+1), optimset('TolX',1e-10)); 
end
end

function n = nae_n(x, Pi)
n = nae(x, Pi);
end

% =========================================================================
function [x, wt] = build_nodes(P, S, xg, wg, dmin)
% Gauss-Legendre composta su [P(1),P(end)]; ogni sotto-intervallo [a,b] viene
% suddiviso in modo geometrico (passo che raddoppia, partendo da dmin) verso
% gli estremi che coincidono con un punto singolare di S.
tol = 1e-12;
X = cell(numel(P)-1, 1);  W = X;
for i = 1:numel(P)-1
    a = P(i); b = P(i+1);  X{i} = zeros(0,1); W{i} = zeros(0,1);
    if b - a < tol, continue; end
    half = (b-a)/2;
    t = dmin * 2.^(0:max(0,ceil(log2(half/dmin))));
    t = t(t < half);
    ed = [a b];
    if any(abs(a-S) < tol), ed = [ed, a + t]; end
    if any(abs(b-S) < tol), ed = [ed, b - t]; end
    ed = unique(ed);
    l = ed(1:end-1);  r = ed(2:end);
    xm = xg*(0.5*(r-l)) + 0.5*(r+l);          % p x npannelli
    wm = wg*(0.5*(r-l));
    X{i} = xm(:);  W{i} = wm(:);
end
x = vertcat(X{:});  wt = vertcat(W{:});
end

function v = pick(v, lo, hi)
v = v(v > lo & v < hi);
v = v(:);
end

function [x, w] = gauleg(p)
% nodi e pesi Gauss-Legendre su [-1,1] (Golub-Welsch)
k = 1:p-1;  b = k./sqrt(4*k.^2 - 1);
[V, L] = eig(diag(b,1) + diag(b,-1));
[x, i] = sort(diag(L));
w = 2*(V(1,i).').^2;
end