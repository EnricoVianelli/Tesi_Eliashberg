function [w_out, s1, s2, info] = eliashberg_nam_hybrid(w_grid, D, Z, kT, gamma, f_pl, w_req, toCGS, opts)
% sigma(w) from Eq. 5 (Nam), Karakozov-Maksimov-Pronin 2003.
%
% Strategy:
%  1) Look for the semi-singular points of n(w), a(w), i.e. where s = sqrt(w^2-D^2) ~ 0:
%     Re(w^2 - D^2) = 0 (sign change on the grid, refined with fzero).
%     At such a point |s|^2 = |Im(w^2-D^2)| = 2|ReD*ImD|, and the peak of |n| has
%     half-width  wid = |Im(w^2-D^2)|/(2w) ~ |Im D|  [meV].
%  2) If wid >= imthr*h for all points (peak resolved by the grid):
%        -> original method: trapezoid rule on the grid points (w_req is snapped
%           to the nearest even multiple of h).
%     If wid <  imthr*h for at least one point:
%        -> D, Z interpolated with splines, integration domain split at the
%           singular points (x=E, om-E on [0,om/2];  x=E, E-om on [0,wmax-om])
%           and composite Gauss-Legendre with a geometric mesh towards each
%           singular point.
%
% w_grid : uniform grid [meV], w(1)=0      D, Z : complex Delta(w), Z(w)
% kT [meV], gamma [meV] (as in 2i*gamma of Eq. 5), f_pl [meV], w_req [meV]
% toCGS  : true -> (Ohm cm)^-1 ; false -> meV (hbar=1)
% opts (all optional):
%   .mode   = 'auto'   'auto' | 'grid' | 'interp'  (force the method)
%   .imthr  = 1        threshold on wid in units of h: below it -> 'interp' method
%   .order  = 12       Gauss-Legendre points per panel                  (interp)
%   .dmin   = h/4      last panel next to a singular point              (interp)
%   .dxf    = 0.1      base panel width for x < wfine [meV]             (interp)
%   .dxc    = 1.0      base panel width for x > wfine [meV]             (interp)
%   .wfine  = 40       [meV]                                            (interp)
%   .check  = false    if true (interp): recompute with a finer mesh and
%                      return the relative change in info.relchange
% info: .path ('grid'|'interp'), .edges, .wid, .flag, .relchange, .par
if nargin < 8 || isempty(toCGS), toCGS = true; end

w = w_grid(:); D = D(:); Z = Z(:);
N = numel(w); wmax = w(end); h = wmax/(N-1);

if nargin < 9, opts = struct(); end
par = struct('mode','auto', 'imthr',1, 'order',12, 'dmin',h/4, 'dxf',0.1, ...
             'dxc',1.0, 'wfine',40, 'check',true);
fn = fieldnames(opts);
for i = 1:numel(fn)
    if ~isfield(par, fn{i}), error('unknown option: %s', fn{i}); end
    par.(fn{i}) = opts.(fn{i});
end

% ---- interpolants with spline -------------------------------------------------------
% Im(w*Z) is smooth (Z2 ~ 1/w for w->0) ~ Z2(0) 
ZIw = w .* imag(Z);
ZIw(1) = 2*ZIw(2) - ZIw(3);      % extrapolate Im(w*Z) at w=0
Pi.Dr  = griddedInterpolant(w, real(D), 'spline');
Pi.Di  = griddedInterpolant(w, imag(D), 'spline');
Pi.Zr  = griddedInterpolant(w, real(Z), 'spline');
Pi.ZIw = griddedInterpolant(w, ZIw,     'spline');

% ---- check semi-singular points -----------------------------------------
[E, wid] = detect_semising(w, D, Pi, 0.6*h); % E = w_semising, width of the peak
flag = wid < par.imthr*h; % if true interp, split integ. interval and use GL around semipoles 

switch par.mode
    case 'grid',   use_interp = false;
    case 'interp', use_interp = true;
    otherwise,     use_interp = any(flag);
end

w_req = w_req(:);
relchange = nan(numel(w_req), 1);
if ~use_interp
    % ===== original method on the grid =====
    [w_out, sigma] = sigma_grid(w, D, Z, h, kT, gamma, f_pl, w_req);
    pth = 'grid';
else
    % ===== interpolation + split integration domain =====
    w_out = w_req;
    sigma = nan(numel(w_out), 1);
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
    pth = 'interp';
end

if toCGS
    sigma = sigma/(6.582119569e-13*8.98755e11);   % meV -> s^-1 -> (Ohm cm)^-1
end
info = struct('path',pth, 'edges',E, 'wid',wid, 'flag',flag, ...
              'relchange',relchange, 'par',par);
if nargout < 3
    s1 = sigma;
else
    s1 = real(sigma);  s2 = imag(sigma);
end
end

% =================== FIND SEMISINGULARITIES ==============================
function [E, wid] = detect_semising(w, D, Pi, ethr)
% Zeros of Re(w^2 - D^2). A grid point is a candidate if its distance from the
% zero, estimated as |Re z|/(2w) (slope of Re z is ~2w), is <= ethr [meV].
% With ethr ~ h/2 there is (at most) one candidate per zero (two only if the zero
% lies exactly midway); duplicates are discarded after the refinement.
% Each candidate is refined on the splines by minimising |Re z| between its neighbours 
% wid = |Im(w^2-D^2)|/(2w) at the zero = half-width of the |n| peak.
N  = numel(w);
z  = w.^2 - D.^2;
cand = false(N,1);
cand(2:end) = abs(real(z(2:end)))./(2*w(2:end)) <= ethr;   % skip w = 0
zf = @(x) x.^2 - (Pi.Dr(x) + 1i*Pi.Di(x)).^2;
E = zeros(0,1);  wid = zeros(0,1);
for i0 = find(cand).'
    lo = w(max(i0-1, 1));  hi = w(min(i0+1, N));
    x0 = fminbnd(@(x) abs(real(zf(x))), lo, hi, optimset('TolX',1e-12));
    if any(abs(E - x0) < ethr), continue; end              % same zero found twice (fminbnd is only accurate to ~sqrt(eps)*x)
    E(end+1,1)   = x0;
    wid(end+1,1) = abs(imag(zf(x0)))/(2*x0);
end
end
% ========================== FIX SQRT BANCH ===============================
function s = fix_branch(s)
% Branch of the square root: Re(s) >= 0; if Re(s) ~ 0 (below the gap) Im(s) > 0
neg = real(s) < 0 | (abs(real(s)) <= eps*abs(s) & imag(s) < 0);
s(neg) = -s(neg);
end

%% ==================== SIGMA WITH TRAPEZOID ===============================
function [w_out, sigma] = sigma_grid(w, D, Z, h, kT, gamma, f_pl, w_req)
% Original method: trapezoid rule on the grid points, w_req -> even multiple of h
N = numel(w);
s = fix_branch(sqrt(w.^2 - D.^2));
n = w ./ s;  a = D ./ s;  e = Z .* s;
if kT > 0, th = @(x) tanh(x/(2*kT)); else, th = @(x) sign(x); end
fermi = @(x) 0.5*(1 - th(x));

m_all = max(2*round(w_req/(2*h)), 2);
w_out = m_all*h;
sigma = zeros(numel(m_all), 1);
for q = 1:numel(m_all)
    m = m_all(q);  om = m*h;
    if m >= N, sigma(q) = NaN; continue; end
    % [0, om/2]: k = 0..m/2, om-x -> index m-k
    K = (0:m/2).';  J = m - K;  x = K*h;  K1 = K+1;  J1 = J+1;
    A  = 1 + n(J1).*n(K1) - a(J1).*a(K1);
    B  = 1 - n(J1).*conj(n(K1)) + a(J1).*conj(a(K1));
    dp = e(J1) + e(K1) + 2i*gamma;
    dm = e(J1) - conj(e(K1)) + 2i*gamma;
    F1 = (fermi(x) - fermi(x-om)).*(A./dp - B./dm);
    F4 = th(om-x).*real(B./dm);

    % [0, wmax-om]: om+x -> index m+k
    K2 = (0:N-1-m).';  J2 = m + K2;  x2 = K2*h;  K21 = K2+1;  J21 = J2+1;
    A2  = 1 - n(J21).*n(K21) - a(J21).*a(K21);
    B2  = 1 + n(J21).*conj(n(K21)) + a(J21).*conj(a(K21));
    dp2 = e(J21) + e(K21) + 2i*gamma;
    dm2 = e(J21) - conj(e(K21)) + 2i*gamma;
    F2 = (fermi(x2) - fermi(x2+om)).*(A2./dp2 - B2./dm2);
    F3 = th(om+x2).*real(A2./dp2);
    I = h*( trapz(F1) + trapz(F2) - trapz(F3) - trapz(F4) );
    sigma(q) = f_pl^2/(4*pi*1i*om) * I;
end
end

%% ======================= SIMGA INTERP ====================================
function sig = sigma_at(om, Pi, E, kT, gamma, f_pl, wmax, par, xg, wg)
if kT > 0, th = @(x) tanh(x/(2*kT)); else, th = @(x) sign(x); end
fermi = @(x) 0.5*(1 - th(x));
E = E(:);

% ---- Integ dx in [0, om/2]  (F1 and F4), arguments x and om-x -----------
up1 = om/2;
P1  = unique([linspace(0, up1, max(2, ceil(up1/par.dxf)+1)).'; ...
              pick(E, 0, up1); pick(om-E, 0, up1)]);
S1  = [0; up1; E; om-E];
[x, wt] = build_nodes(P1, S1, xg, wg, par.dmin);
[nx, ax, ex] = nae(x, Pi);
[nj, aj, ej] = nae(om-x, Pi);
A  = 1 + nj.*nx - aj.*ax;
B  = 1 - nj.*conj(nx) + aj.*conj(ax);
dp = ej + ex + 2i*gamma;
dm = ej - conj(ex) + 2i*gamma;
I1 = sum(wt .* (fermi(x) - fermi(x-om)) .* (A./dp - B./dm));
I4 = sum(wt .* th(om-x) .* real(B./dm));

% ---- Integ dx in [0, wmax-om]  (F2 and F3), arguments x and om+x --------
up2  = wmax - om;
base = [(0:par.dxf:min(par.wfine,up2)).'; (par.wfine:par.dxc:up2).'; up2];
P2   = unique([base; pick(E, 0, up2); pick(E-om, 0, up2)]);
S2   = [0; E; E-om];
[x, wt] = build_nodes(P2, S2, xg, wg, par.dmin);
[nx, ax, ex] = nae(x, Pi);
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
% n, a, epsilon at frequency x (column vector, x>0) from the D, Z splines
Dx = Pi.Dr(x) + 1i*Pi.Di(x);
Zx = Pi.Zr(x) + 1i*Pi.ZIw(x)./x;
s  = fix_branch(sqrt(x.^2 - Dx.^2));
n = x./s;  a = Dx./s;  e = Zx.*s;
end

% =================== GAUSS-LEGENDRE APPROX ===============================
function [x, wt] = build_nodes(P, S, xg, wg, dmin)
% Composite Gauss-Legendre on [P(1),P(end)]; each sub-interval [a,b] is
% sudivided geometrically (step doubling, starting from dmin) towards the
% endpoints that coincide with a semisingular point in S.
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
    xm = xg*(0.5*(r-l)) + 0.5*(r+l);   % p x npanels
    wm = wg*(0.5*(r-l));
    X{i} = xm(:);  W{i} = wm(:);
end
x = vertcat(X{:});  wt = vertcat(W{:});
end

function v = pick(v, lo, hi)
% keep only the entries of v strictly inside (lo, hi)
v = v(v > lo & v < hi);
v = v(:);
end

function [x, w] = gauleg(p)
% Gauss-Legendre nodes and weights on [-1,1] (Golub-Welsch)
k = 1:p-1;  b = k./sqrt(4*k.^2 - 1);
[V, L] = eig(diag(b,1) + diag(b,-1));
[x, i] = sort(diag(L));
w = 2*(V(1,i).').^2;
end