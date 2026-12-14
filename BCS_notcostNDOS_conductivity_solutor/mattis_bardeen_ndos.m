function [s1, s2, r1, info] = mattis_bardeen_ndos(hw, Delta, kT, L, mat, opts)
% MATTIS_BARDEEN_NDOS  Mattis-Bardeen conductivity with an energy-dependent normal DOS
%   (Seibold, Benfatto, Castellani, PRB 96, 144507: Eq. A1 for a general DOS, Eqs. 12-16 for a
%   symmetric DOS, Eqs. 17-18 for the superfluid term) for a thin film whose normal DOS is the
%   quantum-confinement DOS of Ummarino-Zaccone (Condens. Matter 10, 17, Eq. 6 for L >= Lc,
%   Eq. 16 for L < Lc).
%
%   hw    [meV] : photon energies, hw > 0
%   Delta [meV] : superconducting gap at the chosen temperature
%   kT    [meV] : k_B*T (kT = 0 allowed)
%   L     [Angstrom] : film thickness; L = [] -> constant DOS (standard Mattis-Bardeen)
%   mat   (optional) struct: .n0 [A^-3] carrier density, .EF_bulk [meV], .hbar2m [meV A^2]
%                    defaults: magnesium, n0 = 0.0861 A^-3, EF_bulk = 7080 meV, hbar^2/m = 7619.9642 meV A^2
%   opts  (optional) struct:
%         .mirror = 'none'   'none': general (asymmetric) DOS, Eq. A1, with N(xi) = Nb(E_F + xi),
%                            i.e. Eq. 6/16 with the energy origin moved to the Fermi level, no symmetrisation.
%                            Symmetrised DOS used in Eq. 14 (for comparison):
%                            'below': Nb(E_F-|xi|)   'above': Nb(E_F+|xi|)
%                            'avg'  : [Nb(E_F+|xi|) + Nb(E_F-|xi|)]/2
%         .kk     = true     compute sigma_2 (Kramers-Kronig, slower); false -> s2 = NaN
%         .ns     = 'eq18'   superfluid 1/w term of sigma_2: 'eq18' = limit integral of Eq. 18
%                            (valid at any T); 'T0' = pi*Delta (Eq. 19, exact only at T = 0)
%         .Wfac   = 400      upper cut-off of the KK integral, W = Wfac*Delta
%         .RelTol = 1e-10, .AbsTol = 1e-12   tolerances of integral()
%
%   s1 : sigma_1s(w)/sigma_n,   s2 : sigma_2s(w)/sigma_n,  with sigma_n = sigma_1n(w -> 0)
%   r1 : sigma_1s(w)/sigma_1n(w) = I(w)/Phi(w)   (Eq. 12)
%   info : DOS parameters (Lc, E_F, eps*, ...)
%
%   N(E) of Seibold et al. is N(E)/N(0) of the DOS paper (the normalisation cancels in all ratios).
%   xi = energy from the Fermi level; Nb(e) = DOS of Eq. 6/16, e = energy from the band bottom;
%   in Seibold's formulas N(xi) = Nb(E_F + xi).   e1 = sqrt(E^2-D^2), e2 = sqrt((E+w)^2-D^2):
%     Phi(w) = 1/w * int dxi N(xi) N(xi+w) [f(xi) - f(xi+w)]                           (13)
%     I(w)   = 1/(2w) int_D^inf dE [f(E)-f(E+w)]/(e1 e2) * B
%            - theta(w-2D)/(4w) int_{D-w}^{-D} dE [1-2f(E+w)]/(e1 e2) * B                (A1)
%     B = [E(E+w)+e1 e2+D^2][N(e1)N(e2)+N(-e1)N(-e2)] + [E(E+w)-e1 e2+D^2][N(e1)N(-e2)+N(-e1)N(e2)]
%   For a symmetric DOS, B = 4[E(E+w)+D^2] N(e1)N(e2) and A1 reduces to Eq. 14.
%   The singular factors at the ends of the integrals are removed as in mattis_bardeen.m
%   (E = D cosh u in the first term, E = mid + half*sin t in the second one).
%   sigma_2: superfluid term + Kramers-Kronig of the DIFFERENCE sigma_1s - sigma_1n:
%     s2(w) = Dn/w - 2w/pi * P int_0^inf dw' h(w')/(w'^2 - w^2),   h = [I - Phi]/Phi(0),
%     Dn = lim_{w->0} w*s2 = N(0)^2/Phi(0) * J,                                          (17)-(18)
%     J  = lim_{w->0} int_{D-w}^{D} dE [1-2f(E+w)] [E(E+w)+D^2] / (sqrt(D^2-E^2) sqrt((E+w)^2-D^2))
%   J is evaluated numerically (opts.ns = 'eq18'). It equals pi*Delta only at T = 0 (Eq. 19);
%   at T > 0 it gives pi*Delta*tanh(Delta/2kT). opts.ns = 'T0' forces J = pi*Delta.
%   (the KK transform of sigma_1s alone would also contain the normal-state background
%   Phi(w'), which depends on the cut-off W and is not part of the Mattis-Bardeen result).

if nargin < 5 || isempty(mat),  mat  = struct(); end
if nargin < 6 || isempty(opts), opts = struct(); end
mat  = set_defaults(mat,  struct('n0', 0.0861, 'EF_bulk', 7080, 'hbar2m', 7619.9642));
opts = set_defaults(opts, struct('mirror','none', 'kk',true, 'ns','eq18', 'Wfac',400, 'RelTol',1e-10, 'AbsTol',1e-12));

% ---- normal DOS N(xi), xi from the Fermi level -------------------------------------
[Nf, asym, dinfo] = build_dos(L, mat, opts.mirror);

% ---- bundle of parameters used by the local functions ----------------------
P.Delta = Delta;  P.kT = kT;  P.N = Nf;  P.asym = asym;
P.ot = {'RelTol', opts.RelTol, 'AbsTol', opts.AbsTol};
if kT > 0
    P.th    = @(x) tanh(x/(2*kT));                 % = 1 - 2 f(x)
    P.fermi = @(x) 0.5*(1 - tanh(x/(2*kT)));       % overflow-safe Fermi function
else
    P.th    = @(x) ones(size(x));                  % T = 0 (arguments are always > 0 where used)
    P.fermi = @(x) double(x < 0);                  % step function
end
Phi0 = Phi0f(P);

s1 = zeros(size(hw));  s2 = nan(size(hw));  r1 = zeros(size(hw));
for k = 1:numel(hw)
    w = hw(k);
    I = Iw(w, P);
    r1(k) = I/Phi0;
    s1(k) = I/PhiW(w, P);
end

% ---- sigma_2 by Kramers-Kronig on (sigma_1s - sigma_1n) + superfluid 1/w term --
if opts.kk
    D = Delta;
    W = max(opts.Wfac*D, 20*max(hw(:)));
    grid = unique([logspace(log10(1e-9*D), log10(0.05*D), 60), ...         % log singularity of sigma_1 for w -> 0 (T > 0)
                   linspace(0.05*D, 2*D, 70), ...
                   2*D*(1 - logspace(-1, -7, 60)), 2*D*(1 + logspace(-7, -1, 60)), ...   % threshold 2*Delta
                   linspace(2.2*D, 2.6*D, 12), ...
                   logspace(log10(2.6*D), log10(W), 260)]);
    hv = zeros(size(grid));
    for i = 1:numel(grid)
        hv(i) = (Iw(grid(i), P) - PhiW(grid(i), P))/Phi0;
    end
    hint = griddedInterpolant(grid(:), hv(:), 'spline');

    switch opts.ns
        case 'eq18', J = ns_limit(P);                % limit integral of Eq. (18), evaluated numerically
        case 'T0',   J = pi*D;                       % last equality of Eq. (19), exact only at T = 0
        otherwise,   error('opts.ns must be ''eq18'' or ''T0''');
    end
    Dn = P.N(0)^2/Phi0 * J;                                                % coefficient of 1/w, Eqs. (17)-(18)

    for k = 1:numel(hw)
        w = hw(k);
        c = hint(w);
        f = @(x) kk_integrand(x, w, c, hint);
        edges = unique([0, w, 2*D, W]);
        Ik = 0;
        for j = 1:numel(edges)-1
            Ik = Ik + integral(f, edges(j), edges(j+1), P.ot{:});
        end
        tail = (hint(W) - c)/(2*w) * log((W + w)/(W - w));
        s2(k) = Dn/w - 2*w/pi*(Ik + tail);
    end
end

info = dinfo;  info.Phi0 = Phi0;  info.mirror = opts.mirror;  info.asymmetric = asym;
end

% =========================================================================
function [N, asym, dinfo] = build_dos(L, mat, mirror)
% Normal DOS N(xi)/N(0), xi = energy measured from the Fermi level.
% The band DOS Nb(e) (e = energy from the band bottom) is Eq. 6 (L >= Lc) or Eq. 16 (L < Lc);
% in Seibold's formulas N(xi) = Nb(E_F + xi) (only the energy origin is moved).
asym = false;
if isempty(L)
    N  = @(x) ones(size(x));
    dinfo = struct('regime', 'constant DOS');
    return
end
Lc = (2*pi/mat.n0)^(1/3);                         % critical thickness
es = 2*pi^2*mat.hbar2m/L^2;                       % eps*
if L >= Lc
    C  = (1 + Lc^3/(3*L^3))^(1/3);
    EF = C^2*mat.EF_bulk;                         % Eq. 7
    Nb = @(e) C*( (e < es).*sqrt(EF/es).*e/EF + (e >= es).*sqrt(e/EF) );   % Eq. 6
    regime = 'L >= Lc (Eq. 6)';  Cfac = C;
else
    Cp = (4/3)^(1/3)*sqrt(L/Lc);                  % C' (Eq. 15, fixed by continuity at Lc)
    EF = Cp^2*mat.EF_bulk;                        % Eq. 14
    Nb = @(e) sqrt(EF/es)*e/EF;                   % Eq. 16
    regime = 'L < Lc (Eq. 16)';  Cfac = Cp;
end
switch mirror
    case 'none',  N = @(x) Nb(max(EF + x, 0));  asym = true;    % general DOS, Eq. A1 (no states below the band bottom)
    case 'below', N = @(x) Nb(max(EF - abs(x), 0));
    case 'above', N = @(x) Nb(EF + abs(x));
    case 'avg',   N = @(x) 0.5*(Nb(EF + abs(x)) + Nb(max(EF - abs(x), 0)));
    otherwise,    error('opts.mirror must be ''none'', ''below'', ''above'' or ''avg''');
end
dinfo = struct('regime', regime, 'Lc', Lc, 'EF', EF, 'eps_star', es, 'C', Cfac);
end

% =========================================================================
function I = Iw(w, P)
% I(w): Eq. A1 (general DOS) or Eq. 14 (symmetric DOS); for a symmetric DOS they coincide.
D = P.Delta;  I = 0;
if P.kT > 0                                       % thermally excited quasi-particles
    umax = acosh(1 + 40*P.kT/D);                  % E = D*cosh(u), up to D + 40 kT
    I = 1/(2*w) * integral(@(u) integrand1(u, w, P), 0, umax, P.ot{:});
end
if w > 2*D                                        % photon-induced term
    a = D - w;  b = -D;
    I = I - 1/(4*w) * integral(@(t) integrand2(t, w, a, b, P), -pi/2, pi/2, P.ot{:});
end
end

function B = brace(E, w, e1, e2, P)
% curly bracket of Eq. A1 (for a symmetric DOS it reduces to 4[E(E+w)+D^2] N(e1) N(e2))
A = E.*(E + w) + P.Delta^2;
if P.asym
    N = P.N;
    B = (A + e1.*e2) .* (N(e1).*N(e2) + N(-e1).*N(-e2)) ...
      + (A - e1.*e2) .* (N(e1).*N(-e2) + N(-e1).*N(e2));
else
    B = 4*A .* P.N(e1) .* P.N(e2);
end
end

function v = integrand1(u, w, P)
% dE/(e1 e2) = du/e2 with E = D cosh(u), e1 = D sinh(u)
D = P.Delta;
E = D*cosh(u);  e1 = D*sinh(u);  e2 = sqrt((E + w).^2 - D^2);
v = (P.fermi(E) - P.fermi(E + w)) .* brace(E, w, e1, e2, P) ./ e2;
end

function v = integrand2(t, w, a, b, P)
% dE/(e1 e2) = dt/(sqrt(D-E) sqrt(E+w+D)): the 1/sqrt singularities at a, b cancel against dE
D = P.Delta;
E  = (a + b)/2 + (b - a)/2*sin(t);
e1 = sqrt(max(E.^2 - D^2, 0));
e2 = sqrt(max((E + w).^2 - D^2, 0));
v = P.th(E + w) .* brace(E, w, e1, e2, P) ./ (sqrt(D - E) .* sqrt(E + w + D));
v(~isfinite(v)) = 0;                              % protects nodes falling exactly on an end point
end

% =========================================================================
function v = PhiW(w, P)
% Phi(w) of Eq. 13 (valid for symmetric and asymmetric DOS)
if P.kT > 0
    lo = -w - 40*P.kT;  hi = 40*P.kT;
    g  = @(x) P.N(x) .* P.N(x + w) .* (P.fermi(x) - P.fermi(x + w));
    v  = integral(g, lo, hi, 'Waypoints', [-w 0], P.ot{:})/w;
else
    v  = integral(@(x) P.N(x) .* P.N(x + w), -w, 0, P.ot{:})/w;
end
end

function v = Phi0f(P)
% Phi(w -> 0) = int dxi N(xi)^2 (-df/dxi)
if P.kT > 0
    kT = P.kT;
    g = @(x) P.N(x).^2 ./ (4*kT*cosh(x/(2*kT)).^2);
    v = integral(g, -40*kT, 40*kT, 'Waypoints', 0, P.ot{:});
else
    v = P.N(0)^2;
end
end

% =========================================================================
function J = ns_limit(P)
% Limit integral of Eq. (18):  J = lim_{w->0} int_{D-w}^{D} dE [1-2f(E+w)] [E(E+w)+D^2]
%                                    / ( sqrt(D^2-E^2) sqrt((E+w)^2-D^2) )
% evaluated at a very small w. With E = mid + half*sin(t) on [a,b] = [D-w, D] the factors
% sqrt(D-E) = sqrt(b-E) and sqrt(E+w-D) = sqrt(E-a) cancel against dE, leaving a smooth integrand.
D = P.Delta;  w = 1e-7*D;
a = D - w;  b = D;
E = @(t) (a + b)/2 + (b - a)/2*sin(t);
g = @(t) P.th(E(t) + w) .* (E(t).^2 + D^2 + w*E(t)) ./ (sqrt(D + E(t)) .* sqrt(E(t) + w + D));
J = integral(g, -pi/2, pi/2, P.ot{:});
end

% =========================================================================
function v = kk_integrand(x, w, c, hint)
den = x.^2 - w^2;
v = (hint(x) - c) ./ den;
v(abs(den) < 1e-13) = 0;                          % removable singularity at x = w
end

function s = set_defaults(user, def)
s = def;
fn = fieldnames(user);
for i = 1:numel(fn)
    if ~isfield(def, fn{i}), error('unknown field: %s', fn{i}); end
    s.(fn{i}) = user.(fn{i});
end
end