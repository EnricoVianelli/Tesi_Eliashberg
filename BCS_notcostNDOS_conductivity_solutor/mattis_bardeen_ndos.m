function [s1, s2, info] = mattis_bardeen_ndos(hw, Delta, kT, film, opts)
%MATTIS_BARDEEN_NDOS Generalized Mattis-Bardeen conductivity with nonconstant NDOS.
%
%   [s1,s2,info] = mattis_bardeen_ndos(hw,Delta,kT,film,opts)
%
%   INPUT
%     hw      photon energies [meV], real, positive
%     Delta   BCS gap at the selected temperature [meV], scalar >= 0
%     kT      k_B*T [meV], scalar >= 0
%     film    structure passed to ndos_confinement:
%               L_A, n0_m3, EFbulk_meV, optional m_eff_rel
%     opts    optional numerical settings:
%               RelTol          (default 1e-7)
%               AbsTol          (default 1e-10)
%               KKLinearPoints  (default 500)
%               KKLogPoints     (default 250)
%               KKMax_meV       (default 2*sqrt(EF^2+Delta^2))
%
%   OUTPUT
%     s1 = sigma_1s(hw)/sigma_1n(hw) [dimensionless], Eq. (12).
%     s2 = sigma_2s(hw)/sigma_1n(0) [dimensionless]. The numerator is
%          computed from Kramers-Kronig of sigma_1s plus the 1/omega
%          superfluid term fixed by Eq. (18). This normalization makes
%          lim(hw->0) hw*s2 equal to the Eq. (18) coefficient.
%     info contains the unratioed shapes, normalized to a reference
%          sigma_n0: info.I = sigma_1s/sigma_n0, info.Gamma = sigma_1n/sigma_n0,
%          info.sigma2 = sigma_2s/sigma_n0, and DOS/convergence metadata.
%
%   PHYSICS / NORMALIZATION
%     The paper's Eqs. (12)-(16) give sigma_1s/sigma_1n = I/Gamma.
%     Thus sigma_1n is frequency-dependent when the NDOS is not constant.
%     The code returns s1=I/Gamma, and keeps I and Gamma separately in info.
%     For constant NDOS=1, Gamma=1 and s1 reduces to the usual MB result.
%
%     The paper states that sigma_2(omega) is obtained from a KK transform
%     of sigma_1(omega), plus a 1/omega term. Eq. (18) fixes the coefficient
%     of this term; it is NOT a full-frequency formula for sigma_2.
%     As in Eq. (17)-(18), s2 is normalized by the DC normal conductivity.
%
%   All energies are in meV. The NDOS is N(E)/N_bulk(0), symmetric about
%   the chemical potential, using Eq. (6) for L>Lc and Eq. (16) for L<Lc
%   of "DOS normale.pdf".

    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    opts = set_defaults(opts);

    validateattributes(hw, {'numeric'}, {'real','finite','positive','nonempty'});
    validateattributes(Delta, {'numeric'}, {'scalar','real','finite','nonnegative'});
    validateattributes(kT, {'numeric'}, {'scalar','real','finite','nonnegative'});

    originalSize = size(hw);
    w = hw(:);
    if any(w <= 0)
        error('mattis_bardeen_ndos:NonPositiveFrequency', ...
              'All photon energies hw must be strictly positive.');
    end

    % Build confinement parameters once; use the local fast evaluator below.
    [~, dosInfo] = ndos_confinement([], film);
    EF = dosInfo.EF_meV;
    nu = @(E) eval_ndos_from_info(E, dosInfo);
    nu0 = dosInfo.N_at_fermi_over_Nbulk0;

    % Frequency-dependent normal-state response Gamma(omega), Eq. (13).
    Gamma = zeros(size(w));
    for k = 1:numel(w)
        Gamma(k) = calc_Gamma(w(k), kT, EF, nu, dosInfo, opts);
    end

    % Superconducting regular response I(omega), Eq. (14)-(16).
    I = zeros(size(w));
    if Delta == 0
        % Normal-state limit: I(omega)=Gamma(omega), hence sigma1s/sigma1n=1.
        I = Gamma;
    else
        for k = 1:numel(w)
            I(k) = calc_I(w(k), Delta, kT, nu, EF, dosInfo, opts);
        end
    end

    s1 = I ./ Gamma;
    s1(Gamma <= 0) = NaN;

    % Eq. (18): low-frequency superfluid coefficient.
    % In the paper, Eq. (18) gives lim[w*sigma2/sigma1n(0)] =
    % (nu0^2/Gamma0)*pi*Delta*tanh(Delta/(2*kT)). At T=0 the
    % integral is pi*Delta [Eq. (19)]. Since the KK transform below is
    % stored in units of the reference sigma_n0 (for which
    % sigma1n(0)=sigma_n0*Gamma0), its 1/w coefficient is Gamma0
    % times the Eq. (18) coefficient, namely nu0^2*pi*Delta*tanh(...).
    Gamma0 = calc_Gamma_zero(kT, EF, nu, nu0, opts);
    if Delta == 0
        eq18Coeff = 0;
        stiffnessCoeff = 0;
    else
        if kT > 0
            thermalFactor = tanh(Delta/(2*kT));
        else
            thermalFactor = 1;
        end
        eq18Coeff = (nu0^2/Gamma0) * pi*Delta*thermalFactor;
        stiffnessCoeff = Gamma0*eq18Coeff;
    end

    % Kramers-Kronig transform of the regular sigma_1s, plus stiffness/omega.
    [wKK, IKK, kkMeta] = make_kk_grid(w, Delta, kT, EF, opts);
    if Delta == 0
        % In the normal state IKK=Gamma; this also retains the finite-band
        % dispersive contribution associated with the energy-dependent NDOS.
        for j = 2:numel(wKK)
            IKK(j) = calc_Gamma(wKK(j), kT, EF, nu, dosInfo, opts);
        end
    else
        for j = 2:numel(wKK)
            IKK(j) = calc_I(wKK(j), Delta, kT, nu, EF, dosInfo, opts);
        end
    end
    % I(0) is a limiting value. The grid begins at a very small positive
    % frequency; copying the first sample to zero has negligible effect on
    % the KK integral, and avoids evaluating the 0/0 form of Eq. (14).
    IKK(1) = IKK(2);

    sigma2Norm = zeros(size(w));
    for k = 1:numel(w)
        sigma2Norm(k) = kk_regular_part(w(k), wKK, IKK) + stiffnessCoeff/w(k);
    end
    % Eq. (17)-(18) normalize sigma2 by the normal DC conductivity
    % sigma_1n(0)=sigma_n0*Gamma0 (not by Gamma(hw)).
    s2 = sigma2Norm ./ Gamma0;
    if Gamma0 <= 0
        s2(:) = NaN;
    end

    % Return diagnostics and all intermediate dimensionless quantities.
    info = struct();
    info.hw_meV = reshape(w, originalSize);
    info.I = reshape(I, originalSize);               % sigma_1s / sigma_n0
    info.Gamma = reshape(Gamma, originalSize);       % sigma_1n / sigma_n0
    info.sigma2 = reshape(sigma2Norm, originalSize); % sigma_2s / sigma_n0
    info.sigma1s_over_sigma1n = reshape(I./Gamma, originalSize);
    info.sigma2s_over_sigma1n0 = reshape(sigma2Norm./Gamma0, originalSize);
    info.Gamma0 = Gamma0;
    info.N0 = nu0;
    info.eq18Coefficient = eq18Coeff;
    info.superfluidCoefficient_referenceNormalization = stiffnessCoeff;
    info.DOS = dosInfo;
    info.kk = kkMeta;
    info.kk.frequency_meV = wKK;
    info.kk.I = IKK;
    info.normalization = ['I and sigma2 are normalized to a reference ', ...
                          'sigma_n0; Gamma is sigma_1n/sigma_n0; ', ...
                          's1=I/Gamma(omega), while s2=sigma2/Gamma0 ', ...
                          'uses the normal DC conductivity as in Eq. (17)-(18).'];

    s1 = reshape(s1, originalSize);
    s2 = reshape(s2, originalSize);
end

% -------------------------------------------------------------------------
function opts = set_defaults(opts)
    defaults.RelTol = 1e-7;
    defaults.AbsTol = 1e-10;
    defaults.KKLinearPoints = 500;
    defaults.KKLogPoints = 250;
    defaults.KKMax_meV = [];

    names = fieldnames(defaults);
    for j = 1:numel(names)
        name = names{j};
        if ~isfield(opts,name) || isempty(opts.(name))
            opts.(name) = defaults.(name);
        end
    end

    validateattributes(opts.RelTol, {'numeric'}, {'scalar','positive','finite'});
    validateattributes(opts.AbsTol, {'numeric'}, {'scalar','positive','finite'});
    validateattributes(opts.KKLinearPoints, {'numeric'}, {'scalar','integer','>=',100});
    validateattributes(opts.KKLogPoints, {'numeric'}, {'scalar','integer','>=',50});
    if ~isempty(opts.KKMax_meV)
        validateattributes(opts.KKMax_meV, {'numeric'}, {'scalar','positive','finite'});
    end
end

% -------------------------------------------------------------------------
function N = eval_ndos_from_info(E, p)
% Evaluate N(E)/N_bulk(0), with E measured from the Fermi level.
    epsBand = p.EF_meV - abs(E);
    N = zeros(size(E));
    inBand = epsBand >= 0;

    if strcmp(p.regime,'L > Lc')
        lowBand = inBand & (epsBand < p.epsStar_meV);
        highBand = inBand & (epsBand >= p.epsStar_meV);
        N(lowBand) = p.C * sqrt(p.EF_meV/p.epsStar_meV) .* ...
                     (epsBand(lowBand)/p.EF_meV);
        N(highBand) = p.C * sqrt(epsBand(highBand)/p.EF_meV);
    else
        N(inBand) = sqrt(p.EF_meV/p.epsStar_meV) .* ...
                    (epsBand(inBand)/p.EF_meV);
    end
end

% -------------------------------------------------------------------------
function G = calc_Gamma(w, kT, EF, nu, dosInfo, opts)
% Eq. (13): Gamma(w)=1/w int dE N(E)N(E+w)[f(E)-f(E+w)].
    if w >= 2*EF
        G = 0;
        return
    end

    if kT > 0
        lo = max(-EF, -w - 40*kT);
        hi = min(EF-w, 40*kT);
    else
        lo = max(-EF, -w);
        hi = min(EF-w, 0);
    end
    if hi <= lo
        G = 0;
        return
    end

    f = @(x) fermi_fn(x,kT);
    g = @(x) nu(x).*nu(x+w).*(f(x)-f(x+w));
    pts = gamma_waypoints(lo,hi,w,dosInfo);
    if isempty(pts)
        val = integral(g,lo,hi,'RelTol',opts.RelTol,'AbsTol',opts.AbsTol);
    else
        val = integral(g,lo,hi,'Waypoints',pts, ...
                       'RelTol',opts.RelTol,'AbsTol',opts.AbsTol);
    end
    G = val/w;
end

% -------------------------------------------------------------------------
function G0 = calc_Gamma_zero(kT, EF, nu, nu0, opts)
% Limit of Eq. (13) as w->0: int N(E)^2[-df/dE] dE.
    if kT == 0
        G0 = nu0^2;
        return
    end

    Emax = min(EF,40*kT);
    minus_df = @(E) (1-tanh(E/(2*kT)).^2)/(4*kT);
    g = @(E) nu(E).^2 .* minus_df(E);
    val = integral(g,-Emax,Emax,'RelTol',opts.RelTol,'AbsTol',opts.AbsTol);
    G0 = val;
end

% -------------------------------------------------------------------------
function I = calc_I(w, Delta, kT, nu, EF, dosInfo, opts)
% Eq. (14)-(16), evaluated with endpoint-regularizing substitutions.
    if w <= 0
        I = NaN;
        return
    end
    if Delta == 0
        I = calc_Gamma(w,kT,EF,nu,dosInfo,opts);
        return
    end
    if w >= 2*sqrt(EF^2+Delta^2)
        I = 0;
        return
    end

    f = @(x) fermi_fn(x,kT);
    if kT > 0
        th = @(x) tanh(x/(2*kT));
    else
        th = @(x) ones(size(x));
    end

    % First term in Eq. (14): E = Delta*cosh(u), dE/sqrt(E^2-Delta^2)=du.
    I1 = 0;
    if kT > 0
        Emax = Delta + 40*kT;
        umax = acosh(Emax/Delta);
        g1 = @(u) first_integrand(u,w,Delta,kT,nu,f);
        I1 = (2/w)*integral(g1,0,umax, ...
                            'RelTol',opts.RelTol,'AbsTol',opts.AbsTol);
    end

    % Second term in Eq. (14), present only for w > 2 Delta.
    I2 = 0;
    if w > 2*Delta
        a = Delta-w;
        b = -Delta;
        EofT = @(t) (a+b)/2 + (b-a)/2*sin(t);
        g2 = @(t) second_integrand(t,w,Delta,nu,th,EofT);
        I2 = (1/w)*integral(g2,-pi/2,pi/2, ...
                            'RelTol',opts.RelTol,'AbsTol',opts.AbsTol);
    end

    I = I1-I2;
end

% -------------------------------------------------------------------------
function y = first_integrand(u,w,Delta,kT,nu,f)
    E = Delta*cosh(u);
    eps1 = Delta*sinh(u);
    eps2 = sqrt(max((E+w).^2-Delta^2,0));
    coh = E.*(E+w)+Delta^2;
    y = (f(E)-f(E+w)).*coh.*nu(eps1).*nu(eps2)./eps2;
end

% -------------------------------------------------------------------------
function y = second_integrand(t,w,Delta,nu,th,EofT)
    E = EofT(t);
    eps1 = sqrt(max(E.^2-Delta^2,0));
    eps2 = sqrt(max((E+w).^2-Delta^2,0));
    coh = E.*(E+w)+Delta^2;
    % The Jacobian of the sine substitution cancels the endpoint factors
    % sqrt(-E-Delta)*sqrt(E+w-Delta), leaving these two factors.
    denom = sqrt(max(Delta-E,0)).*sqrt(max(E+w+Delta,0));
    y = th(E+w).*coh.*nu(eps1).*nu(eps2)./denom;
end

% -------------------------------------------------------------------------
function pts = gamma_waypoints(lo,hi,w,p)
% Split Gamma integral at DOS kinks and Fermi-function crossover points.
    pts = [0, -w];
    if strcmp(p.regime,'L > Lc')
        Ebreak = p.EF_meV-p.epsStar_meV;
        pts = [pts, Ebreak, -Ebreak, -w+Ebreak, -w-Ebreak]; %#ok<AGROW>
    end
    pts = unique(pts(pts>lo & pts<hi));
end

% -------------------------------------------------------------------------
function y = fermi_fn(x,kT)
    if kT > 0
        y = 0.5*(1-tanh(x/(2*kT)));
    else
        y = double(x<0) + 0.5*double(x==0);
    end
end

% -------------------------------------------------------------------------
function [wKK, IKK, meta] = make_kk_grid(w,Delta,kT,EF,opts)
% Build a nonuniform positive-frequency grid for the KK principal value.
    physicalCutoff = 2*sqrt(EF^2+Delta^2);
    if isempty(opts.KKMax_meV)
        W = physicalCutoff;
    else
        W = opts.KKMax_meV;
    end
    if W <= max(w)
        error('mattis_bardeen_ndos:KKCutoffTooSmall', ...
              'KKMax_meV must be larger than every requested hw.');
    end

    scale = max([Delta,kT,max(w),1e-3]);
    wMin = min([1e-4*scale, 0.01*min(w), 1e-3*max(Delta,1e-8)]);
    wMin = max(wMin,1e-10);
    wLinearEnd = min(W,max([8*Delta,2*max(w),20*kT,10*wMin]));
    wLinearEnd = max(wLinearEnd,10*wMin);

    wLogLow = logspace(log10(wMin),log10(wLinearEnd), ...
                       max(100,round(opts.KKLinearPoints/3))).';
    wLinear = linspace(wMin,wLinearEnd,opts.KKLinearPoints).';

    if W > wLinearEnd*(1+1e-12)
        wLogTail = logspace(log10(wLinearEnd),log10(W),opts.KKLogPoints).';
    else
        wLogTail = W;
    end

    extra = [w(:);2*Delta;W];
    wKK = unique([0;wLogLow;wLinear;wLogTail;extra]);
    wKK = wKK(wKK>=0 & wKK<=W);
    IKK = zeros(size(wKK));

    meta = struct();
    meta.cutoff_meV = W;
    meta.physical_cutoff_meV = physicalCutoff;
    meta.cutoff_fraction = W/physicalCutoff;
    meta.points = numel(wKK);
    meta.w_min_positive_meV = wMin;
    meta.linear_end_meV = wLinearEnd;
    meta.note = ['KK uses a finite positive-frequency grid and a subtracted ', ...
                 'principal-value integral. Check convergence by increasing ', ...
                 'KKLinearPoints/KKLogPoints and, if truncated, KKMax_meV.'];

    if W < physicalCutoff*(1-1e-8)
        warning('mattis_bardeen_ndos:TruncatedKK', ...
                ['KKMax_meV is below the finite-band support. Increase it ', ...
                 'and check convergence of sigma2.']);
    end
end

% -------------------------------------------------------------------------
function val = kk_regular_part(w,wGrid,IGrid)
% sigma2_reg(w)=-(2w/pi) PV int_0^W I(Omega)/(Omega^2-w^2) dOmega.
% Subtract I(w) to remove the pole; add the constant part analytically.
    idx = find(wGrid==w,1,'first');
    if isempty(idx)
        error('mattis_bardeen_ndos:KKGridMissingFrequency', ...
              'Requested frequency is not present in the KK grid.');
    end
    if idx <= 1 || idx >= numel(wGrid)
        error('mattis_bardeen_ndos:KKGridBoundary', ...
              'Requested frequency is too close to a KK grid boundary.');
    end

    Iw = IGrid(idx);
    dIdw = (IGrid(idx+1)-IGrid(idx-1))/(wGrid(idx+1)-wGrid(idx-1));

    denom = w^2-wGrid.^2;
    g = zeros(size(wGrid));
    mask = true(size(wGrid));
    mask(idx) = false;
    g(mask) = (IGrid(mask)-Iw)./denom(mask);
    g(idx) = -dIdw/(2*w);

    W = wGrid(end);
    pv = trapz(wGrid,g) + (Iw/(2*w))*log(abs((W+w)/(W-w)));
    val = (2*w/pi)*pv;
end
