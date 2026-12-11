function [Nnorm, info] = ndos_confinement(E, film)
%NDOS_CONFINEMENT Normal-state DOS for a quantum-confined thin film.
%
%   Nnorm = N(E)/N_bulk(0), with E measured from the chemical potential
%   (E = 0 at the Fermi level). The DOS is taken symmetric, N(E)=N(-E),
%   as assumed in the generalized Mattis-Bardeen equations.
%
%   INPUT
%     E      : real energy array [meV], measured from the Fermi level
%     film   : structure with fields
%                L_A          film thickness [Angstrom]
%                n0_m3        carrier concentration [m^-3]
%                EFbulk_meV   bulk Fermi energy [meV]
%              optional:
%                m_eff_rel    electron mass / bare electron mass (default 1)
%
%   OUTPUT
%     Nnorm  : dimensionless DOS N(E)/N_bulk(0)
%     info   : derived confinement parameters and regime
%
%   The equations (6) and (16) of "DOS normale.pdf" are written using the
%   band-energy variable eps measured from the band bottom. To use them in
%   the Mattis-Bardeen integrals, whose energy E is measured from the Fermi
%   level, we set eps_band = EF - abs(E). This also enforces the symmetric
%   DOS assumption used in Eqs. (12)-(16) of "BCS generalizzata.pdf".

    if nargin < 2
        error('ndos_confinement:MissingInput', ...
              'Provide E and a film parameter structure.');
    end

    required = {'L_A','n0_m3','EFbulk_meV'};
    for j = 1:numel(required)
        if ~isfield(film, required{j})
            error('ndos_confinement:MissingParameter', ...
                  'Missing film.%s.', required{j});
        end
    end

    L_A = film.L_A;
    n0 = film.n0_m3;
    EFbulk = film.EFbulk_meV;
    if isfield(film,'m_eff_rel') && ~isempty(film.m_eff_rel)
        mEffRel = film.m_eff_rel;
    else
        mEffRel = 1;
    end

    validateattributes(L_A, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(n0, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(EFbulk, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(mEffRel, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(E, {'numeric'}, {'real'});

    % Constants in SI.
    hbar = 1.054571817e-34;       % J s
    me   = 9.1093837015e-31;      % kg
    eVJ  = 1.602176634e-19;       % J/eV

    L = L_A * 1e-10;              % m
    m = mEffRel * me;

    % Eqs. (6), (7), (12)-(16) of "DOS normale.pdf".
    Lc = (2*pi/n0)^(1/3);         % m
    epsStar_J = 2*pi^2*hbar^2/(m*L^2);
    epsStar_meV = (epsStar_J/eVJ)*1e3;

    if L > Lc
        regime = 'L > Lc';
        C = (1 + (1/3)*(Lc/L)^3)^(1/3);
        Cprime = NaN;
        EF = C^2 * EFbulk;
    elseif L < Lc
        regime = 'L < Lc';
        C = NaN;
        Cprime = (2/6^(1/3))*sqrt(L/Lc);
        EF = Cprime^2 * EFbulk;
    else
        error('ndos_confinement:AtCriticalThickness', ...
              ['L equals Lc within floating-point precision. The paper ', ...
               'gives separate expressions for L > Lc and L < Lc; ', ...
               'choose a thickness on one side of the crossover.']);
    end

    % The DOS equations in the source use eps measured from the band bottom.
    % The MB energy E is measured from EF. With particle-hole symmetry:
    %     eps_band = EF - |E|.
    epsBand = EF - abs(E);
    Nnorm = zeros(size(E));
    inBand = (epsBand >= 0);

    if strcmp(regime, 'L > Lc')
        % Eq. (6): N(eps)/N_bulk(0) = C * [linear branch below epsStar
        %                                  + square-root branch above epsStar].
        lowBand = inBand & (epsBand < epsStar_meV);
        highBand = inBand & (epsBand >= epsStar_meV);

        Nnorm(lowBand) = C * sqrt(EF/epsStar_meV) .* ...
                         (epsBand(lowBand)/EF);
        Nnorm(highBand) = C * sqrt(epsBand(highBand)/EF);
    else
        % Eq. (16): N(eps)/N_bulk(0) = sqrt(EF/epsStar) * eps/EF.
        Nnorm(inBand) = sqrt(EF/epsStar_meV) .* (epsBand(inBand)/EF);
    end

    info = struct();
    info.regime = regime;
    info.L_A = L_A;
    info.Lc_A = Lc/1e-10;
    info.EFbulk_meV = EFbulk;
    info.EF_meV = EF;
    info.epsStar_meV = epsStar_meV;
    info.C = C;
    info.Cprime = Cprime;
    info.N_at_fermi_over_Nbulk0 = local_dos_at_zero(EF, epsStar_meV, regime, C);

    % Check the regime relations stated in the paper (EF > epsStar for L>Lc,
    % and EF < epsStar for L<Lc). A warning is preferable to silently
    % changing the requested branch if rounded/material inputs violate them.
    if strcmp(regime,'L > Lc') && EF <= epsStar_meV
        warning('ndos_confinement:InconsistentRegime', ...
                'L > Lc but the derived EF is not greater than epsStar. Check the input material parameters.');
    elseif strcmp(regime,'L < Lc') && EF >= epsStar_meV
        warning('ndos_confinement:InconsistentRegime', ...
                'L < Lc but the derived EF is not smaller than epsStar. Check the input material parameters.');
    end
end

function y = local_dos_at_zero(EF, epsStar, regime, C)
    if strcmp(regime,'L > Lc')
        y = C;                  % Eq. (6) evaluated at eps_band = EF
    else
        y = sqrt(EF/epsStar);   % Eq. (16) evaluated at eps_band = EF
    end
end
