% Parameters
T = 4.;
kB = 0.08617;
kT = kB*T;

Tc = 9.31;
alpha = 4.1;

gamma = 46.68/2;
f_pl = 9200;

% BCS gap
Delta0 = 0.5*alpha*kB*Tc;
DeltaT = Delta0*tanh(1.74*sqrt(Tc/T-1));
% Energy grid
h = 0.01;
w = (0:h:120).';

% BCS Eliashberg functions
D = DeltaT*ones(size(w));
Z = ones(size(w));

% Requested frequencies
freq_cm = linspace(5,30,40);
w_req = freq_cm/8.065556846;

% Nam conductivity
[wo,s1_Nam,s2_Nam] = ...
    eliashberg_nam(w,D,Z,kT,gamma,f_pl,w_req);

% Zimmermann conductivity
[s1_Zim,s2_Zim] = ...
    zimmermann_finite_tau(wo,DeltaT,kT,2*gamma);

% Normal state conductivity
sigma_n = 10/4.1;

% Comparison
figure
hold on
plot(wo*8.065556846,s1_Nam*1e-5,'r-*')
plot(wo*8.065556846,s1_Zim*sigma_n,'b-o')
grid on
legend('Nam','Zimmermann')
xlabel('Frequency (cm^{-1})')
ylabel('\sigma_1 (10^5 \Omega^{-1}cm^{-1})')