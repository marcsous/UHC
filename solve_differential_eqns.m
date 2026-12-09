%% solve differential equations for T1 variation with B1
%
% binary spin bath model with irradiation of bound pool
%
% dMfdt = -R1f*(Mf - Mf_eq) - kf*Mf + kb*Mb;
% dMbdt = -R1b*(Mb - Mb_eq) - kb*Mb + kf*Mf - RFb*Mb;
%
clear

%% differential equations
syms kf kb K R1f R1b Mf_eq Mb_eq positive
syms Mf Mb RFb real
assume(RFb>=0)

dMfdt = -R1f*(Mf - Mf_eq) - kf*Mf + kb*Mb;
dMbdt = -R1b*(Mb - Mb_eq) - kb*Mb + kf*Mf - RFb*Mb;

% matrix form: dM/dt = A * M + b with M = [Mf Mb]
[A b] = equationsToMatrix([dMfdt dMbdt],[Mf Mb]);

% fix sign convention
b = -b;

%% coefficients bS and bL - use initial conditions at t=0
syms Mf_ss Mb_ss R1S R1L positive
syms bS bL uf ub t real
assume(t>=0)

% model solution is a biexponential
Mf = Mf_ss * (1 + bS*exp(-R1S*t) + bL*exp(-R1L*t));

% initial condition 1: Mf(0) = uf*Mf_ss (eliminate bL)
Mf = subs(Mf,bL,uf-1-bS);

% substutute model solution into differential eqn
dMfdt = subs(dMfdt,sym('Mf'),Mf);

% equate dMfdt with diff(Mf,t) to get bS 
bS = solve(dMfdt==diff(Mf,t),bS);

% initial condition 2: Mb(0) = ub*Mb_ss (eliminate Mb)
bS = subs(bS,Mb,ub*Mb_ss);

% set t=0 as per initial conditions
bS = subs(bS,t,0);

%% rates
tmp = eig(A);
R1S = -tmp(1);
R1L = -tmp(2);
R1SAT = limit(R1L,RFb,Inf);

fprintf('<strong>R1S</strong>\n');
pretty(R1S);

fprintf('<strong>R1L</strong>\n');
pretty(R1L);

fprintf('<strong>R1SAT (R1L at RFb->Inf)</strong>\n');
pretty(R1SAT);

%% steady state at t->Inf (dM/dt = 0 => A*M + b = 0)
tmp = A \ b;
Mf_ss = -tmp(1);
Mb_ss = -tmp(2);

% quotient Q at steady state
Q = Mb_ss/Mf_ss;

% substitute K = Mb_eq / Mf_eq = kf / kb
Q = simplify(subs(Q,Mb_eq,kf*Mf_eq/kb));
Q = simplify(subs(Q,kf/kb,K));

fprintf('<strong>Q = Mb/Mf</strong>\n');
pretty(Q);

%% express using saturation fraction
syms v real
assume(v>=0 & v<1)

% RFb as a function of v
RFb_v = solve(v==1-Q/K,RFb);

% Mf_ss and Mb_ss as functions of v
Mf_ss = simplify(subs(Mf_ss,RFb,RFb_v));
Mb_ss = simplify(subs(Mb_ss,RFb,RFb_v));

% substitute K = Mb_eq / Mf_eq = kf / kb
Mf_ss = simplify(subs(Mf_ss,Mb_eq,kf*Mf_eq/kb));
Mb_ss = simplify(subs(Mb_ss,Mf_eq,kb*Mb_eq/kf));

% MTR = 1 - Mf(v)/Mf(0)
MTR = 1-Mf_ss/subs(Mf_ss,v,0);

% substitute K = Mb_eq / Mf_eq = kf / kb
MTR = simplify(subs(MTR,Mb_eq,kf*Mf_eq/kb));

fprintf('<strong>Mf_ss</strong>\n');
pretty(Mf_ss);

fprintf('<strong>Mb_ss</strong>\n');
pretty(Mb_ss);

fprintf('<strong>MTR</strong>\n');
pretty(MTR);

%% update coefficients with steady-state values 

% eliminate Mb_ss
bS = subs(bS,sym('Mb_ss'),Mb_ss);

% eliminate Mf_ss
bS = subs(bS,sym('Mf_ss'),Mf_ss);

% eliminate Mb_eq and Mf_eq
bS = simplify(subs(bS,sym('Mb_eq'),Mf_eq*kf/kb));

% calculate bL (initial condition 1)
bL = uf-1-bS;

% display
fprintf('<strong>bS</strong>\n');
pretty(bS);

%% express v in terms of B1
syms g gamma B1 positive

% saturation fraction
v = solve(RFb_v==RFb,v);

% RFb = pi*g*gamma^2*B1^2 
v_B1 = subs(v,RFb,pi*g*gamma^2*B1^2);

fprintf('<strong>v (in terms of B1)</strong>\n');
pretty(v_B1);

%% approximate formulas (large kb assumption)

% rates
R1S_v = simplify(series(subs(R1S,RFb,RFb_v),kb,Inf,'order',1));
R1L_v = simplify(series(subs(R1L,RFb,RFb_v),kb,Inf,'order',2));

% coefficients 
bSbL = bS/bL;

% eliminate R1S and R1L
bSbL = subs(bSbL,sym('R1S'),R1S);
bSbL = subs(bSbL,sym('R1L'),R1L);

% convert to a function of v
bSbL = subs(bSbL,RFb,RFb_v);

% simplifying approximation
bSbL = simplify(series(bSbL,kb,Inf,'order',2));

% substitute K = kf / kb
bSbL = subs(bSbL,kf/kb,K);

fprintf('<strong>R1S (approx)</strong>\n');
pretty(R1S_v);

fprintf('<strong>R1L (approx)</strong>\n');
pretty(R1L_v);

fprintf('<strong>bS/bL (approx)</strong>\n');
pretty(bSbL);

%% sensitivity of T1L to MT parameters
if 0

dT1Ldkf  = simplify(diff(1/R1L,kf));
dT1Ldkb  = simplify(diff(1/R1L,kb));
dT1LdR1f = simplify(diff(1/R1L,R1f));
dT1LdR1b = simplify(diff(1/R1L,R1b));

% dT1L/dT2
shape = 'superLorentzian';

syms T2 delta pi positive
switch shape
    case 'Lorentzian';
        g = (T2/pi)/(1+(2*pi*delta*T2)^2);
        dT1LdT2 = -subs(diff(R1L,RFb)/R1L^2,RFb,pi*g*gamma^2*B1^2)*pi*gamma^2*B1^2*(1/pi)*(1-(2*pi*delta*T2)^2)/(1+(2*pi*delta*T2)^2)^2;
    case 'Gaussian';
        g = (T2/sqrt(2*pi))*exp(-(2*pi*delta*T2)^2/2);
        dT1LdT2 = -subs(diff(R1L,RFb)/R1L^2,RFb,pi*g*gamma^2*B1^2)*pi*gamma^2*B1^2*exp(-(2*pi*delta*T2)^2/2)*(1-(2*pi*delta*T2)^2)/sqrt(2*pi);
    case 'superLorentzian';
        f = @(z)abs(3*z.^2-1); % z=cos(theta)
        g = (T2*sqrt(2/pi))*integral(@(z)exp(-2*(2*pi*delta*T2./f(z)).^2)./f(z),0,1);
        dT1LdT2 = -subs(diff(R1L,RFb)/R1L^2,RFb,pi*g*gamma^2*B1^2)*pi*gamma^2*B1^2*(g/T2-4*sqrt(2/pi)*(2*pi*delta*T2)^2*integral(@(z)exp(-2*(2*pi*delta*T2./f(z)).^2)./f(z).^3,0,1));
end

end

%% scenarios for IR with MT
if 0

syms v real
syms TI positive
assume(v>=0 & v<1)

% Mf and R1 as functions of v
Mf = symfun(Mf_ss/Mf_eq,v);
R1 = symfun(R1L_v,v);

% signal equations (hajnal 1992 describes 4 cases)
Sa = abs(Mf(0) - (Mf(0) + Mf(0))*exp(-TI*R1(0))); % (a) no MT
Sb = abs(Mf(v) - (Mf(v) + Mf(0))*exp(-TI*R1(0))); % (b) MT pre IR only
Sc = abs(Mf(v) - (Mf(v) + Mf(v))*exp(-TI*R1(v))); % (c) MT pre and post
Sd = abs(Mf(0) - (Mf(v) + Mf(0))*exp(-TI*R1(v))); % (d) MT post IR only

% null points (TI to zero the signal)
warning off
TIa = simplify(solve(Sa==0,TI));
TIb = simplify(solve(Sb==0,TI));
TIc = simplify(solve(Sc==0,TI));
TId = simplify(solve(Sd==0,TI));
warning on

% dSIR functions
syms TI1 TI2 positive
assume(TI1 < TI2)
dSIRa = simplify(subs(Sa,TI,TI1)-subs(Sa,TI,TI2))/(subs(Sa,TI,TI1)+subs(Sa,TI,TI2));
dSIRb = simplify(subs(Sb,TI,TI1)-subs(Sb,TI,TI2))/(subs(Sb,TI,TI1)+subs(Sb,TI,TI2));
dSIRc = simplify(subs(Sc,TI,TI1)-subs(Sc,TI,TI2))/(subs(Sc,TI,TI1)+subs(Sc,TI,TI2));
dSIRd = simplify(subs(Sd,TI,TI1)-subs(Sd,TI,TI2))/(subs(Sd,TI,TI1)+subs(Sd,TI,TI2));

end
