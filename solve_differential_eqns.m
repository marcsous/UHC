%% solve differential equations for T1 variation with B1
%
% binary spin bath model with irradiation of bound pool
%
% dMfdt = -R1f*(Mf - Mf_eq) - kf*Mf + kb*Mb;
% dMbdt = -R1b*(Mb - Mb_eq) - kb*Mb + kf*Mf - RFb*Mb;
%
clear

%% differential equations
syms kf kb K R1f R1b RFb Mf_eq Mb_eq positive
syms Mf Mb real

dMfdt = -R1f*(Mf - Mf_eq) - kf*Mf + kb*Mb;
dMbdt = -R1b*(Mb - Mb_eq) - kb*Mb + kf*Mf - RFb*Mb;

[A s] = equationsToMatrix(-[dMfdt dMbdt],[Mf Mb]);

%% coefficients bS and bL - use initial conditions at t=0
syms Mf_ss Mb_ss R1S R1L positive
syms bS bL uf ub t v real
assume(v>=0 & v<1)
assume(t>=0)

% model solution is biexponential
Mf = Mf_ss * (1 + bS*exp(-R1S*t) + bL*exp(-R1L*t));

% initial condition 1: Mf(0) = uf*Mf_ss
Mf = subs(Mf,bL,uf-1-bS);

% use eval to update dMfdt with model Mf
dMfdt = eval(dMfdt);

% equate with diff(Mf,t) to get bS 
bS = solve(diff(Mf,t)==dMfdt,bS);

% set t=0 to apply initial conditions
bS = subs(bS,t,0);

% initial condition 2: Mb(0) = ub*Mb_ss
bS = subs(bS,Mb,ub*Mb_ss);

% substitute Mb_ss: Q = Mb_ss/Mf_ss = (1-v)*K
bS = simplify(subs(bS,Mb_ss,(1-v)*Mf_ss*kf/kb));

% substitute Mf_ss: MTR = 1-Mf_ss/Mf_eq = v*kf/(R1f+v*kf)
bS = simplify(subs(bS,Mf_ss,(1-v*kf/(R1f+v*kf))*Mf_eq));

% now calculate bL (initial condition 1)
bL = uf-1-bS;

% display
fprintf('<strong>bS</strong>\n');
pretty(bS);

%% rates
tmp = eig(A);
R1L = tmp(1);
R1S = tmp(2);
R1SAT = limit(R1L,RFb,Inf);

fprintf('<strong>R1S</strong>\n');
pretty(R1S);

fprintf('<strong>R1L</strong>\n');
pretty(R1L);

fprintf('<strong>R1SAT (R1L at RFb->Inf)</strong>\n');
pretty(R1SAT);

%% steady state at t->Inf (dM/dt = 0 => A - s = 0)
tmp = A \ s;
Mf_ss = tmp(1);
Mb_ss = tmp(2);

% quotient Q at steady state
Q = Mb_ss/Mf_ss;

% substitute K = Mb_eq / Mf_eq = kf / kb
Q = simplify(subs(Q,Mb_eq,kf*Mf_eq/kb));
Q = simplify(subs(Q,kf/kb,K));

fprintf('<strong>Q = Mb/Mf</strong>\n');
pretty(Q);

%% MTR = 1 - Mf(v)/Mf(0) at steady state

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

%% express v in terms of B1
syms g gamma B1 positive

% saturation fraction v = 1-Q/K
v = solve(RFb_v==RFb,v);

% RFb = pi*g*gamma^2*B1^2 
v_B1 = subs(v,RFb,pi*g*gamma^2*B1^2);

fprintf('<strong>v (in terms of RFb)</strong>\n');
pretty(v);

fprintf('<strong>v (in terms of B1)</strong>\n');
pretty(v_B1);

%% approximate formulas (large kb assumption)

% rates
R1S_v = simplify(series(subs(R1S,RFb,RFb_v),kb,Inf,'order',1));
R1L_v = simplify(series(subs(R1L,RFb,RFb_v),kb,Inf,'order',2));

% coefficients - use eval to update R1S and R1L inline 
bSbL = subs(eval(bS/bL),RFb,RFb_v);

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

%% sensitivity of T1L to kf
if 0

dT1Ldkf  = simplify(diff(1/R1L,kf));
dT1Ldkb  = simplify(diff(1/R1L,kb));
dT1LdR1f = simplify(diff(1/R1L,R1f));
dT1LdR1b = simplify(diff(1/R1L,R1b));

end

%% 4 Hajnal scenarios for IR MT
if 0

syms TI positive

% baseline at v=0
Mf_0  = subs(Mf_v,v,0);
R1L_0 = subs(R1L_v,v,0);

% signal equations (hajnal 1992 describes 4 cases)
Sa = (Mf_0 - (Mf_0 + Mf_0)*exp(-TI*R1L_0)); % (a) no MT
Sb = (Mf_v - (Mf_v + Mf_0)*exp(-TI*R1L_0)); % (b) MT pre IR only
Sc = (Mf_v - (Mf_v + Mf_v)*exp(-TI*R1L_v)); % (c) MT pre and post
Sd = (Mf_0 - (Mf_v + Mf_0)*exp(-TI*R1L_v)); % (d) MT post IR only

% nulling times
warning off
TIa = simplify(solve(Sa==0,TI));
TIb = simplify(solve(Sb==0,TI));
TIc = simplify(solve(Sc==0,TI));
TId = simplify(solve(Sd==0,TI));
warning on

% dSIR functions
%syms TI1 TI2 positive
%dSIRa = (subs(Sa,TI,TI1)-subs(Sa,TI,TI2))/(subs(Sa,TI,TI1)+subs(Sa,TI,TI2))
%dSIRb = (subs(Sb,TI,TI1)-subs(Sb,TI,TI2))/(subs(Sb,TI,TI1)+subs(Sb,TI,TI2))
%dSIRc = (subs(Sc,TI,TI1)-subs(Sc,TI,TI2))/(subs(Sc,TI,TI1)+subs(Sc,TI,TI2))
%dSIRd = (subs(Sd,TI,TI1)-subs(Sd,TI,TI2))/(subs(Sd,TI,TI1)+subs(Sd,TI,TI2))

end

