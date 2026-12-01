%% solve differential equation for T1 dependence on B1
%
% dMfdt = -R1f*(Mf - Mf_eq) - kf*Mf + kb*Mb;
% dMbdt = -R1b*(Mb - Mb_eq) - kb*Mb + kf*Mf - RFb*Mb;
%
clear

syms kf kb R1f R1b RFb Mf_eq positive

% (optional) to tidy some equations
%Mf_eq = 1;

% thermal equilibrium constant
K = kf/kb;

% equilibrium magnetization
Mb_eq = K * Mf_eq;

% differential equations
syms Mf(t) Mb(t)
ode1 = diff(Mf,t) == -R1f*(Mf - Mf_eq) - kf*Mf + kb*Mb;
ode2 = diff(Mb,t) == -R1b*(Mb - Mb_eq) - kb*Mb + kf*Mf - RFb*Mb;

%% get coefficients bS and bL
syms bS bL R1S R1L Mf_ss Mb_ss uf ub v real
assume(0<=v<=1)

% know solution is a biexponential
Mf = Mf_ss * (1 + bS*exp(-R1S*t) +  bL*exp(-R1L*t));

% initial condition 1: Mf = uf*Mf_ss
Mf = subs(Mf,bL,uf-1-bS);

% substitute solution into differential eqn 1
ode3 = diff(Mf,t) == -R1f*(Mf - Mf_eq) - kf*Mf + kb*Mb;

% solve for bS 
bS = solve(ode3,bS);

% bS is constant so true for all time including 0
bS = subs(bS,t,0);

% initial condition 2: Mb = ub*Mb_ss
bS = subs(bS,Mb(0),ub*Mb_ss);

% remove Mb_ss: Q = Mb_ss/Mf_ss = (1-v)*K
bS = simplify(subs(bS,Mb_ss,(1-v)*K*Mf_ss));

% remove Mf_ss: MTR = 1-Mf_ss/Mf_eq = v*kf/(R1f+v*kf)
bS = simplify(subs(bS,Mf_ss,(1-v*kf/(R1f+v*kf))*Mf_eq));

% now calculate bL 
bL = simplify(uf-1-bS);

% display
fprintf('<strong>bS</strong>\n');
pretty(bS);

fprintf('<strong>bL</strong>\n');
pretty(bL);

%% steady state (t->Inf)

% solve to get R1L and R1S
soln = dsolve([ode1 ode2]);

% limits() with t->Inf doesn't work so expand all terms and
% manually exclude any with a t-dependence (kludgy but works)

tmp = children(expand(soln.Mf));
for k = 1:numel(tmp)
    if has(tmp{k},t)
        tmp{k} = sym(0);
    end
end
Mf_ss = simplify(sum([tmp{:}]));

fprintf('<strong>Mf_ss (t->Inf)</strong>\n');
pretty(Mf_ss);

tmp = children(expand(soln.Mb));
for k = 1:numel(tmp)
    if has(tmp{k},t)
        tmp{k} = sym(0);
    end
end
Mb_ss = simplify(sum([tmp{:}]));

fprintf('<strong>Mb_ss (t->Inf)</strong>\n');
pretty(Mb_ss);

%% relaxation rates (exact)

% short exponential term 
R1S = (RFb+R1b+kb+R1f+kf + sqrt((RFb+R1b+kb-R1f-kf)^2+4*kf*kb)) / 2;

% long exponential term
R1L = (RFb+R1b+kb+R1f+kf - sqrt((RFb+R1b+kb-R1f-kf)^2+4*kf*kb)) / 2;

% limits as RFb -> Inf
R1SAT = limit(R1L,RFb,Inf); % R1SAT = R1f + kf

fprintf('<strong>R1S</strong>\n');
pretty(R1S);

fprintf('<strong>R1L</strong>\n');
pretty(R1L);

fprintf('<strong>R1SAT (R1L as RFb->Inf)</strong>\n');
pretty(R1SAT);

%% quotient Q at steady state

% quotient Q = Mb/Mf at steady state
Q = Mb_ss/Mf_ss; % Q = K * (R1b*R1f + R1f*kb + R1b*kf) / (R1b*R1f + R1f*RFb + R1f*kb + R1b*kf)

fprintf('<strong>Q = Mb/Mf</strong>\n');
pretty(Q);

% saturation fraction v = 1-Q/K
fprintf('<strong>v = 1-Q/K</strong>\n');
pretty(simplify(1-Q/K));

%% MTR = 1 - Mf(v)/Mf(0) at steady state

% RFb as a function of v
RFb_v = solve(v==1-Q/K,RFb);

fprintf('<strong>RFb</strong>\n');
pretty(simplify(RFb_v));

% steady state magnetization as a function of v
Mf_v = simplify(subs(Mf_ss,RFb,RFb_v));

fprintf('<strong>Mf_ss</strong>\n');
pretty(Mf_v);

% MTR = 1 - Mf(v)/Mf(0)
MTR = simplify(1-Mf_v/subs(Mf_v,v,0));

fprintf('<strong>MTR</strong>\n');
pretty(MTR);

%% approximate formulas (large kb assumption)

% rates
R1S_v = simplify(series(subs(R1S,RFb,RFb_v),kb,Inf,'order',1));
R1L_v = simplify(series(subs(R1L,RFb,RFb_v),kb,Inf,'order',2));

% coefficients - use eval to update R1S and R1L inline 
exact = subs(eval(bS/bL),RFb,RFb_v);

% simplifying approximation
approx = simplify(series(exact,kb,Inf,'order',2));

fprintf('<strong>R1S (approx)</strong>\n');
pretty(R1S_v);

fprintf('<strong>R1L (approx)</strong>\n');
pretty(R1L_v);

fprintf('<strong>bS/bL (approx)</strong>\n');
pretty(approx);

%% relate v to B1

syms g gamma B1 positive

% v as a function of B1
v_B1 = solve(RFb_v==RFb,v);

% B1 = sqrt(RFb/pi/g)/gamma; % T
v_B1 = subs(v_B1,RFb,pi*g*gamma^2*B1^2);

fprintf('<strong>v (as function of B1)</strong>\n');
pretty(v_B1);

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

% linear regression between the nullpoints

end

