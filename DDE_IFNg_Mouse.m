%% ------------------------------------------------------------------------
%  The IFN-gamma Paradox: Mechanistic Modeling Uncouples Cytokine Abundance
%  from Influenza Pathogenesis
%
%  Author:       Cailan Jeynes-Smith
%  Last updated: 09 November 2026
% -------------------------------------------------------------------------

function xdot = DDE_Fitting(t, x, z, par,n_eqns,num1,num2)
% Defines the murine delay differential equation system (viral, epithelial, 
% IFN-γ, NK cell, and CD8+ T cell compartments) using equations (1)-(15). 
% It is the model evaluated for both the control and CD8-depleted BALB/c
% infections, and control and Ifnar-/- C57BL/6 infections.

% preallocate
n=num1+n_eqns;n2=n_eqns+num1+num2;
xdot = zeros(n2,1); 

% Delays
Z_tauM = z(7,1);Z_tauN = z(2,2);
if Z_tauM < 0
    Z_tauM = 0;
end
if Z_tauN < 0
    Z_tauN = 0;
end

% Parameters
% Virus
p = par(1);c = par(2);beta = par(3);k = par(4);delta = par(5);
delta_E = par(6);Kd = par(7);
% T cells
zeta = par(8);%tauM=par(9);
% NK-IFNg
omega=par(10);d_N=par(11);%tauN=par(12);
% IFNg+ CD4 
pc4=par(13);l4=par(14);dD=par(15);KD=par(16);
% IFNg+ CD8
pc8=par(17);l8=par(18);dD8=par(19);KD8=par(20);
% IFNg
phi=par(21);Kphi=par(22);dF=par(23);Kgamma1=par(24);
gamma2=par(25);Kgamma2=par(26);alpha1=par(27);alpha2=par(28);
% uptake
dpsi1=par(29);dpsi2=par(30);dpsiK=par(31);dalpha1=par(32);dalpha2=par(33);Kdalp=par(34);
% number of links in chain
nH=20;nE=20; 

% State Variables
NegatedVariables = x<0;
x(NegatedVariables) = 0;

T=x(1);I1=x(2);I2=x(3);V=x(4);EM=x(6);Eifn=x(7);N=x(8);F=x(9)+x(10)+x(11);
E4ifn=x(n);


% Equations
% dT/dt
xdot(1) = -beta*T*V;
% dI1/dt
xdot(2) = beta*T*V - k*I1;
% dI2/dt
xdot(3) = k*I1 - delta*I2 - delta_E*Eifn*I2/(Kd + I2);
% dV/dt
xdot(4) = p*I2 - c*V;
% dE_M/dt
xdot(6) = zeta*Z_tauM;

% IFNg+ NK cells
xdot(8) = omega*Z_tauN - d_N*N*E4ifn;

% IFNg dF/dt 
xdot(9)= phi*N/(Kphi+E4ifn) - dF*x(9) - dpsi1*x(9)*N - dpsi2*x(9)*E4ifn/(E4ifn+dpsiK); % NK
xdot(10)= gamma2*E4ifn^2/(Kgamma2+E4ifn) - dF*x(10) - x(10)*(dalpha1*Eifn+dalpha2*EM)*EM/(Kdalp+EM);%CD4
xdot(11)= alpha1*I2*E4ifn/(Kgamma1+E4ifn)*Eifn + alpha2*(Eifn)*Eifn/(Kgamma2+Eifn) - dF*x(11) - x(11)*(dalpha1*Eifn+dalpha2*EM)*EM/(Kdalp+EM); % CD8
% IFN contributions - decay
xdot(n+1) = phi*N/(Kphi+E4ifn) - dF*x(n+1); % NK
xdot(n+2) = gamma2*E4ifn*E4ifn/(Kgamma2+E4ifn) - dF*x(n+2); % CD4
xdot(n+3) = alpha1*I2*Eifn*E4ifn/(Kgamma1+E4ifn) + alpha2*(Eifn)*Eifn/(Kgamma2+Eifn) - dF*x(n+3); % CD8

% LCT for IFNg+ CD4 T cells
xdot(n_eqns+1) = pc4*N - nH/l4*x(n_eqns+1); % activ. by NKg cells
for i=(n_eqns+2):n-1
    xdot(i) = nH/l4*(x(i-1)-x(i));
end
xdot(n) = nH/l4*x(n-1)-dD*E4ifn*EM/(EM+KD); % final

% LCT for IFNg+ CD8+ T cells
xdot(n+4) = pc8*N - nE/l8*x(n+4); % activ. by NKg cells
for i=(n+5):(n2)
    xdot(i) = nE/l8*(x(i-1)-x(i));
end
xdot(7) = nE/l8*x(n2)-dD8*Eifn*EM/(EM+KD8); % final

xdot(NegatedVariables) = 0;

end

%% ------------------------------------------------------------------------
%  The IFN-gamma Paradox: Mechanistic Modeling Uncouples Cytokine Abundance
%  from Influenza Pathogenesis
%  Cailan Jeynes-Smith | Last updated: 09 November 2026
% -------------------------------------------------------------------------