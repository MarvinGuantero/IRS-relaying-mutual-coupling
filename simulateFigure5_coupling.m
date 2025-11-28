%% Enhanced simulateFigure5.m: Energy Efficiency vs Rate for Multiple Coupling Strengths
% This script plots the energy efficiency versus achievable rate
% for SISO, DF relay, and IRS under different mutual coupling strengths.
% IRS is evaluated for gamma = 0, 0.3, 0.6, and 0.9.

close all; clear;

%% Parameters
fc = 3;                   % GHz
B = 10e6;                 % 10 MHz bandwidth
noiseFiguredB = 10;       % dB
sigma2dBm = -174 + 10*log10(B) + noiseFiguredB;
sigma2 = db2pow(sigma2dBm); % linear scale

pathloss_3GPP_LOS  = @(x) db2pow(-28 - 20*log10(fc) - 22*log10(x));
pathloss_3GPP_NLOS = @(x) db2pow(-22.7 - 26*log10(fc) - 36.7*log10(x));

antennaGainS = db2pow(5);
antennaGainR = db2pow(5);
antennaGainD = db2pow(0);

alpha = 1;
Rbar  = [0.01 0.1:0.1:10];

Ps = 100; Pd = 100; Pe = 5; Pr = 100; nu = 0.5;

d_SR = 80; dv = 10; d1 = 70;
d_SD = sqrt(d1^2 + dv^2);
d_RD = sqrt((d1 - d_SR)^2 + dv^2);

betaSR = pathloss_3GPP_LOS(d_SR)*antennaGainS*antennaGainR;
betaRD = pathloss_3GPP_LOS(d_RD)*antennaGainR*antennaGainD;
betaSD = pathloss_3GPP_NLOS(d_SD)*antennaGainS*antennaGainD;

%% Coupling params
c = 3e8;
lambda = c/(fc*1e9);
d_elem = lambda/2;
couplingStrength = 0.9;
useCircuitModel  = false;
C_off = 0.37e-12;
C_on  = 0.50e-12;
omega = 2*pi*fc*1e9;

EE_SISO = zeros(length(Rbar),1);
EE_DF   = zeros(length(Rbar),1);
EE_IRS_ideal   = zeros(length(Rbar),1);
EE_IRS_coupled = zeros(length(Rbar),1);
Nopt_ideal     = zeros(length(Rbar),1);

for ind = 1:length(Rbar)
    SINR    = 2^(Rbar(ind)) - 1;
    SINR_DF = 2^(2*Rbar(ind)) - 1;

    P_SISO = SINR*sigma2 / betaSD;
    EE_SISO(ind) = 1000*B*Rbar(ind)/(P_SISO/nu + Ps + Pd);

    P_DF = SINR_DF*sigma2*(betaSR+betaRD-betaSD)/(2*betaRD*betaSR);
    EE_DF(ind) = 1000*B*Rbar(ind)/(P_DF/nu + Ps/2 + Pd + Pr);

    Nopt = (2*SINR*sigma2/(nu*alpha^2*betaSR*betaRD*Pe))^(1/3) ...
           - sqrt(betaSD/(betaSR*betaRD))/alpha;
    if Nopt < 0, Nopt = 0; end
    Nopt_ideal(ind) = Nopt;

    P_IRS_ideal = SINR*sigma2 / (sqrt(betaSD) + Nopt*alpha*sqrt(betaSR*betaRD))^2;
    EE_IRS_ideal(ind) = 1000*B*Rbar(ind)/(P_IRS_ideal/nu + Ps + Pd + Nopt*Pe);

    Nceil = ceil(Nopt);
    if Nceil == 0
        G_eff = 0;
    else
        M = couplingMatrix(Nceil, lambda, d_elem, couplingStrength);
        if useCircuitModel
            G_eff = effectiveRISGainCircuit(M, ones(Nceil,1), omega, C_off, C_on);
        else
            G_eff = effectiveRISGain(M, ones(Nceil,1));
        end
    end

    P_IRS_coupled = SINR*sigma2 / (sqrt(betaSD) + alpha*G_eff*sqrt(betaSR*betaRD))^2;
    EE_IRS_coupled(ind) = 1000*B*Rbar(ind)/(P_IRS_coupled/nu + Ps + Pd + Nopt*Pe);
end

figure; hold on; box on;
plot(Rbar, EE_DF/1e6,'b-.','LineWidth',2);
plot(Rbar, EE_IRS_ideal/1e6,'r-','LineWidth',2);
plot(Rbar, EE_IRS_coupled/1e6,'m:','LineWidth',2);
plot(Rbar, EE_SISO/1e6,'k--','LineWidth',2);
xlabel('Achievable rate $R$ [bit/s/Hz]','Interpreter','latex');
ylabel('Energy efficiency [Mbit/Joule]','Interpreter','latex');
title(sprintf('Coupling strength $\\gamma=%.2f$',couplingStrength),'Interpreter','latex');
legend({'DF relay','IRS ideal','IRS coupled','SISO'},'Interpreter','latex','Location','NorthWest');
set(gca,'FontSize',14);

figure; hold on; box on;
plot(Rbar, Nopt_ideal,'r-','LineWidth',2);
xlabel('Achievable rate $R$ [bit/s/Hz]','Interpreter','latex');
ylabel('$N_{\mathrm{opt}}$ (ideal)','Interpreter','latex');
title('Ideal $N_{\mathrm{opt}}$ (uncoupled formula)','Interpreter','latex');
set(gca,'FontSize',14);

%% Helper functions
function M = couplingMatrix(N, lambda, d_elem, couplingStrength)
    Nside = ceil(sqrt(N));
    [xGrid,yGrid] = meshgrid(0:Nside-1, 0:Nside-1);
    xpos = xGrid(:)*d_elem; ypos = yGrid(:)*d_elem;
    xpos = xpos(1:N); ypos = ypos(1:N);
    D = zeros(N,N);
    for i = 1:N
        dx = xpos(i)-xpos; dy = ypos(i)-ypos;
        D(i,:) = sqrt(dx.^2 + dy.^2);
    end
    R = sinc(2*D/lambda);
    M = (1-couplingStrength)*eye(N) + couplingStrength*R;
end

function G_eff = effectiveRISGain(M, activeVector)
    G_eff = sum(M*activeVector);
end

function G_eff = effectiveRISGainCircuit(M, config, omega, C_off, C_on)
    config = config > 0;
    C_values = C_off + (C_on - C_off)*config;
    C_eff = M * C_values;
    N = length(C_eff);
    r = zeros(N,1);
    for n = 1:N
        r(n) = refcoefficient(C_eff(n), omega);
    end
    G_eff = abs(sum(r));
end

function r = refcoefficient(C, omega)
    Z0 = 50; Rloss = 1; L = 0.5e-9;
    X_L = omega*L;
    X_C = -1/(omega*C);
    Z_in = Rloss + 1i*(X_L + X_C);
    r = (Z_in - Z0)/(Z_in + Z0);
    if abs(r) > 1
        r = r/abs(r);
    end
end