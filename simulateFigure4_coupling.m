%% Enhanced version of simulateFigure4.m with mutual coupling (fixed LaTeX titles)
% Mutual coupling: replace N by effective gain G_eff from coupling matrix.
% Ideal vs coupled curves: solid vs dotted.

close all; clear;

%% Parameters
fc = 3;              % GHz
B = 10e6;
noiseFiguredB = 10;
sigma2dBm = -174 + 10*log10(B) + noiseFiguredB;
sigma2 = db2pow(sigma2dBm);

antennaGainS = db2pow(5);
antennaGainR = db2pow(5);
antennaGainD = db2pow(0);

pathloss_3GPP_LOS  = @(x) db2pow(-28 - 20*log10(fc) - 22*log10(x));
pathloss_3GPP_NLOS = @(x) db2pow(-22.7 - 26*log10(fc) - 36.7*log10(x));

alpha  = 1;
Nrange = [25 50 100 150];
Rbar   = [4 6];

d_SR   = 80;
dv     = 10;
d1range = 40:100;

%% Coupling parameters
c = 3e8;
lambda = c/(fc*1e9);
d_elem = lambda/2;
couplingStrength = 0.9;
useCircuitModel  = false;

% Circuit params (if used)
C_off = 0.37e-12;
C_on  = 0.50e-12;
omega = 2*pi*fc*1e9;

powerFractionRelay = zeros(length(d1range),length(Rbar));
Nmin = zeros(length(Rbar),1);

for ind = 1:length(Rbar)
    P_IRS_ideal   = zeros(length(d1range),length(Nrange));
    P_IRS_coupled = zeros(length(d1range),length(Nrange));
    P_DF          = zeros(length(d1range),1);
    P_SISO        = zeros(length(d1range),1);

    SINR    = 2^(Rbar(ind)) - 1;
    SINR_DF = 2^(2*Rbar(ind)) - 1;

    for k = 1:length(d1range)
        d1  = d1range(k);
        d_SD = sqrt(d1^2 + dv^2);
        d_RD = sqrt((d1 - d_SR)^2 + dv^2);

        betaSR = pathloss_3GPP_LOS(d_SR)*antennaGainS*antennaGainR;
        betaRD = pathloss_3GPP_LOS(d_RD)*antennaGainR*antennaGainD;
        betaSD = pathloss_3GPP_NLOS(d_SD)*antennaGainS*antennaGainD;

        P_SISO(k) = SINR*sigma2/betaSD;

        if betaSR >= betaSD
            P_DF(k) = SINR_DF*sigma2*(betaSR + betaRD - betaSD)/(2*betaRD*betaSR);
            powerFractionRelay(k,ind) = 2*(betaSR - betaSD)/(betaSR + betaRD - betaSD);
        else
            P_DF(k) = SINR_DF*sigma2/betaSD;
            powerFractionRelay(k,ind) = 0;
        end

        for nInd = 1:length(Nrange)
            N = Nrange(nInd);
            % Ideal
            P_IRS_ideal(k,nInd) = SINR*sigma2 / (sqrt(betaSD) + N*alpha*sqrt(betaSR*betaRD))^2;

            % Coupled
            M = couplingMatrix(N, lambda, d_elem, couplingStrength);
            if useCircuitModel
                config = ones(N,1);
                G_eff = effectiveRISGainCircuit(M, config, omega, C_off, C_on);
            else
                G_eff = effectiveRISGain(M, ones(N,1));
            end
            P_IRS_coupled(k,nInd) = SINR*sigma2 / (sqrt(betaSD) + alpha*G_eff*sqrt(betaSR*betaRD))^2;
        end

        if d1 == d_SR
            rho = P_DF(k)/sigma2;
            Nmin(ind) = sqrt((sqrt(1 + rho*2*betaRD*betaSR/(betaSR + betaRD - betaSD)) - 1)/(rho*betaSR*betaRD)) ...
                        - sqrt(betaSD/(betaSR*betaRD));
        end
    end

    figure; hold on; box on;
    hSISO = plot(d1range,10*log10(P_SISO),'k--','LineWidth',2);
    hDF   = plot(d1range,10*log10(P_DF),'b-.','LineWidth',2);

    colors = lines(length(Nrange));
    hIdeal   = gobjects(length(Nrange),1);
    hCoupled = gobjects(length(Nrange),1);

    for nInd = 1:length(Nrange)
        hIdeal(nInd) = plot(d1range,10*log10(P_IRS_ideal(:,nInd)), ...
            'Color',colors(nInd,:),'LineStyle','-','LineWidth',2);
        hCoupled(nInd) = plot(d1range,10*log10(P_IRS_coupled(:,nInd)), ...
            'Color',colors(nInd,:),'LineStyle',':','LineWidth',2);
    end

    xlabel('Distance $d_1$ [m]','Interpreter','latex');
    ylabel('Transmit power [dBm]','Interpreter','latex');

    % LaTeX-safe title
    title(sprintf('Target rate $R=%.1f$ bit/s/Hz, coupling $\\gamma=%.2f$', ...
        Rbar(ind), couplingStrength),'Interpreter','latex');

    legHandles = [hSISO; hDF; hIdeal; hCoupled];
    legStrings = [{'SISO','DF relay'}, ...
        arrayfun(@(x) sprintf('IRS ideal N=%d',x),Nrange,'UniformOutput',false), ...
        arrayfun(@(x) sprintf('IRS coupled N=%d',x),Nrange,'UniformOutput',false)];

    legend(legHandles, legStrings,'Interpreter','latex','Location','NorthWest');
    set(gca,'FontSize',14);
    xlim([min(d1range) max(d1range)]);
end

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