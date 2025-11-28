function G_eff = effectiveRISGainCircuit(M, config, omega, C_off, C_on)
% effectiveRISGainCircuit: Circuit-based coupled RIS gain computation.
%
% Inputs:
%   M      : Coupling matrix
%   config : Binary/on-off or continuous control vector (N x 1)
%   omega  : Angular frequency
%   C_off  : Capacitance value for "off" state
%   C_on   : Capacitance value for "on" state
%
% Output:
%   G_eff : |sum_n r_n| where r_n are reflection coefficients after coupling
%
% Steps:
%   1. Map config to nominal capacitances.
%   2. Apply coupling (C_eff = M * C_values).
%   3. Compute reflection coefficients via refcoefficient().
%   4. Sum coherently (assumed phase alignment strategy).
%
% Note: For genuine phase optimization, you would select config (or an
% added phase control) to maximize |sum r_n|.

config = config > 0; % binary map
C_values = C_off + (C_on - C_off) * config;

C_eff = M * C_values;

N = length(C_eff);
r = zeros(N,1);
for n = 1:N
    r(n) = refcoefficient(C_eff(n), omega);
end

G_eff = abs(sum(r));  % Coherent sum magnitude

end