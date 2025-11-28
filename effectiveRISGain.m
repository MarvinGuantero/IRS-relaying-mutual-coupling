function G_eff = effectiveRISGain(M, activeVector)
% effectiveRISGain: Compute coherent combining gain under coupling.
%
% Inputs:
%   M            : Coupling matrix (N x N)
%   activeVector : Control/status vector (N x 1), e.g., ones(N,1)
%
% Output:
%   G_eff : Scalar effective coherent amplitude sum |sum_n a_n|
%
% Model:
%   a = M * activeVector
%   G_eff = sum(a)    (assuming phases aligned ideally)
%
% If you incorporate per-element phases, replace sum(a) with |sum( a .* exp(j*phi_n) )|.

a = M * activeVector;
G_eff = sum(a);

end