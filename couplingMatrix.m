function M = couplingMatrix(N, lambda, d_elem, couplingStrength)
% couplingMatrix: Construct a mutual coupling mixing matrix M for a square RIS.
%
% M = (1 - couplingStrength)*I + couplingStrength*R
% R(i,j) = sinc( 2 * distance(i,j) / lambda )
%
% Inputs:
%   N               : Number of RIS elements
%   lambda          : Wavelength
%   d_elem          : Element center-to-center spacing (meters)
%   couplingStrength: Scalar in [0,1), 0 = no coupling, bigger = stronger
%
% Output:
%   M : N x N coupling matrix
%
% Notes:
% - This is a phenomenological model (hybrid of correlation and coupling).
% - For strong coupling, a full EM-derived impedance/admittance matrix would be preferable.

% Square side (approx). If N not perfect square, we pad positions.
Nside = ceil(sqrt(N));
[xGrid,yGrid] = meshgrid(0:Nside-1, 0:Nside-1);
xpos = xGrid(:)*d_elem;
ypos = yGrid(:)*d_elem;

% Keep only first N positions
xpos = xpos(1:N);
ypos = ypos(1:N);

% Build distance matrix
D = zeros(N,N);
for i = 1:N
    dx = xpos(i) - xpos;
    dy = ypos(i) - ypos;
    D(i,:) = sqrt(dx.^2 + dy.^2);
end

% Correlation/coupling kernel
R = sinc( 2*D / lambda );  % MATLAB sinc(x) = sin(pi x)/(pi x)

% Construct M
M = (1 - couplingStrength)*eye(N) + couplingStrength*R;

end