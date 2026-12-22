%% Analytical tests of the sparse Type 1 projection
clearvars;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(here),'algorithms','CurrentDensity'));
M = 25; N = 31; dx = 0.002; dy = 0.003;
Mask = true(M,N);
mu0 = 4*pi*1e-7;
[x,y] = meshgrid((0:N-1)*dx,-(0:M-1)*dy);
J0 = zeros(M,N,3);
J0(:,:,1) = 0.4;
% A linear field is harmonic: it should not change the reference J.
B = 1e-8+1e-6*x-2e-6*y;
[Jp,p] = mrci_projected_current_density1_2D(J0,B,Mask,dx,dy);
assert(max(abs(Jp(:)-J0(:)))<1e-9,'Harmonic field test failed.');
assert(max(abs(p(:)))<1e-11,'Harmonic stream function is not zero.');

% Manufactured zero-boundary stream function with an affine background.
pTrue = 0.01*sin(pi*x/((N-1)*dx)).*sin(pi*(-y)/((M-1)*dy));
[Jp,p] = mrci_projected_current_density1_2D(J0,B+mu0*pTrue,Mask,dx,dy);
assert(max(abs(p(:)-pTrue(:)))<1e-11,'Stream-function test failed.');
px = (pTrue(2:end-1,3:end)-pTrue(2:end-1,1:end-2))/(2*dx);
py = (pTrue(1:end-2,2:end-1)-pTrue(3:end,2:end-1))/(2*dy);
ex = Jp(2:end-1,2:end-1,1)-0.4-py;
ey = Jp(2:end-1,2:end-1,2)+px;
assert(max(abs([ex(:);ey(:)]))<1e-9,'Projected current sign or magnitude test failed.');
fprintf('Projected current density analytical tests passed.\n');
