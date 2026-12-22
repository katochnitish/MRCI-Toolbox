%% Analytical test: homogeneous rectangle with full-edge contacts.
% Run from the examples folder after adding the toolbox paths.
clearvars;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(here),'utilities','Numerical'));

M = 20; N = 30;
dx = 0.002; dy = 0.003;
height = 0.14; I = 0.01; sigma0 = 1;
Mask = true(M,N);
[J0,U,info] = mrci_forward_solver2D(Mask,dx,dy,height,I,sigma0, ...
    [M*dy N*dx],[1 1]);
JxExact = I/(height*M*dy);
JyExact = -I/(height*N*dx);
a = J0(:,:,1,1)-JxExact; b = J0(:,:,2,1);
c = J0(:,:,1,2); d = J0(:,:,2,2)-JyExact;
assert(max(abs([a(:);b(:);c(:);d(:)])) < 1e-9, ...
    'Uniform current density test failed.');
assert(max(info.relativeResidual)<1e-9,'Current conservation test failed.');
assert(max(abs(info.injectedCurrent_A-I))<1e-12);
assert(max(abs(info.extractedCurrent_A-I))<1e-12);
[Jrev,~,~] = mrci_forward_solver2D(Mask,dx,dy,height,I,sigma0, ...
    [M*dy N*dx],[-1 -1]);
assert(max(abs(Jrev(:)+J0(:))) < 1e-9,'Polarity reversal test failed.');
fprintf('Forward solver analytical tests passed.\n');
