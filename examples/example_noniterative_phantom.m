%% MRCI Toolbox: Noniterative phantom example (Part 1)
% Prepare measured MR and Bz and inspect the threshold-based mask.
% Base MATLAB only. Conductivity reconstruction is not performed yet.

clearvars;
close all;
clc;

%% 1. Set toolbox paths
rootDir = fileparts(mfilename('fullpath'));
while ~isfolder(fullfile(rootDir,'algorithms')) || ...
      ~isfolder(fullfile(rootDir,'utilities'))
    parentDir = fileparts(rootDir);
    if isempty(parentDir) || strcmp(parentDir,rootDir)
        error('Save this script inside the MRCI-Toolbox repository.');
    end
    rootDir = parentDir;
end

addpath(genpath(fullfile(rootDir,'algorithms')));
addpath(genpath(fullfile(rootDir,'utilities')));
if isfolder(fullfile(rootDir,'third_party'))
    addpath(genpath(fullfile(rootDir,'third_party')));
end

%% 2. Dataset and reconstruction parameters
dataDir = fullfile(rootDir,'datasets','DTMREIT_phantom_001');

% Acquisition and physical geometry from Kwon et al. (2014),
% Phys. Med. Biol. 59, 2955-2974, doi:10.1088/0031-9155/59/12/2955.
% FOV also reported for phantom_001 in Sajib et al. (2017),
% IEEE TBME, doi:10.1109/TBME.2017.2732502.
FOV_mm    = [260 260]; % [x y], mm
I_mA      = 10;        % Current magnitude per injection, mA
sigma0    = 1.0;       % Published saline conductivity, S/m
mu0       = 4*pi*1e-7; % Magnetic permeability, H/m
threshold = 0.10;     % Fraction of maximum MR magnitude

FOV = FOV_mm * 1e-3;  % m
I   = I_mA * 1e-3;    % A

phantomDiameter = 200e-3; % Physical cylinder diameter, m
phantomHeight   = 140e-3; % Physical cylinder height, m
sliceThickness  = 5e-3;   % Acquired MRI slice thickness, m
sigmaGel        = 2.0;    % Published gel conductivity, S/m


%% 3. Load the measured data
mrFile = fullfile(dataDir,'MR.mat');
bzFile = fullfile(dataDir,'Bz.mat');

assert(isfile(mrFile),'MR.mat not found: %s',mrFile);
assert(isfile(bzFile),'Bz.mat not found: %s',bzFile);

mrData = load(mrFile,'MR');
bzData = load(bzFile,'Bz');
assert(isfield(mrData,'MR'),'Variable MR not found.');
assert(isfield(bzData,'Bz'),'Variable Bz not found.');

MR = mrData.MR;
Bz = bzData.Bz;

fprintf('MR dimensions: %s\n',mat2str(size(MR)));
fprintf('Bz dimensions: %s\n',mat2str(size(Bz)));

[M,N] = size(MR);
assert(ismatrix(MR) && isequal(size(Bz),[M N 2]), ...
    'Expected MR[M,N] and Bz[M,N,2].');
assert(isreal(Bz),'Bz must be real.');

% In-plane pixel spacing in metres: x = columns, y = rows.
dx = FOV(1)/N;
dy = FOV(2)/M;

%% 4. Prepare magnetic flux density
% The original Bz data are already in tesla.
Bz_T = double(Bz);
Bz_nT = Bz_T * 1e9; % nT for visualization only.

% Confirmed injection order.
Bz_horizontal = Bz_T(:,:,1);
Bz_vertical   = Bz_T(:,:,2);

%% 5. Generate mask from MR magnitude
mr = abs(double(MR));
assert(all(isfinite(mr(:))) && max(mr(:))>0, ...
    'MR must be finite and contain positive signal.');
assert(isscalar(threshold) && isfinite(threshold) && ...
    threshold>=0 && threshold<1,'Invalid mask threshold.');

MRnorm = mr/max(mr(:));
Mask = MRnorm > threshold;

assert(any(Mask(:)),'Mask is empty. Reduce the threshold.');

% Check Bz inside the reconstruction domain.
validBz = isfinite(Bz_horizontal) & isfinite(Bz_vertical);
assert(all(validBz(Mask)), ...
    'Nonfinite Bz inside mask. Review the measured data and mask.');

%% 6. Display MR and threshold-based mask
figure('Name','Phantom mask','Color','w');

ax = subplot(1,3,1);
imagesc(ax,MRnorm,[0 1]);
axis(ax,'image'); axis(ax,'off');
colormap(ax,gray(256));
title(ax,'MR magnitude');

ax = subplot(1,3,2);
imagesc(ax,Mask,[0 1]);
axis(ax,'image'); axis(ax,'off');
colormap(ax,gray(256));
title(ax,'Phantom mask');

ax = subplot(1,3,3);
imagesc(ax,MRnorm,[0 1]);
axis(ax,'image'); axis(ax,'off');
colormap(ax,gray(256));
hold(ax,'on');
contour(ax,double(Mask),[0.5 0.5],'g','LineWidth',1.5);
hold(ax,'off');
title(ax,'Mask overlay');

%% 7. Display measured Bz maps in nT
% Both maps use the same symmetric colour limits.
finiteValues = Bz_nT(isfinite(Bz_nT));
clim = max(abs(finiteValues));
if clim == 0
    clim = 1;
end

figure('Name','Measured magnetic flux density','Color','w');
injectionNames = {'Horizontal injection','Vertical injection'};

for e = 1:2
    ax = subplot(1,2,e);
    b = Bz_nT(:,:,e);
    h = imagesc(ax,b);
    set(ax,'CLim',[-clim clim]);
    set(h,'AlphaData',isfinite(b));
    axis(ax,'image'); axis(ax,'off');
    colormap(ax,jet(256));
    cb = colorbar(ax);
    ylabel(cb,'B_z (nT)');
    title(ax,injectionNames{e});
end

%% 8. Summary
fprintf('\nPhantom parameters\n');
fprintf('FOV: %.1f x %.1f mm\n',FOV_mm);
fprintf('Pixel spacing: %.5f x %.5f mm\n',dx*1e3,dy*1e3);
fprintf('Injection current: %.1f mA\n',I_mA);
fprintf('Phantom diameter: %.1f mm\n',phantomDiameter*1e3);
fprintf('Phantom height: %.1f mm\n',phantomHeight*1e3);
fprintf('MRI slice thickness: %.1f mm\n',sliceThickness*1e3);
fprintf('Reference conductivity: %.2f S/m\n',sigma0);
fprintf('MR threshold: %.2f\n',threshold);
fprintf('Bz range: %.3f to %.3f nT\n',min(finiteValues),max(finiteValues));
fprintf('Mask: %d pixels (%.1f%% of FOV)\n', ...
    nnz(Mask),100*nnz(Mask)/numel(Mask));

% Keep the original MR and Bz, Mask (logical), Bz_T (tesla),
% dx, dy, I, sigma0 and mu0 in the workspace.
% Next: define electrode locations and polarities and calculate
% reference current densities J0 using a 2-D forward model.
% The 2-D model will approximate the through-plane current distribution
% using the physical phantom height, subject to electrode contact geometry.

fprintf('Inputs prepared. Review the mask before reconstruction.\n');
