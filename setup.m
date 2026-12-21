%% MRCI Toolbox Initialization
% Magnetic Resonance Conductivity Imaging Toolbox
% Version: 1.0.0
% Original development: Impedance Imaging Research Center (IIRC)

rootDir = fileparts(mfilename('fullpath'));

% Configure MATLAB search paths
addpath(genpath(fullfile(rootDir, 'algorithms')));
addpath(genpath(fullfile(rootDir, 'utilities')));
addpath(genpath(fullfile(rootDir, 'third_party')));
addpath(fullfile(rootDir, 'examples'));

% Display toolbox information
fprintf('\n');
fprintf('========================================\n');
fprintf('         MRCI Toolbox v1.0.0\n');
fprintf('========================================\n');
fprintf('Toolbox initialized successfully.\n');
fprintf('Location: %s\n', rootDir);
fprintf('========================================\n');
