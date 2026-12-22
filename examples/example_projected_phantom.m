%% MRCI Toolbox: Type 1 projected current density (single slice)
% Requires the preparation and forward-model example scripts.
run(fullfile(fileparts(mfilename('fullpath')),'example_forward_phantom.m'));

%% Estimate Jp from measured Bz (tesla) and reference J0
[Jp,psi,projectionInfo] = mrci_projected_current_density1_2D( ...
    J0,Bz_T,Mask,dx,dy);

%% Compare current-density magnitudes
J0mag = sqrt(J0(:,:,1,:).^2+J0(:,:,2,:).^2);
Jpmag = sqrt(Jp(:,:,1,:).^2+Jp(:,:,2,:).^2);
delta = Jp-J0;
deltaMag = sqrt(delta(:,:,1,:).^2+delta(:,:,2,:).^2);

% Use common 99th percentile display limits for J0 and Jp, across
% both injections. This limits the effect of boundary outliers.
v = sort([J0mag(repmat(Mask,1,1,1,2));Jpmag(repmat(Mask,1,1,1,2))]);
limit = max(v(ceil(0.99*numel(v))),eps);
v = sort(deltaMag(repmat(Mask,1,1,1,2)));
deltaLimit = max(v(ceil(0.99*numel(v))),eps);

figure('Name','Projected current density','Color','w');
names = {'Horizontal','Vertical'};
for e = 1:2
    maps = {J0mag(:,:,1,e),Jpmag(:,:,1,e),deltaMag(:,:,1,e)};
    labels = {'Reference J_0','Projected J^P','Correction |J^P-J_0|'};
    for k = 1:3
        ax = subplot(2,3,(e-1)*3+k);
        h = imagesc(ax,maps{k});
        set(h,'AlphaData',Mask);
        if k==3, set(ax,'CLim',[0 deltaLimit]);
        else, set(ax,'CLim',[0 limit]); end
        axis(ax,'image'); axis(ax,'off');
        colormap(ax,parula(256));
        cb = colorbar(ax); ylabel(cb,'A/m^2');
        title(ax,[names{e} ': ' labels{k}]);
    end
end

%% Inspect the signed current density components
figure('Name','Projected current density components','Color','w');
a = Jp(:,:,1:2,:);
valid = repmat(Mask,1,1,2,2);
v = sort(abs(a(valid)));
signedLimit = max(v(ceil(0.99*numel(v))),eps);
for e = 1:2
    for k = 1:2
        ax = subplot(2,2,(e-1)*2+k);
        h = imagesc(ax,Jp(:,:,k,e));
        set(h,'AlphaData',Mask);
        set(ax,'CLim',[-signedLimit signedLimit]);
        axis(ax,'image'); axis(ax,'off');
        colormap(ax,jet(256));
        cb = colorbar(ax); ylabel(cb,'A/m^2');
        if k==1, component = 'J_x^P'; else, component = 'J_y^P'; end
        title(ax,[names{e} ': ' component]);
    end
end

%% Numerical summary (use interior pixels only)
roi = projectionInfo.interiorMask;
fprintf('\nType 1 projected current density (2-D approximation)\n');
for e = 1:2
    a = J0mag(:,:,1,e); b = Jpmag(:,:,1,e);
    fprintf('%s: mean J0 %.4f A/m^2, mean Jp %.4f A/m^2\n', ...
        names{e},mean(a(roi)),mean(b(roi)));
    fprintf('  RMS correction %.4f A/m^2; harmonic solve residual %.3e T/m^2\n', ...
        projectionInfo.rmsCorrection_A_per_m2(e), ...
        projectionInfo.maxHarmonicResidual_T_per_m2(e));
end

% Inputs for the original noniterative harmonic Bz conductivity routine:
J = Jp(:,:,1:2,:);
% J is M-by-N-by-2-by-2. Conductivity reconstruction is a separate step.
