%% MRCI Toolbox: Phantom forward model
% Run the existing preparation example first (loads data and creates Mask).
% Then estimate J0 for both current injections independently of COMSOL.
run(fullfile(fileparts(mfilename('fullpath')),'example_noniterative_phantom.m'));

%% Electrode geometry (provisional until measured contact sizes are known)
electrodeWidth_mm = [50 50]; % approximate widths accepted from phantom overlay
polarity = [1 1];            % assumed left->right, top->bottom

[J0,U0,forwardInfo] = mrci_forward_solver2D(Mask,dx,dy, ...
    phantomHeight,I,sigma0,electrodeWidth_mm*1e-3,polarity);

fprintf('\nForward-model diagnostics\n');
fprintf('Effective contact widths (L R T B), mm: %.2f %.2f %.2f %.2f\n', ...
    forwardInfo.effectiveWidth_m*1e3);
for e = 1:2
    fprintf('Injection %d: input %.6f mA, output %.6f mA, residual %.3e A\n', ...
        e,forwardInfo.injectedCurrent_A(e)*1e3, ...
        forwardInfo.extractedCurrent_A(e)*1e3,forwardInfo.maxCellResidual_A(e));
end

%% Verify electrode placement visually
figure('Name','Estimated electrode contacts','Color','w');
imagesc(MRnorm,[0 1]); colormap gray; axis image off; hold on;
contour(double(Mask),[0.5 0.5],'w');
colors = {'r','r','c','c'};
for k = 1:4
    [r,c] = find(forwardInfo.electrodeMasks(:,:,k));
    plot(c,r,'.','Color',colors{k},'MarkerSize',12);
    text(mean(c),mean(r),forwardInfo.electrodeNames{k}, ...
        'Color','y','FontWeight','bold','HorizontalAlignment','center');
end
title('Estimated contacts: red horizontal, cyan vertical');
hold off;

%% Inspect reference current density and direction
figure('Name','Reference current density J0','Color','w');
Jmag = sqrt(J0(:,:,1,:).^2+J0(:,:,2,:).^2);
limit = max(Jmag(:));
if limit <= 0, limit = 1; end
step = 4;
[xx,yy] = meshgrid(1:step:size(Mask,2),1:step:size(Mask,1));
idx = sub2ind(size(Mask),yy,xx);
inside = Mask(idx);
for e = 1:2
    ax = subplot(1,2,e);
    h = imagesc(ax,Jmag(:,:,1,e));
    set(ax,'CLim',[0 limit]);
    set(h,'AlphaData',Mask);
    axis(ax,'image'); axis(ax,'off');
    colormap(ax,parula(256));
    cb = colorbar(ax); ylabel(cb,'|J_0| (A/m^2)');
    hold(ax,'on');
    jx = J0(:,:,1,e); jy = J0(:,:,2,e);
    % Image y increases downward, physical y increases upward.
    quiver(ax,xx(inside),yy(inside),jx(idx(inside)),-jy(idx(inside)), ...
        'k','LineWidth',1);
    hold(ax,'off');
    if e==1, title(ax,'Horizontal injection');
    else, title(ax,'Vertical injection'); end
end

% J0(:,:,1:3,e) is compatible with the projected-current-density API.
% Conductivity reconstruction is deliberately deferred until electrode
% locations, polarities and the reference current field are checked.
