function [J0,U,info] = mrci_forward_solver2D(Mask,dx,dy,height,I,sigma0,electrodeWidth,polarity)
%MRCI_FORWARD_SOLVER2D Homogeneous 2-D current-driven forward problem.
%   [J0,U,info] = mrci_forward_solver2D(Mask,dx,dy,height,I,sigma0,width,polarity)
%   Mask: M-by-N binary conducting domain.
%   dx,dy,height,width: metres; width scalar or [horizontal vertical].
%   I: positive injected current magnitude (A), sigma0: positive S/m.
%   polarity: [1 1] defaults to left->right and top->bottom (image rows).
%   Use -1 to reverse an injection. Positive x is right, positive y is up.
%   J0: M-by-N-by-3-by-2 (A/m^2), with zero out-of-plane component.
%   U: M-by-N-by-2 (V), zero outside mask; voltage gauge is mean zero in mask.
%   info: electrode pixel masks, effective widths and conservation diagnostics.
%
%   Cell-centred finite volume, insulating walls and prescribed uniform
%   normal current on selected outer pixel faces. Contacts are approximated
%   using centred strips of outermost faces, not equipotential electrodes.
%   The conducting domain is extruded uniformly over height. Real 3-D
%   electrode geometry and out-of-plane current are not modelled.
%
%   Reference: Kwon et al., Phys. Med. Biol. 59 (2014) 2955-2974,
%   doi:10.1088/0031-9155/59/12/2955, section 2.3.
%   This finite-volume implementation is a new 2-D approximation.

if nargin < 8 || isempty(polarity)
    polarity = [1 1];
end
validateattributes(Mask,{'logical','numeric'},{'2d','nonempty','real','finite'});
assert(all(Mask(:)==0 | Mask(:)==1),'Mask must be binary.');
Mask = logical(Mask);
validateattributes(dx,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(dy,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(height,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(I,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(sigma0,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(electrodeWidth,{'numeric'},{'vector','real','finite','positive'});
if isscalar(electrodeWidth)
    electrodeWidth = [electrodeWidth electrodeWidth];
end
assert(numel(electrodeWidth)==2,'Width must be scalar or [horizontal vertical].');
assert(numel(polarity)==2 && all(abs(polarity(:))==1), ...
    'Polarity must contain two values, each +1 or -1.');

[M,N] = size(Mask);
active = find(Mask);
K = numel(active);
assert(K>=2,'Mask must have at least two conducting cells.');
id = zeros(M,N);
id(active) = 1:K;

% Internal face conductance (S), including physical phantom height.
Gx = sigma0*height*dy/dx;
Gy = sigma0*height*dx/dy;
[rx,cx] = find(Mask(:,1:end-1) & Mask(:,2:end));
[ry,cy] = find(Mask(1:end-1,:) & Mask(2:end,:));
lx = sub2ind([M N],rx,cx);
hx = sub2ind([M N],rx,cx+1);
ty = sub2ind([M N],ry,cy);
by = sub2ind([M N],ry+1,cy);
a = [id(lx);id(ty)];
b = [id(hx);id(by)];
g = [repmat(Gx,numel(lx),1);repmat(Gy,numel(ty),1)];
A = sparse([a;b;a;b],[a;b;b;a],[g;g;-g;-g],K,K);

% Structural connectivity check (4-connected conducting cells).
[~,~,blocks,~] = dmperm(spones(A)+speye(K));
assert(numel(blocks)==2,'Mask must be one 4-connected conducting domain.');

% Ground one cell to remove the Neumann nullspace.
keep = 2:K;
[R,flag] = chol(A(keep,keep));
assert(flag==0,'Mask is disconnected or the conductance matrix is singular.');

% Electrode selection: outermost faces of central rows and columns.
[rr,cc] = find(Mask);
r0 = (min(rr)+max(rr))/2;
c0 = (min(cc)+max(cc))/2;
rows = find(any(Mask,2) & abs(((1:M)'-r0)*dy)<=electrodeWidth(1)/2);
cols = find(any(Mask,1) & abs(((1:N)-c0)*dx)<=electrodeWidth(2)/2);
assert(~isempty(rows) && ~isempty(cols),'Electrode width is too small for this grid.');

left = zeros(numel(rows),1); right = left;
for k = 1:numel(rows)
    r = rows(k);
    left(k) = sub2ind([M N],r,find(Mask(r,:),1,'first'));
    right(k) = sub2ind([M N],r,find(Mask(r,:),1,'last'));
end
top = zeros(numel(cols),1); bottom = top;
for k = 1:numel(cols)
    c = cols(k);
    top(k) = sub2ind([M N],find(Mask(:,c),1,'first'),c);
    bottom(k) = sub2ind([M N],find(Mask(:,c),1,'last'),c);
end
assert(isempty(intersect(left,right)) && isempty(intersect(top,bottom)), ...
    'Opposing electrodes overlap. Review the domain and contact widths.');

J0 = zeros(M,N,3,2);
U = zeros(M,N,2);
info.electrodeMasks = false(M,N,4);
for k = 1:4
    contacts = {left,right,top,bottom};
    m = false(M,N); m(contacts{k}) = true;
    info.electrodeMasks(:,:,k) = m;
end
info.electrodeNames = {'Left','Right','Top','Bottom'};
info.effectiveWidth_m = [numel(left)*dy,numel(right)*dy, ...
                         numel(top)*dx,numel(bottom)*dx];
info.injectedCurrent_A = zeros(1,2);
info.extractedCurrent_A = zeros(1,2);
info.maxCellResidual_A = zeros(1,2);
info.relativeResidual = zeros(1,2);
info.faceCurrentX_A = zeros(M,N+1,2);
info.faceCurrentDown_A = zeros(M+1,N,2);

for e = 1:2
    % Positive RHS = current entering a conductor cell.
    if e==1
        src = left; sink = right;
    else
        src = top; sink = bottom;
    end
    if polarity(e)==-1
        tmp = src; src = sink; sink = tmp;
    end
    rhs = accumarray([id(src);id(sink)], ...
        [repmat(I/numel(src),numel(src),1); ...
         repmat(-I/numel(sink),numel(sink),1)],[K 1]);

    u = zeros(K,1);
    u(keep) = R\(R'\rhs(keep));
    u = u-mean(u);
    Ue = zeros(M,N);
    Ue(active) = u;
    U(:,:,e) = Ue;

    % Flux across faces in A: x positive to the right, row flux positive
    % downwards. All non-electrode exterior faces have zero flux.
    fx = zeros(M,N+1);
    fd = zeros(M+1,N);
    fx(sub2ind(size(fx),rx,cx+1)) = Gx*(Ue(lx)-Ue(hx));
    fd(sub2ind(size(fd),ry+1,cy)) = Gy*(Ue(ty)-Ue(by));
    if e==1
        [r,c] = ind2sub([M N],left);
        fx(sub2ind(size(fx),r,c)) = polarity(e)*I/numel(left);
        [r,c] = ind2sub([M N],right);
        fx(sub2ind(size(fx),r,c+1)) = polarity(e)*I/numel(right);
    else
        [r,c] = ind2sub([M N],top);
        fd(sub2ind(size(fd),r,c)) = polarity(e)*I/numel(top);
        [r,c] = ind2sub([M N],bottom);
        fd(sub2ind(size(fd),r+1,c)) = polarity(e)*I/numel(bottom);
    end

    % Interpolate face fluxes to cell centres; convert to A/m^2.
    jx = (fx(:,1:N)+fx(:,2:N+1))/(2*height*dy);
    jy = -(fd(1:M,:)+fd(2:M+1,:))/(2*height*dx);
    J0(:,:,1,e) = jx.*Mask;
    J0(:,:,2,e) = jy.*Mask;

    % Outward flux sum per cell must be close to zero.
    divergence = diff(fx,1,2)+diff(fd,1,1);
    info.maxCellResidual_A(e) = max(abs(divergence(Mask)));
    info.relativeResidual(e) = info.maxCellResidual_A(e)/I;
    info.injectedCurrent_A(e) = sum(rhs(rhs>0));
    info.extractedCurrent_A(e) = -sum(rhs(rhs<0));
    info.faceCurrentX_A(:,:,e) = fx;
    info.faceCurrentDown_A(:,:,e) = fd;
end
end
