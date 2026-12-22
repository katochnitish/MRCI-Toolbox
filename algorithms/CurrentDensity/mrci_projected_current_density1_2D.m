function [Jp,psi,info] = mrci_projected_current_density1_2D(J0,Bz,Mask,dx,dy)
%MRCI_PROJECTED_CURRENT_DENSITY1_2D Sparse single-slice Type 1 projection.
%
% MRCI Toolbox 2.0 (development)
% Original implementation: Saurav Z. K. Sajib, PhD (2017-01-20)
% Original function: mrci_projected_current_density1.m
% Revised by: Nitish Katoch, PhD
% Revision date: 2026-12-22 (YYYY-MM-DD)
%
% Changes from the 2017 implementation:
%   1. Replaces the dense Poisson solver with a sparse five-point
%      finite-difference harmonic-extension solver.
%   2. Uses psi = (Bz - H)/mu0, avoiding explicit second derivatives
%      of the measured Bz in the single-slice 2-D formulation.
%   3. Removes the Image Processing Toolbox dependency for the mask
%      boundary and Poisson solve.
%   4. Supports rectangular image grids and independent dx and dy
%      in metres rather than assuming a square isotropic grid.
%   5. Reuses one sparse Cholesky factorization for multiple injections.
%   6. Uses mask-aware central and one-sided spatial derivatives,
%      with explicit x-right and y-up coordinate conventions.
%   7. Validates inputs and provides the stream function, harmonic
%      field and numerical diagnostics as optional outputs.
%
% Limitations: through-plane derivatives are neglected; no denoising
% is applied. This is not a full 3-D current-density reconstruction.
% The original function and its attribution are retained in the toolbox.
% [Jp,psi,info] = mrci_projected_current_density1_2D(J0,Bz,Mask,dx,dy)
% J0: M-by-N-by-3-by-E reference current density (A/m^2).
% Bz: M-by-N-by-E measured magnetic flux density (tesla).
% Mask: M-by-N binary conducting domain, dx/dy: pixel spacings (m).
% Jp: same size as J0; psi: M-by-N-by-E stream function (A/m).
% Axes: x positive right, y positive up (opposite to image row index).
%
% In the 2-D approximation, laplacian(psi) = laplacian(Bz)/mu0,
% with psi=0 on the pixel boundary. Equivalently, solve for the harmonic
% extension H of the boundary field and set psi=(Bz-H)/mu0.
% Jp = J0 + [dpsi/dy, -dpsi/dx, 0].
%
% This version avoids a dense Poisson matrix, exterior Bz values, and
% Image Processing Toolbox calls. It does not recover through-plane
% derivatives or include denoising. Staircase boundaries and derivatives
% may produce local errors; inspect the interior separately.
%
% References: Kwon et al., Phys. Med. Biol. 59 (2014), 2955-2974,
% doi:10.1088/0031-9155/59/12/2955, section 2.3.
% Sajib et al., IEEE TBME (2017), doi:10.1109/TBME.2017.2732502.
% Independent sparse 2-D implementation of the Type 1 formulation.

validateattributes(Mask,{'logical','numeric'},{'2d','nonempty','real','finite'});
assert(all(Mask(:)==0 | Mask(:)==1),'Mask must be binary.');
Mask = logical(Mask);
validateattributes(dx,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(dy,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(J0,{'numeric'},{'real','finite'});
validateattributes(Bz,{'numeric'},{'real'});
[M,N] = size(Mask);
E = size(Bz,3);
assert(ndims(Bz)<=3 && size(Bz,1)==M && size(Bz,2)==N, ...
    'Bz must be M-by-N-by-E.');
assert(ndims(J0)<=4 && size(J0,1)==M && size(J0,2)==N && ...
    size(J0,3)==3 && size(J0,4)==E,'J0 must be M-by-N-by-3-by-E.');
mu0 = 4*pi*1e-7;

% Only pixels with four in-domain neighbours are interior unknowns.
interior = Mask & conv2(double(Mask),[0 1 0;1 0 1;0 1 0],'same')==4;
boundary = Mask & ~interior;
unknown = find(interior);
K = numel(unknown);
assert(K>0,'Mask has no four-neighbour interior pixels.');
id = zeros(M,N);
id(unknown) = 1:K;
% MATLAB column-major offsets for left, right, up, down neighbours.
nbr = [unknown-M,unknown+M,unknown-1,unknown+1];
w = [1/dx^2,1/dx^2,1/dy^2,1/dy^2];

% Negative discrete Laplacian, Dirichlet boundary.
A = spdiags(repmat(sum(w),K,1),0,K,K);
for d = 1:4
    q = id(nbr(:,d));
    row = find(q>0);
    A = A+sparse(row,q(row),-w(d)*ones(numel(row),1),K,K);
end
[R,flag] = chol(A);
assert(flag==0,'Harmonic-extension system is not positive definite.');

Jp = zeros(M,N,3,E);
psi = zeros(M,N,E);
info.harmonicBz_T = zeros(M,N,E);
info.interiorMask = interior;
info.boundaryMask = boundary;
info.maxHarmonicResidual_T_per_m2 = zeros(1,E);
info.rmsCorrection_A_per_m2 = zeros(1,E);
for e = 1:E
    B = double(Bz(:,:,e));
    assert(all(isfinite(B(Mask))),'Nonfinite Bz inside conducting mask.');
    % Solve for the harmonic extension of measured boundary values.
    H = zeros(M,N);
    H(boundary) = B(boundary);
    rhs = zeros(K,1);
    for d = 1:4
        n = nbr(:,d);
        isBoundary = id(n)==0;
        rhs(isBoundary) = rhs(isBoundary)+w(d)*H(n(isBoundary));
    end
    H(unknown) = R\(R'\rhs);
    info.harmonicBz_T(:,:,e) = H;
    info.maxHarmonicResidual_T_per_m2(e) = max(abs(A*H(unknown)-rhs));
    p = zeros(M,N);
    p(interior) = (B(interior)-H(interior))/mu0;
    psi(:,:,e) = p;

    % Central differences when both neighbours are inside the mask.
    % Use one-sided differences at the domain edge rather than sampling
    % arbitrary exterior data. Physical y is opposite to image row.
    [px,py] = maskedGradient(p,Mask,dx,dy);
    jx = double(J0(:,:,1,e)); jy = double(J0(:,:,2,e));
    jz = double(J0(:,:,3,e));
    Jp(:,:,1,e) = (jx+py).*Mask;
    Jp(:,:,2,e) = (jy-px).*Mask;
    Jp(:,:,3,e) = jz.*Mask;
    info.rmsCorrection_A_per_m2(e) = sqrt(mean(px(interior).^2+py(interior).^2));
end
end

function [px,py] = maskedGradient(p,mask,dx,dy)
[M,N] = size(mask);
left = [false(M,1),mask(:,1:end-1)] & mask;
right = [mask(:,2:end),false(M,1)] & mask;
up = [false(1,N);mask(1:end-1,:)] & mask;
down = [mask(2:end,:);false(1,N)] & mask;
pl = [zeros(M,1),p(:,1:end-1)];
pr = [p(:,2:end),zeros(M,1)];
pu = [zeros(1,N);p(1:end-1,:)];
pd = [p(2:end,:);zeros(1,N)];
px = zeros(M,N); py = zeros(M,N);
both = left & right; px(both) = (pr(both)-pl(both))/(2*dx);
only = right & ~left; px(only) = (pr(only)-p(only))/dx;
only = left & ~right; px(only) = (p(only)-pl(only))/dx;
both = up & down; py(both) = (pu(both)-pd(both))/(2*dy);
only = up & ~down; py(only) = (pu(only)-p(only))/dy;
only = down & ~up; py(only) = (p(only)-pd(only))/dy;
end
