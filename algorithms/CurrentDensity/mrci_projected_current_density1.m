function Jp = mrci_projected_current_density1(J0,Bz,recon_parameters)
% This function is the part of magnetic resonance conductivity imaging (mrci)
% toolbox calulating the projected current density (type-1) in MREIT. 
% For details of the algorithm please see the below reference,
% Park C. et al. Phys. Med. Biol., 52, 2007.  
% Writen by Saurav Z. K. Sajib, PhD. 
% Last date of modify [yyyy-mm-dd]: 2017-01-20.
% Copyright (C) to Impedance Imaging Research Center (IIRC).
% If you use this function please cite the below article:
% Sajib S. Z. K. et al, "Software Toolbox for Low-frequency Conductivity
% and Current Density Imaging using MRI," article submitted to IEEE Trans. Biomed. Eng.
% For any suggestion feel free to contact at iirc.mrci@gmail.com.
% Inputs of the function is,
% J0[M¡¿N¡¿3]: calculated current density from a homogeneous domain where,
% J0x = J0(:,:,1), J0y = J0(:,:,2), and J0z = J0(:,:,3).
% Bz[M¡¿N]: measured Bz data.
% recon_parameters.VoxelSize[1¡¿3]: voxel size in millimeter.
% recon_parameters.Mask[M¡¿N]: region of interest (optional).
% Output of the function,
% Jp[M¡¿N¡¿3]: computed projected current density where,
% Jpx = Jp(:,:,1), Jpy = Jp(:,:,2), and Jpz = Jp(:,:,3).

%%%%%%%%%%%%%%%%%%%%%%%%%%% Checking the inputs %%%%%%%%%%%%%%%%%%%%%%%%%%%
if isempty(recon_parameters.Mask)
    Mask = double(J0(:,:,1)~=0);
else 
    Mask = recon_parameters.Mask;
end
VoxelSize = recon_parameters.VoxelSize;
imSize    = size(Bz,1);
FOV       = VoxelSize(1)*imSize;

J0x = squeeze(J0(:,:,1));
J0y = squeeze(J0(:,:,2));
J0z = squeeze(J0(:,:,3));

lap_bz = mk_laplacian2D(Bz,FOV,imSize); %Laplcian of Bz
mu0 = 4*pi*1e-7;
lap_bz = (1/mu0)*lap_bz;

%Poisson equation 
beta = mrci_poisson_solver2D(lap_bz,VoxelSize,0,Mask);
[beta_x,beta_y] = mk_gradient2D(beta,FOV,imSize);
%%%%%%%%%%%%%%%%%%%%%%%% Projected current density %%%%%%%%%%%%%%%%%%%%%%%%
Jp(:,:,1) = Mask.*J0x+beta_y;
Jp(:,:,2) = Mask.*J0y-beta_x;
Jp(:,:,3) = Mask.*J0z;
end

function har2 = mk_laplacian2D(data,FOV,imSize)
grad_data = mk_grad_ft(data,imSize,FOV);
data_x = squeeze(grad_data(2,:,:));
data_y = -1*squeeze(grad_data(1,:,:));
clear grad_data;
grad_data_x = mk_grad_ft(data_x,imSize,FOV);
data_xx = squeeze(grad_data_x(2,:,:));
clear grad_data_x;
grad_data_y = mk_grad_ft(data_y,imSize,FOV);
data_yy = -1*squeeze(grad_data_y(1,:,:));
clear grad_data_y;
har2 = data_xx+data_yy;
end

function [data_x,data_y] = mk_gradient2D(data,FOV,imSize)
grad_data = mk_grad_ft(data,imSize,FOV);
data_x = squeeze(grad_data(2,:,:));
data_y = -1*squeeze(grad_data(1,:,:));
clear grad_data;
end