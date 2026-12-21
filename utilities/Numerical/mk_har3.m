function har3=mk_har3(rho,xsize,zsize,ith1,ith2)
% This code is the part of the MRCI Toolbox used to calulate the 3D Laplacian 
% Rceived from Prof. O. I. Kwon
% Date unknown 
si=size(rho);
har3=zeros(si(1),si(2),si(3));
[gft]=mk_grad_ft3(rho,xsize,zsize,ith1,ith2);

rho1=squeeze(gft(1,:,:,:));
[gftx]=mk_grad_ft3(rho1,xsize,zsize,ith1,ith2);

rho1=squeeze(gft(2,:,:,:));
[gfty]=mk_grad_ft3(rho1,xsize,zsize,ith1,ith2);

rho1=squeeze(gft(3,:,:,:));
[gftz]=mk_grad_ft3(rho1,xsize,zsize,ith1,ith2);

har3(:,:,ith1+2)=gftx(1,:,:,ith1+2)+gfty(2,:,:,ith1+2)+gftz(3,:,:,ith1+2);


