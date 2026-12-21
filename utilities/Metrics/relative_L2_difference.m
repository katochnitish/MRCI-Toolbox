function err = relative_L2_difference(Data0,Data1)
% This code is the part of the MRCI Toolbox used to calulate the L2 norm
Mask = double(Data1~=0);
Data0 = Mask.*Data0; Data0 = Data0(:);
Data1 = Mask.*Data1; Data1 = Data1(:);
num = (Data1-Data0).^2; num = sum(nonzeros(num));
den =  Data0.^2;        den = sum(nonzeros(den));
err = sqrt(sum(num/den));
