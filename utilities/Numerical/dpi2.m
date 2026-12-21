function  val =dpi2(id,index,xx,yy)
% This code is the part of the MRCI Toolbox used to calulate the gradient 
% Rceived from Prof. O. I. Kwon
% Date unknown 
if(index==1)
    if(id==1)
        val=-(1-yy);
    elseif(id==2)
        val=-(1.d0-xx);
    end
elseif(index == 2)
    if(id == 1)
        val=(1.d0-yy);
    elseif(id==2)
        val=-xx;
    end
elseif(index == 3)
    if(id == 1)
        val=yy;
    elseif(id==2)
        val=xx;
    end
elseif(index == 4)
    if(id == 1)
        val=-yy;
    elseif(id==2)
        val=(1.d0-xx);
    end
end

















