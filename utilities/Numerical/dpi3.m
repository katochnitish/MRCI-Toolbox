function  val =dpi3(id,index,xx,yy,zz)
% This code is the part of the MRCI Toolbox used to calulate the gradient 
% Rceived from Prof. O. I. Kwon
% Date unknown 
if(index==1)
    if(id==1)
        val=-(1-yy)*(1-zz);
    elseif(id==2)
        val=-(1.d0-xx)*(1-zz);
    elseif(id==3)
        val=-(1.d0-xx)*(1-yy);
    end
elseif(index == 2)
    if(id == 1)
        val=(1.d0-yy)*(1-zz);
    elseif(id==2)
        val=-xx*(1-zz);
    elseif(id==3)
        val=-xx*(1-yy);
    end
elseif(index == 3)
    if(id == 1)
        val=yy*(1.d0-zz);
    elseif(id==2)
        val=xx*(1.d0-zz);
    elseif(id==3)
        val=-xx*yy;
    end
elseif(index == 4)
    if(id == 1)
        val=-yy*(1.d0-zz);
    elseif(id==2)
        val=(1.d0-xx)*(1.d0-zz);
    elseif(id==3)
        val=-(1.d0-xx)*yy;
    end
elseif(index == 5)
    if(id == 1)
        val=-(1.d0-yy)*zz;
    elseif(id==2)
        val=-(1.d0-xx)*zz;
    elseif(id==3)
        val=(1.d0-xx)*(1.d0-yy);
    end
elseif(index == 6)
    if(id == 1)
        val=(1.d0-yy)*zz;
    elseif(id==2)
        val=-xx*zz;
    elseif(id==3)
        val=xx*(1.d0-yy);
    end
elseif(index == 7)
    if(id == 1)
        val=yy*zz;
    elseif(id==2)
        val=xx*zz;
    elseif(id==3)
        val=xx*yy;
    end
elseif(index == 8)
    if(id == 1)
        val=-yy*zz;
    elseif(id==2)
        val=(1.d0-xx)*zz;
    elseif(id==3)
        val=(1.d0-xx)*yy;
    end
end

















