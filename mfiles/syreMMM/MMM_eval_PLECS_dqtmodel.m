
function MMM_eval_PLECS_dqtmodel(Maps4Q)
    
    resFolder = 'SimMatFiles';
    
    % Enhance map size
    
    Nd_ref = 120+1;
    Nq_ref = 120+1;
    Id_min = min(Maps4Q.Id,[],'all');
    Id_max = max(Maps4Q.Id,[],'all');
    Iq_min = min(Maps4Q.Iq,[],'all');
    Iq_max = max(Maps4Q.Iq,[],'all');
    
    Id_v = linspace(Id_min,Id_max,Nd_ref);
    Iq_v = linspace(Iq_min,Iq_max,Nq_ref);
    th_v = Maps4Q.th_v;
    
    [Id,Iq,th] = ndgrid(Id_v,Iq_v,th_v);
    Fd = interpn(Maps4Q.Id,Maps4Q.Iq,Maps4Q.th,Maps4Q.Fd,Id,Iq,th);
    Fq = interpn(Maps4Q.Id,Maps4Q.Iq,Maps4Q.th,Maps4Q.Fq,Id,Iq,th);
    Tm = interpn(Maps4Q.Id,Maps4Q.Iq,Maps4Q.th,Maps4Q.Tm,Id,Iq,th);
           
    % add last position
    th_v = [th_v 360];
    
    Id(:,:,length(th_v)) = Id(:,:,1);
    Iq(:,:,length(th_v)) = Iq(:,:,1);
    th(:,:,length(th_v)) = th(:,:,1);
    Fd(:,:,length(th_v)) = Fd(:,:,1);
    Fq(:,:,length(th_v)) = Fq(:,:,1);
    Tm(:,:,length(th_v)) = Tm(:,:,1);
    
    
    
    % Compute LUTs for the VBR Model
    ComputeVBR_LUTs(Id_v,Iq_v,th_v,Id,Iq,th,Fd,Fq,Tm,resFolder);
    
    
    % Compute Inverse Flux maps for the RRF model
    ComputeRRF_LUTs(Id,Iq,Fd,Fq,Tm,th_v,resFolder);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%-------------------------------------------------------------------------%
%                           CUSTOM FUNCTIONS                               %
%-------------------------------------------------------------------------%


function ComputeVBR_LUTs(Id_v,Iq_v,th_v,Id,Iq,th,Fd,Fq,Tm,resFolder)

    % Compute Incremental Flux Maps 
    
    [~,dIdd,~]    = gradient(Id);
    [dIqq,~,~]    = gradient(Iq);
    [~,~,dth]     = gradient(th);
    
    [dFdq,dFdd,dFdth] = gradient(Fd);
    [dFqq,dFqd,dFqth] = gradient(Fq);
    
    Ldd = dFdd./dIdd;
    Ldq = dFdq./dIqq;
    Lqq = dFqq./dIqq;
    Lqd = dFqd./dIdd;
    
    
    % Compute flux derivative respect to position
    
    dFd_dth = dFdth./(dth*pi/180);
    dFq_dth = dFqth./(dth*pi/180);
    dFd_dth(:,:,end) = dFd_dth(:,:,1);
    dFq_dth(:,:,end) = dFq_dth(:,:,1);
    


    % save mat file
    [xS,yS,zS] = size(Id);
    fileName = ['VBR_LUTs_' num2str(xS) 'x' num2str(yS) 'x' num2str(zS) '.mat'];
    save([resFolder '/' fileName],'Id_v','Iq_v','th_v','Id_v','Iq_v','th_v','Id','Iq','th','Fd','Fq','Tm','Ldd','Ldq','Lqd','Lqq','dFd_dth','dFq_dth');

end
    

function ComputeRRF_LUTs(Id,Iq,Fd,Fq,Tm,th_v,resFolder)
    
    % ------------------------------------------------------------------------%
    %                   COMPUTE EXTRAPOLATED INVERSE FLUX MAPS                %
    %-------------------------------------------------------------------------%
    
    %------------------------INITIALIZE MATRICIES-----------------------------%
    
    [xS,yS,zS] = size(Id);
    Nd_ref = xS;
    Nq_ref = yS;
    
    
    iD_fu   = zeros([Nd_ref,Nq_ref,zS]);
    iQ_fu   = zeros([Nd_ref,Nq_ref,zS]);
    fD_fu   = zeros([Nd_ref,Nq_ref,zS]);
    fQ_fu   = zeros([Nd_ref,Nq_ref,zS]);
    iT_fu   = zeros([Nd_ref,Nq_ref,zS]);
    th_fu   = zeros([Nd_ref,Nq_ref,zS]);
    fD_min  = zeros([1,zS]);
    fD_max  = zeros([1,zS]);
    fQ_max  = zeros([1,zS]);
    fQ_min  = zeros([1,zS]);
    
    tic
    for z=1:length(th_v)
    
        %--------------EXTRACT 2D MAPS FOR EVERY ROTOR POSITION---------------%
        
        Id_tmp = Id(:,:,z);
        Iq_tmp = Iq(:,:,z);
        Fd_tmp = Fd(:,:,z);
        Fq_tmp = Fq(:,:,z);
        T_tmp  = Tm(:,:,z);
    
        %-----------------------DEFINE FLUX DOMAIN----------------------------%
    
        FdMin = min(Fd_tmp,[],"all");
        FqMin = min(Fq_tmp,[],"all");
        FdMax = max(Fd_tmp,[],"all");
        FqMax = max(Fq_tmp,[],"all");    
        
        fD_vect = linspace(FdMin,FdMax,Nd_ref);
        fQ_vect = linspace(FqMin,FqMax,Nq_ref);
        
        [fD,fQ] = ndgrid(fD_vect,fQ_vect);
    
        %--------------------CREATE INTERPOLATING OBJECTS---------------------%
    
        index = 1:1:numel(Id_tmp);
        
        % Create Vectors for scattered Interpolant
        IdVect = Id_tmp(index)';
        IqVect = Iq_tmp(index)';
        FdVect = Fd_tmp(index)';
        FqVect = Fq_tmp(index)';
        TVect  = T_tmp(index)' ;
    
        % Interpolating functions
        
        intD = scatteredInterpolant(FdVect,FqVect,IdVect,'natural','linear');
        intQ = scatteredInterpolant(FdVect,FqVect,IqVect,'natural','linear');
        intT = scatteredInterpolant(FdVect,FqVect,TVect,'natural','linear');
    
        iD = intD(fD,fQ);
        iQ = intQ(fD,fQ);
        iT  = intT(fD,fQ);
    
        %---------------------------------------------------------------------%
        %                       Normalize q-axis                              %
        %---------------------------------------------------------------------%
    
        fQVct_fu = linspace(0,1,Nq_ref);
        tmp_fq_unorm = (fQ(1,:)-FqMin)/(FqMax-FqMin);
    
        iD_fu_q = interpn(fD(:,1),tmp_fq_unorm,iD,fD(:,1),fQVct_fu); 
        iQ_fu_q = interpn(fD(:,1),tmp_fq_unorm,iQ,fD(:,1),fQVct_fu);
        iT_fu_q = interpn(fD(:,1),tmp_fq_unorm,iT,fD(:,1),fQVct_fu);   
    
    
        %---------------------------------------------------------------------%
        %                       Normalize d-axis                              %
        %---------------------------------------------------------------------%
    
        fDVct_fu = linspace(0,1,Nd_ref);    
        tmp_fd_unorm = (fD(:,1)-FdMin)/(FdMax-FdMin);    
        
        iD_fu_tmp = interpn(tmp_fd_unorm,fQVct_fu,iD_fu_q,fDVct_fu',fQVct_fu); 
        iQ_fu_tmp = interpn(tmp_fd_unorm,fQVct_fu,iQ_fu_q,fDVct_fu',fQVct_fu);
        iT_fu_tmp = interpn(tmp_fd_unorm,fQVct_fu,iT_fu_q,fDVct_fu',fQVct_fu);
       
        [fD_fu_tmp,fQ_fu_tmp] = ndgrid(fDVct_fu,fQVct_fu);
    
          %--------------------------Save Data----------------------------------%
    
        iD_fu(:,:,z) = iD_fu_tmp;
        iQ_fu(:,:,z) = iQ_fu_tmp;      
        iT_fu(:,:,z) = iT_fu_tmp;
        fD_fu(:,:,z) = fD_fu_tmp;     
        fQ_fu(:,:,z) = fQ_fu_tmp;     
        th_fu(:,:,z) = th_v(z);     
        fD_max(z) = FdMax;
        fD_min(z) = FdMin;
        fQ_max(z) = FqMax;
        fQ_min(z) = FqMin;
        
        percentage = (z / length(th_v)) * 100;
        fprintf(1, '\rComputing inverse dqt model: %.1f%%', percentage);

    end
    
    fprintf('\n');
    toc
    
    
    %-----------------------------Save Data---------------------------------%
    fD_v = fD_fu(:,1,1);
    fQ_v = fQ_fu(1,:,1);
    
    [xS,yS,zS] = size(iD_fu);
    fileName = ['RRF_LUTs_' num2str(xS) 'x' num2str(yS) 'x' num2str(zS) '.mat'];
    save([resFolder '\' fileName],'fD_v','fQ_v','th_v','iD_fu','iQ_fu','iT_fu','fD_min','fD_max','fQ_min','fQ_max');

end 










