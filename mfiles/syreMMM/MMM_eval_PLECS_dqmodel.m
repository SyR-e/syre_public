
function MMM_eval_PLECS_dqmodel(motorModel)

    resFolder = 'SimMatFiles';

    dqMaps = motorModel.FluxMap_dq;
    
    
    Id = dqMaps.Id;
    Iq = dqMaps.Iq;
    Fd = dqMaps.Fd;
    Fq = dqMaps.Fq;
    
    switch(motorModel.data.motorType)
        case 'PM'
    
            Id_4Q = [Id(2:end,:);Id];
            Iq_4Q = [-flipud(Iq(2:end,:));Iq];
            Fd_4Q = [flipud(Fd(2:end,:));Fd];
            Fq_4Q = [-flipud(Fq(2:end,:));Fq];
    
        case 'SR'
            
            Id_2Q = [-fliplr(Id(:,2:end)) Id];
            Iq_2Q = [Iq(:,2:end) Iq];
            Fd_2Q = [-fliplr(Fd(:,2:end)) Fd];
            Fq_2Q = [fliplr(Fq(:,2:end)) Fq];
    
            Id_4Q = [Id_2Q(2:end,:);Id_2Q];
            Iq_4Q = [-flipud(Iq_2Q(2:end,:));Iq_2Q];
            Fd_4Q = [flipud(Fd_2Q(2:end,:));Fd_2Q];
            Fq_4Q = [-flipud(Fq_2Q(2:end,:));Fq_2Q];
    
    end
    
    
    Nd_ref = 120+1;
    Nq_ref = 120+1;
    Id_min = min(Id_4Q,[],'all');
    Id_max = max(Id_4Q,[],'all');
    Iq_min = min(Iq_4Q,[],'all');
    Iq_max = max(Iq_4Q,[],'all');
    Id_v = linspace(Id_min,Id_max,Nd_ref);
    Iq_v = linspace(Iq_min,Iq_max,Nq_ref);
    
    
    [Id,Iq] = meshgrid(Id_v,Iq_v);
    Fd = interp2(Id_4Q,Iq_4Q,Fd_4Q,Id,Iq);
    Fq = interp2(Id_4Q,Iq_4Q,Fq_4Q,Id,Iq);
    
    % Voltage Behind Reactance
    
    [dFdd,dFdq] = gradient(Fd);
    [dFqd,dFqq] = gradient(Fq);
    [dIdd,~]    = gradient(Id);
    [~,dIqq]    = gradient(Iq);
    
    Ldd = dFdd./dIdd;
    Ldq = dFdq./dIqq;
    Lqd = dFqd./dIdd;
    Lqq = dFqq./dIqq;
   
    [xS,yS] = size(Id);
    fileName = ['VBR_LUTs_' num2str(xS) 'x' num2str(yS) '.mat'];
    save([resFolder '/' fileName],'Id_v','Iq_v','Id_v','Iq_v','Id','Iq','Fd','Fq','Ldd','Ldq','Lqd','Lqq');

    % Rotor Reference Frame
    
    Fd_Min = min(Fd,[],"all");
    Fq_Min = min(Fq,[],"all");
    Fd_Max = max(Fd,[],"all");
    Fq_Max = max(Fq,[],"all");    
    
    fD_v = linspace(Fd_Min,Fd_Max,Nd_ref);
    fQ_v = linspace(Fq_Min,Fq_Max,Nq_ref);
    
    [fD,fQ] = meshgrid(fD_v,fQ_v);
    
    %--------------------CREATE INTERPOLATING OBJECTS---------------------%
    
    index = 1:1:numel(Id);
    
    % Create Vectors for scattered Interpolant
    IdVect = Id(index)';
    IqVect = Iq(index)';
    FdVect = Fd(index)';
    FqVect = Fq(index)';
    
    % Interpolating functions
    
    intD = scatteredInterpolant(FdVect,FqVect,IdVect,'natural','linear');
    intQ = scatteredInterpolant(FdVect,FqVect,IqVect,'natural','linear');
    
    iD = intD(fD,fQ);
    iQ = intQ(fD,fQ);
    
    
    [xS,yS] = size(iD);
    fileName = ['RRF_LUTs_' num2str(xS) 'x' num2str(yS) '.mat'];
    save([resFolder '\' fileName],'fD_v','fQ_v','iD','iQ');



end





