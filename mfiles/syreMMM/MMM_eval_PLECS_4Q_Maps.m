
function [Maps4Q] = MMM_eval_PLECS_4Q_Maps(motorModel)
    
    dqtMaps = motorModel.FluxMap_dqt;
    
    
    Id_v = dqtMaps.Id;
    Iq_v = dqtMaps.Iq;
    th_v = dqtMaps.th;
    
    Id = dqtMaps.data.Id;
    Iq = dqtMaps.data.Iq;
    th = dqtMaps.data.th;
    Fd = dqtMaps.data.Fd;
    Fq = dqtMaps.data.Fq;
    T = dqtMaps.data.T;
    
    
    switch(motorModel.data.motorType)
        case 'SR'
            % Compute the 4 Quadrant Flux Maps from the 1 Quadrant Flux Maps
            Maps4Q = Compute4QMaps_SyR(Id_v,Iq_v,th_v,Id,Iq,th,Fd,Fq,T);
        case 'PM'
            % Compute the 4 Quadrant Flux Maps from the 2 Quadrant Flux Maps
            Maps4Q = Compute4QMaps_PM(Id_v,Iq_v,th_v,Id,Iq,th,Fd,Fq,T);
    end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%-------------------------------------------------------------------------%
%                           CUSTOM FUNCTIONS                              %
%-------------------------------------------------------------------------%

% Compute 4Q Maps for SyR machines starting with 1Q

function [Map4Q] = Compute4QMaps_SyR(Id_v,Iq_v,th_v,Id,Iq,th,Fd,Fq,Tm)
    
    fprintf(1, '\rExtending quadrants...');

    % Compute 2st quadrant 

    MapQ2.Id_v = flip(-Id_v);
    MapQ2.Iq_v = Iq_v;
    MapQ2.th_v = th_v;

    [MapQ2.Id,MapQ2.Iq,MapQ2.th] = ndgrid(MapQ2.Id_v,MapQ2.Iq_v,MapQ2.th_v);

    len_id = length(MapQ2.Id_v);
    len_iq = length(MapQ2.Iq_v);

    for idx=1:len_id
        for iqx=1:len_iq
            MapQ2.Fd(len_id-idx+1,iqx,:) =  -flip(Fd(idx,iqx,:)); 
            MapQ2.Fq(len_id-idx+1,iqx,:) =   flip(Fq(idx,iqx,:));
            MapQ2.Tm(len_id-idx+1,iqx,:) =  -flip(Tm(idx,iqx,:));
        end
    end


    % Assemble the 1st and 2st quadrant 

    index = 1:1:numel(Id);

    IdVect1 = MapQ2.Id(index);
    IdVect2 = Id(index);
    IdVect  = [IdVect1 IdVect2]';
    
    IqVect1 = MapQ2.Iq(index);
    IqVect2 = Iq(index);
    IqVect  = [IqVect1 IqVect2]';

    thVect = [MapQ2.th(index) th(index)]';
    
    FdVect1 = MapQ2.Fd(index);
    FdVect2 = Fd(index);
    FdVect = [FdVect1 FdVect2]';
    
    FqVect1 = MapQ2.Fq(index);
    FqVect2 = Fq(index);
    FqVect = [FqVect1 FqVect2]';
    
    TmVect1 = MapQ2.Tm(index);
    TmVect2 = Tm(index);
    TmVect = [TmVect1 TmVect2]';
    
    intFd = scatteredInterpolant(IdVect,IqVect,thVect,FdVect,'natural','none');
    intFq = scatteredInterpolant(IdVect,IqVect,thVect,FqVect,'natural','none');
    intTm = scatteredInterpolant(IdVect,IqVect,thVect,TmVect,'natural','none');
    
    
    MapQ12.Id_v = [MapQ2.Id_v(1:end-1) Id_v];
    MapQ12.Iq_v = Iq_v;
    MapQ12.th_v = th_v;
    
    [MapQ12.Id,MapQ12.Iq,MapQ12.th] = ndgrid(MapQ12.Id_v,MapQ12.Iq_v,MapQ12.th_v);
    
    MapQ12.Fd = intFd(MapQ12.Id,MapQ12.Iq,MapQ12.th);
    MapQ12.Fq = intFq(MapQ12.Id,MapQ12.Iq,MapQ12.th);
    MapQ12.Tm = intTm(MapQ12.Id,MapQ12.Iq,MapQ12.th);
    
     
    % compute the 3st quadrant
    MapQ3.Id_v = -flip(Id_v);
    MapQ3.Iq_v = -flip(Iq_v);
    MapQ3.th_v = th_v;
    
    
    [MapQ3.Id,MapQ3.Iq,MapQ3.th] = ndgrid(MapQ3.Id_v,MapQ3.Iq_v,MapQ3.th_v);
    len_id = length(MapQ3.Id_v);
    len_iq = length(MapQ3.Iq_v);
    
    
    for idx=1:len_id
        for iqx=1:len_iq
    
        MapQ3.Fd(len_id-idx+1,len_iq-iqx+1,:) = -Fd(idx,iqx,:); 
        MapQ3.Fq(len_id-idx+1,len_iq-iqx+1,:) = -Fq(idx,iqx,:);
        MapQ3.Tm(len_id-idx+1,len_iq-iqx+1,:) =  Tm(idx,iqx,:);
    
        end
    end

    % Compute the 4st quadrant 

    MapQ4.Id_v = Id_v;
    MapQ4.Iq_v = -flip(Iq_v);
    MapQ4.th_v = th_v;

    
    [MapQ4.Id,MapQ4.Iq,MapQ4.th] = ndgrid(MapQ4.Id_v,MapQ4.Iq_v,MapQ4.th_v);
    len_id = length(MapQ4.Id_v);
    len_iq = length(MapQ4.Iq_v);
    
    
    for idx=1:len_id
        for iqx=1:len_iq
            MapQ4.Fd(idx,len_iq-iqx+1,:) =   flip(Fd(idx,iqx,:)); 
            MapQ4.Fq(idx,len_iq-iqx+1,:) =   -flip(Fq(idx,iqx,:));
            MapQ4.Tm(idx,len_iq-iqx+1,:) =  -flip(Tm(idx,iqx,:));
        end
    end


    % assemble 3st and 4st quadrant
    
    index = 1:1:numel(MapQ3.Id);

    IdVect1 = MapQ3.Id(index);
    IdVect2 = MapQ4.Id(index);
    IdVect = [IdVect1 IdVect2]';
    
    IqVect1 = MapQ3.Iq(index);
    IqVect2 = MapQ4.Iq(index);
    IqVect = [IqVect1 IqVect2]';
    
    thVect = [MapQ3.th(index) MapQ4.th(index)]';
    
    FdVect1 = MapQ3.Fd(index);
    FdVect2 = MapQ4.Fd(index);
    FdVect = [FdVect1 FdVect2]';
    
    FqVect1 = MapQ3.Fq(index);
    FqVect2 = MapQ4.Fq(index);
    FqVect = [FqVect1 FqVect2]';
    
    TmVect1 = MapQ3.Tm(index);
    TmVect2 = MapQ4.Tm(index);
    TmVect = [TmVect1 TmVect2]';
    
    intFd = scatteredInterpolant(IdVect,IqVect,thVect,FdVect,'natural','none');
    intFq = scatteredInterpolant(IdVect,IqVect,thVect,FqVect,'natural','none');
    intTm = scatteredInterpolant(IdVect,IqVect,thVect,TmVect,'natural','none');
    
    
    MapQ34.Id_v = [MapQ3.Id_v(1:end-1) MapQ4.Id_v];
    MapQ34.Iq_v = [MapQ3.Iq_v];
    MapQ34.th_v = MapQ3.th_v;
    
    [MapQ34.Id,MapQ34.Iq,MapQ34.th] = ndgrid(MapQ34.Id_v,MapQ34.Iq_v,MapQ34.th_v);
    
    MapQ34.Fd = intFd(MapQ34.Id,MapQ34.Iq,MapQ34.th);
    MapQ34.Fq = intFq(MapQ34.Id,MapQ34.Iq,MapQ34.th);
    MapQ34.Tm = intTm(MapQ34.Id,MapQ34.Iq,MapQ34.th);
     
    
    fprintf(1, '\rInterpolating...');
    
    % Assemble the 1st and 2st Flux Maps with the 3st and 4st Flux Maps

    index = 1:1:numel(MapQ34.Id);

    % Id Vect
    IdVect1 = MapQ12.Id(index);
    IdVect2 = MapQ34.Id(index);
    IdVect  = [IdVect1 IdVect2]';

    % Iq Vect
    IqVect1 = MapQ12.Iq(index);
    IqVect2 = MapQ34.Iq(index);
    IqVect  = [IqVect1 IqVect2]';
    
    % th Vect
    thVect = [MapQ12.th(index) MapQ34.th(index)]';

    % Fd Vect
    FdVect1 = MapQ12.Fd(index);
    FdVect2 = MapQ34.Fd(index);
    FdVect  = [FdVect1 FdVect2]';

    % Fq Vect
    FqVect1 = MapQ12.Fq(index);
    FqVect2 = MapQ34.Fq(index);
    FqVect  = [FqVect1 FqVect2]';

    % Tm Vect
    TmVect1 = MapQ12.Tm(index);
    TmVect2 = MapQ34.Tm(index);
    TmVect  = [TmVect1 TmVect2]';
    
    % interpolating functions
    intFd = scatteredInterpolant(IdVect,IqVect,thVect,FdVect,'natural','none');
    intFq = scatteredInterpolant(IdVect,IqVect,thVect,FqVect,'natural','none');
    intTm = scatteredInterpolant(IdVect,IqVect,thVect,TmVect,'natural','none');
    
    % current domain in the 4 quadrants
    Id_v_4Q = MapQ12.Id_v;
    Iq_v_4Q = [MapQ34.Iq_v(1:end-1) Iq_v];
    th_v_4Q = th_v;

    [Id_4Q,Iq_4Q,th_4Q] = ndgrid(Id_v_4Q,Iq_v_4Q,th_v_4Q);

    % Interpolate Flux and Torque Maps in the 4 quadrants domain
    Map4Q.Fd = intFd(Id_4Q,Iq_4Q,th_4Q);
    Map4Q.Fq = intFq(Id_4Q,Iq_4Q,th_4Q);
    Map4Q.Tm = intTm(Id_4Q,Iq_4Q,th_4Q);
    
    Map4Q.Id = Id_4Q;
    Map4Q.Iq = Iq_4Q;
    Map4Q.th = th_4Q;

    Map4Q.Id_v = Id_v_4Q;
    Map4Q.Iq_v = Iq_v_4Q;
    Map4Q.th_v = th_v_4Q;
    
end


% Compute 4Q Maps for PMSM machine starting from two quadrands


function [Map4Q] = Compute4QMaps_PM(Id_v,Iq_v,th_v,Id,Iq,th,Fd,Fq,Tm)
               
    
    fprintf(1, '\rExtending quadrants...');

    % Compute 3st and 4st quadrants
    MapQ34.Id_v = Id_v;
    MapQ34.Iq_v = flip(-Iq_v);
    MapQ34.th_v = th_v;

    [MapQ34.Id,MapQ34.Iq,MapQ34.th] = ndgrid(MapQ34.Id_v,MapQ34.Iq_v,MapQ34.th_v);

    len_id = length(MapQ34.Id_v);
    len_iq = length(MapQ34.Iq_v);

    for idx=1:len_id
        for iqx=1:len_iq
            MapQ34.Fd(idx,len_iq-iqx+1,:) =  flip(Fd(idx,iqx,:));
            MapQ34.Fq(idx,len_iq-iqx+1,:) = -flip(Fq(idx,iqx,:));
            MapQ34.Tm(idx,len_iq-iqx+1,:) = -flip(Tm(idx,iqx,:));
        end
    end
    
    % Assemble the 1st and 2st Flux Maps with the 3st and 4st Flux Maps

    index = 1:1:numel(MapQ34.Id);

    % Id Vect
    IdVect1 = Id(index);
    IdVect2 = MapQ34.Id(index);
    IdVect  = [IdVect1 IdVect2]';

    % Iq Vect
    IqVect1 = Iq(index);
    IqVect2 = MapQ34.Iq(index);
    IqVect  = [IqVect1 IqVect2]';
    
    % th Vect
    thVect = [th(index) MapQ34.th(index)]';

    % Fd Vect
    FdVect1 = Fd(index);
    FdVect2 = MapQ34.Fd(index);
    FdVect  = [FdVect1 FdVect2]';

    % Fq Vect
    FqVect1 = Fq(index);
    FqVect2 = MapQ34.Fq(index);
    FqVect  = [FqVect1 FqVect2]';

    % Tm Vect
    TmVect1 = Tm(index);
    TmVect2 = MapQ34.Tm(index);
    TmVect  = [TmVect1 TmVect2]';
    
    fprintf(1, '\rInterpolating...');
    

    % interpolating functions
    intFd = scatteredInterpolant(IdVect,IqVect,thVect,FdVect,'natural','none');
    intFq = scatteredInterpolant(IdVect,IqVect,thVect,FqVect,'natural','none');
    intTm = scatteredInterpolant(IdVect,IqVect,thVect,TmVect,'natural','none');
    
    % current domain in the 4 quadrants
    Id_v_4Q = Id_v;
    Iq_v_4Q = [MapQ34.Iq_v(1:end-1) Iq_v];
    th_v_4Q = th_v;

    [Id_4Q,Iq_4Q,th_4Q] = ndgrid(Id_v_4Q,Iq_v_4Q,th_v_4Q);

    % Interpolate Flux and Torque Maps in the 4 quadrants domain
    Map4Q.Fd = intFd(Id_4Q,Iq_4Q,th_4Q);
    Map4Q.Fq = intFq(Id_4Q,Iq_4Q,th_4Q);
    Map4Q.Tm = intTm(Id_4Q,Iq_4Q,th_4Q);
    
    Map4Q.Id = Id_4Q;
    Map4Q.Iq = Iq_4Q;
    Map4Q.th = th_4Q;

    Map4Q.Id_v = Id_v_4Q;
    Map4Q.Iq_v = Iq_v_4Q;
    Map4Q.th_v = th_v_4Q;
    
   
end



