% Copyright 2021
%
%    Licensed under the Apache License, Version 2.0 (the "License");
%    you may not use this file except in compliance with the License.
%    You may obtain a copy of the License at
%
%        http://www.apache.org/licenses/LICENSE-2.0
%
%    Unless required by applicable law or agreed to in writing, software
%    distributed under the License is distributed on an "AS IS" BASIS,
%    WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
%    See the License for the specific language governing permissions and
%    limitations under the License.

function [out] = calcTnPoint(motorModel,Tref,nref,debug)

if nargin()==3
    debug=0;
end

if ~isfield(motorModel,'mat')
    alphaCondS = motorModel.mat.SlotCond.alpha;
    alphaCondR = motorModel.mat.BarCond.alpha;
else
    alphaCondS = 0.004;
    alphaCondR = 0.004;
end

kActiveSets = 4/4;

Id   = motorModel.FluxMap_dq.Id;
Iq   = motorModel.FluxMap_dq.Iq;
Fd   = motorModel.FluxMap_dq.Fd;
Fq   = motorModel.FluxMap_dq.Fq;
Tem  = motorModel.FluxMap_dq.T;
dTpp = motorModel.FluxMap_dq.dTpp;

if strcmp(motorModel.data.motorType,'EE')
    Ir = motorModel.FluxMap_dq.Ir;
    Fr = motorModel.FluxMap_dq.Fr;
elseif strcmp(motorModel.data.motorType,'IM')
    Ir = motorModel.FluxMap_dq.IM.Ir;
    Fr = zeros(size(Id));
else
    Ir = zeros(size(Id));
    Fr = zeros(size(Id));
end

p         = motorModel.data.p;
axisType  = motorModel.data.axisType;
motorType = motorModel.data.motorType;
tempS0    = motorModel.data.tempCu;
tempR0    = motorModel.data.tempCoRo;
Rs0       = motorModel.data.Rs;
n3phase   = motorModel.data.n3phase;
Imax      = motorModel.data.Imax;
Vdc       = motorModel.data.Vdc;
l         = motorModel.data.l;
lend      = motorModel.data.lend;
VrMax     = motorModel.data.Vr;
IrMax     = motorModel.data.if0;

tempS            = motorModel.TnSetup.temperature;
tempR            = motorModel.TnSetup.temperature;
IronLossFlag     = motorModel.TnSetup.IronLossFlag;
PMLossFlag       = motorModel.TnSetup.PMLossFlag;
PMLossFactor     = motorModel.TnSetup.PMLossFactor;
IronLossFactor   = motorModel.TnSetup.IronLossFactor;
SkinEffectFlag   = motorModel.TnSetup.SkinEffectFlag;
SkinEffectMethod = motorModel.TnSetup.SkinEffectMethod;
MechLoss         = motorModel.TnSetup.MechLoss;
Control          = motorModel.TnSetup.Control;
DemagLimit       = motorModel.DemagnetizationLimit;
ACSsafeFlag      = motorModel.TnSetup.ASCsafeFlag;

if strcmp(motorType,'PM')
    if strcmp(axisType,'PM')
        Tem(Iq==0) = 0;
    else
        Tem(Id==0) = 0;
    end
else
    Tem(Id==0) = 0;
    Tem(Iq==0) = 0;
end

if strcmp(motorType,'IM')
    IM = motorModel.FluxMap_dq.IM;
end

Im  = Id+j*Iq;
Fdq = Fd+j*Fq;

% Mechanical loss computation
Pmech = polyval(MechLoss,abs(nref));

Tm = Tem-Pmech/(nref*pi/30);

Temref = Tref+Pmech/(nref*pi/30);

if nref==0
    Tm = Tem;
    Temref = Tref;
end


% Stator frequency evaluation
if strcmp(motorType,'IM')
    Wslip=IM.wslip*(1+0.004*(temp-temp0));
    f=(sign(Tref)*Wslip+nref*p*pi/30)/(2*pi);
else
    f=(nref*p*pi/30)/(2*pi);
    Wslip = zeros(size(Id));
end

% Iron loss computation
if strcmp(IronLossFlag,'Yes')
    [~,Pfes_h,Pfes_c,Pfer_h,Pfer_c,Ppm] = calcIronLoss(motorModel.IronPMLossMap_dq,motorModel.FluxMap_dq,f,motorType);
    if strcmp(PMLossFlag,'Yes')
        Ppm = Ppm*PMLossFactor;
    else
        Ppm = Ppm*0;
    end
else
    Pfes_h = zeros(size(Id));
    Pfes_c = zeros(size(Id));
    Pfer_h = zeros(size(Id));
    Pfer_c = zeros(size(Id));
    Ppm    = zeros(size(Id));
end
Pfes = IronLossFactor*(Pfes_h+Pfes_c);
Pfer = IronLossFactor*(Pfer_h+Pfer_c);
Pfe  = (Pfes+Pfer+Ppm);


% Stator back-emf computation
if Temref>=0
    Es=1j*2*pi*f.*Fdq;
else
    if strcmp(motorType,'PM')
        if strcmp(axisType,'SR')
            Es=1j*2*pi*f.*(-j.*conj(j*Fdq));
        else
            Es=1j*2*pi*f.*conj(Fdq);
        end
    else
        Es=1j*2*pi*f.*conj(Fdq);
    end
end

% Iron loss equivalent current
Ife=2/3/(n3phase*kActiveSets)*Pfe./conj(Es);
Ife(Pfe==0)=0;

% Evaluation of the total stator current
if Temref>=0
    Is=Im+Ife;
else
    if strcmp(motorType,'PM')
        if strcmp(axisType,'SR') % invert the d-axis
            Is=-j*conj(j*Im)+Ife;
        else    %invert q-axis
            Is=conj(Im)+Ife;
        end
    else    % invert q-axis
        Is=conj(Im)+Ife;
    end
end

% Stator and rotor resistance computation

if strcmp(SkinEffectFlag,'No')
    SkinEffectMethod = '0';
end
[Rs,kAC] = calcRsTempFreq(Rs0,tempS0,alphaCondS,l,lend,motorModel.acLossFactor,SkinEffectMethod,tempS,f);
Rs  = Rs.*ones(size(Id));

if strcmp(motorModel.data.motorType,'IM')
    Rr = IM.Rr*(1+alphaCondR*(tempR-tempR0));
elseif strcmp(motorModel.data.motorType,'EE')
    Rr = motorModel.data.Rf*(1+alphaCondR*(tempR-tempR0));
else
    Rr = zeros(size(Id));
end

% Joule loss computation
Pjs = 3/2*Rs*n3phase*kActiveSets.*abs(Is).^2;
PjsDC = 3/2*Rs*n3phase*kActiveSets.*abs(Is).^2./(kAC*l/(lend+l)+lend/(lend+l));
PjsAC = Pjs-PjsDC;

if strcmp(motorModel.data.motorType,'IM')
    Pjr = 3/2*Rr.*abs(Ir).^2;
else
    Pjr = Rr.*abs(Ir).^2;
end

% Stator and rotor voltage computation
Vs = Rs.*Is+Es;
Vr = Rr.*Ir;
if strcmp(motorModel.data.motorType,'IM')
    Vr = zeros(size(Id));
end

% Power factor computation
PF = cos(angle(Is)-angle(Vs));

% Iso-torque computation
if numel(size(Id))==2
    c = contourc(unique(Id),unique(Iq),Tem,abs(Temref*[1 1]));
    idIso = c(1,2:end);
    iqIso = c(2,2:end);
elseif numel(size(Id))==3
    [~,tmp] = isosurface(Id,Iq,Ir,Tem,abs(Temref));
    if ~isempty(tmp)
        idIso = tmp(:,1);
        iqIso = tmp(:,2);
        irIso = tmp(:,3);
    else
        idIso = [];
        iqIso = [];
        irIso = [];
    end
else
    error('Error in matrix dimension!!!')
end

% Interpolate current, voltage and loss over the Iso and identify the
% operating point
if numel(size(Id))==2
    IsIso    = interp2(Id,Iq,Is,idIso,iqIso,'spline');
    VsIso    = interp2(Id,Iq,Vs,idIso,iqIso,'spline');
    PlossIso = interp2(Id,Iq,Pjs+Pfe+Pjr+Pmech,idIso,iqIso,'spline');
    FdqIso   = interp2(Id,Iq,abs(Fd+j*Fq),idIso,iqIso,'spline');
    
    lim = ones(size(IsIso));
    lim(abs(IsIso)>Imax) = NaN;
    lim(abs(VsIso)>Vdc/sqrt(3)) = NaN;

    if strcmp(motorModel.data.axisType,'SR')
        lim(idIso<0) = NaN;
        lim(iqIso<0) = NaN;
    else
        lim(idIso>0) = NaN;
        lim(iqIso<0) = NaN;
    end

    if strcmp(ACSsafeFlag,'Yes')
        Idemag = interp1(DemagLimit.tempPM,DemagLimit.Idemag,motorModel.data.tempPM);
        switch motorModel.data.axisType
            case 'SR'
                iTmp = unique(Iq);
                fTmp = interp2(Id,Iq,Fq,zeros(size(iTmp)),iTmp);
            case 'PM'
                iTmp = unique(Id);
                fTmp = -interp2(Id,Iq,Fd,iTmp,zeros(size(iTmp)));
                Idemag = -abs(Idemag);
        end
        FlimASC = interp1(iTmp,fTmp,Idemag);

        lim(abs(FdqIso)>=FlimASC) = NaN;
    end

    if strcmp(Control,'Max efficiency')
        [flag,index] = min(PlossIso(:).*lim(:),[],'omitmissing');
    elseif strcmp(Control,'MTPA')
        [flag,index] = min(abs(IsIso(:)).*lim(:),[],'omitmissing');
    else
        error('Control not supported');
    end

    if isempty(index)||isnan(flag)
        id = NaN;
        iq = NaN;
        ir = NaN;
    else
        id = idIso(index);
        iq = iqIso(index);
        ir = NaN;
    end

elseif numel(size(Id))==3
    IsIso   = interp3(Id,Iq,Ir,Is,idIso,iqIso,irIso,'spline');
    VsIso   = interp3(Id,Iq,Ir,Vs,idIso,iqIso,irIso,'spline');
    VrIso   = interp3(Id,Iq,Ir,Vr,idIso,iqIso,irIso,'spline');
    PjsIso  = interp3(Id,Iq,Ir,Pjs,idIso,iqIso,irIso,'spline');
    PjrIso  = interp3(Id,Iq,Ir,Pjr,idIso,iqIso,irIso,'spline');
    PfesIso = interp3(Id,Iq,Ir,Pfes,idIso,iqIso,irIso,'spline');
    PferIso = interp3(Id,Iq,Ir,Pfes,idIso,iqIso,irIso,'spline');
    PFIso   = interp3(Id,Iq,Ir,PF,idIso,iqIso,irIso,'spline');
    
    lim = ones(size(IsIso));
    lim(abs(IsIso)>Imax) = NaN;
    lim(abs(VsIso)>Vdc/sqrt(3)) = NaN;
    lim(abs(irIso)>IrMax) = NaN;
    lim(abs(VrIso)>VrMax) = NaN;

    switch Control
        case 'Min Overall Losses'
            [flag,index] = min((PjsIso(:)+PjrIso(:)+PfesIso(:)+PferIso(:)).*lim(:),[],'omitnan');
        case 'Min Stator Losses'
            [flag,index] = min((PjsIso(:)+PfesIso(:)).*lim(:),[],'omitnan');
        case 'Min Rotor Losses'
            [flag,index] = min((PjrIso(:)+PferIso(:)).*lim(:),[],'omitnan');
        case 'Min Overall Joule Losses'
            [flag,index] = min((PjsIso(:)+PjrIso(:)).*lim(:),[],'omitnan');
        case 'Min Stator Joule Losses'
            [flag,index] = min((PjsIso(:)).*lim(:),[],'omitnan');
        case 'Min Rotor Joule Losses'
            [flag,index] = min((PjrIso(:)).*lim(:),[],'omitnan');
        case 'Max Power Factor'
            [flag,index] = max(PFIso.*lim,[],'omitnan');
    end
    if isempty(index)||isnan(flag)
        id = NaN;
        iq = NaN;
        ir = NaN;
    else
        id = idIso(index);
        iq = iqIso(index);
        ir = irIso(index);
    end
end

if debug
    keyboard
end

% interpolate all the figures



out.T = Tref;
out.n = nref;

if ~isnan(id)
    out.Id = id;
    out.Iq = iq;
    out.Ir = ir;

    if isnan(ir) %2D maps
        out.Fd    = interp2(Id,Iq,Fd,id,iq,'spline');
        out.Fq    = interp2(Id,Iq,Fq,id,iq,'spline');
        out.Fr    = interp2(Id,Iq,Fr,id,iq,'spline');
        out.Is    = interp2(Id,Iq,Is,id,iq,'spline');
        out.Vs    = interp2(Id,Iq,Vs,id,iq,'spline');
        out.Vr    = interp2(Id,Iq,Vr,id,iq,'spline');
        out.Pjs   = interp2(Id,Iq,Pjs,id,iq,'spline');
        out.PjsDC = interp2(Id,Iq,PjsDC,id,iq,'spline');
        out.PjsAC = out.Pjs-PjsDC;
        out.Pfesh = interp2(Id,Iq,Pfes_h,id,iq,'spline');
        out.Pfese = interp2(Id,Iq,Pfes_c,id,iq,'spline');
        out.Pferh = interp2(Id,Iq,Pfer_h,id,iq,'spline');
        out.Pfere = interp2(Id,Iq,Pfer_c,id,iq,'spline');
        out.Ppm   = interp2(Id,Iq,Ppm,id,iq,'spline');
        out.Pfes  = out.Pfesh+out.Pfese;
        out.Pfer  = out.Pferh+out.Pfere;
        out.Pfe   = out.Pfes+out.Pfer+out.Ppm;
        out.Ife   = interp2(Id,Iq,Ife,id,iq,'spline');
        out.Im    = id+j*iq;
        out.Es    = interp2(Id,Iq,Es,id,iq,'spline');
        out.dTpp  = interp2(Id,Iq,dTpp,id,iq,'spline');
        out.Tem   = interp2(Id,Iq,Tem,id,iq,'spline');
        out.Tm    = Tref;
        out.PF    = interp2(Id,Iq,PF,id,iq,'spline');
        out.Pjr   = interp2(Id,Iq,Pjr,id,iq,'spline');
    else % 3D maps
        out.Fd    = interp3(Id,Iq,Ir,Fd,id,iq,ir,'spline');
        out.Fq    = interp3(Id,Iq,Ir,Fq,id,iq,ir,'spline');
        out.Fr    = interp3(Id,Iq,Ir,Fr,id,iq,ir,'spline');
        out.Is    = interp3(Id,Iq,Ir,Is,id,iq,ir,'spline');
        out.Vs    = interp3(Id,Iq,Ir,Vs,id,iq,ir,'spline');
        out.Vr    = interp3(Id,Iq,Ir,Vr,id,iq,ir,'spline');
        out.Pjs   = interp3(Id,Iq,Ir,Pjs,id,iq,ir,'spline');
        out.PjsDC = interp3(Id,Iq,Ir,PjsDC,id,iq,ir,'spline');
        out.PjsAC = out.Pjs-PjsDC;
        out.Pfesh = interp3(Id,Iq,Ir,Pfes_h,id,iq,ir,'spline');
        out.Pfese = interp3(Id,Iq,Ir,Pfes_c,id,iq,ir,'spline');
        out.Pferh = interp3(Id,Iq,Ir,Pfer_h,id,iq,ir,'spline');
        out.Pfere = interp3(Id,Iq,Ir,Pfer_c,id,iq,ir,'spline');
        out.Ppm   = 0;
        out.Pfes  = out.Pfesh+out.Pfese;
        out.Pfer  = out.Pferh+out.Pfere;
        out.Pfe   = out.Pfes+out.Pfer+out.Ppm;
        out.Ife   = interp3(Id,Iq,Ir,Ife,id,iq,ir,'spline');
        out.Im    = id+j*iq;
        out.Es    = interp3(Id,Iq,Ir,Es,id,iq,ir,'spline');
        out.dTpp  = interp3(Id,Iq,Ir,dTpp,id,iq,ir,'spline');
        out.Tem   = interp3(Id,Iq,Ir,Tem,id,iq,ir,'spline');
        out.Tm    = Tref;
        out.PF    = interp3(Id,Iq,Ir,PF,id,iq,ir,'spline');
        out.Pjr   = interp3(Id,Iq,Ir,Pjr,id,iq,ir,'spline');
    end
    out.Pm    = out.Tm.*out.n*pi/30;
    out.Pmech = Pmech;
    out.Ploss = out.Pjs+out.Pjr+out.Pfe+out.Pmech;
    
    if Temref<0
        if strcmp(motorType,'PM')
            if strcmp(axisType,'SR') % invert d current for generator
                out.Id = -out.Id;
                out.Fd = -out.Fd;
            else % invert q current for generator
                out.Iq = -out.Iq;
                out.Fq = -out.Fq;
            end
        elseif strcmp(motorType,'EE') % invert q current for generator
            out.Iq = -out.Iq;
            out.Fq = -out.Fq;
        else % SyR or IM: invert q axis current for generator
            out.Iq = -out.Iq;
            out.Fq = -out.Fq;
        end
    end
    
    if strcmp(motorType,'IM')
        out.slip = interp2(Id,Iq,Wslip./(2*pi*f),id,iq);
    else
        out.slip = NaN;
    end
    
    out.PjsAC = out.Pjs-out.PjsDC;
    out.Ploss = out.Pjs+out.Pfes+out.Pfer+out.Ppm+out.Pjr;
    out.P     = out.Tm*out.n*pi/30;

    if Tref>0
        out.eff = out.P/(out.P+out.Ploss);
    else
        out.eff = -out.P/(-out.P+out.Ploss);
    end

    switch motorType
        case {'SR','PM'}
            if strcmp(axisType,'SR')
                iTmp = unique(Iq);
                fTmp = interp2(Id,Iq,Fq,min(abs(Id(:)))*ones(size(iTmp)),iTmp);
            else
                iTmp = unique(Id);
                fTmp = -interp2(Id,Iq,Fd,iTmp,zeros(size(iTmp)));
                iTmp = -iTmp;
            end
            out.IHWC = interp1(fTmp,iTmp,abs(out.Fd+j*out.Fq),'linear','extrap');
            out.F0 = interp2(Id,Iq,abs(Fd+j*Fq),0,0);
            out.VUGO = out.F0*out.n*pi/30*p*sqrt(3);

            if ~isempty(DemagLimit)
                out.Idemag = interp1(DemagLimit.tempPM,DemagLimit.Idemag,motorModel.data.tempPM);
            else
                out.Idemag = NaN;
            end

            if out.VUGO<Vdc
                out.UGOsafe = 1;
            else
                out.UGOsafe = 0;
            end

            if isnan(out.Idemag)
                out.ASCsafe = NaN;
            else
                if out.Idemag>out.IHWC
                    out.ASCsafe = 1;
                else
                    out.ASCsafe = 0;
                end
            end
        case {'IM','EE'}
            out.Idemag = NaN;
            out.IHWC   = NaN;
            out.F0     = NaN;
            out.VUGO   = NaN;
            out.UGOsafe = 1;
            out.ASCsafe = 1;
    end

else
    out.Id      = NaN;
    out.Iq      = NaN;
    out.Ir      = NaN;
    out.Fd      = NaN;
    out.Fq      = NaN;
    out.Fr      = NaN;
    out.Is      = NaN;
    out.Vs      = NaN;
    out.Vr      = NaN;
    out.Pjs     = NaN;
    out.PjsDC   = NaN;
    out.PjsAC   = NaN;
    out.Pfesh   = NaN;
    out.Pfese   = NaN;
    out.Pferh   = NaN;
    out.Pfere   = NaN;
    out.Ppm     = NaN;
    out.Pfes    = NaN;
    out.Pfer    = NaN;
    out.Pfe     = NaN;
    out.Ife     = NaN;
    out.Im      = NaN;
    out.Es      = NaN;
    out.dTpp    = NaN;
    out.Tem     = NaN;
    out.Tm      = NaN;
    out.PF      = NaN;
    out.Pjr     = NaN;
    out.P       = NaN;
    out.Pmech   = NaN;
    out.T       = NaN;
    out.Pm      = NaN;
    out.eff     = NaN;
    out.Idemag  = NaN;
    out.IHWC    = NaN;
    out.F0      = NaN;
    out.VUGO    = NaN;
    out.UGOsafe = NaN;
    out.ASCsafe = NaN;
    out.Ploss   = NaN;
    out.slip    = NaN;
end



