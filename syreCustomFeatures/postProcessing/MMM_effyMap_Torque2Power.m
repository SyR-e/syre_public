% Copyright 2023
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

function [PwMap] = MMM_effyMap_Torque2Power(TwMap)

if nargin()==0
    [filename,pathname] = uigetfile(checkPathSyntax([cd '\*.mat']),'Select the TwMap file');
    load([pathname filename],'TwMap')
    saveFlag = 0;
end

if isfield(TwMap,'T_top_W')

    limits.n = unique(TwMap.n)';
    limits.Tmax = TwMap.T_top_W;
    limits.Tmin = TwMap.T_bot_W;
    
    TwMap = rmfield(TwMap,'T_top_W');
    TwMap = rmfield(TwMap,'T_bot_W');
else
    limits = TwMap.limits;

    TwMap = rmfield(TwMap,'limits');
end

limits.Tmax = smooth(limits.Tmax)';
limits.Tmin = smooth(limits.Tmin)';

limits.Pmax = limits.Tmax.*limits.n*pi/30;
limits.Pmin = limits.Tmin.*limits.n*pi/30;

fields = fieldnames(TwMap);

nvect = unique(TwMap.n);
Tvect = unique(TwMap.T);

Pvect = linspace(min(TwMap.Pm(:))*1.1,max(TwMap.Pm(:))*1.1,numel(Tvect));

[nmap,Pmap] = meshgrid(nvect,Pvect);

x = TwMap.n;
y = TwMap.T;

for ii=1:length(fields)
    if strcmp(fields{ii},'n')
        PwMap.n = nmap;
    elseif strcmp(fields{ii},'Pm')
        PwMap.Pm = Pmap;
    else
        z = TwMap.(fields{ii});
        if (min(z(:))==0 && max(z(:))==0)
            PwMap.(fields{ii}) = zeros(size(nmap));
        elseif sum(isnan(z(:)))==numel(z)
            PwMap.(fields{ii}) = zeros(size(nmap));
        else
            xFilt = x(~isnan(z));
            yFilt = y(~isnan(z));
            zFilt = z(~isnan(z));
            fInt = scatteredInterpolant(xFilt(:),yFilt(:),zFilt(:),'linear','linear');
            zTmp = fInt(nmap,Pmap./(nmap*pi/30));
            zTmp(Pmap>limits.Pmax) = NaN;
            zTmp(Pmap<limits.Pmin) = NaN;
            PwMap.(fields{ii}) = zTmp;
        end
    end
end

if isfield(TwMap,'ASCsafe')
    PwMap.ASCsafe = round(PwMap.ASCsafe);
    PwMap.UGOsafe = round(PwMap.UGOsafe);
end

PwMap.limits = limits;

