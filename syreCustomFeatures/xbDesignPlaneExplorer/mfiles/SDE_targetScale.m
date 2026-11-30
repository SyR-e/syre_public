% Copyright 2022
%
%    Licensed under the Apache License, Version 2.0 (the "License");
%    you may not use this file except in compliance with the License.
%    You may obtain a copy of the License at
%
%        http://www.apache.org/licenses/LICENSE-2.0
%
%    Unless required by applicable law or agreed to in writing, dx
%    distributed under the License is distributed on an "AS IS" BASIS,
%    WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
%    See the License for the specific language governing permissions and
%    limitations under the License.

function [mapOut] = SDE_targetScale(map,setup)

if isfield(map,'xSelect')
    map = rmfield(map,'xSelect');
    map = rmfield(map,'bSelect');
    map = rmfield(map,'dataAvailable');
    map = rmfield(map,'dataSelect');
end


if nargin()==1
    if exist('calc_hairpinTurns.m','file')
        Ns = calc_hairpinTurns(map.dataSet);
        Ns = unique(Ns);
        Ns = Ns';
    else
        Ns = map.dataSet.TurnsInSeries;
    end

    prompt  = {'Peak phase current [Apk]','DC link voltage [V]','Target torque [Nm]','Target power factor','Feasible number of turns','Target power [W]'};
    answers = {num2str(map.dataSet.RatedCurrent),int2str(map.Vdc),'100','0.9',mat2str(Ns),'100000'};
    answers = inputdlg(prompt,'Design Targets',1,answers);

    setup.Imax = eval(answers{1});
    setup.Vdc  = eval(answers{2});
    setup.T    = eval(answers{3});
    setup.PF   = eval(answers{4});
    setup.Ns   = eval(answers{5});
    setup.P    = eval(answers{6});
end

setup.w    = setup.P/setup.T;
setup.n    = setup.w*30/pi;
setup.Fmax = setup.Vdc/(sqrt(3)*map.dataSet.NumOfPolePairs*setup.w);
if isnan(setup.PF)
    setup.PF   = setup.P/(sqrt(3)/2*setup.Vdc*setup.Imax);
end
nPoints = 1001;

xx = linspace(min(map.xx(:)),max(map.xx(:)),nPoints);
bb = linspace(min(map.bb(:)),max(map.bb(:)),nPoints);
[xx,bb] = meshgrid(xx,bb);


% axial scaling : Torque difference
kL = setup.T*ones(size(map.xx))./map.T;

mapOut = SDE_scaleL(map,kL);
mapOut.kL = kL;

% inverter scaling for PF
kImax = setup.PF*ones(size(map.xx))./map.PF;
mapOut.Imax = setup.Imax.*kImax;
mapOut.kImax = kImax;

mapOut.NsTargetI = mapOut.NsI0./mapOut.Imax;
mapOut.NsTargetV = setup.Fmax./mapOut.F0_Ns;


figure()
figSetting()
contour(mapOut.xx,mapOut.bb,mapOut.kL,'-k','DisplayName','$k_L = \frac{T}{T^*}$','ShowText','on');
contour(mapOut.xx,mapOut.bb,mapOut.kImax,'--k','DisplayName','$k_I = \frac{cos\varphi}{cos\varphi^*}$','ShowText','on');
contour(mapOut.xx,mapOut.bb,mapOut.NsTargetI,':k','DisplayName','$N_s^I$','ShowText','on');
contour(mapOut.xx,mapOut.bb,mapOut.NsTargetV,'-.k','DisplayName','$N_s^V$','ShowText','on');

legend('show','Location','southwest');

colors = get(gca,'ColorOrder');
colors = [colors;colors;colors;colors];
colors = [colors;colors;colors;colors];

for ii=1:length(setup.Ns)
    feasible = zeros(size(xx));
    tmp = interp2(mapOut.xx,mapOut.bb,mapOut.NsI0,xx,bb);
    Imax = interp2(mapOut.xx,mapOut.bb,mapOut.Imax,xx,bb);
    feasible(tmp>=setup.Ns(ii).*Imax) = NaN;
    tmp = interp2(mapOut.xx,mapOut.bb,mapOut.F0_Ns,xx,bb);
    feasible(tmp>=setup.Fmax/setup.Ns(ii)) = NaN;
    if sum(~isnan(feasible(:)))==0
        plotName = ['$N_s=' int2str(setup.Ns(ii)) '$ - unfeasible'];
    else
        plotName = ['$N_s=' int2str(setup.Ns(ii)) '$ - feasible'];
    end
    surf(xx,bb,feasible,'EdgeColor','none','FaceColor',colors(ii,:),'FaceAlpha',0.5,'DisplayName',plotName)
end


if nargout()==0
    clear mapOut;
end




