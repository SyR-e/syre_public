% Copyright 2026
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

function plot_singtIron(geo,out,newDir,filemot)

debug = 0;

figure
figSetting()
ylabel('(W)')

xNames{1} = '$P_{Fe,s,h}$';
xNames{2} = '$P_{Fe,s,e}$';
xNames{3} = '$P_{Fe,r,h}$';
xNames{4} = '$P_{Fe,r,e}$';
xNames{5} = '$P_{PM}$';

set(gca,'XLim',[0.5 5.5],'XTick',1:1:5,'XTickLabel',xNames);

b=bar([out.Pfes_h out.Pfes_c out.Pfer_h out.Pfer_c out.Ppm]);
xtips2 = b(1).XEndPoints;
ytips2 = b(1).YEndPoints;
labels2 = string(round(b(1).YData,2));
text(xtips2,ytips2,labels2,'HorizontalAlignment','center',...
    'VerticalAlignment','bottom')
ax = gca;
ylim([0 ax.YTick(end)+ax.YTick(2)])

saveas(gcf,[newDir filemot(1:end-4) '_ironLoss.fig'])

if debug
    % prepare data for plots about bs, br, am periodicity
    th_bs_plot   = out.SOL.th_bs - (out.SOL.th_bs(1));
    th_plot      = out.SOL.th - (out.SOL.th(1));
    bs_start_idx = 1;
    bs_end_idx   = find(real(out.SOL.bs(1,:)) == 0,1,"first") - 1;
    br_start_idx = bs_end_idx + 1;
    br_end_idx   = find(real(out.SOL.br(1,br_start_idx:end)) == 0,1,"first") + br_start_idx - 2;
    am_start_idx = br_end_idx + 1;
    am_end_idx   = size(out.SOL.am,2);

    % Bs plots
    figure
    figSetting
    subplot(2,1,1)
    plot(th_bs_plot,real(out.SOL.bs(:,floor((bs_start_idx + bs_end_idx)/2))),'DisplayName','x-axis')
    title('Example of stator $B_s$ waveform')
    xlabel('$\theta$ (elt deg)')
    ylabel('Flux density (T)')
    legend
    subplot(2,1,2)
    plot(th_bs_plot,imag(out.SOL.bs(:,floor((bs_start_idx + bs_end_idx)/2))),'DisplayName','y-axis')
    xlabel('$\theta$ (elt deg)')
    ylabel('Flux density (T)')
    legend
    saveas(gcf,[newDir filemot(1:end-4) '_BsPeriodicity.fig'])

    % Br plots
    figure
    figSetting
    subplot(2,1,1)
    plot(th_plot,real(out.SOL.br(:,floor((br_start_idx + br_end_idx)/2))),'DisplayName','x-axis')
    title('Example of rotor $B_r$ waveform')
    xlabel('$\theta$ (elt deg)')
    ylabel('Flux density (T)')
    legend
    subplot(2,1,2)
    plot(th_plot,imag(out.SOL.br(:,floor((br_start_idx + br_end_idx)/2))),'DisplayName','y-axis')
    xlabel('$\theta$ (elt deg)')
    ylabel('Flux density (T)')
    legend
    saveas(gcf,[newDir filemot(1:end-4) '_BrPeriodicity.fig'])

    % Am plot
    figure
    figSetting
    plot(th_plot,out.SOL.am(:,floor((am_start_idx + am_end_idx)/2)))
    title('Example of magnet $A_m$ waveform')
    xlabel('$\theta$ (elt deg)')
    ylabel('Vector potential (Wb/m)')
    saveas(gcf,[newDir filemot(1:end-4) '_AmPeriodicity.fig'])

    % Ppm vs frequency plot
    freq_end_idx = find(out.SOL.freq(2:end,end) == 0,1,"first");
    figure
    figSetting
    stem(out.SOL.freq(1:freq_end_idx,end)/1000,out.SOL.ppm(1:freq_end_idx,end))
    title('Example of magnet losses vs frequency')
    xlabel('Frequency (kHz)')
    ylabel('Magnet losses (W)')
    saveas(gcf,[newDir filemot(1:end-4) '_PMLossVsFreq.fig'])
end
