% Copyright 2020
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

function out = checkReleases()

out=1;

clc

disp('-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-')
disp('Check minimum release requirements')
disp('-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-')

% Matlab
disp('Check MATLAB release...')
disp('   minimum requirement      : 2023b (23.2) released 18-Jul-2023')
disp('   suggested release        : 2026b (26.2) released 22-May-2026')

tmp = ver('matlab');
vMatlab = eval(tmp.Version);
vMatlabDate = datetime(tmp.Date,'Locale','en_US');

disp(['   installed MATLAB release : ' tmp.Release(3:end-1) ' (' tmp.Version ') released ' tmp.Date])

if usejava('desktop')
    disp('   active MATLAB session    : Desktop');
else
    disp('   active MATLAB session    : Online');
end

if vMatlabDate>=datetime('24-May-2018','Locale','en_US')
    disp('(v) MATLAB release OK')
else
    disp('(x) MATLAB release too old. Some compatibility issues may arise')
    out = 0;
end

disp('-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-')

% FEMM

disp('Check FEMM version...')
disp('   minimum requirement      : FEMM 4.2 (25Feb2018)')
disp('   suggested release        : FEMM 5.0 (25Feb2018)')

FEMMversion = getFEMMversion(0);

if isempty(FEMMversion)
    disp('(x) FEMM not installed. Limited operation')
    out = 0;
else
    disp(['(v) FEMM version OK (FEMM ' FEMMversion ')'])
end

disp('-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-')

% Parallel computing toolbox
disp('Parallel Computing Toolbox check...')
ppState = parallelComputingCheck(0);

if ppState<0
    disp('(x) Parallel Computing Toolbox not available')
else
    disp('(v) Parallel Computing Toolbox available')
end

disp('-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-')

% CF Toolbox
disp('Curve Fitting Toolbox check...')
flag=0;

test = ver();
for ii=1:length(test)
    if strcmp(test(ii).Name,'Curve Fitting Toolbox')
        flag=1;
    end
end

if ~flag
    disp('(x) Curve Fitting Toolbox not available')
else
    disp('(v) Curve Fitting Toolbox available')
end

disp('-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-')

% PDE Toolbox
disp('PDE Toolbox check...')
flag=0;

for ii=1:length(test)
    if strcmp(test(ii).Name,'Partial Differential Equation Toolbox')
        flag=1;
    end
end

if ~flag
    disp('(x) PDE Toolbox not available')
else
    disp('(v) PDE Toolbox available')
end

disp('-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-')

% Statistics and Machine Learning Toolbox
disp('Statistics and Machine Learning Toolbox check...')
flag=0;

for ii=1:length(test)
    if strcmp(test(ii).Name,'Statistics and Machine Learning Toolbox')
        flag=1;
    end
end

if ~flag
    disp('(x) Statistics and Machine Learning Toolbox not available')
else
    disp('(v) Statistics and Machine Learning Toolbox available')
end

disp('-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-')

% Simulink
disp('Simulink/Simscape check...')
flag=0;

for ii=1:length(test)
    if strcmp(test(ii).Name,'Simulink')
        flag=1;
    end
end
if ~flag
    disp('(x) Simulink not available')
else
    disp('(v) Simulink available')
end

flag=0;
for ii=1:length(test)
    if strcmp(test(ii).Name,'Simscape')
        flag=1;
    end
end
if ~flag
    disp('(x) Simscape not available')
else
    disp('(v) Simscape available')
end

flag=0;
for ii=1:length(test)
    if strcmp(test(ii).Name,'Simscape Electrical')
        flag=1;
    end
end
if ~flag
    disp('(x) Simscape Electrical not available')
else
    disp('(v) Simscape Electrical available')
end

disp('-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-')

% if out
%     disp('Minimum requirements fulfilled')
% else
%     disp('Minimum requirements NOT fulfilled!')
% end
% 
% disp('-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-o-')

if nargout==0
    clear out
end

