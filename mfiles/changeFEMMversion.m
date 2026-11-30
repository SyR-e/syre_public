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

function [out] = changeFEMMversion(FEMMversion)

% out=0;

if strcmp(FEMMversion,'4.2')
    if ~ispc
        out=-1;
        disp('FEMM 4.2 not available for non-Windows systems')
    else
        FEMMpath = fileparts(which('femmselect.m'));
        if ~isempty(FEMMpath)
            rmpath(FEMMpath);
        end
        addpath('C:\femm42\mfiles');
        if exist('openfemm.m','file')
            out=1;
            disp('FEMM 4.2 ready to be used')
        elseif ~isempty(FEMMpath)
            addpath(FEMMpath)
            out=0;
            disp('FEMM 4.2 not found. Restored previous path')
        else
            out=0;
            disp('FEMM 4.2 not found. Add it manually to the path')
        end
    end
else
    FEMMpath = fileparts(which('openfemm.m'));
    if ~isempty(FEMMpath)
        rmpath(FEMMpath);
    end
    if ispc
        addpath('C:\femm-qt\mfiles')
    elseif ismac
        addpath('/Applications/femm_gui.app/Contents/Resources/bindings/mfiles');
    end
    if exist('femmselect.m','file')
        out=1;
        disp('FEMM 5.0 ready to be used')
    elseif ~isempty(FEMMpath)
        addpath(FEMMpath)
        out=0;
        disp('FEMM 5.0 not found. Restored previous path')
    else
        out=0;
        disp('FEMM 5.0 not found. Add it manually to the path')
    end
end

if nargout()==0
    clear out
end