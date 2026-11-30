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

function [FEMMversion] = getFEMMversion(flagDisp)

if nargin()==0
    flagDisp=0;
end

FEMMversion = [];

if exist('femmselect.m','file')
    FEMMversion = '5.0';
elseif exist('openfemm.m','file')
    FEMMversion = '4.2';
end

if flagDisp
    if isempty(FEMMversion)
        disp('FEMM not found')
    else
        disp(['FEMM ' FEMMversion ' detected'])
    end
end
