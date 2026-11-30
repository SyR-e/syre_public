% Copyright 2026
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

function [angSpan,notTestedWarning] = calcAngSpanIronLossSyre(Nslot,PolePairs)

q = Nslot/(2*PolePairs)/3;
notTestedWarning = false;
if q >= 1 % distributed windings
    if mod(q,1) == 0 % integer q
        BrAm_Periodicity = 60;
    else % fractional q
        BrAm_Periodicity = 120;
    end
else % concentrated windings
    n = -log2(q);
    tol = 1e-12;
    if q > 0 && abs(n - round(n)) < tol && round(n) >= 1 % q = {0.5, 0.25, 0.125, ...}
        BrAm_Periodicity = 60/q;
    elseif Nslot == 18 % 18S8P,18S10P,18S14P,18S16P
        BrAm_Periodicity = 60*PolePairs;
        if ~ismember(PolePairs,[4 5 7 8])
            notTestedWarning = true;
        end
    elseif Nslot == 9 % 9S4P,9S8P,9S10P
        BrAm_Periodicity = 360;
        if ~ismember(PolePairs,[2 4 5])
            notTestedWarning = true;
        end
    else % 6S10P,12S10P,24S10P
        BrAm_Periodicity = 300;
        if ~((Nslot == 6 && PolePairs == 5) || (Nslot == 12 && PolePairs == 5) || (Nslot == 24 && PolePairs == 5))
            notTestedWarning = true;
        end
    end
end
angSpan = BrAm_Periodicity*ceil(180/BrAm_Periodicity);

end
