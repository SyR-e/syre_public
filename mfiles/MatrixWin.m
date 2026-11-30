function [MatrixWin] = MatrixWin(Q1,p,q,method)

%%======== MATRIX OF WINDINGS =============================================
%% This function take the vectors of koil and transform it in a matrix,
%% which is used in Syre
%%
%% optional methods:
%%   'matlab' (default) native MATLAB star of slots (koilWinding.m),
%%            works on Windows, macOS and Linux
%%   'exe'    legacy koil_syre.exe (Windows only), kept for cross-checking
%%=========================================================================

if nargin<4 || isempty(method)
    method = 'matlab';
end
if strcmpi(method,'exe') && ~ispc
    warning('MatrixWin: koil_syre.exe is available on Windows only. Using koilWinding.m')
    method = 'matlab';
end

% same coil pitch passed to the exe: num2str(3*q) then integer part
yq = fix(str2double(num2str(3*q)));

[ka,kb,kc] = callKoil(Q1,p,yq,method);

m = 3; % number of phases
if isempty(ka)
    [ka,kb,kc] = callKoil(6*p,p,3,method);
    warning('Winding not set properly!!!')
end
[~,Q] = size(ka); % size of ka
MatrixWin = zeros(2,Q); % matrix of Syre
k = zeros(3,Q); % union of matrices of koil
k = [ka;kb;kc]; % union of matrices of koil
c = 0; % flag true or false for build MatrixWin
for i = 1 : 1 : Q
    for j = 1 : 1 : m
        if j == 1
            if abs(k(j,i)) == 1
                MatrixWin(1,i) = j*sign((k(j,i)));
                MatrixWin(2,i) = j*sign((k(j,i)));
            elseif abs(k(j,i)) == 0.5
                MatrixWin(1,i) = j*sign((k(j,i)));
            end
        elseif j == 3
            if abs(k(j,i)) == 1
                MatrixWin(1,i) = j*sign((k(j,i)));
                MatrixWin(2,i) = j*sign((k(j,i)));
            elseif abs(k(j,i)) == 0.5
                MatrixWin(2,i) = j*sign((k(j,i)));
            end
        else
            if abs(k(j,i)) == 1
                MatrixWin(1,i) = j*sign((k(j,i)));
                MatrixWin(2,i) = j*sign((k(j,i)));
            elseif abs(k(j,i)) == 0.5
                if abs(k(j+1,i)) ~= 0
                    MatrixWin(1,i) = j*sign((k(j,i)));
                else
                    MatrixWin(2,i) = j*sign((k(j,i)));
                end
            end    
        end
    end
end





end

function [ka,kb,kc] = callKoil(Q,p,yq,method)
switch lower(method)
    case 'exe'
        koilPath = fullfile(fileparts(which('syre.png')),'koil');
        oldPath  = cd(koilPath);
        if exist('koil.m','file'), delete('koil.m'); end
        system(['koil_syre.exe',' ',num2str(Q),' ',num2str(p),' ',num2str(yq)]);
        clear ka kb kc
        run(fullfile(koilPath,'koil.m'));
        cd(oldPath);
        if ~exist('ka','var')
            ka = []; kb = []; kc = [];
        end
    otherwise
        [ka,kb,kc] = koilWinding(Q,p,yq);
end
end
