function [ka,kb,kc,kw,yq] = koilWinding(Q,p,yq,outFile)

% Native, cross-platform MATLAB replacement of koil_syre.exe
%
%   Computes the slot matrices of a symmetrical, balanced, double-layer
%   3-phase winding with Q slots and p pole pairs using the star of slots,
%   reproducing the output of koil_syre.exe (L. Alberti, koil.sourceforge.net)
%   used by SyR-e through MatrixWin.m.
%
%   Inputs
%     Q       number of slots
%     p       number of pole pairs
%     yq      coil pitch in slots (truncated to integer, minimum 1)
%     outFile (optional) path of a koil.m-like file to be written, for
%             backward compatibility with scripts that "run koil.m"
%
%   Outputs
%     ka,kb,kc  1xQ slot matrices (values in {0,+-0.5,+-1}: 0.5 per layer)
%               empty [] if the winding is not feasible (Q/(3t) not integer)
%     kw        fundamental winding factor
%     yq        coil pitch actually used
%
%   Conventions (mutuated from koil_syre.exe):
%     - slot k vector angle: (k-1)*p*2*pi/Q - eps, eps = (2*pi*t/Q)/8, t = gcd(Q,p)
%     - phase x positive sector centred on 2*pi*(x-1)/3, width pi/3; negative sector shifted by pi
%     - each slot in a sector is the "go" side of a coil spanning yq slots

m  = 3;
Q  = round(Q);
p  = round(p);
yq = max(1,fix(yq));

ka = []; kb = []; kc = []; kw = NaN;

t = gcd(Q,p);
if mod(Q,m*t)~=0
    % unfeasible winding: koil_syre.exe writes only the header of koil.m
    if nargin>3, writeKoilFile(outFile,Q,p,[],[],[],kw,yq); end
    return
end

alpha_se = 2*pi/Q*p;          % slot electrical angle
alpha_ph = 2*pi/Q*t;          % angle between adjacent spokes
epsilon  = -alpha_ph/8;       % offset avoiding spokes on sector borders

ang = mod(alpha_se*(0:Q-1)+epsilon,2*pi);   % spoke angles

K = zeros(m,Q);
for ph = 1:m
    c = 2*pi*(ph-1)/m;                       % axis of phase ph
    for sgn = [1 -1]
        cc = c + (sgn<0)*pi;
        d  = mod(ang-cc+pi,2*pi)-pi;         % angular distance in [-pi,pi)
        go = find(abs(d) < pi/m/2);          % slots in the sector
        for s = go
            K(ph,s)                = K(ph,s)                + sgn;  % go side
            K(ph,mod(s-1+yq,Q)+1)  = K(ph,mod(s-1+yq,Q)+1)  - sgn;  % return side
        end
    end
end
K = K/2;                                     % 0.5 per layer

ka = K(1,:);
kb = K(2,:);
kc = K(3,:);

% fundamental winding factor (phase a)
den = sum(abs(ka));
if den>0
    kw = abs(sum(ka.*exp(1j*alpha_se*(0:Q-1))))/den;
end

if nargin>3
    writeKoilFile(outFile,Q,p,ka,kb,kc,kw,yq);
end
end

function writeKoilFile(outFile,Q,p,ka,kb,kc,kw,yq)
fid = fopen(outFile,'w');
if fid<0, error('koilWinding: cannot write %s',outFile); end
fprintf(fid,'%% Data for the winding with Q = %d slots and p = %d pole pairs\n',Q,p);
if ~isempty(ka)
    fprintf(fid,'%% Winding factor:\nkw = %.3e;\n',kw);
    fprintf(fid,'%% Coil pitch:   \nyq = %d;\n\n',yq);
    names = 'abc'; K = [ka;kb;kc];
    for ii=1:3
        fprintf(fid,'%% slot matrix of phase %s. Elements: %d\n',upper(names(ii)),Q);
        fprintf(fid,'k%s = [%s]; \n\n',names(ii),strjoin(arrayfun(@(x) sprintf(' %.1f',x),K(ii,:),'UniformOutput',false),','));
    end
end
fclose(fid);
end
