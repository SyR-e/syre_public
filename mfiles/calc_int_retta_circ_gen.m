% Copyright 2023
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

function [x,y]=calc_int_retta_circ_gen(xc,yc,r,a,b,c)
% 
% [x,y]=calc_int_retta_circ_gen(xc,yc,r,a,b,c)
% 
% Calcola intersezioni tra la circonferenza di centro (xc,yc) e raggio r e
% la retta con equazione a*x+b*y+c=0
% Se non ci sono intersezioni, i risultati hanno anche parte immaginaria

A=1+a^2/b^2;
B=-2*xc+2*a*c/b^2+2*a*yc/b;
C=xc^2+c^2/b^2+yc^2+2*c*yc/b-r^2;

% x=roots([A,B,C]);

x(1,1) = (-B+(B^2-4*A*C)^0.5)/(2*A);
x(2,1) = (-B-(B^2-4*A*C)^0.5)/(2*A);

y=-(a*x+c)/b;