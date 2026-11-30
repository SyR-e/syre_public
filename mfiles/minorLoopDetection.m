% Copyright 2020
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

function [major,minor] = minorLoopDetection(x,y,debug)

% ============================================================
% MINOR LOOP DETECTION
%
% Input:
%   x, y : numeric vectors describing one periodic waveform
%
% Output:
%   major.y       : vector containing all values belonging
%                   to the major loop
%
%   minor(mm).y   : vector containing the values belonging
%                   to the mm-th minor loop
%
% ============================================================

if nargin == 2
    debug = 0;
end


%% ------------------------------------------------------------
% 1. Ensure row vectors
% ------------------------------------------------------------

x = reshape(x, [1, numel(x)]);
y = reshape(y, [1, numel(y)]);

if numel(x) ~= numel(y)
    error('x and y must have the same number of elements.');
end

if numel(y) < 3
    error('The waveform must contain at least 3 samples.');
end


%% ------------------------------------------------------------
% 2. Remove x offset
% ------------------------------------------------------------

x = x - x(1);

dx = diff(x(1:2));


%% ------------------------------------------------------------
% 3. Start waveform from the minimum value of y
% ------------------------------------------------------------

index = 1:numel(y);

iMin = index(y == min(y));
iMin = iMin(1);

y = [y(iMin:end) y(1:iMin-1)];
% x = [x(iMin:end) x(1:iMin-1)];

if debug
    figure();
    figSetting(16,16);
    hax = axes('OuterPosition',[0 0 1 1]);
    set(gca,'XLim',[0 360],'XTick',0:60:360);
    set(gca,'GridAlpha',1);
    plot(hax,x,y,'-o','DisplayName','$y = f(x)$');
    legend('show','Location','northeastoutside');
end


%% ------------------------------------------------------------
% 4. Calculate stationary points
%
% dS:
%   +1 / -1  -> stationary point
%   0        -> ordinary point
%
% The first value of y is always ignored as stationary point.
% ------------------------------------------------------------

yTmp = [y(end) y y(1)];

dS = sign(diff(sign(diff(yTmp))));

index = 1:numel(y);

% Maximum and minimum indexes
iMax = index(y == max(y));

iMax = iMax(1);

if debug
    stem(hax,x,dS,'-o','LineWidth',1.5,'DisplayName','$d\Delta$')
end

%% ------------------------------------------------------------
% 5. dS and iD, as in the original code
% ------------------------------------------------------------


iD = index(dS ~= 0);

% The first sample must never be considered a stationary point
iD(iD == 1) = [];

% The max y sample must never be considered a stationary point
iD(iD == iMax) = [];


%% ------------------------------------------------------------
% 6. Initialize output structures
% ------------------------------------------------------------

major = struct('y', []);
minor = struct('y', []);

mm = 0;


%% ------------------------------------------------------------
% 7. State variables
% ------------------------------------------------------------

% Current position in the waveform
ii = 1;

% Initially we are in the major loop
inMajor = true;

% Last value belonging to the major loop.
%
% This is the reference value used by COND.
lastMajorValue = y(1);

% Stationary point that caused the transition
% from major to minor.
iStationary1 = [];


%% ------------------------------------------------------------
% 8. Main detection loop
% ------------------------------------------------------------

while ii <= numel(y)

    %% ========================================================
    % MAJOR LOOP
    % =========================================================

    if inMajor

        % Add current value to major loop
        major.y(end + 1) = y(ii);

        if debug
            plot(hax,x(ii),y(ii),'go','DisplayName','major loop')
        end

        % Update last major value
        lastMajorValue = y(ii);

        % Look for the next stationary point.
        %
        % The first value (ii = 1) is explicitly ignored.
        stationaryIdx = iD(iD > ii);

        if isempty(stationaryIdx)

            major.y = [major.y y(ii+1:end)];

            if debug
                plot(hax,x(ii+1:end),y(ii+1:end),'go','DisplayName','major loop')
            end

            % No more stationary points -> waveform finished
            break;
        end

        % First stationary point encountered
        iStationary1 = stationaryIdx(1);

        % It belongs to the major loop.
        %
        % If we have not reached it yet, append all samples
        % up to and including this stationary point.
        if ii < iStationary1

            major.y = [major.y y(ii+1:iStationary1)];

            if debug
                plot(hax,x(ii+1:iStationary1),y(ii+1:iStationary1),'go','DisplayName','major loop')
            end

        end

        % Update the last value belonging to major
        lastMajorValue = y(iStationary1);

        % Move to the sample immediately after stationary point 1
        ii = iStationary1 + 1;

        % If there is no sample after it, we are finished
        if ii > numel(y)
            break;
        end

        % Find the next stationary point having opposite sign
        oppositeIdx = iD( ...
            iD >= ii & ...
            dS(iD) == -dS(iStationary1) );

        if isempty(oppositeIdx)

            % No opposite stationary point exists.
            % Everything remaining belongs to the major loop.
            major.y = [major.y y(ii:end)];

            if debug
                plot(hax,x(ii:end),y(ii:end),'go','DisplayName','major loop')
            end

            break;
        end

        iStationary2 = oppositeIdx(1);

        % ----------------------------------------------------
        % The minor loop starts immediately AFTER stationary
        % point 1 and includes stationary point 2.
        % ----------------------------------------------------

        mm = mm + 1;

        minor(mm).y = [lastMajorValue y(ii:iStationary2)];

        if debug
            plot(hax,x(ii-1:iStationary2),y(ii-1:iStationary2),'rx','DisplayName','minor loops')
        end

        % Move to stationary point 2
        ii = iStationary2;

        % Change state
        inMajor = false;

    end


    %% ========================================================
    % MINOR LOOP
    % =========================================================

    if ~inMajor

        % We start checking COND from the sample after
        % stationary point 2.
        ii = ii + 1;

        minorClosed = false;

        while ii <= numel(y)

            % ------------------------------------------------
            % Determine which side of the maximum we are on.
            %
            % BEFORE iMax:
            %     COND = y(ii) > lastMajorValue
            %
            % AFTER iMax:
            %     COND = y(ii) < lastMajorValue
            % ------------------------------------------------

            if ii < iMax

                cond = y(ii) > lastMajorValue;

            else

                cond = y(ii) < lastMajorValue;

            end


            % ------------------------------------------------
            % Check whether current point is stationary
            % ------------------------------------------------

            isStationary = dS(ii) ~= 0;

            % ------------------------------------------------
            % The maximum belongs to both the minor loop and
            % the major loop.
            %
            % Close the minor loop at iMax, but do not
            % increment ii, so that the major-loop state
            % processes the same point again.
            % ------------------------------------------------
            
            if ii == iMax
            
                minor(mm).y(end + 1) = y(ii);

                if debug
                    plot(hax,x(ii),y(ii),'rx','DisplayName','minor loops')
                end
            
                minorClosed = true;
                inMajor = true;
            
                break;
            
            end

            % ------------------------------------------------
            % COND satisfied
            % ------------------------------------------------

            if cond

                % ------------------------------------------------
                % Exception:
                %
                % If the COND point is stationary, it remains
                % part of the currently open minor loop.
                %
                % Therefore DO NOT close the minor loop.
                % ------------------------------------------------

                if isStationary

                    % Keep the current minor loop open until the next
                    % stationary point with the opposite sign is found.
                    stationarySign = dS(ii);

                    minor(mm).y(end + 1) = y(ii);

                    if debug
                        plot(hax,x(ii),y(ii),'rx','DisplayName','minor loops')
                    end

                    ii = ii + 1;

                    while ii <= numel(y)

                        minor(mm).y(end + 1) = y(ii);

                        if debug
                            plot(hax,x(ii),y(ii),'rx','DisplayName','minor loops')
                        end

                        if dS(ii) == -stationarySign
                            ii = ii + 1;
                            break;
                        end

                        ii = ii + 1;

                    end

                    continue;

                end


                % ------------------------------------------------
                % COND point is NOT stationary.
                %
                % Therefore this point belongs to the major loop.
                %
                % The minor loop is closed immediately BEFORE
                % this point.
                % ------------------------------------------------

                minor(mm).y(end + 1) = y(ii);

                if debug
                    plot(hax,x(ii),y(ii),'rx','DisplayName','minor loops')
                end

                minorClosed = true;

                inMajor = true;

                % Current point is the first point of the
                % new major-loop segment.
                break;

            end


            % ------------------------------------------------
            % COND not satisfied:
            % current point remains inside the minor loop.
            % ------------------------------------------------

            minor(mm).y(end + 1) = y(ii);

            if debug
                plot(hax,x(ii),y(ii),'rx','DisplayName','minor loops')
            end

            ii = ii + 1;

        end


        % ----------------------------------------------------
        % If the minor loop was closed, do NOT increment ii.
        %
        % The current sample is the first sample of the new
        % major-loop segment and must therefore be processed
        % by the MAJOR state.
        % ----------------------------------------------------

        if minorClosed

            continue;

        else

            % End of waveform reached while still inside
            % a minor loop.
            break;

        end

    end

end

major.x = (0:1:length(major.y)-1)*dx;

if ~exist('minor','var')
    minor.x = [];
    minor.y = [];
end
if length(minor)>1
    for ii=1:length(minor)
        minor(ii).x = (0:1:length(minor(ii).y)-1)*dx;
    end
else
    if ~isempty(minor.y)
        for ii=1:length(minor)
            minor(ii).x = (0:1:length(minor(ii).y)-1)*dx;
        end
    else
        minor.x = [];
    end
end

% debug AM: remove empty elements of minor struct
idx = arrayfun(@(s) isempty(s.y), minor);
minor(idx) = [];

% debug AM: remove scalar elements of minor struct
idx = arrayfun(@(s) isscalar(s.y), minor);
minor(idx) = [];

% debug AM: ensure at least one empty element
if numel(minor) == 0
    minor(1).x = [];
    minor(1).y = [];
end

end