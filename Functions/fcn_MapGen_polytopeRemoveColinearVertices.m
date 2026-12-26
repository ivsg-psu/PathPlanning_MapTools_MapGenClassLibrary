function cleanedVertices = fcn_MapGen_polytopeRemoveColinearVertices(inputVertices, figNum, options)
% fcn_MapGen_polytopeRemoveColinearVertices
% Given a set of vertices that may have multiple points in a line on the
% same edge, this function returns an equivalent polytope with no repeats
% on any edge.
%
% FORMAT:
% 
%     cleanedVertices = fcn_MapGen_polytopeRemoveColinearVertices(inputVertices, (FigNum=figNum))
%
%     The older form, with figNum as the last input by position, still works.
%     It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     inputVertices: an Nx2 matrix of [x y] vertices
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     cleanedVertices: an Mx2 matrix of [x y] points, where no vertices
%     are repeated. A point counts as on a straight edge, or as a repeat,
%     if it is within 1e-7 times the polytope's size. If all points are on
%     one line, the output is empty.
%
% DEPENDENCIES:
% 
%     (none outside base MATLAB)
% 
% EXAMPLES:
%      
% For additional examples, see:
% script_test_fcn_MapGen_polytopeRemoveColinearVertices
%
% This function was written on 2021_08_02 by S. Brennan
% Questions or comments? sbrennan@psu.edu 
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021_08_03 by Sean Brennan, sbrennan@psu.edu
% - first write of code
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_17 by Sean Brennan, sbrennan@psu.edu
% - standardized Debugging and Input checks area, Inputs area
% - made codes use MAX_NARGIN definition at top of code, narginchk
% - made plotting flag_do_plots and code consistent across all functions
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The figure number can be given by name, FigNum=3; the older form still
%   % works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Plots by handle; layout follows the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The size and place of the polytope no longer matter: the tolerance is a
%   % fraction of its size. Small polytopes lost corners, large ones kept
%   % points on straight sides (B031)
% - The corners keep their original numbers, not rounded to 7 decimals
% - Refuses infinite corners, which were left out without a word

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    inputVertices
    figNum = []            % OLD positional 2nd input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopeRemoveColinearVertices:bothForms', ...
        'The figure number was given twice, by position and as FigNum=... Give it once, as FigNum=...');
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given a
% value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(figNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS");
    MATLABFLAG_MAPGEN_FLAG_DO_DEBUG = getenv("MATLABFLAG_MAPGEN_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_MAPGEN_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_MAPGEN_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_MAPGEN_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_figNum = 999978; %#ok<NASGU>
end


%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if (0==flag_max_speed)
    if 1 == flag_check_inputs

        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the inputVertices input: at least 1 row and 2 columns of numbers, [x y]
        if ~isnumeric(inputVertices) || ~ismatrix(inputVertices) || isempty(inputVertices) || size(inputVertices,2)~=2 || ~all(isfinite(inputVertices),'all')
            error('MapGen:polytopeRemoveColinearVertices:badInputVertices', ...
                'inputVertices must have at least 1 row and 2 columns of numbers, [x y], with no NaN or Inf.');
        end

    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && ~isempty(figNum)
    flag_do_plots = 1;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% Work on a copy that is moved to the origin and scaled to a size of 1, so
% that the tolerance means the same for a polytope of any size and place.
% The output keeps the original numbers of the corners.
originalVertices = double(inputVertices);
lowCorner = min(originalVertices,[],1);
polytopeSize = max(max(originalVertices,[],1)-lowCorner);
if 0==polytopeSize
    polytopeSize = 1; % All points are at one place
end

% A point is "on a straight line" if it is less than this from the line, as
% a fraction of the polytope's size. Far from the origin, such as UTM
% meters, the numbers themselves can be coarser than that.
numberSpacing = eps(max(abs(originalVertices),[],'all'))/polytopeSize;
tolerance = max(1E-7, 4*numberSpacing);
scaledVertices = (originalVertices-lowCorner)/polytopeSize;

% Remove repeats
[~,uniqueIndices] = unique(round(scaledVertices/tolerance),'rows','stable');
scaledVertices = scaledVertices(uniqueIndices,:);
Npoints = size(scaledVertices,1);

% Start at the point farthest from the middle: that is always a true corner
fromMiddle = scaledVertices - mean(scaledVertices,1);
[~,startPoint] = max(sum(fromMiddle.^2,2));

% Walk around the polytope. A point is left out if it, and all points left
% out since the last corner, are on the line from that corner to the next
% point. (Looking only at the two neighbors would remove a whole circle of
% many points, since each one is almost on the line between its neighbors)
flagIsCorner = false(Npoints,1);
flagIsCorner(startPoint) = true;
order = [startPoint:Npoints, 1:startPoint]'; % ends where it starts
lastCorner = 1; % its place in the list called order
for ith_point = 2:Npoints
    cornerPoint = scaledVertices(order(lastCorner),:);
    lineVector  = scaledVertices(order(ith_point+1),:) - cornerPoint;
    pointVectors = scaledVertices(order(lastCorner+1:ith_point),:) - cornerPoint;
    lineLength = hypot(lineVector(1),lineVector(2));
    if lineLength>tolerance
        distances = abs(lineVector(1)*pointVectors(:,2) - lineVector(2)*pointVectors(:,1))/lineLength;
    else
        distances = hypot(pointVectors(:,1),pointVectors(:,2)); % the line is only a point
    end
    if any(distances>tolerance)
        flagIsCorner(order(ith_point)) = true;
        lastCorner = ith_point;
    end
end

% Points that are all on one line have no corners
if nnz(flagIsCorner)<3
    flagIsCorner(:) = false;
end

% Final polytope, in the order of the input
cleanedVertices = inputVertices(uniqueIndices(flagIsCorner),:);


%% Plot results?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _                 
%  |  __ \     | |                
%  | |  | | ___| |__  _   _  __ _ 
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/ 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_do_plots
    figHandle = figure(figNum);
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    hold(axesHandle,'on');
    axis(axesHandle,'equal');
    
    % Plot the input vertices
    plot(axesHandle,inputVertices(:,1),inputVertices(:,2),'r.-','MarkerSize',20,'DisplayName','inputVerticies');
    
    % Plot the cropped_vertices
    plot(axesHandle,cleanedVertices(:,1),cleanedVertices(:,2),'ko','MarkerSize',10,'DisplayName','cleanedVertices');

    legend(axesHandle,'Interpreter','none','Location','best');

end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file); 
end

end % Ends function


