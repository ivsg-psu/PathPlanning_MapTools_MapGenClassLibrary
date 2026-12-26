function trimmedPolytopes = fcn_MapGen_polytopesDeleteByAABB(polytopes, boundingBox, figNum, options)
% fcn_MapGen_polytopesDeleteByAABB removes polytopes that extend
% beyond the boundaries specified
%
% FORMAT:
%
% trimmedPolytopes = fcn_MapGen_polytopesDeleteByAABB( polytopes, boundingBox, (FigNum=figNum))
%
% The older form, with the figure number by position, (figNum), still
% works. It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     polytopes: the original polytopes with the same fields as trimmedPolytopes
%
%     boundingBox: a 1 x 4 matrix of [xlow ylow xhigh yhigh] (e.g. in AABB
%     style), in which all the polytopes must exist within these
%     boundaries. Polytopes outside or crossing any boundary are deleted. A
%     polytope inside the box that touches a boundary is kept.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     trimmedPolytopes: a 1-by-n seven field structure of polytopes within the
%     boundaries, where n <= number of polytopes with fields:
%     vertices: a m+1-by-2 matrix of xy points with row1 = rowm+1, where m is
%     the number of the individual polytope vertices
%     xv: a 1-by-m vector of vertice x-coordinates
%     yv: a 1-by-m vector of vertice y-coordinates
%     distances: a 1-by-m vector of perimeter distances from one point to the
%     next point, distances(i) = distance from vertices(i) to vertices(i+1)
%     mean: centroid xy coordinate of the polytope
%     area: area of the polytope
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_plotPolytopes
%
% EXAMPLES:
%
% For examples, see: script_test_fcn_MapGen_polytopesDeleteByAABB
%
% This function was written on 2019_06_13 by Seth Tau
% Questions or comments? sat5340@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021-06-06 by Sean Brennan, sbrennan@psu.edu
% - rewrote function from fc_polytope_editing_remove_edge_polytopes
% - added a test script
% 
% 2021-06-10 by Sean Brennan, sbrennan@psu.edu
% - updated comments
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
% 2025_07_26 by Sean Brennan, sbrennan@psu.edu
% - fixed fcn_MapGen_polytopeCropEdges
%   % renamed 
%   % to fcn_MapGen_polytopesDeleteByAABB, for consistency
%   % changed input to AABB style, for consistency
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Updated rev history to be in Markdown format
% - Replaced fig_+num with figNum
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs without DebugTools: with MATLAB's own functions, and
%   % fcn_MapGen_checkPolytopes
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Accepts polytopes that lack some of the fields, such as stored map 8, and
%   % an empty array of polytopes
% - Header: a polytope that only touches the box from inside is kept, as the
%   % code always did. It said that such a polytope is deleted

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    polytopes
    boundingBox
    figNum = []            % OLD positional last input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopesDeleteByAABB:bothForms', ...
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

        % Check the polytopes input
        fcn_MapGen_checkPolytopes(polytopes, 'polytopesDeleteByAABB');

        % Check the boundingBox input: 1 row of 4 numbers
        if ~isnumeric(boundingBox) || ~isequal(size(boundingBox),[1 4]) || any(isnan(boundingBox))
            error('MapGen:polytopesDeleteByAABB:badBoundingBox', ...
                'boundingBox must be 1 row of 4 numbers, [xmin ymin xmax ymax], with no NaN.');
        end

    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && ~isempty(figNum)
    flag_do_plots = 1;
end

%% Start of main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

xlow = boundingBox(1,1);
ylow = boundingBox(1,2);
xhigh = boundingBox(1,3);
yhigh = boundingBox(1,4);

Npolys = length(polytopes);

flagsKeep = false(1,Npolys); % which polytopes to keep
for poly = 1:Npolys % check each polytope within polytopes
    xv = polytopes(poly).xv;
    yv = polytopes(poly).yv;
    if sum((xv<xlow)+(xv>xhigh)+(yv<ylow)+(yv>yhigh))==0 % if the x or y vertices are inside of the bounds
        flagsKeep(poly) = true;
    end
end

trimmedPolytopes = reshape(polytopes(flagsKeep),1,[]); % Save only the ones inside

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
    axesHandle = figHandle.CurrentAxes; % uses the axes already there, if any
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    hold(axesHandle,'on');

    % Plot the input polytopes in red
    % fcn_MapGen_OLD_plotPolytopes(polytopes,figNum,'r',2,[xlow xhigh ylow yhigh]);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [1 0 0];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat),(fillFormat),(figNum)); 
    set(h_plot,'DisplayName','polytopes');

    % Plot the bounding box in black
    boxVertices = [...
        boundingBox(1,1) boundingBox(1,2);
        boundingBox(1,3) boundingBox(1,2);
        boundingBox(1,3) boundingBox(1,4);
        boundingBox(1,1) boundingBox(1,4);
        boundingBox(1,1) boundingBox(1,2)];
    plot(axesHandle,boxVertices(:,1),boxVertices(:,2),'k-','LineWidth',3,'DisplayName','boundingBox');
    
    % plot the tiled_polytopes in blue
    % fcn_MapGen_OLD_plotPolytopes(trimmedPolytopes,figNum,'b',2,[xlow xhigh ylow yhigh]);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(trimmedPolytopes, (plotFormat), (fillFormat), (figNum)); 
    set(h_plot,'DisplayName','trimmedPolytopes');

    legend(axesHandle,'Interpreter','none','Location','best');

end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end


end % Ends the function



