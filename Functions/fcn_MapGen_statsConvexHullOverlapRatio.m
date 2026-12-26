function [convexHullOverlapRatio, areaOverlap, areaOccupied] = ...
    fcn_MapGen_statsConvexHullOverlapRatio(polytopes, figNum, options)

% fcn_MapGen_statsConvexHullOverlapRatio
% calculates the convex hull of every obstacle, then uses this to find the
% area of the overlap between these hulls relative to the total occupied
% area.
%
% FORMAT:
%
%     [convexHullOverlapRatio, areaOverlap, areaOccupied] = ...
%     fcn_MapGen_statsConvexHullOverlapRatio( polytopes, (FigNum=figNum))
%
% The older form, with the figure number by position, still works. It is kept
% for existing code, and will be removed some day.
%
% INPUTS:
%
%     polytopes: the structure of 'polytopes' type that stores the
%     polytopes to analyze. Polytopes without an area are left out.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot results. Default is [] (no figure).
%      If set to -1, skips any input checking or debugging, no figures will
%      be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     convexHullOverlapRatio: areaOverlap/areaOccupied, or 0 if there are no polytopes
%
%     areaOverlap: the area where two convex hulls overlap, added up over all
%     pairs. So a place where three hulls overlap counts three times, once for
%     each pair, and the ratio can be larger than 1
%
%     areaOccupied: the areas of the polytopes (not of their hulls), added up
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     MATLAB's polyshape object and union object function (method)
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_statsConvexHullOverlapRatio
% for a full test suite.
%
% This function was written 2024_02_23 by Steve Harnett
% Questions or comments? contact sjharnett@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

%
% REVISION HISTORY:
%
% 2024_02_23, Steve Harnett
% - first write of function
% 
% 2025_04_16, Steve Harnett
% - add legend to plotting
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_04_29 by Sean Brennan, sbrennan@psu.edu
% - Fixed script mis-labeling in the docstrings
% 
% 2025_07_15 by Sean Brennan, sbrennan@psu.edu
% - Fixed missing output descriptions in docstrings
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
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Every plotting command names its figure or axes
% - Plots three or more polytopes, and works for one polytope (B028)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Works for an empty map, for a matrix of polytopes (it used only as many as
%   % the longer side), and with polytopes that shrank to nothing
% - Prints its end line in debug mode; the header says what the areas are

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.



% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    polytopes
    figNum = []            % OLD positional 2nd input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:statsConvexHullOverlapRatio:bothForms', ...
        'The figure number was given twice, by position and as FigNum=... Give it once, as FigNum=...');
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given a
% value of -1, which is not a valid figure number.
flag_max_speed = 0;
if isequal(figNum,-1)
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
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
        fcn_MapGen_checkPolytopes(polytopes, 'statsConvexHullOverlapRatio');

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
%See: http://patorjk.com/software/taag/#p=display&f=Big&t=Main
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

% A polytope that shrank to nothing covers nothing, so it is left out
polytopes = reshape(polytopes,1,[]);
if ~isempty(polytopes)
    polytopes = polytopes(arrayfun(@(p) p.area>0 && all(isfinite(p.vertices(:))), polytopes));
end
Npolytopes = numel(polytopes);

% Initialize variables
areaOverlap = 0;
areaOccupied = 0;
conv_hull_polyshapes = repmat(polyshape,1,Npolytopes);

% Loop through the polytopes, adding up area occupied
for ith_polytope = 1:Npolytopes
    this_polytope = polytopes(ith_polytope); % look at one polytope

    these_vertices = this_polytope.vertices(1:(end-1),:); % grab only non-repeating vertices

    % find convex hull of vertices
    k = convhull(these_vertices); 
    convex_hull_vertices = [these_vertices(k,1),these_vertices(k,2)];


    this_conv_hull_polyshape = polyshape(convex_hull_vertices); % convert it to matlab polyshape
    conv_hull_polyshapes(ith_polytope) = this_conv_hull_polyshape; 
    areaOccupied = areaOccupied + this_polytope.area;
end

% Look at overlap by intersecting the convex hulls with each other
NumOverlaps = ((Npolytopes-1)+1)/2 * (Npolytopes-1);
overlap_polyshapes = repmat(polyshape,1,NumOverlaps); % empty for one polytope
Noverlaps = 0;
for ith_polytope = 1:Npolytopes-1
    % if we checked 1,2 we don't need to check 2,1 so ignore j<i
    % also don't want to check j=i because there is meaningless overlap
    for jth_overlap = (ith_polytope+1):Npolytopes
        overlap_polyshape = intersect(conv_hull_polyshapes(ith_polytope),conv_hull_polyshapes(jth_overlap));  

        Noverlaps = Noverlaps + 1;
        overlap_polyshapes(Noverlaps) = overlap_polyshape; 

        areaOverlap = areaOverlap + area(overlap_polyshape);
    end
end

% Calculate overlap ratio
if 0==Npolytopes
    convexHullOverlapRatio = 0; % nothing overlaps
else
    convexHullOverlapRatio = areaOverlap/areaOccupied;
end

%% Plot the results (for debugging)?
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

    % Prep the figure
    figHandle = figure(figNum);
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',figHandle);
    end
    hold(axesHandle,'on');
    box(axesHandle,'on');
 
    % Loop through the polytopes, shading them
    for ith_polytope = 1:Npolytopes
        this_polytope = polytopes(ith_polytope); % look at one polytope
        this_conv_hull_polyshape = conv_hull_polyshapes(ith_polytope);

        h_fill = fill(axesHandle, this_polytope.vertices(:,1)',this_polytope.vertices(:,2),[0 0 1],'FaceAlpha',1);
        if ith_polytope == 1
            set(h_fill,'DisplayName',sprintf('Obstacles, Area: %.3f',areaOccupied));
        else
            set(h_fill,'HandleVisibility','off');
        end

        h_plot = plot(axesHandle, this_conv_hull_polyshape,'FaceColor','green','FaceAlpha',0.2);
        if ith_polytope == 1
            set(h_plot,'DisplayName','Convex hull of obstacles'); 
        else
            set(h_plot,'HandleVisibility','off');
        end

    end

    for ith_overlap = 1:length(overlap_polyshapes)
        h_overlap = plot(axesHandle, overlap_polyshapes(ith_overlap),'FaceColor','red');
        if 1==ith_overlap
            set(h_overlap,'DisplayName',sprintf('Overlap, Area: %.3f, ratio: %.3f',areaOverlap,convexHullOverlapRatio));
        else
            set(h_overlap,'HandleVisibility','off');
        end
    end

    if Npolytopes>0
        legend(axesHandle, 'Interpreter','none');
    end

end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends the function
