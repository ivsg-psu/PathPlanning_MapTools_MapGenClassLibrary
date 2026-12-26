function flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, figNum, options)
% fcn_MapGen_polytopesFlattenMap
% Given a structure array of polytopes that may overlap and/or be concave,
% return a structure array of equivalent polytopes with overlapping regions
% broken into new polytopes with traversal cost equal to the sum of the
% traversal costs of the overlapping polytopes that created the region
% additionally all polytopes will be broken up into triangles to enforce
% convexity
%
% FORMAT:
% flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes, (FigNum=figNum))
%
% The older form, with the figure number by position, (figNum), still
% works. It is kept for existing code, and will be removed some day.
%
% INPUTS:
%     polytopes - the initial polytope field, potentially containing concave
%       and/or overlapping polytopes
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%
%     flattened_polytopes - a polytope field with neither overlapping nor
%       concave polytopes, that is equivalent to the oroginal polytope field.
%       A polytope that overlaps no other comes back as it was. Pieces
%       with an area under 1e-10 are left out
%
% DEPENDENCIES:
%
%     fcn_MapGen_polytopesFillFieldsFromVertices
%     fcn_MapGen_plotPolytopes
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_polytopesFlattenMap.m
% for a full test suite.
%
% Questions or comments? contact sjh6473@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021_10_07
% - first written by Steve Harnett
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - typo fixes in test script name
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% - fixed call to fcn_MapGen_polytopesFillFieldsFromVertices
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
% - Fixed B006: works without a figure number (none, [] or -1), with
%   % polytopes that overlap, and with loaded maps whose polytopes have
%   % other fields than MapGen fills in
% - The polytopes are first cut into regions, then the regions into
%   % triangles. Before, triangles were cut into triangles again and again,
%   % which counted some costs twice and could take minutes
% - Costs are set here, not by the deprecated
%   % fcn_polytope_editing_set_all_costs
% - Plots only into figure figNum (it also cleared figures 1 and 2), and
%   % only if a figure number is given
% - Removed the commented-out trial code at the end of the file
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, FigNum=3; the older form still works
% - Corrected the dependencies in the header
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Works with column arrays in which some polytopes overlap and others do
%   % not, and gives an empty map back for an empty one
% - An overlapping polytope without a cost gives an error that says so
% - The Mapping Toolbox is no longer needed

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    polytopes
    figNum = []            % OLD positional last input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopesFlattenMap:bothForms', ...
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

        % The polytopes are not checked, as before: this function also takes
        % maps whose polytopes have other fields than MapGen fills in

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

% An empty map stays as it is
if isempty(polytopes)
    flattened_polytopes = polytopes;
    return
end

% The polytopes as given, kept for the plot
original_polytopes = polytopes;

% Which polytopes overlap another one? Neighbors that only touch can be
% reported as overlapping, because of rounding, so the overlap must have a
% real area
smallest_area = 1e-10;
polyshapes = fcn_INTERNAL_convertToPolyshapes(polytopes);
overlap_truth_table = overlaps(polyshapes);
flags_overlapping = false(1,length(polytopes));
[r, c] = find(triu(overlap_truth_table,1));
for ith_pair = 1:length(r)
    if area(intersect(polyshapes(r(ith_pair)),polyshapes(c(ith_pair)))) > smallest_area
        flags_overlapping([r(ith_pair) c(ith_pair)]) = true;
    end
end

% Cut the overlapping polytopes into regions that do not overlap, adding one
% polytope at a time. Each region already there is split in two: the part
% outside the new polytope, which keeps its cost, and the part inside, which
% costs both together. What is left of the new polytope is a region too
regions = polyshape.empty;
region_costs = [];
for ith_poly = find(flags_overlapping)
    if ~isfield(polytopes,'cost') || ~isscalar(polytopes(ith_poly).cost)
        error('MapGen:polytopesFlattenMap:noCost', ...
            'Polytope %.0f overlaps another one, so it must have a cost, one number.', ith_poly);
    end
end
for ith_poly = find(flags_overlapping)
    rest_of_poly = polyshapes(ith_poly);
    this_cost = polytopes(ith_poly).cost;
    for ith_region = 1:length(regions)
        old_region = regions(ith_region);
        shared_region = intersect(old_region, polyshapes(ith_poly));
        if area(shared_region) > smallest_area
            regions(ith_region) = subtract(old_region, polyshapes(ith_poly));
            regions(end+1) = shared_region; %#ok<AGROW>
            region_costs(end+1) = region_costs(ith_region) + this_cost; %#ok<AGROW>
            rest_of_poly = subtract(rest_of_poly, old_region);
        end
    end
    regions(end+1) = rest_of_poly; %#ok<AGROW>
    region_costs(end+1) = this_cost; %#ok<AGROW>
end

% The result: the polytopes that overlap nothing, as they were, then the
% regions as triangles
% TODO when making them triangles, set an ID field that the planner can use,
% to know that when planning between two tris from the same parent poly,
% the traversal counts as being interior
flattened_polytopes = reshape(polytopes(~flags_overlapping),1,[]);
for ith_region = 1:length(regions)
    if area(regions(ith_region)) > smallest_area
        flattened_polytopes = [flattened_polytopes, ...
            fcn_INTERNAL_triangulatePolyshape(regions(ith_region), region_costs(ith_region), original_polytopes)]; %#ok<AGROW>
    end
end
% remove very small polytopes
if ~isempty(flattened_polytopes)
    small_poly_logical = [flattened_polytopes.area]<1e-10;
    flattened_polytopes(small_poly_logical) = [];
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
    % The result, shaded by cost: the higher the cost, the darker. The
    % shade must be from 0 to 1, but the cost of an overlap can be more
    polytopesToPlot = flattened_polytopes;
    highestCost = max(1, max([polytopesToPlot.cost]));
    for ith_poly = 1:length(polytopesToPlot)
        polytopesToPlot(ith_poly).cost = polytopesToPlot(ith_poly).cost/highestCost;
    end
    plotFormat.LineWidth = 1;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 0];
    fillFormat = [1 0 0 0 0.5];
    fcn_MapGen_plotPolytopes(polytopesToPlot, (plotFormat),(fillFormat),(figNum));

    % The original outlines, in red
    plotFormat.LineWidth = 2;
    plotFormat.Color = [1 0 0];
    fillFormat = [];
    fcn_MapGen_plotPolytopes(original_polytopes, (plotFormat),(fillFormat),(figNum));
    figHandle = figure(figNum);
    title(figHandle.CurrentAxes, 'final obstacle field (red: the original outlines)');
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends the function

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

%% fcn_INTERNAL_convertToPolyshapes
function polyshapes = fcn_INTERNAL_convertToPolyshapes(polytopes)
% The polytopes as MATLAB polyshapes, which can be cut and compared
polyshapes = repmat(polyshape, 1, length(polytopes));
for ith_poly = 1:length(polytopes)
    polyshapes(ith_poly) = polyshape(polytopes(ith_poly).xv, polytopes(ith_poly).yv);
end
end % Ends fcn_INTERNAL_convertToPolyshapes

%% fcn_INTERNAL_triangulatePolyshape
function triangles = fcn_INTERNAL_triangulatePolyshape(my_polyshape, cost, original_polytopes)
% Splits a polyshape into triangles, as polytopes that all have the given
% cost. They get the same fields, in the same order, as the original
% polytopes they will be joined to: MATLAB joins structures only if their
% fields match. (A field that MapGen does not fill in, such as one of a
% loaded map, is left empty.) Triangles with almost no area are left out.
p_tri = triangulation(my_polyshape);
Ntriangles = size(p_tri.ConnectivityList,1);
filled = struct('vertices', cell(1,Ntriangles));
for i = 1:Ntriangles
    corners = p_tri.Points(p_tri.ConnectivityList(i,:),:);
    filled(i).vertices = [corners; corners(1,:)];
end
filled = fcn_MapGen_polytopesFillFieldsFromVertices(filled, [], -1);
filled = filled([filled.area]>=1e-10);
Ntriangles = length(filled);
[filled.cost] = deal(cost);

fieldNames = fieldnames(original_polytopes);
triangles = struct(fieldNames{1}, cell(1,Ntriangles));
for ith_field = 1:length(fieldNames)
    thisField = fieldNames{ith_field};
    if isfield(filled,thisField)
        [triangles.(thisField)] = filled.(thisField);
    else
        [triangles.(thisField)] = deal([]);
    end
end
end % Ends fcn_INTERNAL_triangulatePolyshape
