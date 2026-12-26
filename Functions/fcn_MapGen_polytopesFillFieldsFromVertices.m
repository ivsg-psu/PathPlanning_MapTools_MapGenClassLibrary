function filled_polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, isNonconvex, figNum, options)
% fcn_MapGen_polytopesFillFieldsFromVertices
% Given a polytoope structure array where the vertices field is filled,
% calculates the values for all the other fields. If the polytope is filled
% "backwards", e.g. with vertices in exactly wrong order, corrects the
% ordering.
%
% FORMAT:
%
%    filled_polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, ...
%        (IsNonconvex=isNonconvex), (CostSeed=costSeed), (FigNum=figNum))
%
%    The older form, by position, still works. It is kept for existing
%    code, and will be removed some day:
%    filled_polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, ...
%        (isNonconvex), (figNum), ('CostSeed', costSeed))
%
% INPUTS:
%
%     polytopes: an individual structure or structure array of 'polytopes'
%     type that stores the polytopes to be filled. See
%     fcn_MapGen_polytopeFillEmptyPoly for structure details.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     IsNonconvex: 1 if some of the polytopes may have an inward corner, 0
%     if none has. Default is 0: an inward corner is then an error.
%
%     CostSeed: asks for new costs for ALL the polytopes, made from this
%     seed (a whole number, 0 or larger), also for those that have a cost
%     already: the same seed gives the same costs every time. MATLAB's own
%     random numbers (see "help rng") are then neither used nor changed.
%     Default is []: a polytope that has a cost keeps it, and one that has
%     none (no cost field, or an empty one) gets a random cost from 0 to 1.
%
%     FigNum: a figure number to plot results. Default is [] (no figure). If
%     set to -1, skips any input checking or debugging, no figures will be
%     generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     filled_polytopes: the polytopes array with all fields completed. The
%     cost is the one that was given, or a random one: see CostSeed above.
%     A parent_poly_id that was given is kept; else it is empty.
%
% DEPENDENCIES:
%
%     fcn_MapGen_polytopeFillEmptyPoly
%     fcn_MapGen_polytopeFindVertexAngles
%     fcn_MapGen_polytopeCentroidAndArea
%     fcn_MapGen_plotPolytopes
%
% EXAMPLES:
%
%     % Fill in all the fields of a triangle
%     triangle.vertices = [0 0; 4 2; 2 4; 0 0];
%     triangle = fcn_MapGen_polytopesFillFieldsFromVertices(triangle);
%
% See the script: script_test_fcn_MapGen_polytopesFillFieldsFromVertices
% for a full test suite.
%
% This function was written on 2021_07_02 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% As: fcn_MapGen_fillPolytopeFieldsFromVertices
% 
% 2021_07_02 by Sean Brennan, sbrennan@psu.edu
% - first write of function
% 
% 2023_03_13 by Sean Brennan, sbrennan@psu.edu
% - added check and fix for ensuring verticies are counter-clockwise
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% - fixed argument list to make figure number last to be consistent with
%    % other functions, and changed all functions/scripts that call this
%    % function to correct this
% 
% 2025_07_15 by Sean Brennan, sbrennan@psu.edu
% - fixed bug where parent_poly_id was not being filled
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
% 2026_12_24 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added the 'CostSeed' option, so that the same random costs can be made
%   % again. Calls without it work as before
% - Header now says that the cost field is random
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - For corners listed clockwise, all fields now agree with the corrected
%   % order. Before, xv, yv, distances, mean and the radii came from the old
%   % order, and mean and the radii were wrong (B016)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - All options can be given by name, such as FigNum=3; the older form, by
%   % position, still works
% - Input errors have identifiers. DebugTools is not used
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - A polytope that already has a cost keeps it. Before, every call replaced
%   % it by a new random number, so obstacles lost their cost when they were
%   % shrunk or expanded (B040). CostSeed still gives new costs to all
% - A polytope that already has a parent_poly_id keeps that too
% - An empty array of polytopes comes back with all the fields

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% -  need a tool to check if polytope is convex. This is causing some 
%     % codes in Bounded_AStar to break


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    polytopes
    isNonconvex = []          % OLD positional 2nd input, kept for existing callers
    figNum = []               % OLD positional 3rd input
    options.IsNonconvex = []  % 1 if some polytopes may have an inward corner; [] for 0
    options.CostSeed = []     % Seed for new costs for all; [] keeps costs, and fills in missing ones
    options.FigNum = []       % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant. An empty one counts as not given.
if isempty(isNonconvex)
    isNonconvex = options.IsNonconvex;
elseif ~isempty(options.IsNonconvex)
    error('MapGen:polytopesFillFieldsFromVertices:bothForms', ...
        'IsNonconvex was given twice, by position and as IsNonconvex=... Give it once, as IsNonconvex=...');
end
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopesFillFieldsFromVertices:bothForms', ...
        'The figure number was given twice, by position and as FigNum=... Give it once, as FigNum=...');
end
costSeed = options.CostSeed;

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given a
% value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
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

        % Check the polytopes input, make sure it has vertices. The other
        % fields are not needed: this function fills them in
        if ~isfield(polytopes,'vertices')
            error('MapGen:polytopesFillFieldsFromVertices:badPolytopes', ...
                'polytopes must be a structure array with the field vertices. Field of vertices was not found');
        end

        % Check the CostSeed input, if given: one whole number, 0 or
        % larger, as large as MATLAB's random number seeds can be
        if ~isempty(costSeed)
            if ~isnumeric(costSeed) || ~isscalar(costSeed) || ~isreal(costSeed) || ~isfinite(costSeed) ...
                    || costSeed<0 || costSeed>=2^32 || round(costSeed)~=costSeed
                error('MapGen:polytopesFillFieldsFromVertices:badCostSeed', ...
                    'CostSeed must be one whole number, 0 or larger, and less than 2^32.');
            end
        end

    end
end

% Does user specify if not convex?
is_nonconvex = 0;
if ~isempty(isNonconvex)
    is_nonconvex = isNonconvex;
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

% Initialize variables
filled_polytopes = polytopes;
num_poly = length(polytopes);

% Make one random cost per polytope. Without a costSeed, only the polytopes
% that have no cost use theirs; but one is made for each, so that the n-th
% polytope always gets the n-th number, and code that uses random numbers
% after this call gets the same ones whether or not there were costs. With a
% costSeed, the numbers come from a separate random number stream, so
% MATLAB's own stream is not changed.
if isempty(costSeed)
    costs = rand(num_poly,1);
else
    costStream = RandStream('mt19937ar','Seed',double(costSeed));
    costs = rand(costStream,num_poly,1);
end

% Loop over each polytope, filling in data for each
for ith_poly = 1:num_poly

    % The corners that the other fields are calculated from. For a repeating
    % point, below, the vertices field becomes NaN, but these stay as given
    orderedVertices = polytopes(ith_poly).vertices;

    % check that verticies are counter-clockwise by calculating the angles.
    [angles, ~, ~] = fcn_MapGen_polytopeFindVertexAngles(...
        filled_polytopes(ith_poly).vertices, -1);

    % Confirm that all angles are positive, e.g. that the polytope is
    % convex
    if ~all(angles>=0)
        if any(isnan(angles)) % This happens when there is a repeating point, which is a degenerate poly
            filled_polytopes(ith_poly).vertices = nan(length(filled_polytopes(ith_poly).vertices),2);
        elseif all(angles<=0)
            % Correct the ordering by flipping vertices 
            orderedVertices = flipud(orderedVertices);
            filled_polytopes(ith_poly).vertices = orderedVertices;
        else
            if ~is_nonconvex
                fprintf(1,'Verticies:\n');
                for ith_vertex = 1:length(filled_polytopes(ith_poly).vertices)
                    fprintf(1,'%.2f %.2f\n',filled_polytopes(ith_poly).vertices(ith_vertex,1),filled_polytopes(ith_poly).vertices(ith_vertex,2))
                end
                fprintf(1,'\nAngles:\n');
                for ith_angle = 1:length(angles)
                    fprintf(1,'%.2f\n',angles(ith_angle));
                end
                warning('on','backtrace');
                warning('Non-convex polytope encountered. Code may break, forcing an error.');
                error('All vertices must be organized counter-clockwise, e.g. with positive cross-products. This error will get thrown for nonconvex obstacles.  Did you mean intentionally create nonconvex obstalces? If so you must pass the "is_nonconvex" flag to fcn_MapGen_polytopesFillFieldsFromVertices to turn off this error.');
            end
        end
    end

    % adjust polytopes. All fields use the corners in their corrected order
    filled_polytopes(ith_poly).xv        = (orderedVertices(1:end-1,1)');
    filled_polytopes(ith_poly).yv        = (orderedVertices(1:end-1,2)');
    filled_polytopes(ith_poly).distances = ...
        sum((orderedVertices(1:end-1,:) - ...
        orderedVertices(2:end,:)).^2,2).^0.5;

    % Calculate the mean and area
    [filled_polytopes(ith_poly).mean,filled_polytopes(ith_poly).area] = ...
        fcn_MapGen_polytopeCentroidAndArea(orderedVertices, -1);

    % Find max radius
    radii = sum(...
        (filled_polytopes(ith_poly).vertices(1:end-1,:) - ...
        ones(length(filled_polytopes(ith_poly).xv),1)*filled_polytopes(ith_poly).mean).^2,2).^0.5;
    filled_polytopes(ith_poly).max_radius = ...
        max(radii);
    filled_polytopes(ith_poly).min_radius = ...
        min(radii);
    filled_polytopes(ith_poly).mean_radius = ...
        mean(radii);
    filled_polytopes(ith_poly).radii = radii;

    % A cost that is there is kept, unless a seed asks for new ones
    if ~isempty(costSeed) || ~isfield(polytopes,'cost') || isempty(polytopes(ith_poly).cost)
        filled_polytopes(ith_poly).cost = costs(ith_poly);
    end

    % A parent_poly_id that is there is kept. If not, fill in an empty one
    if ~isfield(polytopes,'parent_poly_id')
        filled_polytopes(ith_poly).parent_poly_id = [];
    end
end

% With no polytopes at all, the loop above has not added any fields
if 0==num_poly
    sizeAsGiven = size(polytopes);
    fieldNames = fieldnames(fcn_MapGen_polytopeFillEmptyPoly(-1));
    for ith_field = 1:length(fieldNames)
        if ~isfield(filled_polytopes,fieldNames{ith_field})
            filled_polytopes(1).(fieldNames{ith_field}) = [];
        end
    end
    filled_polytopes = reshape(filled_polytopes([]),sizeAsGiven);
end


%§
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
    figHandle = figure(figNum);

    % plot the polytopes
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    fcn_MapGen_plotPolytopes(filled_polytopes, (plotFormat),(fillFormat),(figNum));

    % plot the means in black, in the same axes (plotPolytopes holds them)
    polytopeMeans = zeros(length(filled_polytopes),2);
    for ith_poly = 1:length(filled_polytopes)
        polytopeMeans(ith_poly,:) = filled_polytopes(ith_poly).mean;
    end
    plot(figHandle.CurrentAxes,polytopeMeans(:,1),polytopeMeans(:,2),'ko','Markersize',3,'DisplayName','mean');

end % Ends the flag_do_plot if statement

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



