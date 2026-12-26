function interpolatedPolytopes = fcn_MapGen_polytopesIncreaseVertexCount(polytopes, resolution, figNum, options)
% fcn_MapGen_polytopesIncreaseVertexCount
% Given polytope field and a desired resolution distance, n, returns an equivalent
% polytope field with colinear vertices added to each polytope side such that
% there is a vertex every n units
% The utility of this is that if path planning is restricted to using polytope
% vertices as waypoints, this increases the number of options the planner has
% while keeping the obstacle field the same. This allows testing of whether
% the path plan is benefited by using waypoints that are within edges,
% rather than on just the vertices.
%
% FORMAT:
%     interpolatedPolytopes = fcn_MapGen_polytopesIncreaseVertexCount(polytopes,resolution, (FigNum=figNum))
%
% The older form, with the figure number by position, (figNum), still
% works. It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     polytopes - the initial polytope field
%     resolution - the desired linear spacing between vertices along each polytope side, larger than 0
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
%     interpolatedPolytopes - a polytope field equivalent to the input but with vertices added
%     along the polytopes sides every RESOLUTION units such that each polytope now has more vertices.
%     The original corners are all kept, so the last gap on a side may be
%     shorter. All fields agree with the new vertices. Each polytope keeps
%     its cost and its parent_poly_id
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_polytopesFillFieldsFromVertices
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_polytopesIncreaseVertexCount.m
% for a full test suite.
%
% Questions or comments? contact sjh6473@psu.edu or Sean Brennan,
% sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021_10_13
% - first written by Steve Harnett
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_15 by Sean Brennan, sbrennan@psu.edu
% - improved docstrings to clarify figNum input
% - cleaned up variable names to avoid underscores.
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
% - Every corner of the polytopes is kept, once, and the vertices on a
%   % vertical side are in the right order. Before, many corners were left
%   % out, which changed the shape (B019)
% - All fields are calculated from the new vertices. Before, only xv and yv
%   % were. The cost and parent_poly_id are kept (B019)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs without DebugTools: with MATLAB's own functions, and
%   % fcn_MapGen_checkPolytopes
% - Layout and plotting (by handle) follow the IVSG function template v1.2
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - A polytope with an empty cost gets a random one, as from the other
%   % functions. Before, it stayed empty
% - A resolution of zero or less is refused. Zero stopped with an error about
%   % memory, and a negative one was ignored

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    polytopes
    resolution
    figNum = []            % OLD positional last input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopesIncreaseVertexCount:bothForms', ...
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
        fcn_MapGen_checkPolytopes(polytopes, 'polytopesIncreaseVertexCount');

        % Check the resolution input: one number, larger than 0
        if ~isnumeric(resolution) || ~isscalar(resolution) || isnan(resolution) || resolution<=0
            error('MapGen:polytopesIncreaseVertexCount:badResolution', ...
                'resolution must be one number, larger than 0.');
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
%See: http://patorjk.com/software/taag/#p=display&f=Big&t=Main
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

plotting_vertices = [];
plotting_updated_vertices = [];

% loop through all polytopes
for i = 1:length(polytopes)
    new_verts = [];

    if flag_do_plots
        plotting_vertices = [plotting_vertices; polytopes(i).vertices; nan nan]; %#ok<AGROW>
    end

    % loop through all vertices
    for j = 1:(size(polytopes(i).vertices,1)-1)
        % the corners at the start and the end of this side
        side_start = polytopes(i).vertices(j,:);
        side_vector = polytopes(i).vertices(j+1,:) - side_start;
        % find the side length
        side_length = sqrt(sum(side_vector.^2));

        % Place a vertex at the start corner, and one after every step of
        % the resolution, up to the end corner. The end corner itself is
        % left out: it is the start corner of the next side. The small
        % number keeps rounding from adding a vertex almost on the end
        % corner. A side of zero length (a repeated corner) adds nothing.
        num_verts_this_side = ceil(side_length/resolution - 1e-6);
        steps = (0:num_verts_this_side-1)';
        if 0==side_length
            steps = zeros(0,1);
        elseif isempty(steps)
            steps = 0; % a very short side still has its start corner
        end

        % log new vertices for this side
        new_verts_this_side = side_start + steps*(resolution/side_length)*side_vector;

        % append to array of new vertices for this polytope
        new_verts = [new_verts; new_verts_this_side]; %#ok<AGROW>

    end

    % update this polytope's vertices. One that is a single repeated point
    % has no sides, and stays as it is
    if ~isempty(new_verts)
        polytopes(i).vertices = [new_verts;new_verts(1,:)];
    end

    % plot the new vertices in a different color for comparison
    if flag_do_plots
        plotting_updated_vertices = [plotting_updated_vertices; polytopes(i).vertices; nan nan]; %#ok<AGROW>
    end
end

% Calculate all the other fields from the new vertices. The polytopes are
% passed as nonconvex, because rounding can turn a vertex along a side very
% slightly inward. The cost and the parent do not depend on the vertices, so
% they are kept. (The seed keeps MATLAB's random numbers unchanged; its costs
% are used only for polytopes that have none.)
interpolatedPolytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, 1, -1, 'CostSeed', 0);
if isfield(polytopes,'cost')
    for ith_poly = 1:numel(polytopes)
        if ~isempty(polytopes(ith_poly).cost)
            interpolatedPolytopes(ith_poly).cost = polytopes(ith_poly).cost;
        end
    end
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
    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes('Parent',figHandle);
    hold(axesHandle,'on');

    % plot original polytope vertices
    plot(axesHandle,plotting_vertices(:,1),plotting_vertices(:,2),'k.-','DisplayName','original vertices','MarkerSize',10);
    %plot(plotting_vertices(:,1),plotting_vertices(:,2),'kx','DisplayName','original vertices');

    % Plot updated vertices
    plot(axesHandle,plotting_updated_vertices(:,1),plotting_updated_vertices(:,2),'r.','DisplayName','dense vertices','MarkerSize',5);

    legend(axesHandle);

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





