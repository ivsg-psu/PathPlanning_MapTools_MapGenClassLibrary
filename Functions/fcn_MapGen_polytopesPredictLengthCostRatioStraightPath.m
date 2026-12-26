function r_lc_straight_through = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(...
    pre_shrink_polytopes,polytopes,des_gap_size,start_x,start_y,finish_x,finish_y, figNum, options)
% fcn_MapGen_polytopesPredictLengthCostRatioStraightPath
% Given an polytope field, predict the length cost ratio of driving through
% the entire field in a straight line
%
%
%
% FORMAT:
% r_lc_straight_through = fcn_MapGen_polytopesPredictLengthCostRatioStraightPath(...
%   pre_shrink_polytopes,polytopes,des_gap_size,start_x,start_y,finish_x,finish_y, (FigNum=figNum))
%
% The older form, with the figure number by position, still works. It is kept
% for existing code, and will be removed some day.
%
% INPUTS:
%
% pre_shrink_polytopes - the fully tiled polytope array prior to shrinking
% polytopes - the polytopes with the desired shrinking applied
% des_gap_size - the gap size applied to go from pre_shrink_polytopes to polytopes
% start_x, start_y, finish_x, finish_y - the (x,y) coordinates of the start and finish points
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot results. Default is [] (no figure).
%      If set to -1, skips any input checking or debugging, no figures will
%      be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     r_lc_straight_through - the estimated length cost ratio of driving straight through the field.
%     It comes from averages over the whole field, so it does not depend on where
%     the start and finish are. 1 if there are no polytopes to cross
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_plotPolytopes
%     fcn_MapGen_polytopesPredictUnoccupancyRatio
%
% EXAMPLES:
%
% See the script: script_planning_performed_at_multiple_costs.m
% in the repo PathPlanning_GridFreePathPlanners_BoundedAStar
% for a comparison of predicted costs from this function to costs from a straight path planner
%
% Questions or comments? contact sjh6473@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2022_05_20
% - first written by Steve Harnett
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
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Every plotting command names its figure or axes
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Right for maps of any size, since fcn_MapGen_polytopesPredictUnoccupancyRatio
%   % now is
% - An empty map gives 1, and a start equal to the finish no longer gives NaN;
%   % polytopes without a cost get a clear error
% - The figure shows the polytopes and the path; it was left empty
% - No longer needs the Mapping Toolbox here

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - add better input checking


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    pre_shrink_polytopes
    polytopes
    des_gap_size
    start_x
    start_y
    finish_x
    finish_y
    figNum = []            % OLD positional 8th input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopesPredictLengthCostRatioStraightPath:bothForms', ...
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

        % Check the pre_shrink_polytopes input
        if ~isstruct(pre_shrink_polytopes)
            error('MapGen:polytopesPredictLengthCostRatioStraightPath:badPreShrinkPolytopes', 'pre_shrink_polytopes must be a structure array.');
        end

        % Check the polytopes input
        fcn_MapGen_checkPolytopes(polytopes, 'polytopesPredictLengthCostRatioStraightPath');

        % Check the des_gap_size input: one number
        if ~isnumeric(des_gap_size) || ~isscalar(des_gap_size)
            error('MapGen:polytopesPredictLengthCostRatioStraightPath:badGapSize', 'des_gap_size must be one number.');
        end

        % Check the start and finish: four numbers
        if ~all(cellfun(@(x) isnumeric(x) && isscalar(x), {start_x, start_y, finish_x, finish_y}))
            error('MapGen:polytopesPredictLengthCostRatioStraightPath:badStartOrFinish', 'start_x, start_y, finish_x and finish_y must each be one number.');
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

% A polytope that shrank to nothing is not crossed, so it is left out
pre_shrink_polytopes = reshape(pre_shrink_polytopes,1,[]);
polytopes = reshape(polytopes,1,[]);
if ~isempty(polytopes)
    polytopes = polytopes(arrayfun(@(p) p.area>0 && all(isfinite(p.vertices(:))), polytopes));
end

% find distance from start to finish. The ratio does not depend on it, so a
% path of no length gets the ratio of all others
a_b = ((finish_x - start_x)^2 + (finish_y - start_y)^2)^0.5;
if 0==a_b
    a_b = 1;
end

if isempty(polytopes)
    % Nothing to cross: the cost is the length
    r_lc_straight_through = 1;
else
    if ~isfield(polytopes,'cost') || ~all(arrayfun(@(p) isnumeric(p.cost) && isscalar(p.cost), polytopes))
        error('MapGen:polytopesPredictLengthCostRatioStraightPath:noCost', ...
            'Every polytope must have a cost, one number: see fcn_MapGen_polytopesSetCosts.');
    end

    % find area unoccupancy ratio
    unocc_ests = fcn_MapGen_polytopesPredictUnoccupancyRatio(pre_shrink_polytopes,polytopes,des_gap_size, -1);
    L_unocc = unocc_ests.L_unocc_est_avg_circle_min_rad_est_1;
    % convert to occupancy ratio
    L_occ = 1-L_unocc;
    % find average cost for polytope field
    cost_avg = mean([polytopes.cost]);
    % scale percent of occupied distance from start to finish by 1+cost
    cost_in_polys = a_b * L_occ *(1+cost_avg);
    % add on distance outside of polytopes as unscaled length cost
    total_cost = cost_in_polys + (1-L_occ)*a_b;
    % find cost ratio as cost/distance travelled
    r_lc_straight_through = total_cost/a_b;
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
    axis(axesHandle,'equal');
    if ~isempty(polytopes)
        plotFormat.LineWidth = 2;
        plotFormat.LineStyle = '-';
        plotFormat.Color = [0 0 0];
        fcn_MapGen_plotPolytopes(polytopes, plotFormat, [], figNum);
    end
    plot(axesHandle, [start_x finish_x], [start_y finish_y], 'b-', 'LineWidth', 3);
    plot(axesHandle, start_x, start_y, 'g.', 'MarkerSize', 30);
    plot(axesHandle, finish_x, finish_y, 'r.', 'MarkerSize', 30);
    title(axesHandle, sprintf('Predicted cost of the straight path: %.3f times its length', r_lc_straight_through));

end % Ends the flag_do_plot if statement

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end


end % Ends the function

