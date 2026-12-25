function [filled_polytopes] = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, varargin)
% fcn_MapGen_polytopesFillFieldsFromVertices
% Given a polytoope structure array where the vertices field is filled,
% calculates the values for all the other fields. If the polytope is filled
% "backwards", e.g. with vertices in exactly wrong order, corrects the
% ordering.
%
% FORMAT:
%
%    [filled_polytopes] = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes,
%    (is_nonconvex),...
%    (figNum),...
%    ('CostSeed', costSeed))
%
% INPUTS:
%
%     polytopes: an individual structure or structure array of 'polytopes'
%     type that stores the polytopes to be filled. See
%     fcn_MapGen_polytopeFillEmptyPoly for structure details.
%
%     (optional inputs)
%
%     is_nonconvex - boolean flag indicating if there are or are not non-convex polytopes
%
%      figNum: a figure number to plot results. If set to -1, skips any
%      input checking or debugging, no figures will be generated, and sets
%      up code to maximize speed. As well, if given, this forces the
%      variable types to be displayed as output and as well makes the input
%      check process verbose.
%
%      'CostSeed', costSeed: a name and value, given after all the other
%      inputs. The cost of each polytope is a random number from 0 to 1, so
%      by default two equal calls give different costs. If costSeed is
%      given (a whole number, 0 or larger), the costs are made from this
%      seed: the same seed gives the same costs every time. MATLAB's own
%      random numbers (see "help rng") are then neither used nor changed.
%      If empty, the costs are random as usual.
%
% OUTPUTS:
%
%     filled_polytopes: the polytopes array with all fields completed. The
%     cost field is random: see 'CostSeed' above.
%
% DEPENDENCIES:
%
%     fcn_MapGen_polytopeCentroidAndArea
%     fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_polytopesFillFieldsFromVertices
% for a full test suite.
%
% This function was written on 2021_07_02 by Sean Brennan
% Questions or comments? contact sbrennan@psu.edu

%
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

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% -  need a tool to check if polytope is convex. This is causing some 
%     % codes in Bounded_AStar to break


%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 3; % The largest Number of argument inputs to the function, not counting 'CostSeed' and its value

% Take the 'CostSeed' name and its value off the end of the inputs, if they
% are there. What is left are the older inputs, in their usual order.
costSeed = [];
Ninputs = nargin;
if Ninputs>=3 && (ischar(varargin{end-1}) || isstring(varargin{end-1})) && strcmpi(varargin{end-1},'CostSeed')
    costSeed = varargin{end};
    varargin = varargin(1:end-2);
    Ninputs = Ninputs - 2;
end

flag_max_speed = 0;
if (Ninputs==MAX_NARGIN && isequal(varargin{end},-1))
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

        % Are there the right number of inputs?
        if Ninputs>MAX_NARGIN
            error('Too many inputs: expected at most polytopes, is_nonconvex and figNum, then optionally ''CostSeed'' and its value.');
        end

        % Check the polytopes input, make sure it has vertices
        if ~isfield(polytopes,'vertices')
            error('Field of vertices was not found');
        end

        % Check the costSeed input, if given
        if ~isempty(costSeed)
            validateattributes(costSeed,{'numeric'},{'scalar','integer','nonnegative','<',2^32},mfilename,'costSeed');
        end

    end
end

% Does user specify if not convex?
is_nonconvex = 0;
if Ninputs >= 2
    temp = varargin{1};
    if ~isempty(temp) % Make sure the user is not giving empty input
        is_nonconvex = temp;
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && (MAX_NARGIN == Ninputs)
    temp = varargin{end};
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        figNum = temp;
        figure(figNum);
        flag_do_plots = 1;
    end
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

% Make one random cost per polytope. With a costSeed, the numbers come from
% a separate random number stream, so MATLAB's own stream is not changed.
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
    filled_polytopes(ith_poly).cost = costs(ith_poly);

    % Fill in empty parent_poly_id
    filled_polytopes(ith_poly).parent_poly_id = [];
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
    figure(figNum);
    hold on

    % plot the polytopes
    % fcn_MapGen_OLD_plotPolytopes(filled_polytopes,figNum,'b',2);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(filled_polytopes, (plotFormat),(fillFormat),(figNum)); %#ok<NASGU>

    % plot the means in black
    temp = zeros(length(filled_polytopes),2);
    for ith_poly = 1:length(filled_polytopes)
        temp(ith_poly,:) = filled_polytopes(ith_poly).mean;
    end
    plot(temp(:,1),temp(:,2),'ko','Markersize',3,'DisplayName','mean');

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



