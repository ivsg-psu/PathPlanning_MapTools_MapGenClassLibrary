function [shrunkPolytopes] = ...
    fcn_MapGen_polytopesShrinkToGapSize(...
    polytopes,...
    des_gap_size,...
    figNum, options)
% fcn_MapGen_polytopesShrinkToGapSize shrinks the polytopes to achieve the
% desired gap size between polytopes
%
% FORMAT:
%
% [shrunkPolytopes] = ...
%     fcn_MapGen_polytopesShrinkToGapSize(...
%     polytopes,...
%     des_gap_size,...
%     (SkeletonMethod=skeletonMethod),...
%     (FigNum=figNum))
%
% The older form, with the figure number by position, (figNum), still
% works. It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     POLYTOPES: original polytopes with same fields as shrunkPolytopes
%
%     DES_GAP_SIZE: desired normal gap size between polytopes, note this is
%     relative, not absolute e.g. if the input polytopes have no gap and a
%     des_gap_size of 0.005 km is input, the resulting gap size will be
%     0.005 km.  However if the input polytopes already have a gap size of
%     0.002 km the resulting gap size will be 0.007 km for a des_gap_size
%     of 0.005 km.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     SkeletonMethod: how each polytope is shrunk, as text (details in
%     fcn_MapGen_polytopeShrinkEvenly):
%
%       'convex' (default): for convex polytopes only. The output has as
%       many polytopes as the input, in the same order. If a polytope is
%       cut until nothing is left, it stays in the list with NaN corners and
%       area 0. One polytope that is not convex stops the whole call.
%
%       'nonconvex': also for polytopes with inward corners. It is several
%       times slower. NOTE that THE NUMBER OF POLYTOPES CAN CHANGE: a
%       polytope that splits gives several, and one that is cut until
%       nothing is left gives none. If nothing at all is left, the output is
%       a 1-by-0 structure array (check it with isempty). The pieces are in
%       the order of the polytopes they came from, and the field
%       parent_poly_id of each piece is the index of that polytope in the
%       input. (A parent_poly_id of the input is replaced.)
%
%     With both methods, a polytope whose corners are already NaN is kept in
%     the list, not shrunk.
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     shrunkPolytopes: a 1-by-n structure of shrunken polytopes. n is the
%     number of polytopes given, but with 'nonconvex' it can be larger or
%     smaller: see above. Among its fields are:
%       vertices: a m+1-by-2 matrix of xy points with row1 = rowm+1, where m is
%         the number of the individual polytope vertices
%       xv: a 1-by-m vector of vertice x-coordinates
%       yv: a 1-by-m vector of vertice y-coordinates
%       distances: a 1-by-m vector of perimeter distances from one point to the
%         next point, distances(i) = distance from vertices(i) to vertices(i+1)
%       mean: centroid xy coordinate of the polytope
%       area: area of the polytope
%       max_radius: distance from the mean to the farthest vertex
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_polytopeShrinkEvenly
%     fcn_MapGen_polytopesShrinkEvenly (for 'nonconvex')
%     fcn_MapGen_plotPolytopes
%     fcn_MapGen_statsPolytopes (in debug mode only)
%
% EXAMPLES:
%
% For additional examples, see: script_test_fcn_MapGen_polytopesShrinkToGapSize
%
% This function was written on 2022_01_17 by Steve Harnett using fcn_MapGen_polytopesShrinkToRadius
% as a template
% Questions or comments? sjh6473@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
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
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Removed a leftover old-style call fcn_MapGen_plotPolytopes(...,figNum,'b',2)
%   % that made every call with a figure number error (B005)
% - Debug mode plots into debug_figNum; it named fig_for_debug, which was
%   % never set
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs without DebugTools: with MATLAB's own functions, and
%   % fcn_MapGen_checkPolytopes
% - Layout and plotting (by handle) follow the IVSG function template v1.2
% - New option SkeletonMethod: 'nonconvex' also shrinks polytopes with
%   % inward corners. The number of polytopes can then change

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% copied from TODOs in fcn_MapGen_polytopesShrinkToRadius
% - Vectorize the for loop if possible
% - check inputs are positive numbers where appropriate (e.g. make a
%   % "positive number" check
% - add non uniform shrinking and allow specification of a gap size variance,
%   % similar to how a radius variance is allowed in fcn_MapGen_polytopesShrinkToRadius.m


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    polytopes
    des_gap_size
    figNum = []                        % OLD positional last input, kept for existing callers
    options.SkeletonMethod = 'convex'  % 'convex' or 'nonconvex'
    options.FigNum = []                % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopesShrinkToGapSize:bothForms', ...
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
    debug_figNum = 999978;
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
        fcn_MapGen_checkPolytopes(polytopes, 'polytopesShrinkToGapSize');

        % Check the des_gap_size input: one number, zero or more
        if ~isnumeric(des_gap_size) || ~isscalar(des_gap_size) || isnan(des_gap_size) || des_gap_size<0
            error('MapGen:polytopesShrinkToGapSize:badDesGapSize', ...
                'des_gap_size must be one number, zero or more.');
        end

    end
end

% Which method? This is checked in fast mode too, since it takes no time
if strcmpi(options.SkeletonMethod,'convex')
    flagUseConvexMethod = true;
elseif strcmpi(options.SkeletonMethod,'nonconvex')
    flagUseConvexMethod = false;
else
    error('MapGen:polytopesShrinkToGapSize:badSkeletonMethod', ...
        'SkeletonMethod must be ''convex'' or ''nonconvex''.');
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


if flag_do_debug
    initial_stats = fcn_MapGen_statsPolytopes(polytopes, -1);
    initial_average_max_rad = initial_stats.average_max_radius;

    fprintf(1,'Target statistics:\n');
    fprintf(1,'\tGap size: %.4f\n',des_gap_size);

    fprintf(1,'Input field statistics:\n');
    fprintf(1,'\tAvg Max Rad: %.4f\n',initial_average_max_rad);

    % fcn_MapGen_OLD_plotPolytopes(polytopes,fig_for_debug,'b',2);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat), (fillFormat), (debug_figNum)); %#ok<NASGU>

end

%% shrink polytopes to achieve the distribution
% Check that the old polytopes are large enough to shrink and
% achieve the new radius distribution. Want all the changes to be smaller
% than -2 times the minimum radius, to ensure we do not get singular
% polytopes.

% Initialize the shrunk polytopes structure array, and tolerance for
% distance between vertices, below which vertices are merged into one.
clear shrunkPolytopes
if flagUseConvexMethod
    shrinker = polytopes(1); % obstacle to be shrunk
    temp = fcn_MapGen_polytopeShrinkEvenly(shrinker,des_gap_size/2, [], [], [], -1);
    shrunkPolytopes(length(polytopes)) = temp;

    % Loop through each polytope, shrinking it to the reference size
    for ith_poly = 1:length(polytopes)
        shrinker = polytopes(ith_poly); % obstacle to be shrunk

        if isnan(shrinker.vertices(1,1)) % Degenerate
            shrunkPolytopes(ith_poly)=shrinker;
        else
            % assign to shrunkPolytopes
            % gap_size over 2 is the normal distance to pull edges in
            shrunkPolytopes(ith_poly) = fcn_MapGen_polytopeShrinkEvenly(shrinker,des_gap_size/2, [], [], [], -1);
        end
    end
else
    % The number of polytopes can change, which this function takes care of.
    % It also keeps the degenerate ones
    shrunkPolytopes = fcn_MapGen_polytopesShrinkEvenly(polytopes, des_gap_size/2, SkeletonMethod='nonconvex', FigNum=-1);
end



if flag_do_debug && isempty(shrunkPolytopes)
    fprintf(1,'Final distrubution statistics: no polytopes are left\n');
elseif flag_do_debug
    final_stats = fcn_MapGen_statsPolytopes(shrunkPolytopes, -1);
    final_average_max_rad = final_stats.average_max_radius;
    fprintf(1,'Final distrubution statistics:\n');
    fprintf(1,'\tAvg mag rad: %.4f\n',final_average_max_rad);
end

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
    % fcn_MapGen_OLD_plotPolytopes(polytopes,figNum,'r',2);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [1 0 0];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat), (fillFormat), (figNum)); %#ok<NASGU>

    % plot the shrunk in blue
    if ~isempty(shrunkPolytopes) % 'nonconvex' can leave nothing to plot
        plotFormat.LineWidth = 2;
        plotFormat.MarkerSize = 10;
        plotFormat.LineStyle = '-';
        plotFormat.Color = [0 0 1];
        fillFormat = [];
        h_plot = fcn_MapGen_plotPolytopes(shrunkPolytopes, (plotFormat), (fillFormat), (figNum)); %#ok<NASGU>
    end


end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends function
