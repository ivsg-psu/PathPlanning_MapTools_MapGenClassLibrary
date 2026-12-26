function poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(polytopes, figNum, options)
% fcn_MapGen_polytopesRadiusDistributions uses statistics and calculus to get
% estimates of polytope radius distribution, expected radius, and expected
% width, independent of traversal location and direction
% by rotating polytopes about their centroids to produce a radial probability of
% occupation
% for a description of how this works, please see:
% S. J. Harnett, S. Brennan, K. Reichard, J. Pentzer, ”Determining a Direction- and Position-Agnostic
% Occupancy Probability and Occupancy Ratio from Maps of Obstacle Fields for Ground Vehicle Navigation,”
% In Proceedings of the Ground Vehicle Systems Engineering and Technology Symposium (GVSETS), NDIA,
% Novi, MI, Aug. 15-17, 2023.
% available for download here:
% http://gvsets.ndia-mich.org/documents/AAIR/2023/2%2010PM%20Determining%20a%20Direction%20and%20Position%20Agnostic%20Occupancy%20Probability%20and%20Occupancy%20Ration%20from%20Maps.pdf
%
% FORMAT:
% poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(polytopes, (FigNum=figNum))
%
% The older form, with the figure number by position, still works. It is kept
% for existing code, and will be removed some day.
%
% INPUTS:
%
%     POLYTOPES: polytopes to analyze. Their corners may point inward, and
%     may run either way around. Polytopes without an area are left out
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot results. Default is [] (no figure).
%      More figures show the steps for the last polytope: their numbers
%      start with 12345
%      If set to -1, skips any input checking or debugging, no figures will
%      be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     poly_size_stats: a structure whose fields contain radii distributions and
%     expected values for polytopes in the field. Lengths are in thousandths
%     of the unit of the polytopes: for a map in km, in m, as the plots say
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_statsPolytopes
%
% EXAMPLES:
%
% For additional examples, see: script_test_fcn_MapGen_polytopesRadiusDistributions
%
% This function was written in 07_2022 by Steve Harnett
% Questions or comments? sjharnett@psu.edu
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
% - Reads field_stats.experimental_linear_density_mean, the field that
%   % fcn_MapGen_statsPolytopes makes; the old name linear_density_mean
%   % does not exist, so every call errored (B004)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Fixed the error with a figure number and fewer than 500 polytopes (B008)
% - The figure figNum shows the effective depths; it was left empty
% - No longer prints a histogram's properties, or writes d_eff_*.fig files
%   % into the current folder
% - Much faster: the inner loop over depths is one step. Same answers
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Every plotting command names its figure or axes
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Upright sides gave NaN, so the chance of occupation of a square was up to
%   % 0.5 too high
% - Corners that point inward, and corners that run clockwise, are right;
%   % before, they gave wrong answers or stopped
% - Works for maps of any size: very small polytopes got one or two steps in
%   % radius, and large ones took hours. The estimate of the offset no
%   % longer takes the map to be 1 wide
% - Leaves out polytopes that shrank to nothing; clear error if none is left
% - The centroid is drawn in the right place; no longer needs the Mapping
%   % Toolbox here

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - plotting of the steps needs to be consolodated to one part of the function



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
    error('MapGen:polytopesRadiusDistributions:bothForms', ...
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
        fcn_MapGen_checkPolytopes(polytopes, 'polytopesRadiusDistributions');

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
% A polytope that shrank to nothing has no size, so it is left out
polytopes = reshape(polytopes,1,[]);
if ~isempty(polytopes)
    polytopes = polytopes(arrayfun(@(p) p.area>0 && all(isfinite(p.vertices(:))), polytopes));
end
if isempty(polytopes)
    error('MapGen:polytopesRadiusDistributions:noPolytopes', ...
        'There are no polytopes that have an area, so they have no sizes.');
end

% r vs theta curve for all polys (vectors per poly)
poly_size_stats.r_of_theta_all_polys = [];
% probability of occupation for all polys (vectors per poly)
poly_size_stats.N_all_polys = [];
poly_size_stats.bin_edges_all_polys = [];
% expected radius values for all polys (scalar per poly)
poly_size_stats.expected_radii = [];
% effective depths as a function of offset for all polys (vectors per poly)
poly_size_stats.offsets = [];
poly_size_stats.effective_depths = [];

poly_size_stats.effective_depth_scalars = [];

poly_size_stats.d_eff_i_at_middle_o = [];

poly_size_stats.a_d_eff_i_eval_at_o_i = [];
poly_size_stats.a_d_eff_i_eval_at_o_avg = [];

% max radius of all polys in the field
all_max_radii = [polytopes.max_radius];
max_radius_field = max(all_max_radii);
field_stats = fcn_MapGen_statsPolytopes(polytopes, -1);
field_avg_r_D = field_stats.avg_r_D;
N_int = field_stats.experimental_linear_density_mean;
D_L = field_avg_r_D;
map_width = field_stats.max_x - field_stats.min_x;
D_L_i_avg = D_L/N_int*1000*map_width;
o_avg = mean(all_max_radii)*1000-D_L_i_avg;
if o_avg < 0
    o_avg = 0;
end

% The steps in radius, depth and offset are 0.1, 0.1 and 0.2 thousandths,
% as they always were for maps about 1 wide. For very small or very large
% polytopes, they are changed so that there are 100 to 5000 steps in radius:
% fewer would give wrong answers, and more would take hours
% max bin should be factor of safety of 1.2 over max_radius in m
largest_radius = 1000*max_radius_field*1.2;
delta_R = min(max(0.1, largest_radius/5000), largest_radius/100);
bin_edges = 0:delta_R:largest_radius;
o = 0:(2*delta_R):largest_radius; % the offset range
smallest_depth = 0.001*delta_R; % shorter depths count as none
if 0.1==delta_R
    smallest_depth = 0.0001;
end

for ith_poly = 1:numel(polytopes)

    %% find average radius from calculus
    % gather information for this polytope
    poly = polytopes(ith_poly);
    centroid = poly.mean;
    % translate polytope so centroid is at (0,0)
    vertices_recentered = [poly.vertices(:,1)-centroid(1),poly.vertices(:,2)-centroid(2)];
    if flag_do_plots
        % plot original polytope
        axesHandle = fcn_INTERNAL_getAxes(12345321, true);
        plot(axesHandle, 1000*poly.vertices(:,1),1000*poly.vertices(:,2));
        box(axesHandle,'on');
        hold(axesHandle,'on');
        plot(axesHandle, 1000*centroid(1),1000*centroid(2),'kd');
        axesHandle = fcn_INTERNAL_getAxes(12345322, true);
        % plot recentered sides
        plot(axesHandle, 1000*vertices_recentered(:,1),1000*vertices_recentered(:,2));
        hold(axesHandle,'on');
        box(axesHandle,'on');
        % plot recentered centroid
        plot(axesHandle, 0,0,'kd');
    end

    % find r(theta), the distance from the centroid to the sides
    [theta_range_ordered, r_of_theta_all_sides, side_signs] = fcn_INTERNAL_findRadii(vertices_recentered);

    if flag_do_plots
        axesHandle = fcn_INTERNAL_getAxes(12345322, false);
        % plot vertices, and the polytope to check that polar form of line
        % forming side matches rectangular
        plot(axesHandle, 1000*vertices_recentered(:,1),1000*vertices_recentered(:,2),'ro');
        plot(axesHandle, 1000*r_of_theta_all_sides.*cosd(theta_range_ordered),1000*r_of_theta_all_sides.*sind(theta_range_ordered),'kx');
        xlabel(axesHandle, 'x [m]');
        ylabel(axesHandle, 'y [m]');
        title(axesHandle, 'polytope, plotted from Cartesian and Polar coordinates');
        legend(axesHandle, 'Cartesian','centroid','vertices','polar');

        axesHandle = fcn_INTERNAL_getAxes(12345323, true);
        % plot r(theta) for whole polytope on rectangular axes
        plot(axesHandle, theta_range_ordered,1000*r_of_theta_all_sides,'kx');
        box(axesHandle,'on');
        xlabel(axesHandle, '\theta [deg]');
        ylabel(axesHandle, 'R (\theta) [m]');
        title(axesHandle, 'Radius, R, as a function of angle from centroid to wall, \theta, for one polytope');

        axesHandle = fcn_INTERNAL_getAxes(12345324, true);
        % plot histogram of single polytope
        h = histogram(axesHandle, 1000*r_of_theta_all_sides);
        box(axesHandle,'on');
        xlabel(axesHandle, 'radius value, R [m]');
        ylabel(axesHandle, 'count');
        title(axesHandle, sprintf('Histogram of Polytope Radius Values,\n measured from a single polytope'));
        h.BinWidth = 2*delta_R;

        % plot PDF of single polytope
        axesHandle = fcn_INTERNAL_getAxes(12345325, true);
        h2 = histogram(axesHandle, 1000*r_of_theta_all_sides,'Normalization','pdf');
        h2.BinWidth = 2*delta_R;
        box(axesHandle,'on');
        title(axesHandle, sprintf('Empirical PDF of Polytope Radius Values,\n measured from a single polytope'));
        xlabel(axesHandle, 'radius value, R [m]');
        ylabel(axesHandle, 'P(R_0 = R)');

        % plot CDF of single polytope
        axesHandle = fcn_INTERNAL_getAxes(123453255, true);
        h3 = histogram(axesHandle, 1000*r_of_theta_all_sides,'Normalization','cdf');
        h3.BinWidth = 2*delta_R;
        box(axesHandle,'on');
        title(axesHandle, sprintf('Empirical CDF of Polytope Radius Values,\n measured from a single polytope'));
        xlabel(axesHandle, 'radius value, R [m]');
        ylabel(axesHandle, 'P(R_0 \geq R)');
    end

    % 1-CDF of single polytope: the probability of occupation. instead of
    % probability of radius having that value or less
    if all(side_signs>0)
        % Seen from the centroid, there is one side in each direction
        [N,edges] = histcounts(1000*r_of_theta_all_sides,bin_edges,'Normalization','cdf');
    else
        % Some directions cross several sides: the space is occupied where
        % more sides that lead out of the polytope than sides that lead
        % into it are still ahead. The centroid may be outside
        edges = bin_edges;
        countOut = histcounts(1000*r_of_theta_all_sides(side_signs>0),bin_edges);
        countIn  = histcounts(1000*r_of_theta_all_sides(side_signs<0),bin_edges);
        N = 1 - (sum(side_signs) - cumsum(countOut-countIn))/360;
    end
    bin_center = (edges(1:end-1)+edges(2:end))/2;
    poly_size_stats.N_all_polys = [poly_size_stats.N_all_polys; 1-N];
    poly_size_stats.bin_edges_all_polys = [poly_size_stats.bin_edges_all_polys; bin_center];
    if flag_do_plots
        % plot 1-CDF of a single polytope - this is probability of occupation
        axesHandle = fcn_INTERNAL_getAxes(123453256, true);
        plot(axesHandle, bin_center,1-N);
        box(axesHandle,'on');
        title(axesHandle, sprintf('Probability of occupation at a given radius\n measured from a single polytope'));
        xlabel(axesHandle, 'radius value, R [m]');
        ylabel(axesHandle, 'P that space is occupied by obstacle at R');
    end
    % find average depth from integrating P(occupied): P(R)*delta_R, added
    % up over the bins
    expected_radius = sum((1-N(1:end-1)).*diff(bin_center));
    poly_size_stats.expected_radii = [poly_size_stats.expected_radii, expected_radius];
    if flag_do_plots
        % show expected radius on probability of occupation plot
        axesHandle = fcn_INTERNAL_getAxes(123453256, false);
        hold(axesHandle,'on');
        box(axesHandle,'on');
        plot(axesHandle, [expected_radius, expected_radius],[-0.1,1.1],'-k');
        leg2 = sprintf('expected value of R = %.2f',expected_radius);
        legend(axesHandle, 'probability of occupation',leg2);
        xlim(axesHandle, [0,1000*max_radius_field*1.1]);
        ylim(axesHandle, [-0.05,1.05]);
    end
    farthest = 1000*max(r_of_theta_all_sides);
    o_this_poly = farthest-D_L_i_avg;
    if o_this_poly < 0
        o_this_poly = 0;
    end
    %% find effective depth for d at some offset, o
    effective_depths = zeros(1,length(o));
    % loop through all possible offets (i.e. strike positions)
    for j = 1:1:length(o)
        offset = o(j);
        % integrate over all probabilities
        d_max = sqrt(max(farthest^2-offset^2,0));
        % expected value is P(R)*delta_R, added up over all depths d
        all_d = (0:length(0:delta_R:d_max)-1)*delta_R;
        R_at_all_d = sqrt(all_d.^2+offset^2);
        % the r we're at may not be have an associated probability
        % so let's find the closest R we have prob for, and its prob
        closest_indices = fcn_INTERNAL_findClosestBins(bin_center, R_at_all_d);
        effective_depths(j) = sum(1-N(closest_indices))*delta_R;
    end

    % find the closest o to the estiamted o for this poly
    [~,closest_index] = min(abs(o-o_this_poly));
    d_eff_i_eval_at_o_i = effective_depths(closest_index);
    poly_size_stats.a_d_eff_i_eval_at_o_i = [poly_size_stats.a_d_eff_i_eval_at_o_i, d_eff_i_eval_at_o_i];

    % find the closest o to the estimate o for all polys
    [~,closest_index] = min(abs(o-o_avg));
    d_eff_i_eval_at_o_avg = effective_depths(closest_index);
    poly_size_stats.a_d_eff_i_eval_at_o_avg = [poly_size_stats.a_d_eff_i_eval_at_o_avg, d_eff_i_eval_at_o_avg];

    poly_size_stats.offsets = [poly_size_stats.offsets; o];
    poly_size_stats.effective_depths = [poly_size_stats.effective_depths;effective_depths];
    poly_size_stats.effective_depth_scalars = [poly_size_stats.effective_depth_scalars,mean(effective_depths(effective_depths>smallest_depth))];
% end loop through all polys
end
mean_d_eff = mean(poly_size_stats.effective_depths,1);
poly_size_stats.mean_d_eff = mean_d_eff;

% find the closest o to the estimate o for all polys
[~,closest_index] = min(abs(o-o_avg));
d_eff_avg_eval_at_o_avg = mean_d_eff(closest_index);
poly_size_stats.d_eff_avg_eval_at_o_avg = d_eff_avg_eval_at_o_avg;

% find average of average scalar value of average d_eff curve
poly_size_stats.mean_d_eff_scalar = mean(mean_d_eff(mean_d_eff>smallest_depth));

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
    % How the average settles: over the first few curves, up to as many as
    % there are
    axesHandle = fcn_INTERNAL_getAxes(12345329, true);
    hold(axesHandle,'on');
    box(axesHandle,'on');
    num_curves = [1,5,20,50,100,500];
    num_curves = num_curves(num_curves<=size(poly_size_stats.effective_depths,1));
    for i = 1:1:length(num_curves)
        avg_curve = mean(poly_size_stats.effective_depths(1:num_curves(i),:),1);
        plot(axesHandle, o,avg_curve,'LineWidth',i,'DisplayName',sprintf('first %.0f polytopes',num_curves(i)));
    end
    xlabel(axesHandle, 'offset from centroid, o [m]');
    ylabel(axesHandle, 'effective depth, d_{eff} [m]');
    title(axesHandle, 'Average effective depth, from more and more polytopes');
    legend(axesHandle);

    % The main result: each polytope's effective depth as a function of the
    % offset, and their average
    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes(figHandle);
    hold(axesHandle,'on');
    box(axesHandle,'on');
    h_each = plot(axesHandle, o, poly_size_stats.effective_depths, 'Color', 0.7*[1 1 1]);
    h_mean = plot(axesHandle, o, mean_d_eff, 'k-', 'LineWidth', 3);
    h_scalar = plot(axesHandle, [0 max(o)], poly_size_stats.mean_d_eff_scalar*[1 1], 'k-');
    xlabel(axesHandle, 'offset from centroid, o [m]');
    ylabel(axesHandle, 'effective depth, d_{eff} [m]');
    title(axesHandle, 'Effective depth of each polytope, and their average');
    legend(axesHandle, [h_each(1) h_mean h_scalar], {'each polytope','average','average over the offsets'});
end % Ends the flag_do_plot if statement

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end


end % Ends main function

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

%% fcn_INTERNAL_findRadii
function [allThetas, allRadii, allSigns] = fcn_INTERNAL_findRadii(corners)
% How far each side is from (0,0), in every direction that crosses it, one
% whole degree at a time. The sign is 1 where a line from (0,0) leaves the
% polytope through that side, and -1 where it enters. The corners may run
% either way around; the first is repeated at the end.
signedArea = sum(corners(1:end-1,1).*corners(2:end,2) - corners(2:end,1).*corners(1:end-1,2))/2;
if signedArea<0
    corners = flipud(corners);
end
starts = corners(1:end-1,:);
ends   = corners(2:end,:);
crossProducts = starts(:,1).*ends(:,2) - starts(:,2).*ends(:,1); % > 0: counter-clockwise, seen from (0,0)
tolerance = 1e-12*max(sum(corners.^2,2));
seesEverySideOnce = all(crossProducts>-tolerance);

allThetas = []; allRadii = []; allSigns = [];
for ith_side = 1:size(starts,1)
    if abs(crossProducts(ith_side))<=tolerance
        continue % this side points at (0,0), so it fills no angle
    end
    sideSign = sign(crossProducts(ith_side));
    % The angles where the side starts and ends, counter-clockwise
    if sideSign>0
        firstTheta = atan2d(starts(ith_side,2),starts(ith_side,1));
        lastTheta  = atan2d(ends(ith_side,2),ends(ith_side,1));
    else
        firstTheta = atan2d(ends(ith_side,2),ends(ith_side,1));
        lastTheta  = atan2d(starts(ith_side,2),starts(ith_side,1));
    end
    if firstTheta<0, firstTheta = firstTheta + 360; end
    if lastTheta<0,  lastTheta  = lastTheta + 360; end
    if firstTheta>lastTheta
        % this side crosses 0 degrees
        thetas = [ceil(firstTheta):359, 0:floor(lastTheta)];
    else
        thetas = ceil(firstTheta):floor(lastTheta);
    end
    if ~seesEverySideOnce
        % Here the numbers of sides are compared, so a direction that goes
        % exactly through a corner may count for one of its sides only
        thetas = thetas(thetas~=lastTheta);
    end
    % The line through the side, in polar form
    direction = ends(ith_side,:) - starts(ith_side,:);
    radii = crossProducts(ith_side)./(cosd(thetas)*direction(2) - sind(thetas)*direction(1));
    allThetas = [allThetas, thetas]; %#ok<AGROW>
    allRadii  = [allRadii, radii]; %#ok<AGROW>
    allSigns  = [allSigns, sideSign*ones(size(thetas))]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_findRadii

%% fcn_INTERNAL_getAxes
function axesHandle = fcn_INTERNAL_getAxes(figNumber, flagClear)
% The axes of the figure with this number. Both are made if they are not
% there. If flagClear is true, the figure is cleared first.
figHandle = figure(figNumber);
if flagClear
    clf(figHandle);
end
axesHandle = get(figHandle,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes('Parent',figHandle);
end
end % Ends fcn_INTERNAL_getAxes

%% fcn_INTERNAL_findClosestBins
function closestIndices = fcn_INTERNAL_findClosestBins(binCenters, values)
% For each value, the index of the closest bin center; the lower one if two
% are equally close. The bin centers are evenly spaced, so the place is
% worked out from the spacing, and only the bins next to it are compared.
% This gives the same answer as comparing every value with every bin, in a
% small part of the time.
Nbins = length(binCenters);
if Nbins<2
    closestIndices = ones(size(values));
    return
end
binWidth = binCenters(2)-binCenters(1);
guesses = floor((values-binCenters(1))/binWidth) + 1;
candidates = min(max(guesses + [-1; 0; 1; 2], 1), Nbins);
[~, bestRows] = min(abs(reshape(binCenters(candidates),size(candidates)) - values), [], 1);
closestIndices = candidates(sub2ind(size(candidates), bestRows, 1:length(values)));
end % Ends fcn_INTERNAL_findClosestBins

