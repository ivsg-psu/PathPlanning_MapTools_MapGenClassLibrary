function unocc_ests = fcn_MapGen_polytopesPredictUnoccupancyRatio(...
    pre_shrink_polytopes,polytopes,des_gap_size, figNum, options)
% fcn_MapGen_polytopesPredictUnoccupancyRatio
% Given a polytope field, both before and after shrinking, use different
% methods to predict linear and area unoccupancy (which is 1-occupancy)
%
% FORMAT:
%     unocc_ests = fcn_MapGen_polytopesPredictUnoccupancyRatio(...
%     pre_shrink_polytopes,polytopes,des_gap_size, (FigNum=figNum))
%
% The older form, with the figure number by position, still works. It is kept
% for existing code, and will be removed some day.
%
% INPUTS:
%     pre_shrink_polytopes - the fully tiled field
%     polytopes - the field after shrinking has been applied
%     gap_size - the commanded gap size used when shrinking was applied
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot histograms of the side angles, and of
%      how much longer a gap is along a line than it is wide. Default is [] (no figure).
%      If set to -1, skips any input checking or debugging, no figures will
%      be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%
%     unocc_ests - struct of different unooccupancy ratio estimation methods.
%     All are ratios, whatever the size of the map (except mean_exp_rad, the
%     mean expected radius in thousandths of the map's unit):
%         A_unocc_meas: the free part of the area, measured
%         A_unocc_est_...: predictions of it. The best is
%             A_unocc_est_parallelograms_and_kites, for narrow gaps
%         L_unocc_est_...: predictions of the free part of a horizontal line
%             across the map. They are rough, and can be negative
%     Polytopes that shrank to nothing are left out
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_statsPolytopes
%     fcn_MapGen_polytopesRadiusDistributions
%
% EXAMPLES:
%
% See the script: script_test_fcn_MapGen_polytopesPredictUnoccupancyRatio.m
% for tests of area unoccupancy methods compared to calculated area unoccupancy
% for a test of the linear unoccupancy/occupancy estiamtes (which depends on a path planner
% to measure ground truth as a means of comparison) please see the file:
% script_test_linear_occupancy.m
% in the repo PathPlanning_GridFreePathPlanners_BoundedAStar
%
% Questions or comments? contact sjh6473@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2022_01_17 by Sean Brennan, sbrennan@psu.edu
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
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Reads field_stats.experimental_linear_density_mean, the field that
%   % fcn_MapGen_statsPolytopes makes; the old name linear_density_mean
%   % does not exist, so every call errored (B004)
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Options can be given by name, FigNum=3; the older form still works
% - Checks its inputs with MATLAB's own functions, not DebugTools
% - Every plotting command names its figure or axes
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The kites were worked out by dividing a list as a matrix, which was right
%   % only if all corners had the same angle (B052)
% - L_unocc_est_gap_size: the same mistake, and cos(pi-angle) where
%   % sin(angle) was needed, gave free lengths near 0 or below. It now
%   % averages over the gaps that lines cross
% - The predictions are ratios for maps of any size. Before, they were
%   % right only for maps with a width and an area of 1
% - The ..._kites_avg estimate is no longer NaN if all corners are of one kind
% - Leaves out polytopes that shrank to nothing; clear error if none is left
% - The figure shows the histograms; it was left empty, and two more figures
%   % opened at every call

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - fill in to-do items here.


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    pre_shrink_polytopes
    polytopes
    des_gap_size
    figNum = []            % OLD positional 4th input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopesPredictUnoccupancyRatio:bothForms', ...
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
            error('MapGen:polytopesPredictUnoccupancyRatio:badPreShrinkPolytopes', 'pre_shrink_polytopes must be a structure array.');
        end

        % Check the polytopes input
        fcn_MapGen_checkPolytopes(polytopes, 'polytopesPredictUnoccupancyRatio');

        % Check the des_gap_size input: one number
        if ~isnumeric(des_gap_size) || ~isscalar(des_gap_size)
            error('MapGen:polytopesPredictUnoccupancyRatio:badGapSize', 'des_gap_size must be one number.');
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

%% extract necessary stats from polytopes
% A polytope that shrank to nothing covers nothing, so it is left out
pre_shrink_polytopes = reshape(pre_shrink_polytopes,1,[]);
polytopes = reshape(polytopes,1,[]);
if ~isempty(polytopes)
    polytopes = polytopes(arrayfun(@(p) p.area>0 && all(isfinite(p.vertices(:))), polytopes));
end
if isempty(pre_shrink_polytopes) || isempty(polytopes)
    error('MapGen:polytopesPredictUnoccupancyRatio:noPolytopes', ...
        'Both maps need at least one polytope that has an area. A map without polytopes is all free.');
end

pre_shrink_stats = fcn_MapGen_statsPolytopes(pre_shrink_polytopes, -1);
total_area = pre_shrink_stats.total_area;
map_width  = pre_shrink_stats.max_x - pre_shrink_stats.min_x; % the length of a line across the map
R_bar_initial = pre_shrink_stats.average_max_radius;
field_stats = fcn_MapGen_statsPolytopes(polytopes, -1);
field_avg_r_D = field_stats.avg_r_D;
occ_area = field_stats.occupied_area;
r_occ_meas = occ_area/total_area; % calculated occupancy ratio
r_unocc_meas = 1-r_occ_meas;
lambda = field_stats.experimental_linear_density_mean;
P_tot = field_stats.total_perimeter;
P_tot_orig = pre_shrink_stats.total_perimeter;
N_vert = field_stats.NtotalVertices;
% write out measured unoccupancy ratio to return struct
unocc_ests.A_unocc_meas = r_unocc_meas;

% The estimates below that start with area_ are areas; they are divided by
% the area of the map to give ratios

%% simple A_unocc estimates: perimeter
area_perim = 1/2*des_gap_size*P_tot;
unocc_ests.A_unocc_est_density = des_gap_size^2*lambda/total_area; % theoretial occupancy ratio from gap size
unocc_ests.A_unocc_est_perim = area_perim/total_area;
unocc_ests.A_unocc_est_orig_perim = 1/2*des_gap_size*P_tot_orig/total_area;
unocc_ests.A_unocc_est_perim_improved = (area_perim + N_vert/3*des_gap_size^2*sqrt(3)/4)/total_area;

%% advanced A_unocc estimates: parallelograms
% modify perimieter estimate by subtracting one parallelogram from each vertex
% we can do this with one parellelogram per angle for the average angle size instead of a unique parallelogram
% note this is interior angles
% parallelogram
angles = field_stats.angle_column_no_nan;
parallelogram_areas = des_gap_size/2*des_gap_size/2*sin(angles);
total_parallelogram_area = sum(parallelogram_areas);
unocc_ests.A_unocc_est_parallelogram = (area_perim + total_parallelogram_area)/total_area;
% average parallelogram
average_sine = mean(sin(angles));
total_avg_parallelogram_area = des_gap_size/2*des_gap_size/2*average_sine*numel(parallelogram_areas);
unocc_ests.A_unocc_est_avg_parallelogram = (area_perim + total_avg_parallelogram_area)/total_area;

%% advanced A_unocc estimates: parallelograms and kites
% if the angle is over 90, 180-the angle forms a kite rather than a parallelogram
angles_acute  = angles(angles <= pi/2);
angles_obtuse = angles(angles > pi/2);
total_parallelogram_area_acute = sum(des_gap_size/2*des_gap_size/2*sin(angles_acute));
total_kite_areas = sum(fcn_INTERNAL_kiteArea(angles_obtuse, des_gap_size/2));
% The same from the average angles. Without angles of a kind, there is no
% average of them, and nothing to add
total_parallelogram_area_acute_avg = 0;
if ~isempty(angles_acute)
    total_parallelogram_area_acute_avg = numel(angles_acute)*des_gap_size/2*des_gap_size/2*sin(mean(angles_acute));
end
total_kite_areas_avg = 0;
if ~isempty(angles_obtuse)
    total_kite_areas_avg = numel(angles_obtuse)*fcn_INTERNAL_kiteArea(mean(angles_obtuse), des_gap_size/2);
end
unocc_ests.A_unocc_est_parallelograms_and_kites = (area_perim + total_parallelogram_area_acute + total_kite_areas)/total_area;
unocc_ests.A_unocc_est_parallelograms_and_kites_avg = (area_perim + total_parallelogram_area_acute_avg + total_kite_areas_avg)/total_area;

%% poly fit estimate
% for explanation of these magic numbers, please see slide deck in /Documentation
A = -0.0000615365;
B = 0.101206/6.26521;
C = 0;
x = des_gap_size/R_bar_initial*100;
unocc_ests.A_unocc_est_poly_fit = A*x^2+B*x+C;

%% r_L,unocc estimates
% Each is the free part of a horizontal line across the map: a length,
% divided by the width of the map

%% r_L,unocc from gap width and side angle
N_int = field_stats.experimental_linear_density_mean;
num_spaces = N_int + 1;
sides = [];
AABBs = [];
slant_AABBs = [];
for j=1:numel(polytopes)
    poly = polytopes(j);
    sides = [sides; diff(poly.vertices)]; %#ok<AGROW>
    min_x = min(poly.xv);
    max_x = max(poly.xv);
    min_y = min(poly.yv);
    max_y = max(poly.yv);
    x_25th = prctile(poly.xv,25);
    x_75th = prctile(poly.xv,75);
    y_25th = prctile(poly.yv,25);
    y_75th = prctile(poly.yv,75);
    AABBs = [AABBs; min_x, min_y, max_x, max_y]; %#ok<AGROW>
    slant_AABBs = [slant_AABBs; x_25th, y_25th, x_75th, y_75th]; %#ok<AGROW>
end
side_lengths = sqrt(sum(sides.^2,2));
side_angles = atan2(sides(:,2),sides(:,1));

% A gap beside a side at this angle from horizontal is 1/|sin(angle)| times
% as long along a horizontal line as it is wide: once for an upright side,
% and longer the flatter the side is. A line crosses a side the more often,
% the taller the side is: length*|sin(angle)|. So the average over the gaps
% that lines cross is the sum of the lengths over the sum of the heights
side_heights = abs(sides(:,2));
effective_gap_scaling = side_lengths(side_heights>0)./side_heights(side_heights>0); % one for each side
avg_effective_gap_scaling = sum(side_lengths)/sum(side_heights);
L_space = des_gap_size*avg_effective_gap_scaling;
unocc_ests.L_unocc_est_gap_size = num_spaces*L_space/map_width;

%% r_L,unocc from N_int and average polytope width
poly_widths = AABBs(:,3) - AABBs(:,1);
slant_poly_widths = slant_AABBs(:,3) - slant_AABBs(:,1);
avg_poly_width = mean(poly_widths);
avg_slant_poly_width = mean(slant_poly_widths);
unocc_ests.L_unocc_est_AABB_width = 1-N_int*avg_poly_width/map_width;
unocc_ests.L_unocc_est_slant_AABB_width = 1-N_int*avg_slant_poly_width/map_width;

%% r_L,unocc from N_int and statistics on polytope radius
% avg_radii = field_stats.all_average_radius;
% all_radii = field_stats.all_radii;
min_radius = field_stats.average_min_radius;
avg_vertex = field_stats.average_vertex_angle;
min_radius_est = min_radius*sind(avg_vertex/2);
min_radius_est2 = min_radius*sind((180-avg_vertex)/2);
unocc_ests.L_unocc_est_avg_circle_min_rad = 1-N_int*2*pi/4*(min_radius)/map_width;
unocc_ests.L_unocc_est_avg_circle_min_rad_est_1 = 1-N_int*2*pi/4*(min_radius_est)/map_width;
unocc_ests.L_unocc_est_avg_circle_min_rad_est_2 = 1-N_int*2*pi/4*(min_radius_est2)/map_width;

%% r_L,unocc from gap width assuming side angle is 90deg
unocc_ests.L_unocc_est_gap_size_normal = num_spaces*des_gap_size/map_width;

%% poly fit estimate
% for explanation of these magic numbers, please see slide deck in /Documentation
A = 1.07439;
B = 0.0106664/0.0405198;
C = 0;
x = field_avg_r_D;
L_occ_est_poly_fit = A*x^2+B*x+C;
unocc_ests.L_unocc_est_poly_fit = 1 - L_occ_est_poly_fit;

%% estimate using effective depth from calculus
% fcn_MapGen_polytopesRadiusDistributions gives lengths in thousandths
poly_size_stats = fcn_MapGen_polytopesRadiusDistributions(polytopes, -1);
d_eff = poly_size_stats.mean_d_eff_scalar;
L_occ_est_d_eff = N_int*d_eff/1000*2/map_width;
unocc_ests.L_unocc_est_d_eff = 1 - L_occ_est_d_eff;

d_eff = mean(poly_size_stats.effective_depth_scalars);
unocc_ests.L_unocc_est_d_eff5 = 1 - N_int*d_eff/1000*2/map_width;

%% estimate using expected radius form calculus
expected_rad = mean(poly_size_stats.expected_radii);
unocc_ests.mean_exp_rad = expected_rad;
L_occ_est_exp_r = N_int*2*pi/4*(expected_rad/1000)/map_width;
unocc_ests.L_unocc_est_exp_r = 1 - L_occ_est_exp_r;

unocc_ests.L_unocc_est_d_eff2 = 1 - N_int/1000*2*mean(poly_size_stats.a_d_eff_i_eval_at_o_i)/map_width;
unocc_ests.L_unocc_est_d_eff3 = 1 - N_int/1000*2*mean(poly_size_stats.a_d_eff_i_eval_at_o_avg)/map_width;
unocc_ests.L_unocc_est_d_eff4 = 1 - N_int/1000*2*poly_size_stats.d_eff_avg_eval_at_o_avg/map_width;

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

    axesHandle = subplot(1,2,1,'Parent',figHandle);
    histogram(axesHandle, side_angles*180/pi,'BinWidth',10,'FaceColor','r','FaceAlpha',0.4)
    xlabel(axesHandle, 'polytope side angle from horizontal [deg]')
    ylabel(axesHandle, 'count')
    title(axesHandle, 'Histogram of side angles')

    axesHandle = subplot(1,2,2,'Parent',figHandle);
    histogram(axesHandle, min(effective_gap_scaling,10),'BinWidth',0.5,'FaceColor','g','FaceAlpha',0.4)
    xlabel(axesHandle, 'gap along a horizontal line / gap width (10: 10 or more)')
    ylabel(axesHandle, 'count')
    title(axesHandle, 'Histogram of gap scaling')

end % Ends the flag_do_plot if statement

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end


end % Ends the function

%% Functions follow

%% fcn_INTERNAL_kiteArea
function areas = fcn_INTERNAL_kiteArea(insideAngles, halfGap)
% The free space at a corner that the strips along its two sides leave out:
% a kite with two right angles, whose short sides are half a gap long. a+c
% is its length and 2*b its width. The area is halfGap^2*cot(angle/2), and
% negative for a corner that points inward, where the strips overlap
a = halfGap*cos((pi-insideAngles)/2);
b = halfGap*sin((pi-insideAngles)/2);
c = b./tan(insideAngles/2);
areas = (a+c).*(2*b)/2;
end % Ends fcn_INTERNAL_kiteArea
