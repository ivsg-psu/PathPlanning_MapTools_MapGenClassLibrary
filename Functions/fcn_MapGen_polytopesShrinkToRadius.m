function [shrunkPolytopes,muFinal,sigmaFinal] = ...
    fcn_MapGen_polytopesShrinkToRadius(...
    polytopes,...
    desiredRadius,...
    sigmaRadius,...
    minRadius,...
    figNum, options)
% fcn_MapGen_polytopesShrinkToRadius shrinks the polytopes to achieve the
% desired mean radius and specified variance
%
% FORMAT:
% 
% [shrunkPolytopes,muFinal,sigmaFinal] = ...
%     fcn_MapGen_polytopesShrinkToRadius(...
%     polytopes,...
%     desiredRadius,...
%     sigmaRadius,...
%     minRadius,...
%     (FigNum=figNum))
%
% The older form, with the figure number by position, (figNum), still
% works. It is kept for existing code, and will be removed some day.
%
% INPUTS:
%
%     polytopes: original polytopes with same fields as shrunkPolytopes
%
%     desiredRadius: desired average max radius   
%
%     sigmaRadius: desired variance in the radii 
%
%     minRadius: minimum acceptable radius
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. Default is [] (no figure).
%     If set to -1, skips any input checking or debugging, no figures will
%     be generated, and sets up code to maximize speed.
%
% OUTPUTS:
%
%     shrunkPolytopes: a structure of shrunken polytopes. Each keeps its
%     cost and its parent_poly_id
%
%     muFinal: final average maximum radius achieved
%
%     sigmaFinal: final variance achieved
%   
%
% DEPENDENCIES:
%
%     fcn_MapGen_checkPolytopes
%     fcn_MapGen_polytopeShrinkToRadius
%     fcn_MapGen_plotPolytopes
%     normrnd (Statistics and Machine Learning Toolbox)
%
% EXAMPLES:
%
% For additional examples, see: script_test_fcn_MapGen_polytopesShrinkToRadius
%
% This function was written on 2019_08_29 by Seth Tau
% Questions or comments? sat5340@psu.edu 
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
% 
% 2021-06-08 by Sean Brennan, sbrennan@psu.edu
% - revised function to prep for MapGen class 
% - added plotting option
% - added comments, added debugging option
% 
% 2021-06-12 by Sean Brennan, sbrennan@psu.edu
% - added minimum radius check on inputs, throws warning if min radius
%   % less than zero.
% - made warnings more clear on the truncations.
% 
% 2021-06-16 by Sean Brennan, sbrennan@psu.edu
% - added more comments via Seth's inputs
% 
% 2021-07-06 by Sean Brennan, sbrennan@psu.edu
% - added positive input checking to fcn_MapGen_polytopesShrinkToRadius
% 
% 2025_04_25 by Sean Brennan, sbrennan@psu.edu
% - added global debugging options
% - switched input checking to fcn_DebugTools_checkInputsToFunctions
% 
% 2025_07_14 by Sean Brennan, sbrennan@psu.edu
% - cleaned up variable naming for clarity and avoid underscores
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
% - Checks its inputs without DebugTools: with MATLAB's own functions, and
%   % fcn_MapGen_checkPolytopes
% - Layout and plotting (by handle) follow the IVSG function template v1.2
% - Debug mode plots into debug_figNum; it named fig_for_debug, which was
%   % never set
% - The loop that adjusts the mean radius always ends (B027). If the mean
%   % cannot be reached, for example because minRadius is larger than
%   % desiredRadius, the function stops with an error
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The obstacles keep their cost (B040, fixed in
%   % fcn_MapGen_polytopesFillFieldsFromVertices)
% - Accepts polytopes that lack some of the fields, such as stored map 8
% - The check that the radii can be reached compares each old radius with one
%   % new radius. Before, it compared each with all of them

% TO-DO:
% 
% 2025_11_20 by Sean Brennan, sbrennan@psu.edu
% - Vectorize the for loop if possible
% - check inputs are positive numbers where appropriate (e.g. make a
%    % "positive number" check


% Declare the inputs. This block only names the inputs and sets the
% defaults. The real input checks are in the gated section below.
arguments
    polytopes
    desiredRadius
    sigmaRadius
    minRadius
    figNum = []            % OLD positional last input, kept for existing callers
    options.FigNum = []    % Figure to plot in; [] for none, -1 for fast mode
end

% Merge the two forms: use whichever was given. Giving both is an error,
% since it is not clear which was meant.
if isempty(figNum)
    figNum = options.FigNum;
elseif ~isempty(options.FigNum)
    error('MapGen:polytopesShrinkToRadius:bothForms', ...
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
        fcn_MapGen_checkPolytopes(polytopes, 'polytopesShrinkToRadius');

        % Check the desiredRadius input: one number, zero or more
        if ~isnumeric(desiredRadius) || ~isscalar(desiredRadius) || isnan(desiredRadius) || desiredRadius<0
            error('MapGen:polytopesShrinkToRadius:badDesiredRadius', ...
                'desiredRadius must be one number, zero or more.');
        end

        % Check the sigmaRadius input: one number
        if ~isnumeric(sigmaRadius) || ~isscalar(sigmaRadius) || isnan(sigmaRadius)
            error('MapGen:polytopesShrinkToRadius:badSigmaRadius', ...
                'sigmaRadius must be one number, and not NaN.');
        end

        % Check the minRadius input: one number, zero or more
        if ~isnumeric(minRadius) || ~isscalar(minRadius) || isnan(minRadius) || minRadius<0
            error('MapGen:polytopesShrinkToRadius:badMinRadius', ...
                'minRadius must be one number, zero or more.');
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


%% find current distribution
old_max_radii = [polytopes.max_radius]';
Nradii = length(old_max_radii);
old_r_mu = mean(old_max_radii);
old_r_sigma = std(old_max_radii);

if flag_do_debug
    fprintf(1,'Target distrubution statistics:\n');
    fprintf(1,'\tMean: %.4f\n',desiredRadius);
    fprintf(1,'\tStd dev: %.4f\n',sigmaRadius);
    
    fprintf(1,'Input distrubution statistics:\n');
    fprintf(1,'\tMean: %.4f\n',old_r_mu);
    fprintf(1,'\tStd dev: %.4f\n',old_r_sigma);
    
    % fcn_MapGen_OLD_plotPolytopes(polytopes,fig_for_debug,'b',2);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(polytopes, (plotFormat), (fillFormat), (debug_figNum)); %#ok<NASGU>
    
    axesHandle = axes('Parent',clf(figure(debug_figNum+1)));
    histogram(axesHandle,old_max_radii,20)
    title(axesHandle,sprintf('Histogram of input radii. Mean: %.4f, Std-dev: %.4f. Targets are: %.4f and %.4f',...
        old_r_mu,old_r_sigma,...
        desiredRadius,...
        sigmaRadius));
end


if old_r_mu < desiredRadius
    error('cannot achieve the desired radius by shrinking because average radius is already smaller than desired radius')
end

%% determine desired distribution
new_r_dist = normrnd(desiredRadius,sigmaRadius,[Nradii,1]);

% adjust to ensure the mean value is mu. SETH: is this necessary?
new_r_dist = new_r_dist + (desiredRadius-mean(new_r_dist)); 


if flag_do_debug
    new_r_mu = mean(new_r_dist);
    new_r_sigma = std(new_r_dist);
    fprintf(1,'Ideal distrubution statistics:\n');
    fprintf(1,'\tMean: %.4f\n',new_r_mu);
    fprintf(1,'\tStd dev: %.4f\n',new_r_sigma);
    
    targetAxes = axes('Parent',clf(figure(debug_figNum+2)));
    histogram(targetAxes,new_r_dist,20)
    title(targetAxes,sprintf('Histogram of target radii. Mean: %.4f, Std-dev: %.4f. Targets are: %.4f and %.4f',...
        new_r_mu,new_r_sigma,...
        desiredRadius,...
        sigmaRadius));
   
end

% Check to see if truncation will occur. THis is checked by using the
% definition of the maximum radius and minimum radius, and checking how
% many points fall outside of this range. If there are truncations, warn
% the user.

% % OLD: uses a single maximum for all polytopes
% max_r_dist = max(old_max_radii); % largest possible radius
% NEW: uses a each polytope's maximum. SETH: the above code gives wrong
% answers if there's a few polytopes that have very large initial radii,
% when other polytopes have small initial radii.

max_r_dist = old_max_radii; % largest possible radius for each polytope
min_r_dist = minRadius; % smallest possible radius
Ntruncations = sum((new_r_dist>max_r_dist)+(new_r_dist<min_r_dist));

% Warn the user:
if flag_do_debug
    if  Ntruncations> 0
        st = dbstack;
        warning('on','backtrace');
        warning('In function: %s, in file: %s\n\tThe standard deviation will skewed due to truncated distribution.\n\tThe number of truncations per total population of polytopes is: %.0d out of %.0d',...
            st(1).name,st(1).file,Ntruncations,Nradii);
    end
end

% Force the tails of the distribution that stick out of the truncation
% limits, to the truncation limits. So we can re-check how much this
% truncation affects the mean. Specifically: Truncating the edges will
% cause mean to shift. So move the mean around slightly, but each motion
% may require truncation again. Essentially, this piles all the tails of
% the distribution back onto the edges. (not very normal, btw). NOTE: if a
% single-valued max value is used for all polytopes (not just the max for
% EACH polytope), then the code below only works if max radius on all
% polytopes is about the same. If there are a few polytopes with large
% radii, while others are small, then this calculation will still give
% wrong answers.

new_r_dist(new_r_dist>max_r_dist) = max_r_dist(new_r_dist>max_r_dist); % truncate any values that are too large
new_r_dist(new_r_dist<min_r_dist) = min_r_dist; % truncate any values that are too small
[new_r_dist, thisError] = fcn_INTERNAL_adjustMean(new_r_dist, desiredRadius, max_r_dist, min_r_dist);
if thisError > 1e-10 && ~isa(new_r_dist,'double')
    % Numbers of class single are too coarse to get this close: go on with
    % class double
    [new_r_dist, thisError] = fcn_INTERNAL_adjustMean(...
        double(new_r_dist), double(desiredRadius), double(max_r_dist), double(min_r_dist));
end

% What is left is allowed only if it is as small as rounding makes it
roundingError = 1000*max(eps(full(abs(new_r_dist))));
if thisError > max(1e-10, roundingError)
    error('MapGen:polytopesShrinkToRadius:radiusNotReachable', ...
        ['cannot achieve the desired radius: the average radius cannot get closer to %g than %g. ' ...
        'The smallest radius allowed, minRadius, is %g.'], desiredRadius, mean(new_r_dist), minRadius);
end

if flag_do_debug
    muFinal = mean(new_r_dist);
    sigmaFinal = std(new_r_dist);
    fprintf(1,'Target distrubution statistics:\n');
    fprintf(1,'\tMean: %.4f\n',muFinal);
    fprintf(1,'\tStd dev: %.4f\n',sigmaFinal);

   hold(targetAxes,'on');
   histogram(targetAxes,new_r_dist,20)
   title(targetAxes,sprintf('Histogram of bounded target radii. Mean: %.4f, Std-dev: %.4f. Targets are: %.4f and %.4f',...
       muFinal,sigmaFinal,...
       desiredRadius,...
       sigmaRadius));

end

%% shrink polytopes to achieve the distribution
% Sort the radii changes by size. Effectively, this randomizes the changes
% against the old polytopes, since the size of the new radii were
% determined randomly.
% The following lines effectively forces the "sorted" radii and indices to
% match the new_r_dist.
%
% Sorting was used to ensure the biggest old polytope
% becomes the biggest new polytope. This is an easy way to ensure
% there is usually a large enough polytope to shrink for each new polytope.
% Othewise, we might have to grow some obstacles to achieve the
% distribution and this could cause overlapping since the original
% polytopes are tiled together.

[new_radii_sorted,ob_index] = sort(new_r_dist);
% % Uncomment to skip sorting:
% new_radii_sorted = new_r_dist;
% ob_index = find(new_r_dist>=0);

% Check that the old polytopes are large enough to shrink and 
% achieve the new radius distribution. Want all the changes to be smaller
% than -2 times the minimum radius, to ensure we do not get singular
% polytopes.
change_in_radii = sort(old_max_radii)-sort(new_r_dist);
Num_goal_polys_smaller_than_start = sum(change_in_radii>=-2*minRadius);
if  Num_goal_polys_smaller_than_start < Nradii
    error('distribution is unachievable with generated map')
end

% The shrunk polytopes are collected one by one, and joined at the end: they
% can have fields that the given polytopes do not have
collectedPolytopes = cell(1,Nradii);

% Loop through each polytope, shrinking it to the reference size
for ith_radii = 1:length(new_radii_sorted)
    shrinker = polytopes(ob_index(ith_radii)); % obstacle to be shrunk
    des_rad = new_radii_sorted(ith_radii);
        
    % keep it at the place of the given polytope
    collectedPolytopes{ob_index(ith_radii)} = ...
        fcn_MapGen_polytopeShrinkToRadius(...
        shrinker,des_rad, -1);
end

if 0<Nradii
    shrunkPolytopes = reshape([collectedPolytopes{:}],size(polytopes));
else
    shrunkPolytopes = polytopes;
end

% Fill in mu and sigma values from final result
final_max_radii = [shrunkPolytopes.max_radius]';
muFinal = mean(final_max_radii);
sigmaFinal = std(final_max_radii);

if flag_do_debug
    fprintf(1,'Final distrubution statistics:\n');
    fprintf(1,'\tMean: %.4f\n',muFinal);
    fprintf(1,'\tStd dev: %.4f\n',sigmaFinal);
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
    % fcn_MapGen_OLD_plotPolytopes(shrunkPolytopes,figNum,'b',2);
    plotFormat.LineWidth = 2;
    plotFormat.MarkerSize = 10;
    plotFormat.LineStyle = '-';
    plotFormat.Color = [0 0 1];
    fillFormat = [];
    h_plot = fcn_MapGen_plotPolytopes(shrunkPolytopes, (plotFormat), (fillFormat), (figNum)); %#ok<NASGU>

end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file); 
end

end % Ends function



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _                 
%  |  ____|              | | (_)                
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___ 
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%                                               
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_adjustMean
function [new_r_dist, thisError] = fcn_INTERNAL_adjustMean(new_r_dist, desiredRadius, max_r_dist, min_r_dist)
% Shifts the radii until their mean is the desired one, keeping each radius
% between min_r_dist and its own max_r_dist. The loop ends when the mean is
% right, or when it has stopped getting closer. The second happens when no
% set of allowed radii has this mean, or when rounding keeps the mean from
% getting within 1e-10 (radii of class single, or very large ones).
% thisError is how far the mean still is from the desired one.
smallestError = inf;     % the closest that the mean has been
NroundsWithoutGain = 0;  % rounds since then
maxRoundsWithoutGain = 1000;
thisError = abs(mean(new_r_dist) - desiredRadius);
while thisError > 1e-10 && NroundsWithoutGain < maxRoundsWithoutGain
    if thisError < smallestError
        smallestError = thisError;
        NroundsWithoutGain = 0;
    else
        NroundsWithoutGain = NroundsWithoutGain + 1;
    end
    new_r_dist = new_r_dist + (desiredRadius-mean(new_r_dist));
    new_r_dist(new_r_dist>max_r_dist) = max_r_dist(new_r_dist>max_r_dist);
    new_r_dist(new_r_dist<min_r_dist) = min_r_dist;
    thisError = abs(mean(new_r_dist) - desiredRadius);
end
end % Ends fcn_INTERNAL_adjustMean

