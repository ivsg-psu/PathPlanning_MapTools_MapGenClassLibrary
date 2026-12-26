% script_ui_manuallyDefineMapLayers
%
% allow the user to draw polytopes on an opened figure
% store these polytopes in a 2D polytope matrix where each row is a map layer
% (i.e. a set of polytopes defining one type of feature like impassable obstacles
% water features, passable obstacles, rough patches, etc.) and each column is
% a single polytope
%
% REVISION HISTORY:
%
% 2022_15_Sept by S. Harnett
% -- first write of script
% 2022_16_Sept by S. Harnett
% -- allowing user to set polytope costs and changing from matrices of polytopes to cell array
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Sets the costs with fcn_MapGen_polytopesSetCosts. The older function
%   % stored a whole structure as the cost, so flattening the map failed (B051)
% - Shapes with a corner that points inward are allowed
% - The colors repeat also for layers 12, 18 and so on
% - Stops with a message if no file is chosen; a layer may be empty; a
%   % polytope needs at least 3 points
%%%%%%%%%%%%%%§

clear all; %#ok<CLALL>
close all; 

% prompt user to open a fig file
sprintf("Select a satellite photo or other map figure with appropriate coordinates\n")
[FileName,PathName,FilterIndex] = uigetfile('.fig');
if isequal(FileName,0)
    error('No figure file was chosen, so there is no map to draw on. Run the script again.');
end
% open the file of interest, hold on so we can draw on it
openfig(fullfile(PathName,FileName));
hold on;

% want to create a 2D polytope array, of different "maps layers"
prompt_map_layers = "How many map layers would you like to make?\n";
map_layers = input(prompt_map_layers);
% each map layer should have its own color, if possible
colors = ['r','g','c','m','b','y'];
if map_layers > length(colors)
    warning('on','backtrace');
    warning("There are more map layers than colors to plot them in, colors will be recycled\n")
end

for map_layer = 1:map_layers
    prompt_polys = sprintf("How many polytopes would you like to make on layer %i of %i?\n",map_layer,map_layers);
    polys = input(prompt_polys);
    polytopes_this_layer = [];
    for poly = 1:polys
        sprintf("Click all the vertices you would like to make in polytope %i of %i,\n then press return. You do not need to close the polytope (this is done automatically \n between the first and last points.\n",poly,polys)
        pos = ginput;
        while size(pos,1)<3
            fprintf(1,'A polytope needs at least 3 points: click them again, then press return.\n');
            pos = ginput;
        end

        % close the polytope by copying first vertex to end
        pos = [pos; pos(1,:)]; %#ok<AGROW>

        % add vertices to polytope array
        polytopes_this_layer(poly).vertices = pos; %#ok<SAGROW>

        % pull out x and y for plotting
        x = pos(:,1);
        y = pos(:,2);

        % want to plot all polys from each map layer in the same color, as they're drawn
        % after the last color, start again with the first
        plot(x,y,'LineWidth',2,'Color',colors(mod(map_layer-1,length(colors))+1))
    end
    polytopes{map_layer} = polytopes_this_layer; %#ok<SAGROW>
end
% fill out polytope struct from vertices
polytopes_flattened = [];
for i = 1:length(polytopes)
    if isempty(polytopes{i})
        continue; % nothing was drawn on this layer
    end
    prompt_polytope_cost = sprintf("What traversal cost would you like for polytopes in layer %i?\n",i);
    des_polytope_cost = input(prompt_polytope_cost);
    % a hand-drawn shape may have a corner that points inward
    polytopes{i} = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes{i}, IsNonconvex=1);
    polytopes{i} = fcn_MapGen_polytopesSetCosts(polytopes{i}, des_polytope_cost);
    % flatten cell array into regular polytope struct array after setting costs
    polytopes_flattened = [polytopes_flattened,polytopes{i}]; %#ok<AGROW>
end

flattened_polytopes = fcn_MapGen_polytopesFlattenMap(polytopes_flattened);
