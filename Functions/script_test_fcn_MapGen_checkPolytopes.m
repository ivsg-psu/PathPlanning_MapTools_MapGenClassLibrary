% script_test_fcn_MapGen_checkPolytopes
% Tests: fcn_MapGen_checkPolytopes
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of script
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases 20004


% TO-DO:
%
% (none)


%% Set up the workspace
close all

%% Code demos start here
% DEMO figures start with 1

fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: check a map before using it
figNum = 10001;
titleString = sprintf('DEMO case: check a map before using it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% One polytope: a square, with all its fields filled in from its corners
polytopes = fcn_MapGen_polytopeFillEmptyPoly(-1);
polytopes.vertices = [0 0; 1 0; 1 1; 0 1; 0 0];
polytopes = fcn_MapGen_polytopesFillFieldsFromVertices(polytopes, [], -1);

% The call, exactly as you would type it. Nothing happens if all is well:
%   polytopes      - the polytopes to check, made above
%   'myOwnFunction' - the name of the function that asks, for the error
fcn_MapGen_checkPolytopes(polytopes, 'myOwnFunction');

%% Test cases start here. These are very simple, usually trivial
% Figures start with 2

fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: inputs that are allowed
figNum = 20001;
titleString = sprintf('TEST case: inputs that are allowed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodPolytope = struct('vertices',[],'xv',[],'yv',[],'distances',[],'mean',[],'area',[],'max_radius',[]);
withExtraField = goodPolytope;
withExtraField.cost = 0.5;

fcn_MapGen_checkPolytopes(goodPolytope, 'test');
fcn_MapGen_checkPolytopes(repmat(goodPolytope,1,3), 'test'); % several
fcn_MapGen_checkPolytopes(goodPolytope([]), 'test');         % none, with the right fields
fcn_MapGen_checkPolytopes(withExtraField, 'test');           % one field more

%% TEST case: inputs that are not allowed
figNum = 20002;
titleString = sprintf('TEST case: inputs that are not allowed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodPolytope = struct('vertices',[],'xv',[],'yv',[],'distances',[],'mean',[],'area',[],'max_radius',[]);
badInputs = {[]; 5; 'text'; {goodPolytope}; struct(); rmfield(goodPolytope,'area')};
for ith_case = 1:numel(badInputs)
    errorID = '';
    try
        fcn_MapGen_checkPolytopes(badInputs{ith_case}, 'polytopesSetCosts');
    catch ME
        errorID = ME.identifier;
    end
    assert(strcmp(errorID,'MapGen:polytopesSetCosts:badPolytopes'), 'case %.0f: error ID "%s"', ith_case, errorID);
end

%% TEST case: the error names the missing fields, and only those
figNum = 20003;
titleString = sprintf('TEST case: the error names the missing fields, and only those');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

goodPolytope = struct('vertices',[],'xv',[],'yv',[],'distances',[],'mean',[],'area',[],'max_radius',[]);
errorMessage = '';
try
    fcn_MapGen_checkPolytopes(rmfield(goodPolytope,{'area','xv'}), 'test');
catch ME
    errorMessage = ME.message;
end
assert(endsWith(errorMessage,'Missing: xv, area.'), 'The message was: %s', errorMessage);

%% TEST case: the name of the caller can be a string
figNum = 20004;
titleString = sprintf('TEST case: the name of the caller can be a string');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

errorID = '';
try
    fcn_MapGen_checkPolytopes(5, "polytopesSetCosts");
catch ME
    errorID = ME.identifier;
end
assert(strcmp(errorID,'MapGen:polytopesSetCosts:badPolytopes'));

%% Fast Mode Tests
% Figures start with 8

fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');
% (none: this function has no fast mode. Callers in fast mode do not call it)

%% BUG cases
% All bug case figures start with the number 9

%% Fail conditions
if 1==0

    %% Fails because the input is not a structure
    fcn_MapGen_checkPolytopes(5, 'myOwnFunction');

end

%% Functions follow
% (none)
