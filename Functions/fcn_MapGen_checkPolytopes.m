function fcn_MapGen_checkPolytopes(polytopes, callerName)
% fcn_MapGen_checkPolytopes
% Stops with an error if the input is not a polytope structure array. The
% other MapGen functions call this to check their polytopes input, so that
% the list of required fields is kept in one place.
%
% FORMAT:
%
%       fcn_MapGen_checkPolytopes(polytopes, callerName)
%
% INPUTS:
%
%      polytopes: the variable to check. It passes if it is a structure, or
%      an array of structures (an empty one too), with at least the fields
%      in the list requiredFields, below. The values are not checked.
%
%      callerName: the name of the function that asks, as text, without
%      fcn_MapGen_ in front, such as 'polytopesSetCosts'. It goes into the
%      error, so that the user sees which function was called wrongly.
%
% OUTPUTS:
%
%      (none) The error, if there is one, has the identifier
%      MapGen:<callerName>:badPolytopes
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       See the script:
%       script_test_fcn_MapGen_checkPolytopes for a full test suite.
%
% This function was written on 2026_12_25 by Sean Brennan (drafted with Claude)
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of function. It replaces the 'polytopes' check of
%   % fcn_DebugTools_checkInputsToFunctions, with the same required fields
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - callerName can be a string, "...", too; the error itself failed then

% TO-DO:
%
% (none)

% This function is itself an input check, and it has no plot: so it has no
% figure number, no fast mode and no debug mode. A caller in fast mode does
% not call it.
arguments
    polytopes
    callerName
end

% EDIT HERE: the fields that every polytope must have
requiredFields = {'vertices','xv','yv','distances','mean','area','max_radius'};

callerName = char(callerName);
if ~isstruct(polytopes)
    error(['MapGen:' callerName ':badPolytopes'], ...
        'polytopes must be a structure array, but it is of class %s.', class(polytopes));
end

flagIsMissing = ~isfield(polytopes, requiredFields);
if any(flagIsMissing)
    error(['MapGen:' callerName ':badPolytopes'], ...
        'polytopes must have the fields %s. Missing: %s.', ...
        strjoin(requiredFields,', '), strjoin(requiredFields(flagIsMissing),', '));
end

end % Ends the function
