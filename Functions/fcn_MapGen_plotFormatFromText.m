function plotFormat = fcn_MapGen_plotFormatFromText(formatText, callerName)
% fcn_MapGen_plotFormatFromText
% Reads a plot format given as text, such as 'r--o', into a structure with
% one field for each part: the color, the line style and the marker.
%
% FORMAT:
%
%       plotFormat = fcn_MapGen_plotFormatFromText(formatText, callerName)
%
% INPUTS:
%
%      formatText: the plot format, as MATLAB's plot command takes it: a
%      color letter (b g r c m y k w), a line style (-- -. - :) and a
%      marker (. o x + * s d v ^ < > p h _ |), in any order. Each part can be
%      left out.
%
%      callerName: the name of the function that asks, as text, without
%      fcn_MapGen_ in front, such as 'plotPolytopes'. It goes into the
%      error, so that the user sees which function was called wrongly.
%
% OUTPUTS:
%
%      plotFormat: a structure with only the fields that formatText gives:
%      LineStyle, Color (as [red green blue], from 0 to 1) and Marker. If
%      formatText is empty, plotFormat is [].
%
%      Text with anything else in it, or with two of the same part, such as
%      'rg', is an error, with the identifier
%      MapGen:<callerName>:badPlotFormat
%
% DEPENDENCIES:
%
%      (none outside base MATLAB)
%
% EXAMPLES:
%
%       % A red dashed line with circles
%       plotFormat = fcn_MapGen_plotFormatFromText('r--o', 'myOwnFunction');
%
%       See the script:
%       script_test_fcn_MapGen_plotFormatFromText for a full test suite.
%
% This function was written on 2026_12_25 by Sean Brennan (drafted with Claude)
% Questions or comments? contact sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of function. It replaces
%   % fcn_DebugTools_extractPlotFormatFromString, with the same results
%
% 2026_12_25 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Two colors, two line styles or two markers are an error, as in MATLAB's
%   % plot command. One of them was used, without a word
% - Knows the markers _ and |
% - callerName can be a string, "...", too; the error itself failed then

% TO-DO:
%
% (none)

% This function only reads text, and it has no plot: so it has no figure
% number, no fast mode and no debug mode.
arguments
    formatText
    callerName
end

% The parts of a format. The longer line styles come first, so that '--' is
% not read as two of '-'
parts = {'LineStyle', {'--','-.','-',':'}; ...
         'Color',     {'b','g','r','c','m','y','k','w'}; ...
         'Marker',    {'.','o','x','+','*','s','d','v','^','<','>','p','h','_','|'}};
colorRGB = [0 0 1; 0 1 0; 1 0 0; 0 1 1; 1 0 1; 1 1 0; 0 0 0; 1 1 1]; % one row for each color letter

callerName = char(callerName);
if ~(ischar(formatText) || isStringScalar(formatText) || isequal(formatText,[]))
    error(['MapGen:' callerName ':badPlotFormat'], ...
        'The plot format must be text, such as ''r--o'', but it is of class %s.', class(formatText));
end

% Look for each part, and take it out of the text when it is found. What is
% left at the end is not part of a plot format
plotFormat = [];
remainder = char(formatText);
for ith_part = 1:size(parts,1)
    for ith_choice = 1:numel(parts{ith_part,2})
        thisChoice = parts{ith_part,2}{ith_choice};
        if contains(remainder,thisChoice)
            % Each part can be given only once
            if isfield(plotFormat,parts{ith_part,1}) || numel(strfind(remainder,thisChoice))>1
                error(['MapGen:' callerName ':badPlotFormat'], ...
                    'The plot format ''%s'' has more than one %s.', char(formatText), parts{ith_part,1});
            end
            % (not strrep, which takes '---' as two of '--')
            remainder = regexprep(remainder,regexptranslate('escape',thisChoice),'');
            if strcmp(parts{ith_part,1},'Color')
                thisChoice = colorRGB(ith_choice,:);
            end
            plotFormat.(parts{ith_part,1}) = thisChoice;
        end
    end
end

if ~isempty(remainder)
    error(['MapGen:' callerName ':badPlotFormat'], ...
        'The plot format ''%s'' has characters that are not a color, line style or marker: ''%s''.', ...
        char(formatText), remainder);
end

end % Ends the function
