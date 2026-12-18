function outputFile = sort_vars_piecewise(filename)
%SORT_VARS_PIECEWISE Convert a Symbolic Math Toolbox piecewise auto file.
%   sort_vars_piecewise("name_auto_optimized.m") reads that file and writes
%   "name_auto_sorted.m" beside it. For compatibility with sort_vars, a
%   filename prefix is also accepted: sort_vars_piecewise("name_") reads
%   "name_auto_optimized.m" and writes "name_auto_sorted.m".
%
%   This handles MATLAB's piecewise output by pairing each multi-output ft_N
%   call with its matching local function. Scalar ft_N helpers are retained.
%   Temporary ordering only considers standalone t<number> identifiers, so
%   et<number> intermediates do not inflate the iteration range.

filename = string(filename);

if isfile(filename)
    sourceFile = filename;
    [folder, stem, ~] = fileparts(sourceFile);
    if strlength(folder) == 0
        folder = ".";
    end
    if endsWith(stem, "auto_optimized")
        outputStem = extractBefore(stem, "auto_optimized") + "auto_sorted";
    else
        outputStem = stem + "_auto_sorted";
    end
    outputFile = fullfile(folder, outputStem + ".m");
else
    sourceFile = filename + "auto_optimized.m";
    if ~isfile(sourceFile)
        error("sort_vars_piecewise:InputNotFound", ...
            "Could not find input file '%s'.", sourceFile);
    end
    outputFile = filename + "auto_sorted.m";
end

lines = readlines(sourceFile);
if isempty(lines)
    error("sort_vars_piecewise:EmptyInput", "Input file is empty.");
end
insertLines = [];
[~, outputStem] = fileparts(outputFile);

% Capture outputs before rewriting the function signature. Each nargout
% getter below corresponds to one gradient output after T0hat.
outputTokens = regexp(char(lines(1)), ...
    '^\s*function\s*\[([^\]]+)\]\s*=', 'tokens', 'once');
if isempty(outputTokens)
    error("sort_vars_piecewise:BadSignature", ...
        "Expected a function signature with a bracketed output list.");
end
outputNames = strip(split(string(outputTokens{1}), ","));
if numel(outputNames) < 2
    error("sort_vars_piecewise:NoGradientOutputs", ...
        "The input function does not list gradient outputs.");
end
gradientNames = outputNames(2:end);

% Inline only multi-output ft_N helpers. Piecewise generation can leave
% scalar ft_N helpers at the end of the file; those have no bracketed call
% and must remain local functions.
inline_ft_helpers();

updateInsertLines();
if isempty(insertLines)
    error("sort_vars_piecewise:NoNargoutBlocks", ...
        "No 'if nargout > ...' blocks were found.");
end
insert("if nargout > 0", insertLines(1));
insert("end", insertLines(1) + 1);
updateInsertLines();
if numel(insertLines) < 2
    error("sort_vars_piecewise:InsufficientNargoutBlocks", ...
        "Expected nargout blocks for the generated gradients.");
end

addGetValLines();

% Order only standalone t<number> temporaries. The generated piecewise file
% also contains et<number> branch intermediates; those are deliberately not
% treated as t<number> names.
allText = char(join(lines, newline));
tempTokens = regexp(allText, ...
    '(?<![A-Za-z0-9_])t(\d+)(?![A-Za-z0-9_])', 'tokens');
if isempty(tempTokens)
    tempIds = [];
else
    tempIds = cellfun(@(token) str2double(token{1}), tempTokens);
    tempIds = sort(unique(tempIds), 'descend');
end

for k = 1:numel(tempIds)
    tempName = "t" + string(tempIds(k));
    pattern = "(?<![A-Za-z0-9_])" + tempName + "(?![A-Za-z0-9_])";
    rows = find(~cellfun(@isempty, regexpi(lines, pattern, 'once')));
    if numel(rows) < 2
        continue
    end

    boundaries = [1; insertLines(:); numel(lines)];
    uses = unique(discretize(rows(2:end), boundaries));
    uses = uses(~isnan(uses));
    if isempty(uses)
        continue
    elseif uses(1) == 1
        move(rows(1), rows(2) - 1)
    elseif isscalar(uses)
        move(rows(1), min(rows(2) - 1, insertLines(uses(1) - 1)))
    else
        move(rows(1), min(rows(2) - 1, insertLines(1)))
    end
end

updateInsertLines();
for k = 2:numel(insertLines)-1
    if strtrim(lines(insertLines(k) - 1)) ~= "end"
        insert("end", insertLines(k));
        updateInsertLines();
    end
end

replaceNargoutWithGetters();
writelines(lines, outputFile);

    function inline_ft_helpers()
        callTokens = regexp(lines, ...
            '^\s*\[.*\]\s*=\s*ft_(\d+)\s*\(\s*\{', ...
            'tokens', 'once');
        callRows = find(~cellfun(@isempty, callTokens));
        if isempty(callRows)
            return
        end

        ranges = zeros(numel(callRows), 2);
        for q = 1:numel(callRows)
            callRow = callRows(q);
            helperId = string(callTokens{callRow}{1});
            declarationPattern = ...
                ['^\s*function.*=\s*ft_' char(helperId) '\s*\('];
            declarationRows = find(~cellfun(@isempty, ...
                regexpi(lines, declarationPattern, 'once')));
            declarationRows = declarationRows(declarationRows > callRow);
            if isempty(declarationRows)
                error("sort_vars_piecewise:MissingFtFunction", ...
                    "Call to ft_%s has no following local function.", helperId);
            end
            declarationRow = declarationRows(1);

            unpackPattern = '^\s*\[.*\]\s*=\s*ct\{:};\s*$';
            unpackRows = find(~cellfun(@isempty, ...
                regexpi(lines(declarationRow+1:end), unpackPattern, 'once')));
            if isempty(unpackRows)
                error("sort_vars_piecewise:MissingCtUnpack", ...
                    "Local function ft_%s has no ct unpack line.", helperId);
            end
            unpackRow = declarationRow + unpackRows(1);
            ranges(q, :) = [callRow, unpackRow];
        end

        ranges = sortrows(ranges, 1);
        if any(ranges(2:end, 1) <= ranges(1:end-1, 2))
            error("sort_vars_piecewise:OverlappingFtBlocks", ...
                "The generated ft helper blocks overlap; input was not changed.");
        end
        for q = size(ranges, 1):-1:1
            lines(ranges(q, 1):ranges(q, 2)) = [];
        end
    end

    function addGetValLines()
        lines(1) = regexprep(lines(1), ...
            '(?<=\[)([^,\]]+),.*?(?=\])', '$1,Jac');

        % Extract and rename the function inputs.
        funcLine = lines(1);
        tokens = regexp(char(funcLine), '\((.*?)\)', 'tokens', 'once');
        if isempty(tokens)
            error("sort_vars_piecewise:BadSignature", ...
                "Could not parse function inputs.");
        end
        inputNames = strip(split(string(tokens{1}), ","));
        for q = 1:numel(inputNames)
            pattern = "(?<![A-Za-z0-9_])" + ...
                regexptranslate("escape", inputNames(q)) + ...
                "(?![A-Za-z0-9_])";
            lines(1) = regexprep(lines(1), pattern, inputNames(q) + "i");
        end
        % MATLAB requires the primary function name to match the output file.
        lines(1) = string(regexprep(char(lines(1)), ...
            '(^\s*function\s*\[[^\]]+\]\s*=\s*)[A-Za-z]\w*(?=\s*\()', ...
            ['$1' char(outputStem)]));

        insertIdx = 2;
        insertJac = insertLines(2) - 1;
        insert("Jac = [];", insertJac);
        insertJac = insertJac + 1;
        for q = 1:numel(inputNames)
            varName = inputNames(q);
            insert("Jac = addGradient(Jac, " + varName + ...
                "i, @get_grad_" + varName + ");", insertJac);
            insert("" + varName + " = get_val(" + varName + "i);", insertIdx);
            insertIdx = insertIdx + 1;
            insertJac = insertJac + 2;
        end
        updateInsertLines();
    end

    function replaceNargoutWithGetters()
        updateInsertLines();
        expectedBlocks = numel(gradientNames) + 1; % outer nargout guard
        if numel(insertLines) ~= expectedBlocks
            error("sort_vars_piecewise:NargoutBlockCountMismatch", ...
                "Found %d nargout blocks; expected %d for this function.", ...
                numel(insertLines), expectedBlocks);
        end

        lines(insertLines(1)) = "if nargout > 1";
        for q = 1:numel(gradientNames)
            varName = gradientNames(q);
            lines(insertLines(q + 1)) = ...
                "function " + varName + " = get_" + varName + "()";
        end
    end

    function move(current, new)
        if current == new || current == new + 1
            return
        elseif current < new
            lines(current:new, :) = lines([current+1:new, current], :);
        else
            new = new + 1;
            lines(new:current, :) = lines([current, new:current-1], :);
        end
        updateInsertLines();
    end

    function insert(newLine, position)
        newLine = string(newLine);
        lines = [lines(1:position-1); newLine; lines(position:end)];
    end

    function updateInsertLines()
        insertLines = find(startsWith(strtrim(lines), "if nargout >"));
    end
end
