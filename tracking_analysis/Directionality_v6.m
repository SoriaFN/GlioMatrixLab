%DIRECTIONALITY_INDEX v6
%Federico N. Soria and Mario Fernandez Ballester (2024)
%
% DI2 = aspect_ratio * ellipse_area / track_length^2  (dimensionless)
%     = (pi/4) * (major_axis / track_length)^2
% Categories (thresholds fixed on control slices):
%   Sentinel: DI2 < 0.05 | Scout: 0.05 <= DI2 <= 0.15 | Homing: DI2 > 0.15
%
% Select one or more input Excel files (columns: Track, X, Y; rows of each
% track in time order). One output file per input is written to the same
% folder, plus a per-slice summary (DI2_summary.xlsx).

% --- Thresholds ---
T_SENTINEL = 0.05;
T_HOMING   = 0.15;
SHOW_TABLE = false;   % true = open a sorted DI2 table window per file

% --- Select input files (multiselect) ---
[files, filepath] = uigetfile({'*.xlsx', 'Excel Files (*.xlsx)'}, ...
    'Select the input Excel file(s)', 'MultiSelect', 'on');
if isequal(files, 0)
    disp('User selected Cancel');
    return;
end
files = cellstr(files);

% Skip previous outputs in case they were selected too
isOutput = startsWith(files, 'DI2_');
if any(isOutput)
    warning('Skipping %d output file(s) (DI2_*): %s', sum(isOutput), strjoin(files(isOutput), ', '));
    files = files(~isOutput);
end

% --- Process each file ---
nF = numel(files);
summary = table('Size', [nF 10], ...
    'VariableTypes', {'string', 'double', 'double', 'double', 'double', 'double', 'double', 'double', 'double', 'double'}, ...
    'VariableNames', {'File', 'nTracks', 'MedianDI2', 'MedianTrackLength', ...
                      'nSentinel', 'nScout', 'nHoming', 'pSentinel', 'pScout', 'pHoming'});

for f = 1:nF
    fprintf('\n[%d/%d] %s\n', f, nF, files{f});
    try
        T = processFile(filepath, files{f}, T_SENTINEL, T_HOMING, SHOW_TABLE);
        n = height(T);
        nS = sum(T.Category == "Sentinel"); nC = sum(T.Category == "Scout"); nH = sum(T.Category == "Homing");
        summary(f, :) = {string(files{f}), n, median(T.DI2), median(T.TrackLength), ...
            nS, nC, nH, nS/n, nC/n, nH/n};
    catch err
        warning('Failed on %s: %s', files{f}, err.message);
        summary(f, :) = {string(files{f}), 0, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN};
    end
end

% --- Per-slice summary ---
summary_file = fullfile(filepath, 'DI2_summary.xlsx');
writetable(summary, summary_file);
disp(summary);
fprintf('Summary exported to %s\n', summary_file);


%% ===================== Local functions =====================

function T = processFile(filepath, filename, tSent, tHom, showTable)
    data = readtable(fullfile(filepath, filename));
    if ~all(ismember({'Track', 'X', 'Y'}, data.Properties.VariableNames))
        error('Missing Track/X/Y columns. Found: %s', strjoin(data.Properties.VariableNames, ', '));
    end

    trackNumbers = unique(data.Track);
    nT = numel(trackNumbers);
    major_axes    = zeros(nT, 1);
    minor_axes    = zeros(nT, 1);
    aspect_ratios = zeros(nT, 1);
    track_lengths = zeros(nT, 1);
    areas_ellipse = zeros(nT, 1);
    DI2           = zeros(nT, 1);
    valid         = false(nT, 1);

    track_plot_fig = figure('Visible', 'off');
    hold on; axis equal;

    for i = 1:nT
        currentTrack = trackNumbers(i);
        mask = data.Track == currentTrack;
        x = data.X(mask);
        y = data.Y(mask);

        % convhull needs >= 3 points
        if numel(x) < 3
            warning('Track %d has <3 points; skipping.', currentTrack);
            continue;
        end

        plot(x, y, '-o', 'LineWidth', 1);

        % Convex hull
        k = convhull(x, y);
        poly_x = x(k);
        poly_y = y(k);
        plot(poly_x, poly_y, '-.', 'LineWidth', 1);

        % Major/minor axes from the covariance of the hull vertices
        c = [poly_x - mean(poly_x), poly_y - mean(poly_y)];
        ev = sort(eig(c' * c / size(c, 1)), 'descend');
        major_axis = 2 * sqrt(ev(1));
        minor_axis = 2 * sqrt(ev(2));

        track_length = sum(sqrt(diff(x).^2 + diff(y).^2));
        area_ellipse = pi * (major_axis/2) * (minor_axis/2);
        aspect_ratio = major_axis / minor_axis;

        major_axes(i)    = major_axis;
        minor_axes(i)    = minor_axis;
        aspect_ratios(i) = aspect_ratio;
        track_lengths(i) = track_length;
        areas_ellipse(i) = area_ellipse;
        DI2(i)           = aspect_ratio * area_ellipse / track_length^2;
        valid(i)         = true;

        text(mean(x), mean(y), num2str(currentTrack), 'Color', 'k', 'FontSize', 12, ...
            'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    end

    title(sprintf('Track Plot with Convex Hulls: %s', filename), 'Interpreter', 'none');
    xlabel('X Position'); ylabel('Y Position');
    hold off;

    % Keep only computed tracks
    trackNumbers  = trackNumbers(valid);
    major_axes    = major_axes(valid);
    minor_axes    = minor_axes(valid);
    aspect_ratios = aspect_ratios(valid);
    track_lengths = track_lengths(valid);
    areas_ellipse = areas_ellipse(valid);
    DI2           = DI2(valid);

    % Categorize by DI2
    category = repmat("Scout", numel(DI2), 1);
    category(DI2 < tSent) = "Sentinel";
    category(DI2 > tHom)  = "Homing";

    T = table(trackNumbers, major_axes, minor_axes, aspect_ratios, areas_ellipse, ...
              track_lengths, DI2, category, ...
              'VariableNames', {'Track', 'MajorAxis', 'MinorAxis', 'AspectRatio', ...
                                'EllipseArea', 'TrackLength', 'DI2', 'Category'});

    % Export (one output per input file)
    [~, name, ~] = fileparts(filename);
    out_xlsx = fullfile(filepath, ['DI2_track_properties_', name, '.xlsx']);
    if isfile(out_xlsx), delete(out_xlsx); end   % avoid leftover cells from older runs
    writetable(T, out_xlsx);
    set(track_plot_fig, 'CreateFcn', 'set(gcbo, ''Visible'', ''on'')');  % .fig opens visible
    savefig(track_plot_fig,fullfile(filepath, ['DI2_track_plot_', name, '.fig']));
    print(track_plot_fig, fullfile(filepath, ['DI2_track_plot_', name, '.tif']), '-dtiff', '-r300');
    close(track_plot_fig);
    fprintf('  %d tracks | Sentinel %d, Scout %d, Homing %d | exported to %s\n', ...
        height(T), sum(category == "Sentinel"), sum(category == "Scout"), ...
        sum(category == "Homing"), out_xlsx);

    % Optional sorted table window
    if showTable
        [~, s] = sort(DI2, 'descend');
        fig = uifigure('Name', ['DI2 table: ' name]);
        uit = uitable(fig, 'Data', T(s, {'Track', 'DI2', 'Category'}), 'Position', [20 20 360 500]);
        uit.ColumnWidth = 'auto';
    end
end
