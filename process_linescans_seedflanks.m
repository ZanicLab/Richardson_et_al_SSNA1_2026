function results = process_linescans_seedflanks(csvFolder)
%PROCESS_LINESCANS_SEEDFLANKS
% Batch-process FIJI-exported CSV line profiles (dist_um,ch1,ch2,ch3).
% Detect "seed" region from Channel 2, then compute mean Channel 3 in:
%   (1) seed, (2) +/-2 um flanks adjacent to seed, (3) remainder outside window.
%
% Usage:
%   results = process_linescans_seedflanks("path/to/csvs");
%
% Output:
%   results: table with one row per ROI CSV.

    if nargin < 1 || strlength(csvFolder)==0
        csvFolder = uigetdir(pwd, "Select folder containing ROI_*.csv");
        if isequal(csvFolder,0); error("No folder selected."); end
    end

    % ---- Parameters you will likely tune ----
    params.flank_um = 2.0;          % +/- um on either side of seed (adjacent to seed edges)
    params.smooth_span = 7;         % odd integer; smoothing window in points (Savitzky-Golay-ish via movmedian/movmean)
    params.seed_thresh_frac = 0.5;  % seed = contiguous region around peak where ch2 >= frac*peak
    params.min_seed_pts = 3;        % minimum number of points to accept as seed region
    params.use_movmedian = true;    % robust smoothing
    % -----------------------------------------

    files = dir(fullfile(csvFolder, "*.csv"));
    if isempty(files)
        error("No CSV files found in folder: %s", csvFolder);
    end

    out = [];
    for i = 1:numel(files)
        fp = fullfile(files(i).folder, files(i).name);
        T = readtable(fp);

        % Expect columns: dist_um, ch1, ch2, ch3 (case-insensitive-ish)
        % Normalize variable names:
        T.Properties.VariableNames = lower(T.Properties.VariableNames);

        required = ["dist_um","ch1","ch2","ch3"];
        if ~all(ismember(required, string(T.Properties.VariableNames)))
            error("File %s missing required columns. Found: %s", files(i).name, strjoin(T.Properties.VariableNames, ", "));
        end

        dist = T.dist_um(:);
        ch2  = T.ch2(:);
        ch3  = T.ch3(:);

        % Infer sampling step (um per point). Use median to be safe.
        dStep = median(diff(dist), "omitnan");
        if ~isfinite(dStep) || dStep <= 0
            error("Bad dist_um spacing in %s", files(i).name);
        end
        flank_pts = max(1, round(params.flank_um / dStep));

        % Smooth ch2
        if params.smooth_span > 1
            if params.use_movmedian
                ch2s = movmedian(ch2, params.smooth_span, "omitnan");
            else
                ch2s = movmean(ch2, params.smooth_span, "omitnan");
            end
        else
            ch2s = ch2;
        end

        % Seed detection: find peak, then contiguous region around it above threshold
        [peakVal, peakIdx] = max(ch2s);
        if ~isfinite(peakVal)
            warning("Skipping %s (non-finite ch2).", files(i).name);
            continue;
        end

        thresh = params.seed_thresh_frac * peakVal;
        above = ch2s >= thresh;

        % Expand left/right from peakIdx while above threshold
        seedStart = peakIdx;
        while seedStart > 1 && above(seedStart-1)
            seedStart = seedStart - 1;
        end
        seedEnd = peakIdx;
        while seedEnd < numel(ch2s) && above(seedEnd+1)
            seedEnd = seedEnd + 1;
        end

        seedLen = seedEnd - seedStart + 1;
        seedOk = seedLen >= params.min_seed_pts;

        % If seed too small (e.g., single noisy pixel), fallback:
        % Use local neighborhood around peakIdx (min_seed_pts wide)
        if ~seedOk
            half = floor(params.min_seed_pts/2);
            seedStart = max(1, peakIdx - half);
            seedEnd   = min(numel(ch2s), seedStart + params.min_seed_pts - 1);
            seedLen   = seedEnd - seedStart + 1;
        end

        % Flanks: adjacent to seed edges, up to flank_pts each side
        leftFlankStart  = max(1, seedStart - flank_pts);
        leftFlankEnd    = seedStart - 1;

        rightFlankStart = seedEnd + 1;
        rightFlankEnd   = min(numel(ch2s), seedEnd + flank_pts);

        leftFlankIdx  = leftFlankStart:leftFlankEnd;
        rightFlankIdx = rightFlankStart:rightFlankEnd;
        flankIdx = [leftFlankIdx, rightFlankIdx];

        % Full window bounds (seed +/- 2um) to define remainder outside it
        winStart = leftFlankStart;
        winEnd   = rightFlankEnd;

        remainderIdx = [1:winStart-1, winEnd+1:numel(ch2s)];

        seedIdx = seedStart:seedEnd;

        % Compute mean ch3 in each category (omit NaNs)
        m_seed = mean(ch3(seedIdx), "omitnan");
        m_left = mean(ch3(leftFlankIdx), "omitnan");
        m_right = mean(ch3(rightFlankIdx), "omitnan");
        m_flank = mean(ch3(flankIdx), "omitnan");
        m_rem = mean(ch3(remainderIdx), "omitnan");

        % Optional: also record widths in um
        seedWidth_um = dist(seedEnd) - dist(seedStart);
        leftWidth_um = numel(leftFlankIdx)*dStep;
        rightWidth_um = numel(rightFlankIdx)*dStep;

        out = [out; struct( ...
            'file', string(files(i).name), ...        
            'seedStart_idx', seedStart, ...
            'seedEnd_idx', seedEnd, ...
            'seedCenter_um', dist(round((seedStart+seedEnd)/2)), ...
            'seedWidth_um', seedWidth_um, ...
            'leftFlankWidth_um', leftWidth_um, ...
            'rightFlankWidth_um', rightWidth_um, ...
            'meanCh3_seed', m_seed, ...
            'meanCh3_leftFlank', m_left, ...
            'meanCh3_rightFlank', m_right, ...
            'meanCh3_flanksCombined', m_flank, ...
            'meanCh3_remainder', m_rem ...
        )]; %#ok<AGROW>
    end

    results = struct2table(out);

    % Save summary next to data
    outCsv = fullfile(csvFolder, "linescan_ch3_summary.csv");
    writetable(results, outCsv);
    fprintf("Wrote: %s\n", outCsv);
end