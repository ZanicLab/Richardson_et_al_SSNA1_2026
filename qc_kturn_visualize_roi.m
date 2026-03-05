function qc_kturn_visualize_roi(filename)
% qc_kturn_visualize_roi(filename)
% Visual QC for Kturn:
%   - strict ordering (kNN+cutoff, MST fallback)
%   - resample by arclength
%   - compute fixed-step tangents -> theta(s)
%   - overlay tangent vectors on curve
%   - plot theta(s) and cumulative turning sum(|Δθ|)
%
% Example:
 %  qc_kturn_visualize_roi('ROI0777.txt')

    %% ---- Parameters (tune these) ----
    pix_per_micron = 6.25;

    % Ordering strictness
    kNN = 6;
    cutoffFactor = 2.5;

    % Resampling step for smooth-ish sampling along s (µm)
    ds_resample_um = 0.2;

    % Tangent baseline (µm): key knob for Kturn
    ds_turn_um = 0.8;

    % How many tangent arrows to draw (avoid clutter)
    nArrows = 25;

    %% ---- Load ----
    data = readtable(filename, ...
        'FileType','text', ...
        'Delimiter',{' ','\t',','}, ...
        'ReadVariableNames',true);

    if ~all(ismember({'X','Y'}, data.Properties.VariableNames))
        error('File %s must contain columns named X and Y.', filename);
    end

    xy_pix = [data.X, data.Y];

    %% ---- Order points robustly ----
    [xy_pix_ord, info] = order_points_strict_knn(xy_pix, kNN, cutoffFactor);

    %% ---- Convert to microns ----
    xy_um = xy_pix_ord ./ pix_per_micron;

    %% ---- Resample by arc length ----
    [xyU, sU] = resample_by_arclength_with_s(xy_um, ds_resample_um);
    L = sU(end);
    E2E = norm(xyU(end,:) - xyU(1,:));
    Ext = E2E / max(L, eps);

    %% ---- Compute fixed-step tangents + theta(s) ----
    [theta, sTheta, totalTurnCum] = theta_and_cumturn_fixedstep(xyU, sU, ds_turn_um);
%% ---- EXPORT DATA USED IN FIGURES ----

% Base name (strip .txt)
[~, baseName, ~] = fileparts(filename);

% ---------- Figure 1 data: curve coordinates ----------
curveOut = [sU(:), xyU(:,1), xyU(:,2)];
curveHeader = 's_um\tx_um\ty_um';

curveFile = [baseName '_curve_xy_um.txt'];
fid = fopen(curveFile, 'w');
fprintf(fid, '%s\n', curveHeader);
fclose(fid);
dlmwrite(curveFile, curveOut, '-append', 'delimiter', '\t', 'precision', 6);

fprintf('Exported curve coordinates to %s\n', curveFile);

% ---------- Figure 2 data: theta(s) ----------
thetaOut = [sTheta(:), theta(:)];
thetaHeader = 's_um\ttheta_rad';

thetaFile = [baseName '_theta_vs_s.txt'];
fid = fopen(thetaFile, 'w');
fprintf(fid, '%s\n', thetaHeader);
fclose(fid);
dlmwrite(thetaFile, thetaOut, '-append', 'delimiter', '\t', 'precision', 6);

fprintf('Exported theta(s) to %s\n', thetaFile);
    % Kturn from this representation:
    if numel(totalTurnCum) >= 1
        Kturn = totalTurnCum(end) / max(L, eps);
    else
        Kturn = 0;
    end

    %% ---- Choose arrow locations (indices into theta curve) ----
    % theta is defined only on interior indices (where ±m exists).
    nT = numel(theta);
    if nT < 3
        warning('Not enough points after resampling for tangent visualization.');
        return;
    end
    arrowIdx = round(linspace(1, nT, min(nArrows, nT)));

    % Tangent vectors for quiver (unit vectors)
    ux = cos(theta(arrowIdx));
    uy = sin(theta(arrowIdx));

    % Positions for arrows correspond to sTheta indices -> map to xyU
    % We'll find nearest sU index to each sTheta(arrowIdx)
    xArrow = zeros(numel(arrowIdx),1);
    yArrow = zeros(numel(arrowIdx),1);
    for i = 1:numel(arrowIdx)
        [~, j] = min(abs(sU - sTheta(arrowIdx(i))));
        xArrow(i) = xyU(j,1);
        yArrow(i) = xyU(j,2);
    end

    %% ---- Plot 1: curve + tangents ----
    figure('Color','w','Name',[filename ' - Tangents']);
    plot(xyU(:,1), xyU(:,2), '-', 'LineWidth', 2); hold on;
    plot(xyU(:,1), xyU(:,2), 'o', 'MarkerSize', 4);
    plot(xyU(1,1), xyU(1,2), 'go', 'MarkerFaceColor','g', 'MarkerSize', 8);
    plot(xyU(end,1), xyU(end,2), 'ro', 'MarkerFaceColor','r', 'MarkerSize', 8);

    % Quiver arrows (scale factor controls arrow length in plot units)
    arrowLen = 0.6; % µm
    quiver(xArrow, yArrow, arrowLen*ux, arrowLen*uy, 0, 'LineWidth', 1);

    axis equal; grid on; set(gca,'YDir','reverse');
    xlabel('x (\mum)'); ylabel('y (\mum)');
    title(sprintf('%s | L=%.2f µm, E2E=%.2f µm, Ext=%.2f, Kturn=%.3f (dsTurn=%.2f µm) | %s', ...
        filename, L, E2E, Ext, Kturn, ds_turn_um, info.method), 'Interpreter','none');
    legend({'Resampled curve','Points','Start','End','Tangents'}, 'Location','best');
    hold off;

    %% ---- Plot 2: theta(s) ----
    figure('Color','w','Name',[filename ' - Theta(s)']);
    plot(sTheta, theta, '-', 'LineWidth', 2);
    grid on;
    xlabel('Arc length s (\mum)');
    ylabel('\theta(s) (rad, unwrapped)');
    title(sprintf('%s: \\theta(s) using fixed-step tangents (dsTurn=%.2f µm)', ...
        filename, ds_turn_um), 'Interpreter','none');

    %% ---- Plot 3: cumulative turning ----
    figure('Color','w','Name',[filename ' - Cumulative Turning']);
    plot(sTheta, totalTurnCum, '-', 'LineWidth', 2);
    grid on;
    xlabel('Arc length s (\mum)');
    ylabel('Cumulative turning \Sigma|\Delta\theta| (rad)');
    title(sprintf('%s: cumulative turning; final = %.2f rad; Kturn = %.3f µm^{-1}', ...
        filename, totalTurnCum(end), Kturn), 'Interpreter','none');
end

%% ======================================================================
function [xyU, sU] = resample_by_arclength_with_s(xy, ds)
    if size(xy,1) < 2
        xyU = xy;
        sU = 0;
        return;
    end
    d = diff(xy,1,1);
    seglen = sqrt(sum(d.^2,2));
    s = [0; cumsum(seglen)];
    L = s(end);
    if L == 0
        xyU = xy(1,:);
        sU = 0;
        return;
    end
    sU = (0:ds:L).';
    if sU(end) < L
        sU = [sU; L];
    end
    xU = interp1(s, xy(:,1), sU, 'linear');
    yU = interp1(s, xy(:,2), sU, 'linear');
    xyU = [xU, yU];
end

%% ======================================================================
function [theta, sTheta, cumTurn] = theta_and_cumturn_fixedstep(xyU, sU, ds_turn)
% Computes theta(s) from a chord over +/- ds_turn and cumulative turning.

    % Estimate ds from sU
    if numel(sU) < 5
        theta = []; sTheta = []; cumTurn = [];
        return;
    end
    ds = median(diff(sU));
    m = max(1, round(ds_turn / ds));

    n = size(xyU,1);
    if 2*m + 1 > n
        theta = []; sTheta = []; cumTurn = [];
        return;
    end

    idx = (1+m):(n-m);
    dx = xyU(idx+m,1) - xyU(idx-m,1);
    dy = xyU(idx+m,2) - xyU(idx-m,2);

    theta = unwrap(atan2(dy, dx));
    sTheta = sU(idx);

    dtheta = diff(theta);
    cumTurn = [0; cumsum(abs(dtheta))];
end

%% ======================================================================
function [xy_ord, info] = order_points_strict_knn(xy, kNN, cutoffFactor)
% Strict ordering: kNN graph + cutoff + shortest path; MST fallback.

    n = size(xy,1);
    info = struct('usedFallback',false,'method',"kNN+cutoff",'numComponents',1,'cutoffPix',NaN);

    if n <= 2
        xy_ord = xy; return;
    end

    % Pairwise distances (base MATLAB)
    D = zeros(n,n);
    for i = 1:n
        diffs = xy - xy(i,:);
        D(i,:) = sqrt(sum(diffs.^2,2));
    end

    D_noSelf = D + diag(inf(n,1));
    nn1 = min(D_noSelf, [], 2);
    typical = median(nn1(~isinf(nn1) & nn1>0));
    if isempty(typical) || typical == 0
        typical = median(D_noSelf(D_noSelf<inf & D_noSelf>0));
    end
    if isempty(typical) || typical == 0
        xy_ord = xy;
        info.usedFallback = true;
        info.method = "failedSpacing";
        return;
    end

    cutoff = cutoffFactor * typical;
    info.cutoffPix = cutoff;

    edgesI = []; edgesJ = []; edgesW = [];
    kUse = min(kNN, n-1);

    for i = 1:n
        [vals, idx] = sort(D_noSelf(i,:), 'ascend');
        idx = idx(1:kUse);
        vals = vals(1:kUse);

        keep = vals <= cutoff;
        idx = idx(keep);
        vals = vals(keep);

        edgesI = [edgesI; repmat(i, numel(idx), 1)]; %#ok<AGROW>
        edgesJ = [edgesJ; idx(:)];                   %#ok<AGROW>
        edgesW = [edgesW; vals(:)];                  %#ok<AGROW>
    end

    if isempty(edgesI)
        [xy_ord, info] = order_points_mst_fallback(xy, info);
        return;
    end

    G = graph(edgesI, edgesJ, edgesW, n);
    G = simplify(G);

    bins = conncomp(G);
    info.numComponents = max(bins);

    compSizes = accumarray(bins(:), 1);
    [~, biggest] = max(compSizes);
    nodes = find(bins == biggest);

    if numel(nodes) < 3
        [xy_ord, info] = order_points_mst_fallback(xy, info);
        return;
    end

    Gsub = subgraph(G, nodes);

    deg = degree(Gsub);
    ends = find(deg == 1);

    if numel(ends) >= 2
        distMat = distances(Gsub, ends, ends);
        distMat(isinf(distMat)) = -inf;
        [~, idxMax] = max(distMat(:));
        [r,c] = ind2sub(size(distMat), idxMax);
        sNode = ends(r); tNode = ends(c);
    else
        distAll = distances(Gsub);
        distAll(isinf(distAll)) = -inf;
        [~, idxMax] = max(distAll(:));
        [sNode, tNode] = ind2sub(size(distAll), idxMax);
    end

    pathSub = shortestpath(Gsub, sNode, tNode);
    if numel(pathSub) < 3
        [xy_ord, info] = order_points_mst_fallback(xy, info);
        return;
    end

    pathIdx = nodes(pathSub);
    xy_ord = xy(pathIdx, :);

    if numel(pathIdx) < 0.7*n
        info.usedFallback = true;
        info.method = "kNN+cutoff (backbone subset)";
    end
end

function [xy_ord, info] = order_points_mst_fallback(xy, info)
% MST diameter path fallback
    info.usedFallback = true;
    info.method = "MST fallback";

    n = size(xy,1);
    if n <= 2
        xy_ord = xy; return;
    end

    D = zeros(n,n);
    for i = 1:n
        diffs = xy - xy(i,:);
        D(i,:) = sqrt(sum(diffs.^2,2));
    end

    Gfull = graph(D);
    Tmst = minspantree(Gfull, 'Method', 'prim');

    dist1 = distances(Tmst, 1);
    [~, a] = max(dist1);

    dista = distances(Tmst, a);
    [~, b] = max(dista);

    nodePath = shortestpath(Tmst, a, b);
    xy_ord = xy(nodePath, :);
end