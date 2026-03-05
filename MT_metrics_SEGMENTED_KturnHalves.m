%% MT_metrics_from_skeleton_and_SSNA1_Kturn1um_SPLITBRIDGES_v3_longestpath_BGfix.m
clear; clc;

%% ---------------- USER SETTINGS ----------------
mtBinaryFile = "D1_MT.tif";   % 0/255 stack
ssna1File    = "D1_SSNA1_stack.tif";         % aligned SSNA1 stack
pxPerUm = 6.25;

% Binary cleanup
minAreaPx     = 40;
closeRadiusPx = 1;
openRadiusPx  = 0;

% Split thin bridges
bridgeErodeRadiusPx  = 1;
bridgeDilateRadiusPx = 1;

% Skeleton pruning (keep mild)
minBranchPx    = 6;
spurIters      = 2;
minSkelLenPx   = 18;    % for components; we'll filter after extracting path

% Junction cutting
cutBranchNeighborhoodPx = 2;  % remove skeleton pixels within this radius of branchpoints

% Resample/smooth
resampleStepPx = 0.5;
doSmooth = true;
sgolayWin = 11;
sgolayOrd = 2;

% Kturn (turning per µm) on fixed chord baselines
kturnStepUm = 1.0;    % for whole-MT average
segmentLenUm = 5.0;   % split MTs into 5 µm segments for segment-level outputs
segmentKturnStepUm = 1.0;  % within each 5 µm segment, compute Kturn using 1 µm turns

% Segment-level 5 µm curvature defined by TWO 2.5 µm halves inside each 5 µm segment
% (direction over first 2.5 µm vs direction over second 2.5 µm)
segmentHalfUm = 2.5;

% SSNA1 geometry
tubeRadiusPx = 2;
bgInnerPx    = 4;
bgOuterPx    = 8;
excludeMTfromBG = true;

% BG robustness
minBgPix = 50;          % if local bg has < this many pixels, use fallback background

% Output
outCSV  = "MT_metrics_segments_5um_Kturn1um_splitbridges_v3_BGfix.csv";
outMAT  = "MT_metrics_segments_5um_Kturn1um_splitbridges_v3_BGfix.mat";
showFrame = 1;

infoB = imfinfo(mtBinaryFile);
infoS = imfinfo(ssna1File);
T = min(numel(infoB), numel(infoS));

H = infoB(1).Height; W = infoB(1).Width;

rows = struct([]); r = 0;
Frame(T) = struct('polylines',[],'skel',[],'bw',[]);

for t = 1:T
    BW = imread(mtBinaryFile, t) > 0;
    Iss = single(imread(ssna1File, t));

    % Cleanup
    BW = bwareaopen(BW, minAreaPx);
    if closeRadiusPx > 0, BW = imclose(BW, strel('disk', closeRadiusPx, 0)); end
    if openRadiusPx  > 0, BW = imopen (BW, strel('disk', openRadiusPx , 0)); end

    % Split thin bridges
    BW = splitThinBridges(BW, minAreaPx, bridgeErodeRadiusPx, bridgeDilateRadiusPx);

    % Skeletonize + mild prune
    sk = bwskel(BW);
    if minBranchPx > 0, sk = bwskel(sk, 'MinBranchLength', minBranchPx); end
    if spurIters  > 0, sk = bwmorph(sk, 'spur', spurIters); end
    sk = removeSmallComponents(sk, minSkelLenPx);

    CC = bwconncomp(sk, 8);
    polys = {};

    kept = 0;

    for k = 1:CC.NumObjects
        comp = false(H,W); comp(CC.PixelIdxList{k}) = true;

        % --- CUT junction neighborhoods if any branchpoints ---
        bp = bwmorph(comp,'branchpoints');
        if nnz(bp) > 0 && cutBranchNeighborhoodPx > 0
            cut = imdilate(bp, strel('disk', cutBranchNeighborhoodPx, 0));
            comp2 = comp & ~cut;
        else
            comp2 = comp;
        end

        % Remove tiny fragments created by cutting
        comp2 = removeSmallComponents(comp2, minSkelLenPx);

        % Extract the LONGEST path from comp2
        xy = longestPathPolyline(comp2);
        if size(xy,1) < 25
            % fallback: try without cutting (sometimes bp pixels are spurious)
            xy = longestPathPolyline(comp);
        end
        if size(xy,1) < 25
            continue;
        end

        % Resample + smooth
        xy = resamplePolyline(xy, resampleStepPx);
        if doSmooth && size(xy,1) >= sgolayWin
            xy(:,1) = sgolayfilt(xy(:,1), sgolayOrd, sgolayWin);
            xy(:,2) = sgolayfilt(xy(:,2), sgolayOrd, sgolayWin);
        end
        if size(xy,1) < 5, continue; end

        kept = kept + 1;
        polys{end+1} = xy; %#ok<SAGROW>

        % ---- Whole-MT geometry ----
        Lc_px = polylineLength(xy);
        Le_px = hypot(xy(end,1)-xy(1,1), xy(end,2)-xy(1,2));
        Lc_um = Lc_px / pxPerUm;
        Le_um = Le_px / pxPerUm;
        contortion = Lc_px / max(Le_px, eps);

        % ---- Whole-MT Kturn (1 µm turns; rad/µm) ----
        Kturn_whole_1perum = computeKturn(xy, pxPerUm, kturnStepUm);

        % ---- Split into 5 µm segments ----
        segLenPx = segmentLenUm * pxPerUm;

        s_px = arcLengthFromXY(xy);   % cumulative arc length in pixels
        LtotPx = s_px(end);

        if LtotPx < segLenPx
            continue;
        end

        segStartsPx = 0:segLenPx:(LtotPx - segLenPx);
        nSeg = numel(segStartsPx);

        for si = 1:nSeg
            s0 = segStartsPx(si);
            s1 = s0 + segLenPx./2;

            [xySeg, sSegPx] = clipPolylineByArcPx(xy, s_px, s0, s1);
            if size(xySeg,1) < 10
                continue;
            end

            % Segment geometry
            segContourPx = sSegPx(end) - sSegPx(1);
            segEndToEndPx = hypot(xySeg(end,1)-xySeg(1,1), xySeg(end,2)-xySeg(1,2));
            segContourUm = segContourPx / pxPerUm;
            segEndToEndUm = segEndToEndPx / pxPerUm;
            segContortion = segContourPx / max(segEndToEndPx, eps);

            % Segment Kturn (1 µm turns; rad/µm) within the 5 µm segment
            Kturn_seg_1perum = computeKturn(xySeg, pxPerUm, segmentKturnStepUm);

            % Segment Kturn over 5 µm using two 2.5 µm halves (rad/µm)
            Kturn_seg_5perum_halves = computeKturnTwoHalves(xySeg, pxPerUm, segmentHalfUm);

            % ---- SSNA1 tube + annulus (segment-level) ----
            tubeMask = polylineTubeMask([H W], xySeg, tubeRadiusPx);
            bgMask   = polylineAnnulusMask([H W], xySeg, bgInnerPx, bgOuterPx);

            % 1) Prevent annulus from sampling near the tube itself (tight curves)
            tubeExclusion = imdilate(tubeMask, strel('disk', bgInnerPx, 0));
            bgMask = bgMask & ~tubeExclusion;

            % 2) Exclude MT neighborhood CONSERVATIVELY (bgInnerPx, not bgOuterPx),
            %    otherwise bgMask often becomes empty and you drop almost all segments.
            if excludeMTfromBG
                mtExclusion = imdilate(BW, strel('disk', bgInnerPx, 0));
                bgMask = bgMask & ~mtExclusion;
            end

            sigVals = Iss(tubeMask);
            bgVals  = Iss(bgMask);

            % Require signal; but don't discard a segment just because bg is sparse/empty.
            if isempty(sigVals)
                continue;
            end

            if numel(bgVals) < minBgPix
                % Fallback BG: frame-level off-MT region (exclude a wider MT neighborhood)
                mtExclusionWide = imdilate(BW, strel('disk', bgOuterPx, 0));
                frameBgMask = ~mtExclusionWide;

                bgVals2 = Iss(frameBgMask);
                if isempty(bgVals2)
                    SS_bg_mean = NaN; SS_bg_std = NaN;
                else
                    SS_bg_mean = mean(bgVals2);
                    SS_bg_std  = std(bgVals2);
                end
            else
                SS_bg_mean = mean(bgVals);
                SS_bg_std  = std(bgVals);
            end

            SS_sig_mean  = mean(sigVals);
            SS_sig_std   = std(sigVals);
            SS_corr_mean = SS_sig_mean - SS_bg_mean;

            % ---- Row (ONE ROW PER 5 µm SEGMENT) ----
            r = r + 1;

            rows(r).Frame = t;
            rows(r).Component = k;
            rows(r).Segment5um = si;
            rows(r).SegStart_um = s0 / pxPerUm;
            rows(r).SegEnd_um   = s1 / pxPerUm;

            % Whole MT metrics (repeat per segment for convenience)
            rows(r).MT_Contour_um   = Lc_um;
            rows(r).MT_EndToEnd_um  = Le_um;
            rows(r).MT_Contortion   = contortion;
            rows(r).MT_Kturn_1perum = Kturn_whole_1perum;

            % Segment metrics
            rows(r).Seg_Contour_um  = segContourUm;
            rows(r).Seg_EndToEnd_um = segEndToEndUm;
            rows(r).Seg_Contortion  = segContortion;
            rows(r).Seg_Kturn_1perum = Kturn_seg_1perum;
            rows(r).Seg_Kturn_5perum = Kturn_seg_5perum_halves;

            % Segment SSNA1
            rows(r).SSNA1_sig_mean = SS_sig_mean;
            rows(r).SSNA1_sig_std  = SS_sig_std;
            rows(r).SSNA1_bg_mean  = SS_bg_mean;
            rows(r).SSNA1_bg_std   = SS_bg_std;
            rows(r).SSNA1_corr_mean = SS_corr_mean;

            mid = mean(xySeg,1);
            rows(r).MidX = mid(1);
            rows(r).MidY = mid(2);
            rows(r).Npoints = size(xySeg,1);
            rows(r).HadBranchpoints = nnz(bp) > 0;
            rows(r).LocalBgNPix = numel(bgVals); % useful QC
        end
    end

    Frame(t).polylines = polys;
    Frame(t).skel = sk;
    Frame(t).bw = BW;

    fprintf("Frame %d/%d: skel comps=%d, kept=%d\n", t, T, CC.NumObjects, kept);
end

if isempty(rows)
    error("No rows were produced. Likely segmentation/filters too strict or files misaligned.");
end

results = struct2table(rows);
writetable(results, outCSV);
save(outMAT, "results", "Frame", "-v7.3");
fprintf("Wrote %s and %s (rows=%d)\n", outCSV, outMAT, height(results));

% Overlay
if showFrame >= 16 && showFrame <= T
    Iss = single(imread(ssna1File, showFrame));
    figure('Name','Overlay check'); imagesc(Iss); axis image; colormap gray; hold on;
    title(sprintf("Frame %d: SSNA1 + centerlines (split-bridges v3 BGfix)", showFrame));
    for i = 1:numel(Frame(showFrame).polylines)
        xy = Frame(showFrame).polylines{i};
        plot(xy(:,1), xy(:,2), 'c', 'LineWidth', 1.5);
    end
    hold off;
end

%% ================== HELPERS ==================
function BWout = splitThinBridges(BW, minAreaPx, erodeR, dilateR)
    if erodeR <= 0, BWout = BW; return; end
    seE = strel('disk', erodeR, 0);
    seD = strel('disk', max(dilateR,0), 0);

    CC = bwconncomp(BW, 8);
    BWout = false(size(BW));

    for i = 1:CC.NumObjects
        obj = false(size(BW)); obj(CC.PixelIdxList{i}) = true;
        objE = imerode(obj, seE);
        CCe = bwconncomp(objE, 8);

        if CCe.NumObjects > 1
            sizes = cellfun(@numel, CCe.PixelIdxList);
            for j = 1:CCe.NumObjects
                if sizes(j) >= minAreaPx
                    piece = false(size(BW)); piece(CCe.PixelIdxList{j}) = true;
                    if dilateR > 0, piece = imdilate(piece, seD); end
                    BWout = BWout | piece;
                end
            end
        else
            BWout = BWout | obj;
        end
    end
end

function BW2 = removeSmallComponents(BW, minLen)
    CC = bwconncomp(BW, 8);
    BW2 = false(size(BW));
    for k = 1:CC.NumObjects
        if numel(CC.PixelIdxList{k}) >= minLen
            BW2(CC.PixelIdxList{k}) = true;
        end
    end
end

function L = polylineLength(xy)
    d = diff(xy,1,1);
    L = sum(hypot(d(:,1), d(:,2)));
end

function xy2 = resamplePolyline(xy, stepPx)
    if size(xy,1) < 2, xy2 = xy; return; end
    d = diff(xy,1,1);
    ds = hypot(d(:,1), d(:,2));
    s = [0; cumsum(ds)];
    if s(end) < stepPx, xy2 = xy; return; end
    s2 = (0:stepPx:s(end))';
    xy2 = [interp1(s, xy(:,1), s2, 'linear'), interp1(s, xy(:,2), s2, 'linear')];
end

function kturn_1perum = computeKturn(xy, pxPerUm, stepUm)
    stepPx = max(1, round(stepUm * pxPerUm));
    if size(xy,1) < (2*stepPx + 3)
        kturn_1perum = NaN; return;
    end
    ang = [];
    for k = (stepPx+1):(size(xy,1)-stepPx)
        p1 = xy(k-stepPx,:); p2 = xy(k,:); p3 = xy(k+stepPx,:);
        v1 = p2 - p1; v2 = p3 - p2;
        n1 = hypot(v1(1),v1(2)); n2 = hypot(v2(1),v2(2));
        if n1==0 || n2==0, continue; end
        c = dot(v1,v2)/(n1*n2); c = max(-1,min(1,c));
        ang(end+1) = abs(acos(c)); %#ok<AGROW>
    end
    if isempty(ang), kturn_1perum = NaN; return; end
    kturn_1perum = (mean(ang) / (2*stepPx)) * pxPerUm;
end

function kturn_5perum = computeKturnTwoHalves(xySeg, pxPerUm, halfUm)
% For a 5 µm segment, compute turning between two 2.5 µm halves.
% Uses chord directions over [0,2.5] µm and [2.5,5] µm.
% Returns |Δθ| / 5 µm in rad/µm.

   

    s = arcLengthFromXY(xySeg); % pixels
    Lpx = s(end);
    halfPx = halfUm * pxPerUm;
    fullPx = 2 * halfPx;

    if Lpx < 0.95*fullPx
        kturn_5perum = NaN; return;
    end

    P0   = interpPointByArcPx(xySeg, s, 0);
    Pmid = interpPointByArcPx(xySeg, s, halfPx);
    P1   = interpPointByArcPx(xySeg, s, fullPx);

    v1 = Pmid - P0;
    v2 = P1 - Pmid;
  

    th1 = atan2(v1(2), v1(1));
    th2 = atan2(v2(2), v2(1));
    dth = atan2(sin(th2-th1), cos(th2-th1)); % wrap [-pi,pi]

    kturn_5perum = abs(dth) / (2*halfUm); % rad/µm over 5 µm
end

function xy = longestPathPolyline(skelComp)
    if ~any(skelComp(:))
        xy = zeros(0,2); return;
    end

    CC = bwconncomp(skelComp, 8);
    bestXY = zeros(0,2);
    bestLen = -inf;

    for i = 1:CC.NumObjects
        comp = false(size(skelComp));
        comp(CC.PixelIdxList{i}) = true;

        [yy,xx] = find(comp);
        if numel(xx) < 2, continue; end

        s0 = [xx(1) yy(1)];
        D1 = bwdistgeodesic(comp, s0(1), s0(2), 'quasi-euclidean');
        if all(isnan(D1(:))), continue; end
        [~,idx1] = max(D1(:));
        [y1,x1] = ind2sub(size(comp), idx1);

        D2 = bwdistgeodesic(comp, x1, y1, 'quasi-euclidean');
        if all(isnan(D2(:))), continue; end
        [maxd,idx2] = max(D2(:));
        [y2,x2] = ind2sub(size(comp), idx2);

        xyCand = backtraceGeodesic(comp, D2, [x2 y2], [x1 y1]);

        if maxd > bestLen && size(xyCand,1) >= 2
            bestLen = maxd;
            bestXY = xyCand;
        end
    end

    xy = bestXY;
end

function xy = backtraceGeodesic(sk, D, finish, start)
    [H,W] = size(sk);
    nbr = [-1 -1; -1 0; -1 1; 0 -1; 0 1; 1 -1; 1 0; 1 1];

    curr = finish;
    maxSteps = 3 * nnz(sk);
    path = zeros(maxSteps,2); n = 0;

    for step = 1:maxSteps
        x = curr(1); y = curr(2);
        n = n + 1;
        path(n,:) = [x y];

        if x == start(1) && y == start(2), break; end

        best = inf; next = [];
        for k = 1:8
            nx = x + nbr(k,2);
            ny = y + nbr(k,1);
            if nx>=1 && nx<=W && ny>=1 && ny<=H && sk(ny,nx)
                dv = D(ny,nx);
                if ~isnan(dv) && dv < best
                    best = dv; next = [nx ny];
                end
            end
        end
        if isempty(next), break; end
        curr = next;
    end

    xy = flipud(path(1:n,:));
    xy = unique(xy,'rows','stable');
end

function mask = polylineTubeMask(imSize, xy, radiusPx)
    H=imSize(1); W=imSize(2);
    sk=false(H,W);
    xi=round(xy(:,1)); yi=round(xy(:,2));
    good=xi>=1 & xi<=W & yi>=1 & yi<=H;
    sk(sub2ind([H W], yi(good), xi(good)))=true;
    mask = imdilate(sk, strel('disk', round(radiusPx), 0));
end

function mask = polylineAnnulusMask(imSize, xy, rIn, rOut)
    H=imSize(1); W=imSize(2);
    sk=false(H,W);
    xi=round(xy(:,1)); yi=round(xy(:,2));
    good=xi>=1 & xi<=W & yi>=1 & yi<=H;
    sk(sub2ind([H W], yi(good), xi(good)))=true;
    outMask=imdilate(sk, strel('disk', round(rOut), 0));
    inMask =imdilate(sk, strel('disk', round(rIn), 0));
    mask = outMask & ~inMask;
end

function s = arcLengthFromXY(xy)
    if size(xy,1) < 2
        s = 0;
        return;
    end
    d = diff(xy,1,1);
    ds = hypot(d(:,1), d(:,2));
    s = [0; cumsum(ds)];
end

function [xy_clip, s_clip] = clipPolylineByArcPx(xy, s, s0, s1)
    s0 = max(s(1), min(s(end), s0));
    s1 = max(s(1), min(s(end), s1));
    if s1 <= s0
        xy_clip = zeros(0,2);
        s_clip = zeros(0,1);
        return;
    end

    i0 = find(s <= s0, 1, 'last'); if isempty(i0), i0 = 1; end
    i1 = find(s >= s1, 1, 'first'); if isempty(i1), i1 = numel(s); end

    if i0 == numel(s)
        p0 = xy(end,:);
    else
        t = (s0 - s(i0)) / max(s(i0+1)-s(i0), eps);
        p0 = xy(i0,:) + t*(xy(i0+1,:) - xy(i0,:));
    end

    if i1 == 1
        p1 = xy(1,:);
    else
        t = (s1 - s(i1-1)) / max(s(i1)-s(i1-1), eps);
        p1 = xy(i1-1,:) + t*(xy(i1,:) - xy(i1-1,:));
    end

    midIdx = find(s > s0 & s < s1);
    xy_clip = [p0; xy(midIdx,:); p1];

    d = diff(xy_clip,1,1);
    ds = hypot(d(:,1), d(:,2));
    s_clip = [s0; s0 + cumsum(ds)];
end

function P = interpPointByArcPx(xy, s, sq)
    sq = max(s(1), min(s(end), sq));
    j = find(s <= sq, 1, 'last');
    if isempty(j), j = 1; end
    if j == numel(s)
        P = xy(end,:);
    else
        t = (sq - s(j)) / max(s(j+1)-s(j), eps);
        P = xy(j,:) + t*(xy(j+1,:) - xy(j,:));
    end
end
function syntheticCurvatureSanityCheck(pxPerUm, segmentLenUm, segmentHalfUm, segmentKturnStepUm)
% Generates half-circles of known radius and runs the SAME 5um-segment curvature method:
%   - split into 5 µm segments
%   - for each segment compute Δθ between chords (0→2.5 µm) and (2.5→5 µm)
%   - κ = |Δθ| / 5 µm  (rad/µm)
%
% Expected for a perfect circle: κ = 1/R everywhere.

    radiiUm = [5 10 20];
    anglesDeg = [0 45 90 135];
    flips = [false true];   % mirror about y-axis

    % Dense sampling along arc so interpolation is stable
    dsUm = 0.05;  % 50 nm along arc
    segLenPx = segmentLenUm * pxPerUm;

    out = [];
    rr = 0;

    for R = radiiUm
        kappaTrue = 1/R;  % rad/µm

        for a = anglesDeg
            for f = flips
                xyUm = makeHalfCircleXY(R, dsUm);     % Nx2 in µm
                if f
                    xyUm(:,1) = -xyUm(:,1);           % mirror
                end
                xyUm = rotateXY(xyUm, deg2rad(a));    % rotate

                % convert to pixels (like your real pipeline works in pixels)
                xyPx = xyUm * pxPerUm;

                % (optional) make spacing similar to your centerlines
                xyPx = resamplePolyline(xyPx, 0.5);

                % Segment into 5 µm chunks (by arc length in pixels)
                s_px = arcLengthFromXY(xyPx);
                LtotPx = s_px(end);
                if LtotPx < segLenPx
                    continue;
                end
                segStartsPx = 0:segLenPx:(LtotPx - segLenPx);

                kappaVals = nan(numel(segStartsPx),1);
                for si = 1:numel(segStartsPx)
                    s0 = segStartsPx(si);
                    s1 = s0 + segLenPx;
                    [xySeg, ~] = clipPolylineByArcPx(xyPx, s_px, s0, s1);
                    if size(xySeg,1) < 10
                        continue;
                    end

                    % Your method: two 2.5 µm chords inside the 5 µm segment
                    kappaVals(si) = computeKturnTwoHalves(xySeg, pxPerUm, segmentHalfUm);
                end

                kappaVals = kappaVals(~isnan(kappaVals));
                if isempty(kappaVals), continue; end

                rr = rr + 1;
                out(rr).R_um = R;
                out(rr).theta_deg = a;
                out(rr).flip = f;
                out(rr).kappa_true = kappaTrue;
                out(rr).kappa_mean = mean(kappaVals);
                out(rr).kappa_median = median(kappaVals);
                out(rr).kappa_std = std(kappaVals);
                out(rr).rel_err_mean = (mean(kappaVals) - kappaTrue) / kappaTrue;
                out(rr).nSegments = numel(kappaVals);
            end
        end
    end

    Tout = struct2table(out);

    % Print a compact summary grouped by radius
    for R = radiiUm
        idx = Tout.R_um == R;
        if ~any(idx), continue; end
        fprintf("\nR = %g µm (true κ = %.5f 1/µm)\n", R, 1/R);
        fprintf("  mean(measured κ) across orientations = %.5f ± %.5f (SD across cases)\n", ...
            mean(Tout.kappa_mean(idx)), std(Tout.kappa_mean(idx)));
        fprintf("  median(measured κ) across orientations = %.5f\n", median(Tout.kappa_median(idx)));
        fprintf("  mean relative error = %.2f%%\n", 100*mean(Tout.rel_err_mean(idx)));
    end

    % Optional: show full table in command window
    fprintf("\nFull results (each row = radius/orientation/flip case):\n");
    disp(Tout(:, {'R_um','theta_deg','flip','kappa_true','kappa_mean','kappa_std','rel_err_mean','nSegments'}));
end

