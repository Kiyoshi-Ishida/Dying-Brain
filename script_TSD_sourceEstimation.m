%% TSD-like wave detection, arrival-time map, and propagation summary
% Assumptions:
%   heatmaps_1: Y x X x time image stack
%   timestamps: time vector aligned to heatmaps_1, in seconds
%
% Output:
%   TSD: structure containing detection, arrival-time map, source, vectors,
%        latency summary, plane fit, and radial fit.

%% Parameters

waveZThresh = 20;          % Z threshold for TSD-like wave detection
waveSearchStart = 60;      % start time for TSD-like wave detection (s)

smoothWindowSec = 2;       % Gaussian smoothing window for pixel traces

sigma = 9;               % Gaussian smoothing sigma for arrival-time map
vectorStep = 9;            % spatial downsampling step for quiver arrows
arrowLength = 5;           % fixed displayed arrow length in pixels

earlyFrac = 0.02;          % earliest fraction of valid pixels used for source detection
edgeMargin = 9;            % pixels excluded near missing-value boundaries
gradMinPrctile = 1;        % remove pixels with extremely small arrival-time gradient

pixelsPerUm = 22.5 / 1000;
umPerPixel = 1 / pixelsPerUm;

%% Create Z-scored heatmap stack

heatmapRaw = double(heatmaps_3);
frameTime = timestamps(:);

[nY,nX,nFrames] = size(heatmapRaw);

heatmapSmoothed = smoothdata( ...
    heatmapRaw,3,'gaussian',smoothWindowSec,'SamplePoints',frameTime);

baseIdx = frameTime < 0;

baselineMean = mean(heatmapSmoothed(:,:,baseIdx),3,'omitnan');
baselineStd = std(heatmapSmoothed(:,:,baseIdx),0,3,'omitnan');
baselineStd(baselineStd == 0) = NaN;

heatmapZ = (heatmapSmoothed - baselineMean) ./ baselineStd;

%% Detect TSD-like wave arrival time for each pixel

searchIdx = frameTime > waveSearchStart;
searchMask3D = reshape(searchIdx,1,1,[]);

aboveThresh = heatmapZ > waveZThresh & searchMask3D;

[hasWave,firstIdx] = max(aboveThresh,[],3);

waveTmap = nan(nY,nX);
waveTmap(hasWave) = frameTime(firstIdx(hasWave));

peakZMap = max(heatmapZ(:,:,searchIdx),[],3,'omitnan');

analysisMask = isfinite(peakZMap);
detectedMask = isfinite(waveTmap) & analysisMask;
undetectedMask = analysisMask & ~detectedMask;

nAnalysisPixels = sum(analysisMask(:));
nDetectedPixels = sum(detectedMask(:));
detectedFraction = nDetectedPixels / nAnalysisPixels;

%% Smooth arrival-time map with NaN handling

T = double(waveTmap);
Tsm = smoothMapWithNaNs(T,sigma);

validT = isfinite(Tsm);
interiorMask = bwdist(~validT) > edgeMargin;

%% Coordinate grids in pixel units

xPixel = 1:nX;
yPixel = 1:nY;

[Xpixel,Ypixel] = meshgrid(xPixel,yPixel);

%% Estimate putative source from early regional minima
% The source is defined as a regional minimum within the earliest-arrival pixels.

Tvals = Tsm(validT);
earlyThreshold = prctile(Tvals,100 * earlyFrac);

earlyMask = validT & interiorMask & Tsm <= earlyThreshold;

TforMin = Tsm;
TforMin(~validT) = Inf;

localMinMask = imregionalmin(TforMin) & earlyMask;

if any(localMinMask(:))
    cc = bwconncomp(localMinMask);
    minArrivalTime = nan(cc.NumObjects,1);

    for ii = 1:cc.NumObjects
        minArrivalTime(ii) = min(Tsm(cc.PixelIdxList{ii}),[],'omitnan');
    end

    [~,idxSource] = min(minArrivalTime);
    sourceMask = false(size(Tsm));
    sourceMask(cc.PixelIdxList{idxSource}) = true;
    sourceMethod = 'early regional minimum';
else
    sourceMask = earlyMask;
    sourceMethod = 'early-pixel centroid fallback';
end

sourceX = mean(Xpixel(sourceMask),'omitnan');
sourceY = mean(Ypixel(sourceMask),'omitnan');

%% Compute arrival-time gradient and propagation vectors
% MATLAB returns gradients as [d/dx, d/dy] for 2D arrays.
% The gradient points from early to late arrival time.

[dTdx,dTdy] = gradient(Tsm,1,1);

gradMag = hypot(dTdx,dTdy);

u = dTdx ./ gradMag;
v = dTdy ./ gradMag;

gradVals = gradMag(validT & interiorMask & isfinite(gradMag));
gradMin = prctile(gradVals,gradMinPrctile);

validVec = validT ...
    & interiorMask ...
    & isfinite(u) ...
    & isfinite(v) ...
    & gradMag > gradMin;

speedMap = 1 ./ gradMag;       % pixels/s
speedMap(~validVec) = NaN;

%% Prepare fixed-length quiver vectors

sub = false(size(Tsm));
sub(1:vectorStep:end,1:vectorStep:end) = true;
sub = sub & validVec;

Uplot = u * arrowLength;
Vplot = v * arrowLength;

%% Latency summary

fitMask = validT & interiorMask;
fitT = Tsm(fitMask);

latencyPrc = prctile(fitT,[5 25 50 75 95]);

latencyRange = latencyPrc(5) - latencyPrc(1);
latencyIQR = latencyPrc(4) - latencyPrc(2);

%% Direction summary

theta = atan2(v(validVec),u(validVec));
meanVec = mean(exp(1i * theta),'omitnan');

meanDirRad = angle(meanVec);
meanDirDeg = rad2deg(meanDirRad);
dirConc = abs(meanVec);

%% Plane-wave fit
% T = beta0 + betaX * X + betaY * Y

planeTbl = table( ...
    Xpixel(fitMask), ...
    Ypixel(fitMask), ...
    Tsm(fitMask), ...
    'VariableNames',{'X','Y','T'});

mdlPlane = fitlm(planeTbl,'T ~ X + Y');

betaX = mdlPlane.Coefficients.Estimate(2);
betaY = mdlPlane.Coefficients.Estimate(3);

planeGradNorm = hypot(betaX,betaY);
planeSpeed = 1 / planeGradNorm;
planeDirectionDeg = atan2d(betaY,betaX);

%% Radial-source fit
% T = beta0 + betaDistance * distanceFromSource

distanceFromSource = hypot( ...
    Xpixel(fitMask) - sourceX, ...
    Ypixel(fitMask) - sourceY);

radialTbl = table( ...
    distanceFromSource, ...
    Tsm(fitMask), ...
    'VariableNames',{'Distance','T'});

mdlRadial = fitlm(radialTbl,'T ~ Distance');

radialSlope = mdlRadial.Coefficients.Estimate(2);

if radialSlope > 0
    radialSpeed = 1 / radialSlope;
else
    radialSpeed = NaN;
end

%% Connected components of detected pixels

ccDetected = bwconncomp(detectedMask);
componentArea = cellfun(@numel,ccDetected.PixelIdxList);

if ~isempty(componentArea)
    largestComponentArea = max(componentArea);
    largestComponentFraction = largestComponentArea / nDetectedPixels;
else
    largestComponentArea = 0;
    largestComponentFraction = NaN;
end

%% Assemble structure

TSD = struct();

TSD.params = struct();
TSD.params.waveZThresh = waveZThresh;
TSD.params.waveSearchStart = waveSearchStart;
TSD.params.smoothWindowSec = smoothWindowSec;
TSD.params.sigmaPx = sigma;
TSD.params.vectorStep = vectorStep;
TSD.params.arrowLength = arrowLength;
TSD.params.earlyFrac = earlyFrac;
TSD.params.edgeMargin = edgeMargin;
TSD.params.gradMinPrctile = gradMinPrctile;
TSD.params.pixelsPerMm = pixelsPerUm;
TSD.params.umPerPixel = umPerPixel;

TSD.detection = struct();
TSD.detection.zThresh = waveZThresh;
TSD.detection.searchStart = waveSearchStart;
TSD.detection.peakZMap = peakZMap;
TSD.detection.analysisMask = analysisMask;
TSD.detection.detectedMask = detectedMask;
TSD.detection.undetectedMask = undetectedMask;
TSD.detection.nAnalysisPixels = nAnalysisPixels;
TSD.detection.nDetectedPixels = nDetectedPixels;
TSD.detection.detectedFraction = detectedFraction;

peakZVals = peakZMap(analysisMask);
TSD.detection.peakZPrctile = prctile(peakZVals,[5 25 50 75 95]);
TSD.detection.peakZMedian = median(peakZVals,'omitnan');
TSD.detection.peakZMax = max(peakZVals,[],'omitnan');

TSD.detection.connectedComponents = struct();
TSD.detection.connectedComponents.nComponents = ccDetected.NumObjects;
TSD.detection.connectedComponents.area = componentArea;
TSD.detection.connectedComponents.largestArea = largestComponentArea;
TSD.detection.connectedComponents.largestFraction = largestComponentFraction;

TSD.map = struct();
TSD.map.raw = T;
TSD.map.smooth = Tsm;
TSD.map.validMask = validT;
TSD.map.interiorMask = interiorMask;

TSD.source = struct();
TSD.source.x = sourceX;
TSD.source.y = sourceY;
TSD.source.method = sourceMethod;
TSD.source.mask = sourceMask;
TSD.source.earlyMask = earlyMask;
TSD.source.earlyThreshold = earlyThreshold;
TSD.source.localMinMask = localMinMask;

TSD.gradient = struct();
TSD.gradient.dTdx = dTdx;
TSD.gradient.dTdy = dTdy;
TSD.gradient.magnitude = gradMag;
TSD.gradient.gradMin = gradMin;

TSD.vector = struct();
TSD.vector.u = u;
TSD.vector.v = v;
TSD.vector.validMask = validVec;
TSD.vector.theta = theta;
TSD.vector.meanDirRad = meanDirRad;
TSD.vector.meanDirDeg = meanDirDeg;
TSD.vector.dirConc = dirConc;

TSD.quiver = struct();
TSD.quiver.mask = sub;
TSD.quiver.X = Xpixel(sub);
TSD.quiver.Y = Ypixel(sub);
TSD.quiver.U = Uplot(sub);
TSD.quiver.V = Vplot(sub);

TSD.speed = struct();
TSD.speed.map = speedMap;
TSD.speed.median = median(speedMap(:),'omitnan');
TSD.speed.iqr = prctile(speedMap(:),[25 75]);
TSD.speed.unit = 'pixels/s';

TSD.latency = struct();
TSD.latency.nValidPixels = sum(fitMask(:));
TSD.latency.min = min(fitT,[],'omitnan');
TSD.latency.max = max(fitT,[],'omitnan');
TSD.latency.p05 = latencyPrc(1);
TSD.latency.p25 = latencyPrc(2);
TSD.latency.median = latencyPrc(3);
TSD.latency.p75 = latencyPrc(4);
TSD.latency.p95 = latencyPrc(5);
TSD.latency.iqr = latencyIQR;
TSD.latency.rangeP95P05 = latencyRange;
TSD.latency.unit = 's';

TSD.plane = struct();
TSD.plane.model = mdlPlane;
TSD.plane.R2 = mdlPlane.Rsquared.Ordinary;
TSD.plane.adjustedR2 = mdlPlane.Rsquared.Adjusted;
TSD.plane.betaX = betaX;
TSD.plane.betaY = betaY;
TSD.plane.gradNorm = planeGradNorm;
TSD.plane.speed = planeSpeed;
TSD.plane.directionDeg = planeDirectionDeg;
TSD.plane.speedUnit = 'pixels/s';

TSD.radial = struct();
TSD.radial.model = mdlRadial;
TSD.radial.R2 = mdlRadial.Rsquared.Ordinary;
TSD.radial.adjustedR2 = mdlRadial.Rsquared.Adjusted;
TSD.radial.slope = radialSlope;
TSD.radial.speed = radialSpeed;
TSD.radial.speedUnit = 'pixels/s';

TSD.modelComparison = struct();
TSD.modelComparison.radialMinusPlaneR2 = TSD.radial.R2 - TSD.plane.R2;

%%

save('MgSO4_3.TSD.mat','TSD');

%% Plot arrival-time map with contours, source, and propagation vectors

figure('Name','TSD-like wave propagation');
hold on

imagesc(xPixel,yPixel,TSD.map.smooth,'AlphaData',TSD.map.validMask);
axis image

colormap(turbo);
cb = colorbar;
cb.Label.String = 'TSD-like wave latency (s)';

contour(xPixel,yPixel,TSD.map.smooth,10,'k:','LineWidth',0.5);

quiver(TSD.quiver.X,TSD.quiver.Y,TSD.quiver.U,TSD.quiver.V,0, ...
    'k','LineWidth',0.8,'MaxHeadSize',1.2);

plot(TSD.source.x,TSD.source.y,'wo', ...
    'MarkerFaceColor','k', ...
    'MarkerSize',7, ...
    'LineWidth',1);

ax = gca;
ax.Box = 'off';
ax.TickDir = 'out';
ax.XLabel.String = 'X (pixel)';
ax.YLabel.String = 'Y (pixel)';
ax.Title.String = 'TSD-like wave propagation estimated from arrival-time map';
ax.YDir = 'reverse';
ax.XLim = [106 252];
ax.YLim = [23 242];

%% Summary output

fprintf('\nTSD-like wave summary\n');
fprintf('Wave threshold: z = %.2f\n',TSD.detection.zThresh);
fprintf('Detected pixels: %d / %d (%.1f%%)\n', ...
    TSD.detection.nDetectedPixels, ...
    TSD.detection.nAnalysisPixels, ...
    100 * TSD.detection.detectedFraction);
fprintf('Largest detected component: %.1f%% of detected pixels\n', ...
    100 * TSD.detection.connectedComponents.largestFraction);
fprintf('Putative source: X = %.1f px, Y = %.1f px (%s)\n', ...
    TSD.source.x,TSD.source.y,TSD.source.method);
fprintf('Latency range, P95-P05: %.2f s\n',TSD.latency.rangeP95P05);
fprintf('Median speed: %.2f pixels/s\n',TSD.speed.median);
fprintf('Direction concentration: %.3f\n',TSD.vector.dirConc);
fprintf('Plane R2: %.3f\n',TSD.plane.R2);
fprintf('Radial R2: %.3f\n',TSD.radial.R2);
fprintf('Radial - plane R2: %.3f\n',TSD.modelComparison.radialMinusPlaneR2);

%% Local function

function Tsm = smoothMapWithNaNs(T,sigma)
%SMOOTHMAPWITHNANS Apply Gaussian smoothing while ignoring NaNs.
% The output is restricted to the original valid data region.

valid = isfinite(T);

T0 = T;
T0(~valid) = 0;

W = double(valid);

Tnum = imgaussfilt(T0,sigma);
Tden = imgaussfilt(W,sigma);

Tsm = nan(size(T));

ok = Tden >= 0.2 & valid;
Tsm(ok) = Tnum(ok) ./ Tden(ok);
end %smoothMapWithNaNs