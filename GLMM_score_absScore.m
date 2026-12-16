
%% =========================================================
% GLMM with Score + Absolute Score
% One-sided tests for beta1 > 0 and beta2 > 0
%
% Model:
% active ~ score + absScoreC + (1|animalID)
%
% H1:
% beta1 (score) > 0
% beta2 (absScore) > 0
%% =========================================================

%% 1. Prepare data

score = X(:);
active = double(Active(:));
animalID = categorical(mouseID(:));

valid = isfinite(score) & isfinite(active) ...
    & ~isundefined(animalID);

score = score(valid);
active = active(valid);
animalID = animalID(valid);

assert(all(ismember(active,[0 1])), ...
    'active must contain only 0 or 1.');

%% 2. Calculate absolute score

absScore = abs(score);

% Center absolute score
absScoreC = absScore - mean(absScore);

%% 3. Create table

tbl = table(active,score,absScoreC,animalID);

%% 4. Fit GLMM

glme = fitglme(tbl, ...
    'active ~ score + absScoreC + (1|animalID)', ...
    'Distribution','Binomial', ...
    'Link','logit', ...
    'FitMethod','Laplace', ...
    'CovarianceMethod','conditional');

disp(glme);

%% 5. Extract fixed effects and covariance matrix

[beta,betaNames,stats] = fixedEffects(glme, ...
    'DFMethod','none');

disp(stats);

coefNames = string(glme.CoefficientNames(:));

idxScore = find(coefNames=="score",1);
idxAbs = find(coefNames=="absScoreC",1);

V = glme.CoefficientCovariance;

%% 6. Extract estimates and SE

beta1 = beta(idxScore);
beta2 = beta(idxAbs);

SE = sqrt(diag(V));

SE1 = SE(idxScore);
SE2 = SE(idxAbs);

%% 7. Calculate Z statistics

z1 = beta1 / SE1;
z2 = beta2 / SE2;

%% 8. One-sided tests

% H1: beta1 > 0
p_score = normcdf(-z1);

% H1: beta2 > 0
p_abs = normcdf(-z2);

%% 9. One-sided 95% lower confidence bounds

zCrit = norminv(0.95);

CI1_lower = beta1 - zCrit*SE1;
CI2_lower = beta2 - zCrit*SE2;

%% 10. Odds ratios

% OR for score +0.5 vs -0.5
OR_score = exp(beta1);
OR_score_lower = exp(CI1_lower);

% OR for 0.1 increase in absolute score
OR_abs = exp(0.1*beta2);
OR_abs_lower = exp(0.1*CI2_lower);

%% 11. Holm correction for the two coefficient tests

pRaw = [p_score,p_abs];

[sortedP,order] = sort(pRaw);

m = numel(pRaw);

adjustedSorted = cummax( ...
    (m-(1:m)+1).*sortedP);

adjustedSorted = min(adjustedSorted,1);

pHolm = zeros(size(pRaw));
pHolm(order) = adjustedSorted;

%% 12. Calculate slopes on positive and negative sides

% Positive side: beta1 + beta2
cPositive = zeros(numel(beta),1);
cPositive(idxScore) = 1;
cPositive(idxAbs) = 1;

% Negative side, expressed as increasing absolute score:
% beta2 - beta1

cNegative = zeros(numel(beta),1);
cNegative(idxScore) = -1;
cNegative(idxAbs) = 1;

slopePositive = cPositive' * beta;
slopeNegative = cNegative' * beta;

SE_positive = sqrt(cPositive' * V * cPositive);
SE_negative = sqrt(cNegative' * V * cNegative);

p_positiveSide = normcdf(-slopePositive/SE_positive);
p_negativeSide = normcdf(-slopeNegative/SE_negative);

%% 13. Display results

fprintf('\n===== GLMM results =====\n');

fprintf('\n--- Score effect (beta1) ---\n');
fprintf('Beta1 = %.5f\n',beta1);
fprintf('SE = %.5f\n',SE1);
fprintf('Z = %.4f\n',z1);
fprintf('One-sided p = %.6g\n',p_score);
fprintf('Holm-adjusted p = %.6g\n',pHolm(1));
fprintf('95%% lower CI = %.4f\n',CI1_lower);
fprintf('OR (+0.5 vs -0.5) = %.4f\n',OR_score);

fprintf('\n--- Absolute score effect (beta2) ---\n');
fprintf('Beta2 = %.5f\n',beta2);
fprintf('SE = %.5f\n',SE2);
fprintf('Z = %.4f\n',z2);
fprintf('One-sided p = %.6g\n',p_abs);
fprintf('Holm-adjusted p = %.6g\n',pHolm(2));
fprintf('95%% lower CI = %.4f\n',CI2_lower);
fprintf('OR per 0.1 increase in |score| = %.4f\n',OR_abs);

fprintf('\n--- Direction-specific slopes ---\n');

fprintf('Positive-side slope = %.4f\n',slopePositive);
fprintf('Positive-side p = %.6g\n',p_positiveSide);

fprintf('Negative-side magnitude slope = %.4f\n', ...
    slopeNegative);
fprintf('Negative-side p = %.6g\n',p_negativeSide);

%% 14. Interpretation

if beta1 > 0 && p_score < 0.05
    fprintf('\nPositive selectivity bias detected.\n');
else
    fprintf('\nNo significant positive selectivity bias.\n');
end

if beta2 > 0 && p_abs < 0.05
    fprintf('Positive average magnitude effect detected.\n');
else
    fprintf('No significant positive average magnitude effect.\n');
end

if slopePositive > 0 && p_positiveSide < 0.05 ...
   && slopeNegative > 0 && p_negativeSide < 0.05

    fprintf(['Active probability increases with ', ...
        '|score| on both sides.\n']);

end

%% =========================================================
% Plot GLMM fit with raw binary data
%
% Model:
% active ~ score + absScoreC + (1|animalID)
%% =========================================================

%% 1. Extract original data

scorePlot = tbl.score;
activePlot = tbl.active;

%% 2. Create prediction grid

xGrid = linspace(min(scorePlot)-1,max(scorePlot)+1,300)';

% Use the same centering constant as in the fitted model
absCenter = mean(abs(tbl.score));

absScoreGrid = abs(xGrid) - absCenter;

% Use an existing animal ID for prediction table
animalLevels = categories(tbl.animalID);

predAnimal = categorical( ...
    repmat(animalLevels(1),numel(xGrid),1), ...
    animalLevels);

predTbl = table(xGrid,absScoreGrid,predAnimal, ...
    'VariableNames',{'score','absScoreC','animalID'});

%% 3. Predict population-level fitted probability
% Conditional = false:
% Fixed effects only; random effect is set to zero.

[yPred,yPredCI] = predict(glme,predTbl, ...
    'Conditional',false);

%% Empirical recruitment probability
edges = -1:0.25:1;
centers = movmean(edges,2,'Endpoints','discard');

[~,~,bin] = histcounts(X,edges);

nBins = numel(centers);

fracActive = nan(nBins,1);
ciLow = nan(nBins,1);
ciHigh = nan(nBins,1);
nTotal = zeros(nBins,1);

for ii=1:nBins
    idx = bin == ii;

    nTotal(ii) = sum(idx);

    if nTotal(ii) == 0
        continue
    end

    k = sum(Active(idx));

    fracActive(ii) = k/nTotal(ii);

    [~,ci] = binofit(k,nTotal(ii));

    ciLow(ii) = ci(1);
    ciHigh(ii) = ci(2);
end

%% 4. Plot

figure('Color','w');
hold on;

% 95% confidence interval
fill([xGrid;flipud(xGrid)], ...
    [yPredCI(:,1);flipud(yPredCI(:,2))], ...
    [0.7 0.7 0.7], ...
    'FaceAlpha',0.3, ...
    'EdgeColor','none', ...
    'HandleVisibility','off');

% GLMM fitted curve
hFit = plot(xGrid,yPred,'k-', ...
    'LineWidth',2.5);

%% 5. Raw data with jitter

validBinPlot = isfinite(fracActive);

errorbar( ...
    centers(validBinPlot), ...
    fracActive(validBinPlot), ...
    fracActive(validBinPlot) - ciLow(validBinPlot), ...
    ciHigh(validBinPlot) - fracActive(validBinPlot), ...
    'o', ...
    'LineWidth',2);

%% 6. Figure settings

xlabel('Selectivity score');
ylabel('Probability of active cell');

xlim([min(scorePlot)-0.05,max(scorePlot)+0.05]);
ylim([-0.1 1.1]);

% legend([hActive,hNon,hFit], ...
%     {'Active','Non-active','GLMM fit'}, ...
%     'Location','best');

title('GLMM: Active probability vs selectivity score');

set(gca,'FontSize',12,'LineWidth',1);
box off;

hold off;
