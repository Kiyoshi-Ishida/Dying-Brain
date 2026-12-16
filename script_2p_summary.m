%% Pooled correlation between calcium peak time and TSD-like wave latency

folder = pwd;

peakTAll = [];
waveTAll = [];

figure
hold on

colors = lines(3);

for ii=1:3
    filename = fullfile(folder,sprintf('GCaMP6f-p0%d_sin.mat',ii-1));
    S = load(filename,'TwoP');
    data = S.TwoP;

    peakT = data.cells.peakT(data.order.active);
    waveT = data.wave.latency(:);

    valid = isfinite(peakT) & isfinite(waveT);
    peakT = peakT(valid);
    waveT = waveT(valid);

    peakTAll = [peakTAll; peakT];
    waveTAll = [waveTAll; waveT];

    scatter(peakT,waveT,25,'filled', ...
        'MarkerFaceColor',colors(ii,:), ...
        'MarkerFaceAlpha',0.5, ...
        'DisplayName',sprintf('Mouse %d (n = %d)',ii,numel(peakT)));
end

%% Pooled correlation and linear regression

[r,p] = corr(peakTAll,waveTAll,'Type','Pearson');

mdl = fitlm(peakTAll,waveTAll);

xFit = linspace(min(peakTAll),max(peakTAll),100)';
yFit = predict(mdl,xFit);

plot(xFit,yFit,'k-','LineWidth',1.5,'DisplayName','Pooled regression');

%% Format figure

axis square
box off
legend('Location','best')

ax = gca;
ax.TickDir = 'out';
ax.XLabel.String = 'Calcium peak time from CA (s)';
ax.YLabel.String = 'TSD-like wave latency (s)';
ax.Title.String = sprintf('Pooled: r = %.3f, p = %.3g, n = %d cells', ...
    r,p,numel(peakTAll));

fprintf('Pooled Pearson correlation: r = %.4f, p = %.4g, n = %d cells\n', ...
    r,p,numel(peakTAll));