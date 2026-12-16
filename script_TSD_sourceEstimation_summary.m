%% Load data

drug = {'KCl' 'MgSO4'};
nAnimals = [3 3];

TSD = struct();

for ii=1:length(drug)
    for jj=1:nAnimals(ii)
        filename = [drug{ii} '_' num2str(jj) '.TSD.mat'];
        S = load(filename,'TSD');
        TSD.(drug{ii})(jj) = S.TSD;
    end
end

%%

basepath = '\\magi\homes\ishida\論文データ\NearDeathRecording';
load(fullfile(basepath,'ReferenceMap.mat'));

%% Plot TSD source

markers = {'o' '^'};
co = {'b' 'r'};

xidx = 106:252;
yidx = 23:242;

figure
hold on

imagesc(xidx,yidx,~edgeHalf(yidx,xidx))
axis image
colormap gray

for ii=1:length(drug)
    for jj=1:nAnimals(ii)
        x = TSD.(drug{ii})(jj).source.x;
        y = TSD.(drug{ii})(jj).source.y;
        scatter(x,y,50,'filled', ...
            'Marker', markers{ii}, ...
            'MarkerEdgeColor', 'none', ...
            'MarkerFaceColor', co{ii})
    end
end

ax = gca;
ax.YDir = 'reverse';
ax.XAxis.Visible = 'off';
ax.YAxis.Visible = 'off';
ax.XLim = [106 252];
ax.YLim = [23 242];

%%

arrayfun(@(x)x.speed.median,TSD.KCl)
arrayfun(@(x)x.speed.median,TSD.MgSO4)

arrayfun(@(x)x.radial.adjustedR2,TSD.KCl)
arrayfun(@(x)x.radial.adjustedR2,TSD.MgSO4)


[h,p] = ttest(arrayfun(@(x)x.latency.min,TSD.KCl),arrayfun(@(x)x.latency.min,TSD.MgSO4))

%% Re-format TSD figures fot pasting on Illustrator

ax = gca;
% ax.Children(1).Marker = '^'; % for MgSO4
ax.Children(2).ShowArrowHead = false;
ax.Children(3).LineStyle = '-';
