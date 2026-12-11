function figures = ch21_trajectory_pmbm_figures(lab, outputDir)
%CH21_TRAJECTORY_PMBM_FIGURES Plot route ambiguity, last scans and the batch check.
%   Supply a directory to export three PNGs and a three-page vector PDF.

arguments
    lab (1,1) struct
    outputDir (1,1) string = ""
end
s.blue = [0.08,0.34,0.60];
s.rust = [0.67,0.25,0.13];
s.ink = [0.12,0.19,0.25];
figures = [routeFigure(lab.crossing,s),endingFigure(lab.ending,s),studyFigure(lab.study,s)];
if strlength(outputDir)==0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch21-two-routes","ch21-end-time","ch21-path-check"];
book = fullfile(outputDir,"ch21-trajectory-pmbm.pdf");
for i = 1:numel(figures)
    frame = annotation(figures(i),'rectangle',[0.002,0.005,0.996,0.990], ...
        'Color','white','FaceColor','none','LineWidth',0.1);
    removeFrame = onCleanup(@() delete(frame));
    exportgraphics(figures(i),fullfile(outputDir,names(i)+".png"), ...
        'Resolution',360,'BackgroundColor','white');
    exportgraphics(figures(i),book,'ContentType','vector','Append',i>1,'BackgroundColor','white');
    clear removeFrame
end
end

function fig = routeFigure(c,s)
[fig,tiles] = sheet('Two routes compatible with one report in each cell',2);
titles = {sprintf('(a) Both stay  (%.0f%%)',100*c.stay), ...
          sprintf('(b) Riders exchange cells  (%.0f%%)',100*c.swap)};
for j = 1:2
    a = panel(tiles,titles{j},'Scan','Road cell',s);
    pair = c.routes{j};
    plot(a,1:2,pair(1,:),'-o','Color',s.blue,'MarkerFaceColor','white', ...
        'LineWidth',1.7,'MarkerSize',7,'DisplayName','Rider starting on the left');
    plot(a,1:2,pair(2,:),'--s','Color',s.rust,'MarkerFaceColor','white', ...
        'LineWidth',1.7,'MarkerSize',7,'DisplayName','Rider starting on the right');
    set(a,'XLim',[0.85,2.15],'XTick',1:2,'YLim',[0.7,2.3], ...
        'YTick',1:2,'YTickLabel',{'Left','Right'});
end
leg = legend(a,'show','Orientation','horizontal','Box','off','FontSize',9);
leg.Layout.Tile = 'south';
end

function fig = endingFigure(e,s)
[fig,tiles] = sheet('Inference about the last occupied scan',2);
a = panel(tiles,'(a) After the first empty scan','Last occupied scan','Posterior probability',s);
bar(a,1:2,e.endAtTwo,0.52,'FaceColor',s.blue,'EdgeColor','none');
set(a,'XLim',[0.45,2.55],'XTick',1:2);
b = panel(tiles,'(b) After one more scan','Last occupied scan','Posterior probability',s);
bars = bar(b,1:3,[e.endAfterEmpty,e.endAfterHit],0.78,'grouped','EdgeColor','none');
set(bars(1),'FaceColor',s.blue,'DisplayName','Empty scan 3');
set(bars(2),'FaceColor',s.rust,'DisplayName','Detection at scan 3');
set(b,'XLim',[0.45,3.55],'XTick',1:3);
set([a,b],'YLim',[0,1.05],'YTick',0:0.25:1,'XGrid','off');
leg = legend(b,'show','Orientation','horizontal','Box','off','FontSize',9);
leg.Layout.Tile = 'south';
end

function fig = studyFigure(study,s)
[fig,tiles] = sheet('All journeys, current riders and full-path probabilities',2);
t = study.scans;
a = panel(tiles,'(a) How many riders?','Scan','Expected count',s);
plot(a,t.scan,t.allMean,'-o','Color',s.blue,'MarkerFaceColor','white', ...
    'LineWidth',1.65,'MarkerSize',5,'DisplayName','All journeys');
plot(a,t.scan,t.aliveMean,'--s','Color',s.rust,'MarkerFaceColor','white', ...
    'LineWidth',1.65,'MarkerSize',5,'DisplayName','Currently riding');
set(a,'XLim',[1.8,5.2],'XTick',t.scan,'YLim',[0.7,2.14],'YTick',0.75:0.25:2);
legA = legend(a,'show','Location','east','Box','off','FontSize',8);
legA.ItemTokenSize = [16,8];
b = panel(tiles,'(b) Five most likely path pairs','Rank at scan 5','Posterior probability',s);
rank = (1:size(study.top,1)).';
bar(b,rank,study.top(:,1),0.6,'FaceColor',[0.70,0.82,0.91],'EdgeColor',s.blue, ...
    'LineWidth',0.85,'DisplayName','Trajectory PMBM');
plot(b,rank,study.top(:,2),'d','Color',s.rust,'MarkerFaceColor','white', ...
    'LineWidth',1.25,'MarkerSize',5.5,'DisplayName','Direct Bayes');
set(b,'XLim',[0.45,5.55],'XTick',rank,'YLim',[0,0.125],'YTick',0:0.03:0.12,'XGrid','off');
legB = legend(b,'show','Box','off','Location','northeast','FontSize',8);
legB.ItemTokenSize = [16,8];
end

function [fig,tiles] = sheet(name,columns)
fig = figure('Name',name,'NumberTitle','off','Color','white','Units','inches','Position',[1,1,7.16,3.16]);
tiles = tiledlayout(fig,1,columns,'TileSpacing','compact','Padding','compact');
end

function ax = panel(tiles,heading,xName,yName,s)
ax = nexttile(tiles);
hold(ax,'on');
set(ax,'FontName','Times New Roman','FontSize',10,'Box','on','TickDir','out', ...
    'XColor',s.ink,'YColor',s.ink,'XGrid','on','YGrid','on','GridAlpha',0.12);
title(ax,heading);
xlabel(ax,xName);
ylabel(ax,yName);
end
