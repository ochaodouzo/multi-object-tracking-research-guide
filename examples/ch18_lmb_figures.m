function figures = ch18_lmb_figures(lab, outputDir)
%CH18_LMB_FIGURES Plot label marginals, count laws and recursive errors.
%   Pass the output of ch18_lmb. A directory argument writes three PNGs
%   and a three-page vector PDF.

arguments
    lab (1,1) struct
    outputDir (1,1) string = ""
end
s.ink = [0.12,0.19,0.25];
s.blue = [0.08,0.34,0.60];
s.rust = [0.67,0.25,0.13];
s.gray = [0.48,0.54,0.57];
figures = [handFigure(lab.hand,s),coverageFigure(lab.sweep,s),studyFigure(lab.study,s)];
if strlength(outputDir)==0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch18-one-report","ch18-empty-coverage","ch18-recursive-projection"];
book = fullfile(outputDir,"ch18-lmb.pdf");
for j=1:numel(figures)
    frame = annotation(figures(j),'rectangle',[0.002,0.005,0.996,0.990], ...
        'Color','white','FaceColor','none','LineWidth',0.1);
    removeFrame = onCleanup(@() delete(frame));
    exportgraphics(figures(j),fullfile(outputDir,names(j)+".png"), ...
        'Resolution',360,'BackgroundColor','white');
    exportgraphics(figures(j),book,'ContentType','vector','Append',j>1,'BackgroundColor','white');
    clear removeFrame
end
end

function fig = handFigure(h,s)
[fig,tiles] = sheet('One report identifies the count but leaves the label open');
a = panel(tiles,'(a) Who might be present?','Rider label','Existence probability',s);
b = panel(tiles,'(b) How many are present?','Number of riders','Probability',s);
exactR = [sum(h.exactJoint(2:end,:),'all');sum(h.exactJoint(:,2:end),'all')];
bars = bar(a,1:2,[exactR,h.projected.r],0.68,'grouped','EdgeColor','none');
countBars = bar(b,0:2,[h.exactCount,h.projected.countPmf],0.80,'grouped','EdgeColor','none');
names = ["Exact update","LMB projection"];
colors = [s.blue;s.rust];
for j=1:2
    set([bars(j),countBars(j)],'FaceColor',colors(j,:),'DisplayName',names(j));
end
set(a,'XTick',1:2,'XTickLabel',{'A','B'},'XLim',[0.4,2.6]);
set(b,'XTick',0:2,'XLim',[-0.55,2.55]);
set([a,b],'YLim',[0,1.07],'YTick',0:0.25:1,'XGrid','off');
key(a);
end

function fig = coverageFigure(v,s)
[fig,tiles] = sheet('An empty scan covering only the left cell');
a = panel(tiles,'(a) B is outside coverage','Detection probability in left cell','Existence probability of B',s);
b = panel(tiles,'(b) Mean count after the miss','Detection probability in left cell','Expected riders',s);
curve(a,v.detection,v.exactR(:,2),'-o',s.blue,'Exact Bayes');
curve(a,v.detection,v.lmbR(:,2),'--s',s.rust,'Recursive LMB');
curve(b,v.detection,sum(v.exactR,2),'-o',s.blue,'Exact Bayes');
curve(b,v.detection,sum(v.lmbR,2),'--s',s.rust,'Recursive LMB');
set([a,b],'XLim',[-0.02,1.02],'XTick',0:0.25:1,'YLim',[0.35,1.05],'YTick',[0.4,0.6,0.8,1]);
key(a);
end

function fig = studyFigure(study,s)
[fig,tiles] = sheet('Projecting one posterior and projecting at every scan');
a = panel(tiles,'(a) Individual label laws','Scan','Mean label TV distance',s);
b = panel(tiles,'(b) Joint label law','Scan','Mean joint TV distance',s);
scan = (1:size(study.metricsByScan,1)).';
axesList = [a,b];
metrics = [1,3];
for j = 1:numel(axesList)
    ax = axesList(j);
    metric = metrics(j);
    curve(ax,scan,study.metricsByScan(:,metric,1),'-o',s.blue,'Project exact at this scan');
    curve(ax,scan,study.metricsByScan(:,metric,2),'--s',s.rust,'Recursive LMB');
    ylim(ax,[-0.012,max(0.05,max(study.metricsByScan(:,metric,:),[],'all')+0.026)]);
    set(ax,'XTick',scan,'XLim',[0.84,scan(end)+0.16]);
end
key(a);
end

function curve(ax,x,y,spec,color,name)
plot(ax,x,y,spec,'Color',color,'LineWidth',1.55,'MarkerSize',4.2, ...
    'MarkerFaceColor','white','MarkerIndices',1:max(1,round(numel(x)/7)):numel(x),'DisplayName',name);
end

function [fig,tiles] = sheet(name)
fig = figure('Name',name,'NumberTitle','off','Color','white','Units','inches','Position',[1,1,7.16,3.16]);
tiles = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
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

function key(ax)
leg = legend(ax,'show','Orientation','horizontal','Box','off','FontName','Times New Roman','FontSize',9);
leg.ItemTokenSize = [19,8];
leg.Layout.Tile = 'south';
end
