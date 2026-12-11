function figures = ch19_pmbm_figures(lab, outputDir)
%CH19_PMBM_FIGURES Draw the three point-target PMBM experiments.
%   With a directory argument, export high-resolution PNGs and a vector PDF.

arguments
    lab (1,1) struct
    outputDir (1,1) string = ""
end
s.ink = [0.12,0.19,0.25];
s.blue = [0.08,0.34,0.60];
s.rust = [0.67,0.25,0.13];
s.gray = [0.44,0.50,0.54];
figures = [firstFigure(lab.hand,s),spatialFigure(lab.spatial,s),countFigure(lab.study.scans,s)];
if strlength(outputDir)==0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch19-first-detection","ch19-report-sources","ch19-count-check"];
book = fullfile(outputDir,"ch19-pmbm.pdf");
for j = 1:numel(figures)
    frame = annotation(figures(j),'rectangle',[0.002,0.005,0.996,0.990], ...
        'Color','white','FaceColor','none','LineWidth',0.1);
    removeFrame = onCleanup(@() delete(frame));
    exportgraphics(figures(j),fullfile(outputDir,names(j)+".png"), ...
        'Resolution',360,'BackgroundColor','white');
    exportgraphics(figures(j),book,'ContentType','vector','Append',j>1,'BackgroundColor','white');
    clear removeFrame
end
end

function fig = firstFigure(h,s)
[fig,tiles] = sheet('Three empty scans and the first report');
a = panel(tiles,'(a) Is anyone on the road?','Scan','Probability of at least one rider',s);
b = panel(tiles,'(b) How many after the report?','Number of riders','Posterior probability',s);
curve(a,0:4,h.occupied(1:5),'-o',s.blue,'Road occupied');
text(a,3,0.095,'Three empty scans','HorizontalAlignment','center','FontName','Times New Roman');
text(a,3.96,0.805,'First report','HorizontalAlignment','right','FontName','Times New Roman');
bar(b,0:4,h.firstCount.pmf,0.63,'FaceColor',s.blue,'EdgeColor','none');
set(a,'XLim',[-0.20,4.20],'XTick',0:4);
set(b,'XLim',[-0.55,4.55],'XTick',0:4,'XGrid','off');
set([a,b],'YLim',[0,1],'YTick',0:0.25:1);
end

function fig = spatialFigure(v,s)
[fig,tiles] = sheet('One report can have three sources');
a = panel(tiles,'(a) Source of a single report','Report bin','Source probability',s);
b = panel(tiles,'(b) First detection','Report bin','Probability of a first detection',s);
bars = bar(a,1:2,v.source.',0.82,'grouped','EdgeColor','none');
colors = [s.blue;s.rust;s.gray];
names = ["Old track","First detection","Clutter"];
for j = 1:numel(bars)
    set(bars(j),'FaceColor',colors(j,:),'DisplayName',names(j));
end
% Direct labels keep the conditioning explicit without a second legend.
plot(b,1:2,v.givenUnused,'^','Color',s.ink,'MarkerFaceColor','white','LineWidth',1.4,'MarkerSize',7);
plot(b,1:2,v.source(2,:),'o','Color',s.rust,'MarkerFaceColor',s.rust,'MarkerSize',5);
for j = 1:2
    plot(b,[j,j],[v.source(2,j),v.givenUnused(j)],':','Color',s.gray);
end
text(b,1.10,v.givenUnused(1)+0.055,'Given no old match','FontName','Times New Roman','FontSize',9);
text(b,1.10,v.source(2,1),'All associations','FontName','Times New Roman','FontSize',9);
set([a,b],'XTick',1:2,'XTickLabel',{'Left','Right'},'XLim',[0.48,2.52], ...
    'YLim',[0,1.03],'YTick',0:0.25:1,'XGrid','off');
key(a);
end

function fig = countFigure(t,s)
[fig,tiles] = sheet('Exact count check over eight scans');
a = panel(tiles,'(a) Expected number of riders','Scan','Posterior mean count',s);
b = panel(tiles,'(b) Association histories','Scan','Global hypotheses',s);
curve(a,t.scan,t.estimate,'-',s.blue,'PMBM');
plot(a,t.scan,t.reference,'o','MarkerSize',5,'MarkerFaceColor','white', ...
    'Color',s.rust,'LineWidth',1.15,'DisplayName','Independent count recursion');
bar(b,t.scan,t.hypotheses,0.64,'FaceColor',s.blue,'EdgeColor','none');
for k = 1:height(t)
    text(b,t.scan(k),t.hypotheses(k)+1.2,num2str(t.hypotheses(k)), ...
        'HorizontalAlignment','center','FontName','Times New Roman','FontSize',9);
end
set([a,b],'XLim',[0.4,height(t)+0.6],'XTick',t.scan);
set(a,'YLim',[0,2.1],'YTick',0:0.5:2);
set(b,'YLim',[0,42],'XGrid','off');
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
