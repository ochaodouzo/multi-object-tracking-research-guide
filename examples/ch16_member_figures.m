function figures = ch16_member_figures(lab, outputDir)
%CH16_MEMBER_FIGURES Plot one report, detection sensitivity and repeated rides.
%   Input LAB is returned by ch16_member. A directory argument writes three
%   PNGs and a three-page vector PDF. All plots use base MATLAB.

arguments
    lab (1,1) struct
    outputDir (1,1) string = ""
end
style.colors = [0.12,0.19,0.25; 0.66,0.25,0.12; 0.09,0.37,0.62];
style.markers = {'-','--s','-.o'};
style.names = ["Exact Bayes","MeMBer","CBMeMBer"];
figures = [handFigure(lab.hand,style), sweepFigure(lab.sweep,style), rideFigure(lab.rides,style)];
if strlength(outputDir) == 0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch16-one-report","ch16-detection-sweep","ch16-repeated-scans"];
book = fullfile(outputDir,"ch16-member.pdf");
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

function fig = handFigure(h,s)
[fig,tiles] = sheet('One possible rider and one left report');
a = panel(tiles,'(a) Count distribution','Number of riders','Probability');
b = panel(tiles,'(b) Where the mass goes','Road cell','Expected riders');
count = [h.exactPmf,h.original.pmf,h.balanced.pmf];
mass = [h.exactMass,h.original.mass,h.balanced.mass];
bars = bar(a,0:2,count,0.86,'grouped','EdgeColor','none');
other = bar(b,1:2,mass,0.77,'grouped','EdgeColor','none');
for j = 1:3
    set([bars(j),other(j)],'FaceColor',s.colors(j,:),'DisplayName',s.names(j));
end
set(a,'XTick',0:2,'XGrid','off','XLim',[-0.55,2.55],'YLim',[0,0.80]);
set(b,'XTick',1:2,'XTickLabel',{'Left','Right'},'XGrid','off','XLim',[0.4,2.6],'YLim',[0,0.68]);
key(a);
end

function fig = sweepFigure(v,s)
[fig,tiles] = sheet('Changing the probability of detecting one rider');
a = panel(tiles,'(a) Error in the posterior mean','Detection probability','Estimated minus exact count');
b = panel(tiles,'(b) Probability of two riders','Detection probability','Probability');
for j = 1:3
    curve(a,v.detection,v.count(:,j)-v.count(:,1),j,s);
    curve(b,v.detection,v.two(:,j),j,s);
end
set([a,b],'XTick',0:0.25:1,'XLim',[-0.02,1.02]);
ylim(a,[-0.025,0.22]);
ylim(b,[-0.025,0.22]);
key(a);
end

function fig = rideFigure(r,s)
[fig,tiles] = sheet('Paired observations on a two-cell route');
a = panel(tiles,'(a) One ride','Scan','Number of riders');
b = panel(tiles,'(b) Error in the count distribution','Scan','Mean total variation distance');
scan = (1:size(r.count,1)).';
stairs(a,scan,r.trueCount(:,1),':','LineWidth',1.7,'Color',[0.46,0.48,0.49],'DisplayName','Truth');
for j = 1:3
    curve(a,scan,r.count(:,1,j),j,s);
    curve(b,scan,r.tvByScan(:,j),j,s);
end
set([a,b],'XTick',[1,3,5,7,10],'XLim',[0.8,10.2]);
ylim(a,[-0.08,max(2.2,max(r.count(:,1,:),[],'all')+0.2)]);
ylim(b,[-0.012,max(r.tvByScan,[],'all')+0.035]);
key(a);
end

function curve(ax,x,y,j,s)
plot(ax,x,y,s.markers{j},'LineWidth',1.5,'MarkerSize',4, ...
    'MarkerIndices',1:2:numel(x),'Color',s.colors(j,:),'MarkerFaceColor','white','DisplayName',s.names(j));
end

function [fig,tiles] = sheet(name)
fig = figure('Name',name,'NumberTitle','off','Color','white','Units','inches','Position',[1,1,7.16,3.17]);
tiles = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
end

function ax = panel(tiles,name,xName,yName)
ax = nexttile(tiles);
hold(ax,'on');
set(ax,'FontName','Times New Roman','FontSize',10,'Box','on','TickDir','out', ...
    'XColor',[0.12,0.19,0.25],'YColor',[0.12,0.19,0.25],'XGrid','on','YGrid','on','GridAlpha',0.12);
title(ax,name);
xlabel(ax,xName);
ylabel(ax,yName);
end

function key(ax)
leg = legend(ax,'show','Orientation','horizontal','Box','off','FontName','Times New Roman','FontSize',9);
leg.Layout.Tile = 'south';
leg.ItemTokenSize = [21,8];
end
