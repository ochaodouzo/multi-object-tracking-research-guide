function figures = ch20_pmb_figures(lab, outputDir)
%CH20_PMB_FIGURES Plot existence, crossing dependence and recursive error.
%   Supplying a directory also creates three PNGs and a three-page vector PDF.

arguments
    lab (1,1) struct
    outputDir (1,1) string = ""
end
s.blue = [0.08,0.34,0.60];
s.rust = [0.67,0.25,0.13];
s.ink = [0.12,0.19,0.25];
figures = [countFigure(lab.hand,s),crossingFigure(lab.crossing,s),historyFigure(lab.study.scans,s)];
if strlength(outputDir)==0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch20-track-counts","ch20-crossing-cells","ch20-recursive-projection"];
book = fullfile(outputDir,"ch20-pmb.pdf");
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

function fig = countFigure(h,s)
[fig,tiles] = sheet('Existence and count after the fifth scan',2);
a = panel(tiles,'(a) Which tracks exist?','Track event','Probability',s);
b = panel(tiles,'(b) How many tracked riders?','Number of tracked riders','Probability',s);
old = 0;
new = 0;
for branch = h.mixture.hypotheses.'
    old = old + branch.weight*branch.mass(1);
    if size(branch.mass,2)==2
        new = new + branch.weight*branch.mass(2);
    end
end
exact = [old,new,h.exactCount.finitePmf(3)];
product = [h.pmb.hypotheses.mass,h.pmbCount.finitePmf(3)];
barsA = bar(a,1:3,[exact;product].',0.75,'grouped','EdgeColor','none');
barsB = bar(b,0:2,[h.exactCount.finitePmf;h.pmbCount.finitePmf].',0.75,'grouped','EdgeColor','none');
set([barsA(1),barsB(1)],'FaceColor',s.blue,'DisplayName','Exact PMBM');
set([barsA(2),barsB(2)],'FaceColor',s.rust,'DisplayName','Track-oriented PMB');
set(a,'XLim',[0.45,3.55],'XTick',1:3,'XTickLabel',{'Old','New','Both'});
set(b,'XLim',[-0.55,2.55],'XTick',0:2);
set([a,b],'YLim',[0,1],'YTick',0:0.25:1,'XGrid','off');
leg = legend(a,'show','Orientation','horizontal','Box','off','FontSize',9);
leg.Layout.Tile = 'south';
end

function fig = crossingFigure(c,s)
[fig,tiles] = sheet('What two certain reports tell us about two riders',3);
jointMap(tiles,c.exactJoint,'(a) Exact PMBM',s);
jointMap(tiles,c.projectedJoint,'(b) PMB product',s);
ax = panel(tiles,'(c) Same-cell probability','Prior P(A is left)','Probability',s);
t = c.sweep;
plot(ax,t.p,t.pmbTogether,'-o','Color',s.rust,'LineWidth',1.5, ...
    'MarkerFaceColor','white','MarkerSize',3.7,'MarkerIndices',1:4:height(t),'DisplayName','PMB');
plot(ax,t.p,t.exactTogether,'--','Color',s.blue,'LineWidth',1.6,'DisplayName','PMBM');
set(ax,'XLim',[0.48,1.02],'XTick',[0.5,0.75,1],'YLim',[-0.03,0.54],'YTick',[0,0.25,0.5]);
pbaspect(ax,[1,1,1]);
crossKey = legend(ax,'show','Box','off','Location','northeast','FontSize',8);
crossKey.ItemTokenSize = [13,8];
end

function jointMap(tiles,joint,heading,s)
ax = panel(tiles,heading,'Cell of rider B','Cell of rider A',s);
for i = 1:2
    for j = 1:2
        value = joint(i,j);
        strength = min(1,2*value);
        fill = (1-strength)*[0.95,0.97,0.98] + strength*s.blue;
        patch(ax,j+[-0.5,0.5,0.5,-0.5],i+[-0.5,-0.5,0.5,0.5],fill, ...
            'EdgeColor','white','LineWidth',1.1);
        ink = s.ink;
        if strength>0.7
            ink = [1,1,1];
        end
        text(ax,j,i,sprintf('%.2f',value),'HorizontalAlignment','center', ...
            'VerticalAlignment','middle','FontName','Times New Roman','FontSize',11,'Color',ink);
    end
end
axis(ax,'equal');
set(ax,'XLim',[0.5,2.5],'YLim',[0.5,2.5],'YDir','reverse','XGrid','off','YGrid','off', ...
    'XTick',[1,2],'YTick',[1,2],'XTickLabel',{'Left','Right'},'YTickLabel',{'Left','Right'});
end

function fig = historyFigure(t,s)
[fig,tiles] = sheet('One-step projection and recursive approximation',2);
a = panel(tiles,'(a) Expected cell counts','Scan','Sum of absolute differences',s);
b = panel(tiles,'(b) Global associations','Scan','Number of hypotheses',s);
plot(a,t.scan,t.recursiveGap,'-o','Color',s.rust,'MarkerFaceColor','white','LineWidth',1.55, ...
    'MarkerSize',4.5,'DisplayName','Recursive PMB vs. PMBM');
plot(a,t.scan,t.localGap,'--s','Color',s.blue,'MarkerFaceColor','white','LineWidth',1.35, ...
    'MarkerSize',4,'DisplayName','Same-prior projection');
plot(b,t.scan,t.exactHistories,'-o','Color',s.blue,'MarkerFaceColor','white','LineWidth',1.55, ...
    'MarkerSize',4.5,'DisplayName','Full PMBM histories');
plot(b,t.scan,t.scanBranches,'--s','Color',s.rust,'MarkerFaceColor','white','LineWidth',1.35, ...
    'MarkerSize',4,'DisplayName','Before PMB projection');
set([a,b],'XLim',[0.8,height(t)+0.2],'XTick',t.scan);
set(a,'YLim',[-0.008,0.19],'YTick',[0,0.05,0.10,0.15]);
set(b,'YScale','log','YLim',[0.75,260],'YTick',[1,3,10,30,100,200],'YMinorGrid','off');
legend(a,'show','Box','off','Location','northwest','FontSize',8);
legend(b,'show','Box','off','Location','northwest','FontSize',8);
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
