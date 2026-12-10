function figures = ch15_cphd_figures(lab, outputDir)
%CH15_CPHD_FIGURES Plot the count update, spatial dependence and paired trials.
%   Pass the output of ch15_cphd. A directory argument also writes three
%   PNGs and a vector PDF containing all three pages.

arguments
    lab (1,1) struct
    outputDir (1,1) string = ""
end
s.blue = [0.08,0.35,0.61];
s.rust = [0.65,0.24,0.12];
s.violet = [0.42,0.31,0.56];
s.gray = [0.55,0.61,0.65];
s.ink = [0.12,0.19,0.25];
figures = [handFigure(lab.hand,s), coverageFigure(lab.coverage,s), ridesFigure(lab.rides,s)];
if strlength(outputDir) == 0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch15-count-and-intensity","ch15-spatial-dependence","ch15-paired-entries"];
book = fullfile(outputDir,"ch15-cphd.pdf");
for j = 1:numel(figures)
    frame = annotation(figures(j),'rectangle',[0.002,0.005,0.996,0.990],...
        'Color','white','FaceColor','none','LineWidth',0.1);
    removeFrame = onCleanup(@() delete(frame));
    exportgraphics(figures(j),fullfile(outputDir,names(j)+".png"),...
        'Resolution',360,'BackgroundColor','white');
    exportgraphics(figures(j),book,'ContentType','vector','Append',j>1,'BackgroundColor','white');
    clear removeFrame
end
end

function fig = handFigure(h,s)
[fig,tiles] = sheet('One left report changes two population summaries',3.05);
a = panel(tiles,'(a) Count distribution','Number of riders','Probability',s);
b = panel(tiles,'(b) Updated cell mass','State cell','Expected riders',s);
bars = bar(a,0:2,[h.info.predicted.pmf,h.post.pmf],0.83,'grouped','EdgeColor','none');
styleBars(bars,[s.gray;s.blue],["Prediction","After report"]);
bars = bar(b,1:2,[h.info.missedMass,sum(h.info.fromReports,2)],0.55,'stacked','EdgeColor','none');
styleBars(bars,[s.gray;s.blue],["Missed riders","From report"]);
set(a,'XTick',0:2,'XGrid','off');
set(b,'XTick',1:2,'XTickLabel',{'Left','Right'},'XGrid','off');
xlim(a,[-0.58,2.58]);
xlim(b,[0.45,2.55]);
ylim(a,[0,0.80]);
ylim(b,[0,0.90]);
text(b,1,h.post.mass(1)+0.035,'14/21','FontName','Times New Roman','HorizontalAlignment','center');
text(b,2,h.post.mass(2)+0.035,'8/21','FontName','Times New Roman','HorizontalAlignment','center');
key(a,'northwest');
key(b,'northeast');
end

function fig = coverageFigure(v,s)
[fig,tiles] = sheet('An empty scan under two spatial models',3.15);
a = panel(tiles,'(a) Before observing the route','Riders in the left cell','Probability',s);
b = panel(tiles,'(b) After an empty scan','Detection probability in left cell','Expected riders in right cell',s);
bars = bar(a,0:2,v.leftCountLaw.',0.82,'grouped','EdgeColor','none');
styleBars(bars,[s.blue;s.rust],["Independent positions","One rider per cell"]);
curve(b,v.detection,v.iid(:,2),'-o',s.blue,'Independent positions');
curve(b,v.detection,v.separated(:,2),'--s',s.rust,'One rider per cell');
set(a,'XTick',0:2,'XGrid','off');
xlim(a,[-0.6,2.6]);
ylim(a,[0,1.07]);
xlim(b,[0,1]);
ylim(b,[0.85,2]);
leg = key(b,'southoutside');
leg.Layout.Tile = 'south';
end

function fig = ridesFigure(r,s)
[fig,tiles] = sheet('Population estimates at two entry times',3.16);
a = panel(tiles,'(a) First simulated ride','Scan','Number of riders',s);
b = panel(tiles,'(b) All paired trials','Scan','Count RMSE (riders)',s);
scan = (1:size(r.count,1)).';
for k = r.entry
    for ax = [a,b]
        xline(ax,k,':','Color',s.gray,'LineWidth',1,'HandleVisibility','off');
    end
end
stairs(a,scan,r.trueCount(:,1),'-','Color',s.ink,'LineWidth',1.8,'DisplayName','Truth');
colors = [s.blue;s.violet;s.rust];
styles = {'-o','-.^','--s'};
labels = ["CPHD, paired","CPHD, independent","PHD"];
for j = 1:3
    curve(a,scan,r.count(:,1,j),styles{j},colors(j,:),labels(j));
    curve(b,scan,r.rmseByScan(:,j),styles{j},colors(j,:),labels(j));
end
set([a,b],'XTick',[1,5,9,13,16]);
xlim(a,[0.7,16.3]);
xlim(b,[0.7,16.3]);
ylim(a,[0,max(2.2,0.3+max([r.trueCount(:,1);reshape(r.count(:,1,:),[],1)]))]);
ylim(b,[0,max(0.85,0.1+max(r.rmseByScan,[],'all'))]);
leg = key(a,'southoutside');
leg.Layout.Tile = 'south';
end

function styleBars(bars,colors,names)
for j = 1:numel(bars)
    bars(j).FaceColor = colors(j,:);
    bars(j).DisplayName = names(j);
end
end

function curve(ax,x,y,style,color,name)
plot(ax,x,y,style,'Color',color,'LineWidth',1.4,'MarkerSize',4,...
    'MarkerIndices',1:3:numel(x),'MarkerFaceColor','white','DisplayName',name);
end

function [fig,tiles] = sheet(name,height)
fig = figure('Name',name,'NumberTitle','off','Color','white','Units','inches',...
    'Position',[1,1,7.16,height]);
tiles = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
end

function ax = panel(tiles,heading,horizontal,vertical,s)
ax = nexttile(tiles);
hold(ax,'on');
set(ax,'FontName','Times New Roman','FontSize',10,'Box','on','TickDir','out',...
    'XColor',s.ink,'YColor',s.ink,'XGrid','on','YGrid','on','GridAlpha',0.12);
title(ax,heading,'Color',s.ink);
xlabel(ax,horizontal);
ylabel(ax,vertical);
end

function leg = key(ax,location)
leg = legend(ax,'show','Location',location,'Orientation','horizontal','Box','off',...
    'FontName','Times New Roman','FontSize',9);
leg.ItemTokenSize = [18,8];
end
