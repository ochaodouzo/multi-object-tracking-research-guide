function figures = ch17_glmb_figures(lab, outputDir)
%CH17_GLMB_FIGURES Plot label dependence, delayed evidence and truncation.
%   Pass the output of ch17_glmb. Specify a directory to export all three
%   PNGs and a three-page vector PDF.

arguments
    lab (1,1) struct
    outputDir (1,1) string = ""
end
s.ink = [0.12,0.19,0.25];
s.blue = [0.09,0.37,0.62];
s.rust = [0.66,0.25,0.12];
s.gray = [0.49,0.54,0.58];
figures = [handFigure(lab.hand,s), motionFigure(lab.sweep,s), capFigure(lab.study,s)];
if strlength(outputDir)==0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch17-label-dependence","ch17-delayed-evidence","ch17-history-budget"];
book = fullfile(outputDir,"ch17-glmb.pdf");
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
[fig,tiles] = sheet('Two reports and two labeled riders');
a = panel(tiles,'(a) Label locations at scan 1','Cell of A, cell of B','Probability',s);
b = panel(tiles,'(b) Origin of the first reports','Report assigned to A at scan 1','Probability',s);
pairs = [2,2;2,3;3,2;3,3];
ix = sub2ind(size(h.joint),pairs(:,1),pairs(:,2));
bars = bar(a,1:4,[h.joint(ix),h.independent(ix)],0.88,'grouped','EdgeColor','none');
bars(1).FaceColor = s.blue;
bars(2).FaceColor = s.gray;
bars = bar(b,1:2,h.historyMass,0.72,'grouped','EdgeColor','none');
bars(1).FaceColor = s.blue;
bars(2).FaceColor = s.rust;
set(a,'XTick',1:4,'XTickLabel',{'L,L','L,R','R,L','R,R'},'XLim',[0.5,4.5],'XGrid','off');
set(b,'XTick',1:2,'XTickLabel',{'Left','Right'},'XLim',[0.35,2.65],'XGrid','off');
set([a,b],'YLim',[0,0.82],'YTick',0:0.2:0.8);
panelKey(a,["Joint posterior","Product of marginals"]);
panelKey(b,["After scan 1","After scan 2"]);
end

function fig = motionFigure(v,s)
[fig,tiles] = sheet('When can later reports distinguish earlier assignments?');
a = panel(tiles,'(a) Evidence from two left reports','Motion difference parameter','Scan likelihood',s);
b = panel(tiles,'(b) Earlier assignment revisited','Motion difference parameter','P(A took right at scan 1)',s);
curve(a,v.strength,v.likelihood(:,1),'-o',s.blue,'A started left');
curve(a,v.strength,v.likelihood(:,2),'--s',s.rust,'A started right');
curve(b,v.strength,v.probability(:,1),'-o',s.blue,'All histories');
curve(b,v.strength,v.probability(:,2),'--s',s.rust,'Top 1');
yline(b,4/13,':','LineWidth',1.4,'Color',s.gray,'DisplayName','After scan 1');
set([a,b],'XTick',0:0.25:1,'XLim',[-0.025,1.025],'YLim',[-0.035,0.82],'YTick',0:0.2:0.8);
panelKey(a,["A started left","A started right"]);
panelKey(b,["All histories","Top 1","After scan 1"]);
end

function fig = capFigure(v,s)
[fig,tiles] = sheet('A finite budget for association histories');
a = panel(tiles,'(a) Error in labeled state probabilities','Scan','Mean joint TV distance',s);
b = panel(tiles,'(b) Size of the retained mixture','Scan','Mean number of histories',s);
colors = [s.ink;s.blue;s.rust];
styles = {'-^','-.o','--s'};
names = v.summary.method;
scan = (1:size(v.keptByScan,1)).';
for j = 1:numel(names)
    curve(a,scan,v.jointTVByScan(:,j),styles{j},colors(j,:),names(j));
    curve(b,scan,v.keptByScan(:,j),styles{j},colors(j,:),names(j));
end
set([a,b],'XTick',scan,'XLim',[0.85,scan(end)+0.15]);
ylim(a,[-0.025,max(0.1,max(v.jointTVByScan,[],'all')+0.045)]);
upper = max(12,max(v.keptByScan,[],'all')*1.35);
ticks = 10.^(0:floor(log10(upper)));
set(b,'YScale','log','YLim',[0.8,upper],'YTick',ticks,'YTickLabel',string(ticks),'YMinorGrid','off');
leg = legend(a,'show','Orientation','horizontal','Box','off','FontSize',9);
leg.Layout.Tile = 'south';
end

function curve(ax,x,y,spec,color,name)
spacing = max(1,round(numel(x)/7));
plot(ax,x,y,spec,'LineWidth',1.45,'Color',color,'MarkerSize',4, ...
    'MarkerFaceColor','white','MarkerIndices',1:spacing:numel(x),'DisplayName',name);
end

function [fig,tiles] = sheet(name)
fig = figure('Name',name,'NumberTitle','off','Color','white','Units','inches','Position',[1,1,7.16,3.22]);
tiles = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
end

function ax = panel(tiles,name,xName,yName,s)
ax = nexttile(tiles);
hold(ax,'on');
set(ax,'FontName','Times New Roman','FontSize',10,'Box','on','TickDir','out', ...
    'XColor',s.ink,'YColor',s.ink,'XGrid','on','YGrid','on','GridAlpha',0.12);
title(ax,name);
xlabel(ax,xName);
ylabel(ax,yName);
end

function panelKey(ax,names)
leg = legend(ax,names,'Location','southoutside','Orientation','horizontal','Box','off', ...
    'FontName','Times New Roman','FontSize',8.5);
leg.ItemTokenSize = [16,7];
end
