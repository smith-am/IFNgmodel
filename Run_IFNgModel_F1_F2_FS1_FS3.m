%% ------------------------------------------------------------------------ 
% The IFN-gamma Paradox: Mechanistic Modeling Uncouples Cytokine Abundance
%  from Influenza Pathogenesis
%  Authors: Jeynes-Smith  et al. 
%  
%  Figures 1, 2, S1, S2, S3
%
%  Code Copyright (2026): Cailan Jeynes-Smith and Amber M. Smith
%  Last updated: 6 December 2026
% -------------------------------------------------------------------------

clear all;
close all;
warning off;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% define plot configurations
xSize = 21; X=xSize; ySize = 17;xLeft = (xSize-xSize)/2; Y=ySize; yTop = (ySize-ySize)/2;

% font, markers, lines, colors
FS_label = 16; FS_axis = 16;FS_label_In = 16;
MS=10; DL=1.5;
DispXLab=1;DispYLab=1;
Ngcol=[233,102,0]./255;
Hgcol=[42,127,60]./255;
Egcol=[13,116,221]./255;
Fgcol=[0,0,0]./255;
Dpcol=[167,004,189]./255;
Sicol=[079,096,156]./255;
BaseCol = [0,0,0];

%data plots
[DataSetsPlot,~,tmax,tscat,~,~] = LoadData();


% load extracted transcripts
Transcript_IFNg=readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","MouseTranscriptomics","Range",'B3:H4');
Transcript_IFNgR=readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","MouseTranscriptomics","Range",'B7:H8');
Transcript_CD4=readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","MouseTranscriptomics","Range",'B11:H12');
Transcript_CD8a=readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","MouseTranscriptomics","Range",'B15:H15');
Transcript_CD8b1=readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","MouseTranscriptomics","Range",'B18:H20');
Transcript_KLRA=readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","MouseTranscriptomics","Range",'B23:H41');
Transcript_KLR=readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","MouseTranscriptomics","Range",'B44:H48');
Transcript_NK=readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","MouseTranscriptomics","Range",'B51:H52');


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 1A-C: Model Fit with data

load IFNgModel_MurineEnsembleSimulations.mat
tspanE = tspan;
[DataSetsPlot,~,tmax,tscat,~,~] = LoadData();
IFNg_params = readmatrix("IFNgModelParameters.xlsx","Sheet","BALBc Control Fit",'Range','B2:AL2');
tspan = 0:0.01:tmax;
PlotSim = WTPlot(IFNg_params,tspan,tmax,1e7);

xSize = 28; X=xSize; ySize = 18;xLeft = (xSize-xSize)/2; Y=ySize; yTop = (ySize-ySize)/2;
figure;set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
hold on;

subplot(3,4,1);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 1A virus
fill([tspanE, flip(tspanE)], [PlotMax(1,:), flip(PlotMin(1,:))], BaseCol,'FaceAlpha',0.17),hold on
errorbar(tscat,mean(DataSetsPlot{1},1,"omitmissing"),...
    std(DataSetsPlot{1},1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol),hold on
plot(tspan,PlotSim(1,:),'LineWidth',DL*1.5,'Color',BaseCol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[-0.5,8.2],'YTick',0:2:8,'XTickLabelRotation',0);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('Log_{10} Virus (TCID_{50})','FontSize',FS_label)
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman');

subplot(3,4,2);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 1A IFNg
fill([tspanE, flip(tspanE)], [PlotMax(3,:), flip(PlotMin(3,:))], Fgcol,'FaceAlpha',0.17),hold on
errorbar(tscat,mean(DataSetsPlot{3},1,"omitmissing"),...
    std(DataSetsPlot{3},1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Fgcol),hold on
plot(tspan,PlotSim(3,:),'LineWidth',DL*1.5,'Color',Fgcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[-0.2,5.2],'YTick',0:5,'XTickLabelRotation',0);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('Log_{10} IFN-\gamma (pg)','FontSize',FS_label)
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')

subplot(3,4,5);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 1A IFNg+ NK
fill([tspanE, flip(tspanE)], [PlotMax(6,:), flip(PlotMin(6,:))], Ngcol,'FaceAlpha',0.17),hold on
errorbar(tscat(3:6),mean(DataSetsPlot{6}(:,3:6),1,"omitmissing"),...
    std(DataSetsPlot{6}(:,3:6),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Ngcol),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{6}(:,1),1,"omitmissing"),'--','LineWidth',DL,'Color',Ngcol)
errorbar(tscat([1,2,7:end]),mean(DataSetsPlot{6}(:,[1,2,7:end]),1,"omitmissing"),...
    std(DataSetsPlot{6}(:,[1,2,7:end]),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w')
plot(tspan,PlotSim(4,:),'LineWidth',DL*1.5,'Color',Ngcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[3.4,5.6],'YTick',3:0.5:6,'XTickLabelRotation',0);
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('Log_{10} IFN-\gamma^+ NK Cells','FontSize',FS_label)
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')

subplot(3,4,6);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 1A IFNg+ CD4
fill([tspanE, flip(tspanE)], [PlotMax(5,:), flip(PlotMin(5,:))], Hgcol,'FaceAlpha',0.17),hold on
errorbar(tscat(6:end),mean(DataSetsPlot{5}(:,6:end),1,"omitmissing"),...
    std(DataSetsPlot{5}(:,6:end),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Hgcol),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{5}(:,1),1,"omitmissing"),'--','LineWidth',DL,'Color',Hgcol)
errorbar(tscat(1:5),mean(DataSetsPlot{5}(:,1:5),1,"omitmissing"),...
    std(DataSetsPlot{5}(:,1:5),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w')
plot(tspan,PlotSim(5,:),'LineWidth',DL*1.5,'Color',Hgcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[2.8,7.2],'YTick',2:7,'XTickLabelRotation',0);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('Log_{10} IFN-\gamma^+ T Cells','FontSize',FS_label)
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')

subplot(3,4,7);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig1A IFNg+ CD8
fill([tspanE, flip(tspanE)], [PlotMax(4,:), flip(PlotMin(4,:))], Egcol,'FaceAlpha',0.17),hold on
errorbar(tscat(6:end),mean(DataSetsPlot{4}(:,6:end),1,"omitmissing"),...
    std(DataSetsPlot{4}(:,6:end),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Egcol),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{4}(:,1),1,"omitmissing"),'--','LineWidth',DL,'Color',Egcol)
errorbar(tscat(1:5),mean(DataSetsPlot{4}(:,1:5),1,"omitmissing"),...
    std(DataSetsPlot{4}(:,1:5),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w')
plot(tspan,PlotSim(6,:),'LineWidth',DL*1.5,'Color',Egcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[2.8,7.2],'YTick',2:7,'XTickLabelRotation',0);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('Log_{10} IFN-\gamma^+ T Cells','FontSize',FS_label)
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')

subplot(3,4,8);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 1A Memory CD8
fill([tspanE, flip(tspanE)], [PlotMax(2,:), flip(PlotMin(2,:))], BaseCol,'FaceAlpha',0.17),hold on
errorbar(tscat(4:end),mean(DataSetsPlot{2}(:,4:end),1,"omitmissing"),...
    std(DataSetsPlot{2}(:,4:end),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol),hold on
plot(tspan,PlotSim(2,:),'LineWidth',DL*1.5,'Color',BaseCol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[1.9,5.1],'YTick',2:5,'XTickLabelRotation',0);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('Log_{10} CD8^+ T Cells','FontSize',FS_label)
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')

subplot(3,4,9);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 1B NK iMFI
fill([tspanE, flip(tspanE)], [PlotMax(7,:), flip(PlotMin(7,:))], Ngcol,'FaceAlpha',0.17),hold on
errorbar(tscat,mean(DataSetsPlot{7,2},1,"omitmissing"),...
    std(DataSetsPlot{7,2},1,"omitmissing"),'k^','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Ngcol),hold on
plot(tspan,PlotSim(7,:),'LineWidth',DL*1.5,'Color',Ngcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[-0.4,5.3],'YTick',0:5,'XTickLabelRotation',0);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('Log_{10} NK Cell iMdFI','FontSize',FS_label)
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')

subplot(3,4,10);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 1B CD4 iMFI
fill([tspanE, flip(tspanE)], [PlotMax(8,:), flip(PlotMin(8,:))], Hgcol,'FaceAlpha',0.17),hold on
errorbar(tscat,mean(DataSetsPlot{8,2},1,"omitmissing"),...
    std(DataSetsPlot{8,2},1,"omitmissing"),'k^','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Hgcol),hold on
plot(tspan,PlotSim(8,:),'LineWidth',DL*1.5,'Color',Hgcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[-0.4,5.3],'YTick',0:5,'XTickLabelRotation',0);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('Log_{10} T Cell iMdFI','FontSize',FS_label)
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')

subplot(3,4,11);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 1B CD8 iMFI
fill([tspanE, flip(tspanE)], [PlotMax(9,:), flip(PlotMin(9,:))], Egcol,'FaceAlpha',0.17),hold on
errorbar(tscat,mean(DataSetsPlot{9,2},1,"omitmissing"),...
    std(DataSetsPlot{9,2},1,"omitmissing"),'k^','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Egcol),hold on
plot(tspan,PlotSim(9,:),'LineWidth',DL*1.5,'Color',Egcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[-0.4,5.3],'YTick',0:5,'XTickLabelRotation',0);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('Log_{10} T Cell iMdFI','FontSize',FS_label)
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')

subplot(3,4,12);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 1C IFNg Production
errorbar(tscat,mean(DataSetsPlot{3},1,"omitmissing"),...
    std(DataSetsPlot{3},1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Fgcol),hold on
plot(tspan,PlotSim(12,:),':','LineWidth',DL*2,'Color',Ngcol.*0.9)
plot(tspan,PlotSim(13,:),':','LineWidth',DL*2,'Color',Hgcol.*0.9)
plot(tspan,PlotSim(14,:),':','LineWidth',DL*2,'Color',Egcol.*0.9)
plot(tspan,PlotSim(3,:),'LineWidth',DL*1.5,'Color',Fgcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[-0.3,6.3],'YTick',0:6,'XTickLabelRotation',0);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('Log_{10} IFN-\gamma (pg)','FontSize',FS_label)
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ax=gca;disp(ax.Position)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 1D Murine Transcriptomics

load MurineTranscriptSimulationComparisons.mat

xSize = 28; X=xSize; ySize = 6;xLeft = (xSize-xSize)/2; Y=ySize; yTop = (ySize-ySize)/2;

figure;set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);hold on;
subplot(1,3,1);hold on;set(gca,'Fontsize',FS_label);hold on;
% Figure 1D
yyaxis left, hold on
errorbar(tscat(6:end),mean(DataSetsPlot{4}(:,6:end),1,"omitmissing"),...
    std(DataSetsPlot{4}(:,6:end),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[13,116,221]./255),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{4}(:,1),1,"omitmissing"),'--','LineWidth',DL,'Color',[.3,.3,.3])
errorbar(tscat(1:5),mean(DataSetsPlot{4}(:,1:5),1,"omitmissing"),...
    std(DataSetsPlot{4}(:,1:5),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w')
plot(tspan,log10(max(1,Eg8best)),'k-','LineWidth',DL*1.5,'Color',[13,116,221]./255)
set(gca,'YLim',[2.8,7.2],'YTick',2:7),set(gca,'XTick',0:2:14,'XLim',[-0.5 12.7],'XTickLabelRotation',0)
ylabel('Log_{10} IFN-\gamma^+ T cells','FontSize',FS_label)
yyaxis right, hold on
plot([1:3,5,8,10,14],mean(Transcript_CD8a,1),'k-+','LineWidth',DL*1.5,'MarkerSize',MS,'Color',[0.15  0.50  0.47],'MarkerEdgeColor',[0.15  0.50  0.47].*0.5)
ylim([0.1, 7.4]),
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ylabel('Log_{2} Change Cd8a','FontSize',FS_label)
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ax=gca;ax.YAxis(1).Color=[0,0,0];ax.YAxis(2).Color=[0.15  0.50  0.47].*0.7;
ax.YAxis(2).Label.Rotation=270;
ax.YAxis(2).Label.VerticalAlignment='bottom';

subplot(1,3,2);hold on;set(gca,'Fontsize',FS_label);hold on;

set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
yyaxis left, hold on
errorbar(tscat,mean(DataSetsPlot{3},1,"omitmissing"),...
    std(DataSetsPlot{3},1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[0,0,0]),hold on
plot(tspan,log10(max(1,Fgbest)),'k-','LineWidth',DL*1.5)
plot(tspan,log10(max(1,Nprod+Hprod+Eprod)),'k:','LineWidth',DL*1.5)
set(gca,'YTick',0:1:7,'YLim',[-0.2 7.2]),set(gca,'XTick',0:2:14,'XLim',[-0.5 12.7])
ylabel('Log_{10} IFN-\gamma Production (pg)','FontSize',FS_label)
yyaxis right, hold on
plot([1:3,5,8,10,14],mean(Transcript_IFNg),'k-+','LineWidth',DL*1.5,'MarkerSize',MS,'Color',[0.15  0.50  0.47],'MarkerEdgeColor',[0.15  0.50  0.47].*0.5)
ylim([-3.77,7.46])
xlabel('Time (d)','FontSize',FS_label)
ylabel('Log_{2} Change Ifng','FontSize',FS_label),fontname('Times New Roman')
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ax=gca;ax.YAxis(1).Color=[0,0,0];ax.YAxis(2).Color=[0.15  0.50  0.47];
ax.YAxis(2).Label.Rotation=270;
ax.YAxis(2).Label.VerticalAlignment='bottom';

subplot(1,3,3);hold on;set(gca,'Fontsize',FS_label);hold on;
set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
yyaxis left, hold on
plot(tspan,log10(max(1,UpN_Both+UpH_Both+UpE_Both)),'k:','LineWidth',DL*1.5),hold on
set(gca,'YTick',0:1:6,'YLim',[-0.2 6.2]),
set(gca,'XTick',0:2:14,'XLim',[-0.5 12.7])
ylabel('Log_{10} IFN-\gamma Uptake (pg)','FontSize',FS_label)
yyaxis right, hold on
plot([1:3,5,8,10,14],mean(Transcript_IFNgR),'k-+','LineWidth',DL*1.5,'MarkerSize',MS,'Color',[0.15  0.50  0.47],'MarkerEdgeColor',[0.15  0.50  0.47].*0.5)
ylim([-1.01,1.1])
xlabel('Time (d)','FontSize',FS_label)
ylabel('Log_{2} Change Ifngr2','FontSize',FS_label),fontname('Times New Roman')
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ax=gca;ax.YAxis(1).Color=[0,0,0];ax.YAxis(2).Color=[0.15  0.50  0.47];
ax.YAxis(2).Label.Rotation=270;
ax.YAxis(2).Label.VerticalAlignment='bottom';


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Figure 2A: Model CD8+ T cell Depletion

[DataSetsPlot,~,tmax,tscat,DataSets_depl,tscat_depl,WL_data,tscat_WL] = LoadData();
IFNg_params = readmatrix("IFNgModelParameters.xlsx","Sheet","BALBc Control Fit",'Range','B2:AL2');
tspan = 0:0.01:tmax;
PlotSim = WTPlot(IFNg_params,tspan,tmax,1e7);
BestFit = readmatrix("IFNgModelParameters.xlsx","Sheet","BALBc DEPL Fit",'Range','B2:AM3');
PlotDeplSim = DeplPlot(BestFit(2,:),nanmean(DataSets_depl{2}(:,1)),tspan,nanmean(DataSetsPlot{18}(:,1)),nanmean(DataSetsPlot{2}(:,1)));

xSize = 21; X=xSize; ySize = 18;xLeft = (xSize-xSize)/2; Y=ySize; yTop = (ySize-ySize)/2;
figure;set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
hold on;

subplot(3,3,1);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig2A virus
errorbar(tscat,mean(DataSetsPlot{1},1,"omitmissing"),...
    std(DataSetsPlot{1},1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol),hold on
plot(tspan,PlotSim(1,:),'LineWidth',DL*1.5,'Color',BaseCol.*0.9)
errorbar(tscat_depl,mean(DataSets_depl{1},1,"omitmissing"),...
    std(DataSets_depl{1},1,"omitmissing"),'ko','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Dpcol,'Color',[0.3,0.3,0.3])
plot(tspan,PlotDeplSim(1,:),'LineWidth',DL*1.5,'Color',Dpcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'XTickLabelRotation',0,'YLim',[-0.5,8.4],'YTick',0:2:8);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ylabel('Log_{10} Virus (TCID_{50})','FontSize',FS_label)

subplot(3,3,2);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig2A IFNg
errorbar(tscat,mean(DataSetsPlot{3},1,"omitmissing"),...
    std(DataSetsPlot{3},1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol),hold on
plot(tspan,PlotSim(3,:),'LineWidth',DL*1.5,'Color',BaseCol.*0.9)
plot(tspan,PlotSim(11,:),':','LineWidth',DL*1.5,'Color',BaseCol.*0.9)
errorbar(tscat_depl(2:end),mean(DataSets_depl{3},1,"omitmissing"),...
    std(DataSets_depl{3},1,"omitmissing"),'ko','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Dpcol,'Color',[0.3,0.3,0.3])
plot(tspan,PlotDeplSim(3,:),'LineWidth',DL*1.5,'Color',Dpcol.*0.9)
plot(tspan,PlotDeplSim(11,:),':','LineWidth',DL*1.5,'Color',Dpcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'XTickLabelRotation',0,'YLim',[-0.2,6.2],'YTick',0:6);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ylabel('Log_{10} IFN-\gamma (pg)','FontSize',FS_label)

subplot(3,3,3);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig2A IFNg+ NK
errorbar(tscat(3:6),mean(DataSetsPlot{6}(:,3:6),1,"omitmissing"),...
    std(DataSetsPlot{6}(:,3:6),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{6}(:,1),1,"omitmissing"),'k--','LineWidth',DL)
errorbar(tscat([1,2,7:end]),mean(DataSetsPlot{6}(:,[1,2,7:end]),1,"omitmissing"),...
    std(DataSetsPlot{6}(:,[1,2,7:end]),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w')
plot(tspan,PlotSim(4,:),'LineWidth',DL*1.5,'Color',BaseCol.*0.9)
plot(tspan,PlotDeplSim(4,:),'LineWidth',DL*1.5,'Color',Dpcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'XTickLabelRotation',0,'YLim',[3.4,5.6],'YTick',3:0.5:6);
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ylabel('Log_{10} IFN-\gamma^+ NK cells','FontSize',FS_label)

subplot(3,3,4);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig2A IFNg+ CD4
errorbar(tscat(6:end),mean(DataSetsPlot{5}(:,6:end),1,"omitmissing"),...
    std(DataSetsPlot{5}(:,6:end),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{5}(:,1),1,"omitmissing"),'k--','LineWidth',DL)
errorbar(tscat(1:5),mean(DataSetsPlot{5}(:,1:5),1,"omitmissing"),...
    std(DataSetsPlot{5}(:,1:5),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w')
errorbar(tscat_depl(4:6),mean(DataSets_depl{11}(:,4:6),1,"omitmissing"),...
    std(DataSets_depl{11}(:,4:6),1,"omitmissing"),'ko','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor','none','Color',Dpcol)
plot(tspan,PlotSim(5,:),'LineWidth',DL*1.5,'Color',BaseCol.*0.9)
plot(tspan,PlotDeplSim(5,:),'LineWidth',DL*1.5,'Color',Dpcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'XTickLabelRotation',0,'YLim',[2.8,7.2],'YTick',2:7);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ylabel('Log_{10} IFN-\gamma^+ T cells','FontSize',FS_label)

subplot(3,3,5);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig2A IFNg+ CD8
errorbar(tscat(6:end),mean(DataSetsPlot{4}(:,6:end),1,"omitmissing"),...
    std(DataSetsPlot{4}(:,6:end),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{4}(:,1),1,"omitmissing"),'k--','LineWidth',DL)
errorbar(tscat(1:5),mean(DataSetsPlot{4}(:,1:5),1,"omitmissing"),...
    std(DataSetsPlot{4}(:,1:5),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w')
errorbar(tscat_depl,mean(DataSets_depl{10},1,"omitmissing"),...
    std(DataSets_depl{10},1,"omitmissing"),'ko','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor','none','Color',Dpcol)
plot(tspan,PlotSim(6,:),'LineWidth',DL*1.5,'Color',BaseCol.*0.9)
plot(tspan,PlotDeplSim(6,:),'LineWidth',DL*1.5,'Color',Dpcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'XTickLabelRotation',0,'YLim',[2.8,7.2],'YTick',2:7);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ylabel('Log_{10} IFN-\gamma^+ T cells','FontSize',FS_label)

subplot(3,3,6);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig2A memory CD8
errorbar(tscat(4:end),mean(DataSetsPlot{2}(:,4:end),1,"omitmissing"),...
    std(DataSetsPlot{2}(:,4:end),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol),hold on
plot(tspan,PlotSim(2,:),'LineWidth',DL*1.5,'Color',BaseCol.*0.9)
errorbar(tscat_depl(5:6),mean(DataSets_depl{9}(:,5:6),1,"omitmissing"),...
    std(DataSets_depl{9}(:,5:6),1,"omitmissing"),'ko','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor','none','Color',Dpcol)
plot(tspan,PlotDeplSim(2,:),'LineWidth',DL*1.5,'Color',Dpcol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'XTickLabelRotation',0,'YLim',[0.7,5.3],'YTick',1:5);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ylabel('Log_{10} Memory T cells','FontSize',FS_label)
hold off;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 2B-C: C57BL/6 and INFAR Model Fit with data

[~,~,tmax,~,~,~,~,~] = LoadData();
IFNg_params = readmatrix("IFNgModelParameters.xlsx","Sheet","BALBc Control Fit",'Range','B2:AL2');
IFNg_params(29) = 2e-5; % decreased uptake
tspan = 0:0.01:tmax;
load IFNAR_ScalingFactors.mat % plot scaling factors

% C57BL/6 and INFAR data
V_Sil1 = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',5, 'B2:F4');
Fg_Sil1 = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',5, 'B7:F9');
Eg4_Sil1 = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',5, 'B12:F12');
Eg8_Sil1 = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',5, 'B15:F15');
WL_Sil1 = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',5, 'B18:K22')';

PlotSim2 = WTPlot(IFNg_params,tspan,tmax,0.7e7);
Sil1_params = IFNg_params;
T0_Sil1 = 2e7;
PlotSimE = WTPlot(Sil1_params,tspan,tmax,T0_Sil1);

xSize = 21; X=xSize; ySize = 18;xLeft = (xSize-xSize)/2; Y=ySize; yTop = (ySize-ySize)/2;
figure;set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
hold on;

subplot(3,3,1);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig2B virus
box on;
errorbar(V_Sil1(:,1),V_Sil1(:,2),V_Sil1(:,3),'kv','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[0.5,0.5,0.5]),hold on
errorbar(V_Sil1(:,1),V_Sil1(:,4),V_Sil1(:,5),'ks','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Sicol)
plot(tspan,scaleV(1).*PlotSim2(1,:),'-','LineWidth',DL*1.5,'Color',[0.5,0.5,0.5].*0.9) 
plot(tspan(1:901),scaleV(1).*PlotSimE(1,1:901),'-','LineWidth',DL*1.5,'Color',Sicol.*0.9),hold off
set(gca,'XTick',0:2:12,'XLim',[-0.5 12.7],'XTickLabelRotation',0,'YLim',[-0.53 8.2],'Ytick',0:2:8,'Fontsize',FS_axis,'LineWidth',DL);
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ylabel('Log_{10} Virus (PFU)','FontSize',FS_label)

subplot(3,3,2);hold on;set(gca,'Fontsize',FS_label);hold on;
%Fig2B IFNg
box on;
errorbar(Fg_Sil1(:,1),Fg_Sil1(:,2),Fg_Sil1(:,3),'kv','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[0.5,0.5,0.5]),hold on
errorbar(Fg_Sil1(:,1),Fg_Sil1(:,4),Fg_Sil1(:,5),'ks','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Sicol)
plot(tspan,scaleF(1).*PlotSim2(3,:)+scaleF(2),'-','LineWidth',DL*1.5,'Color',[0.5,0.5,0.5].*0.9),hold on
plot(tspan,scaleF(1).*PlotSim2(11,:)+scaleF(2),':','LineWidth',DL*1.5,'Color',[0.5,0.5,0.5].*0.9),hold on
plot(tspan(1:901),scaleF(1).*PlotSimE(3,1:901)+scaleF(2),'-','LineWidth',DL*1.5,'Color',Sicol.*0.9)
plot(tspan(1:901),scaleF(1).*PlotSimE(11,1:901)+scaleF(2),':','LineWidth',DL*1.5,'Color',Sicol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'XTickLabelRotation',0,'Fontsize',FS_axis,'LineWidth',DL,'YLim',[-0.2 5.2],'YTick',0:5);
ylabel('Log_{10} IFN-\gamma (pg/ml)','FontSize',FS_label),fontname('Times New Roman')

subplot(3,3,3);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig2B NK-IFNg+
box on;
plot(tspan,scaleE(1).*PlotSim2(4,:),'-','LineWidth',DL*1.5,'Color',[0.5,0.5,0.5].*0.9),hold on
plot(tspan(1:901),scaleE(1).*PlotSimE(4,1:901),'-','LineWidth',DL*1.5,'Color',Sicol.*0.9),hold off
set(gca,'XTick',0:2:12,'XLim',[-0.5 12.7],'XTickLabelRotation',0,'YLim',[2.8 5.2],'Ytick',3:0.5:5,'Fontsize',FS_axis,'LineWidth',DL);
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
ylabel('Log_{10} IFN-\gamma^+ NK cells','FontSize',FS_label),fontname('Times New Roman')

subplot(3,3,4);hold on;set(gca,'Fontsize',FS_label);hold on;
%Fig2B CD4 T cell IFNg+
box on;
errorbar(Eg4_Sil1(:,1),Eg4_Sil1(:,2),Eg4_Sil1(:,3),'kv','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[0.5,0.5,0.5]),hold on
errorbar(Eg4_Sil1(:,1),Eg4_Sil1(:,4),Eg4_Sil1(:,5),'ks','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Sicol)
plot(tspan,scaleE(1).*PlotSim2(5,:),'-','LineWidth',DL*1.5,'Color',[0.5,0.5,0.5].*0.9),hold on
plot(tspan(1:901),scaleE(1).*PlotSimE(5,1:901),'-','LineWidth',DL*1.5,'Color',Sicol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'XTickLabelRotation',0,'YLim',[2.8    5.2],'YTick',3:0.5:5,'Fontsize',FS_axis,'LineWidth',DL);
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
ylabel('Log_{10} IFN-\gamma^+ T cells','FontSize',FS_label),fontname('Times New Roman')

subplot(3,3,5);hold on;set(gca,'Fontsize',FS_label);hold on;
%Fig2B CD8 T cell IFNg+
box on;
errorbar(Eg8_Sil1(:,1),Eg8_Sil1(:,2),Eg8_Sil1(:,3),'kv','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[0.5,0.5,0.5]),hold on
errorbar(Eg8_Sil1(:,1),Eg8_Sil1(:,4),Eg8_Sil1(:,5),'ks','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Sicol)
plot(tspan,scaleE(1).*PlotSim2(6,:),'-','LineWidth',DL*1.5,'Color',[0.5,0.5,0.5].*0.9),hold on
plot(tspan(1:901),scaleE(1).*PlotSimE(6,1:901),'-','LineWidth',DL*1.5,'Color',Sicol.*0.9),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'XTickLabelRotation',0,'YLim',[2.8    5.2],'YTick',3:0.5:5,'Fontsize',FS_axis,'LineWidth',DL);
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
ylabel('Log_{10} IFN-\gamma^+ T cells','FontSize',FS_label),fontname('Times New Roman')

subplot(3,3,6);hold on;set(gca,'Fontsize',FS_label);hold on;
%Fig2C - Weight loss
errorbar(tscat_WL,WL_data(1,:),WL_data(3,:),'kd-','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol),hold on
errorbar(tscat_WL,WL_data(2,:),WL_data(4,:),'ko-','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Dpcol,'Color',[0.3,0.3,0.3])
errorbar(WL_Sil1(1:end-1,1),WL_Sil1(1:end-1,2),WL_Sil1(1:end-1,3),'kv-','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[0.5,0.5,0.5])
errorbar(WL_Sil1(:,1),WL_Sil1(:,4),WL_Sil1(:,5),'ks-','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Sicol),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'XTickLabelRotation',0,'YLim',[-42,13],'YTick',-40:10:10);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('% Weight Change','FontSize',FS_label),fontname('Times New Roman')


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Figure S1 - Comparing IFNg+ subsets to total populations

xSize = 28; X=xSize; ySize = 6;xLeft = (xSize-xSize)/2; Y=ySize; yTop = (ySize-ySize)/2;
figure; set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
hold on;

%Figure S1A
subplot(1,3,1);hold on;set(gca,'Fontsize',FS_label);hold on;
yyaxis right
errorbar(tscat,mean(DataSetsPlot{14},1,"omitmissing"),...
    std(DataSetsPlot{14},1,"omitmissing"),'k<','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol,'LineStyle','none'),hold on
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[5.4,7.15],'YTick',5.5:0.5:7);
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('Log_{10} Total NK cells');
yyaxis left
errorbar(tscat(3:6),mean(DataSetsPlot{6}(:,3:6),1,"omitmissing"),...
    std(DataSetsPlot{6}(:,3:6),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Ngcol,'LineStyle','none'),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{6}(:,1),1,"omitmissing"),'--','LineWidth',DL,'Color',Ngcol)
errorbar(tscat([1,2,7:end]),mean(DataSetsPlot{6}(:,[1,2,7:end]),1,"omitmissing"),...
    std(DataSetsPlot{6}(:,[1,2,7:end]),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w','LineStyle','none'),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[2.8,7.4],'YTick',3:7);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ylabel('Log_{10} IFN-\gamma^+ NK cells');
ax=gca;ax.YAxis(2).Color='k';ax.YAxis(1).Color=Ngcol.*0.9;
ax.YAxis(2).Label.Rotation=270;
ax.YAxis(2).Label.VerticalAlignment='bottom';
hold off;

%Figure S1B
subplot(1,3,2);hold on;set(gca,'Fontsize',FS_label);hold on;
yyaxis right
errorbar(tscat,mean(DataSetsPlot{13},1,"omitmissing"),...
    std(DataSetsPlot{13},1,"omitmissing"),'k<','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol,'LineStyle','none'),hold on
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[5.85,6.9],'YTick',6:0.2:7);
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ylabel('Log_{10} Total CD4^+ T cells','Rotation',90);box on
yyaxis left
errorbar(tscat(6:end),mean(DataSetsPlot{5}(:,6:end),1,"omitmissing"),...
    std(DataSetsPlot{5}(:,6:end),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Hgcol,'LineStyle','none'),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{5}(:,1),1,"omitmissing"),'--','LineWidth',DL,'Color',Hgcol)
errorbar(tscat(1:5),mean(DataSetsPlot{5}(:,1:5),1,"omitmissing"),...
    std(DataSetsPlot{5}(:,1:5),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w','LineStyle','none'),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[2.8,7.4],'YTick',3:7);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman');
ylabel('Log_{10} IFN-\gamma^+ CD4^+ T cells');
ax=gca;ax.YAxis(2).Color='k';ax.YAxis(1).Color=Hgcol.*0.9;
ax.YAxis(2).Label.Rotation=270;
ax.YAxis(2).Label.VerticalAlignment='bottom';
hold off;

%Fig S1C
subplot(1,3,3);hold on;set(gca,'Fontsize',FS_label);
yyaxis right
errorbar(tscat,mean(DataSetsPlot{18},1,"omitmissing"),...
    std(DataSetsPlot{18},1,"omitmissing"),'k<','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol,'LineStyle','none'),hold on
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[4.9,6.65],'YTick',5:0.5:7);
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
set(gca,'Fontsize',FS_axis,'LineWidth',DL);
ylabel('Log_{10} Total CD8^+ T cells','Rotation',90);box on
yyaxis left
errorbar(tscat,mean(DataSetsPlot{19},1,"omitmissing"),...
    std(DataSetsPlot{19},1,"omitmissing"),'k>','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[.7,.7,.7],'LineStyle','none'),hold on
errorbar(tscat(6:end),mean(DataSetsPlot{4}(:,6:end),1,"omitmissing"),...
    std(DataSetsPlot{4}(:,6:end),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Egcol,'LineStyle','none'),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{4}(:,1),1,"omitmissing"),'--','LineWidth',DL,'Color',Egcol)
errorbar(tscat(1:5),mean(DataSetsPlot{4}(:,1:5),1,"omitmissing"),...
    std(DataSetsPlot{4}(:,1:5),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w','LineStyle','none'),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[1.8,7.4],'YTick',2:7);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ylabel('Log_{10} IFN-\gamma^+ CD8^+ T cells');
hold off
set(gca,'XTickLabelRotation',0)
ax=gca;ax.YAxis(2).Color='k';ax.YAxis(1).Color=Egcol.*0.9;
ax.YAxis(2).Label.Rotation=270;
ax.YAxis(2).Label.VerticalAlignment='bottom';


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Figure S2 - Comparison of data with NK cell, CD4, CD8 transcriptomics

xSize = 28; X=xSize; ySize = 12;xLeft = (xSize-xSize)/2; Y=ySize; yTop = (ySize-ySize)/2;
figure;set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
hold on;

subplot(2,3,1);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S2A
yyaxis left, hold on
errorbar(tscat(3:6),mean(DataSetsPlot{6}(:,3:6),1,"omitmissing"),...
    std(DataSetsPlot{6}(:,3:6),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[.3,.3,.3]),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{6}(:,1),1,"omitmissing"),'--','LineWidth',DL,'Color',[.3,.3,.3])
errorbar(tscat([1,2,7:end]),mean(DataSetsPlot{6}(:,[1,2,7:end]),1,"omitmissing"),...
    std(DataSetsPlot{6}(:,[1,2,7:end]),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w')
set(gca,'YLim',[3.4,5.6],'YTick',3:0.5:6),set(gca,'XTick',0:2:14,'XLim',[-0.5 12.7])
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
ylabel('Log_{10} IFN-\gamma^+ NK cells','FontSize',FS_label)
yyaxis right, hold on
for i = 1:size(Transcript_KLRA,1)
plot([1:3,5,8,10,14],Transcript_KLRA(i,:),'k-+','LineWidth',DL*1.5,'MarkerSize',MS,...
    'Color',([0.15  0.50  0.47].*(1.85.*i/size(Transcript_KLRA,1))),'MarkerEdgeColor',([0.15  0.50  0.47].*(1.85.*i/size(Transcript_KLRA,1))).*0.5)
end
ylim([-1.1, 2.4])
xlabel('Time (d)','FontSize',FS_label)
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ax=gca;ax.YAxis(1).Color=[0,0,0];ax.YAxis(2).Color=[0.15  0.50  0.47].*0.7;
fontname('Times New Roman')
ylabel('Log_{2} Change Klra','FontSize',FS_label)
ax.YAxis(2).Label.Rotation=270;
ax.YAxis(2).Label.VerticalAlignment='bottom';

subplot(2,3,2);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S2B
set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
yyaxis left, hold on
errorbar(tscat(3:6),mean(DataSetsPlot{6}(:,3:6),1,"omitmissing"),...
    std(DataSetsPlot{6}(:,3:6),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[.3,.3,.3]),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{6}(:,1),1,"omitmissing"),'--','LineWidth',DL,'Color',[.3,.3,.3])
errorbar(tscat([1,2,7:end]),mean(DataSetsPlot{6}(:,[1,2,7:end]),1,"omitmissing"),...
    std(DataSetsPlot{6}(:,[1,2,7:end]),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w')
set(gca,'YLim',[3.4,5.6],'YTick',3:0.5:6),set(gca,'XTick',0:2:14,'XLim',[-0.5 12.7])
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
ylabel('Log_{10} IFN-\gamma^+ NK cells','FontSize',FS_label)
yyaxis right, hold on
for i = 1:size(Transcript_KLR,1)
plot([1:3,5,8,10,14],Transcript_KLR(i,:),'k-+','LineWidth',DL*1.5,'MarkerSize',MS,...
    'Color',([0.15  0.50  0.47].*(1.85.*i/size(Transcript_KLR,1))),'MarkerEdgeColor',([0.15  0.50  0.47].*(1.85.*i/size(Transcript_KLR,1))).*0.5)
end
ylim([-0.6, 1.2]),set(gca,'YTick',-0.5:0.5:1)
xlabel('Time (d)','FontSize',FS_label)
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ax=gca;ax.YAxis(1).Color=[0,0,0];ax.YAxis(2).Color=[0.15  0.50  0.47].*0.7;
fontname('Times New Roman')
ylabel('Log_{2} Change Klr','FontSize',FS_label)
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
ax.YAxis(2).Label.Rotation=270;
ax.YAxis(2).Label.VerticalAlignment='bottom';

subplot(2,3,3);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S2C
set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
yyaxis left, hold on
errorbar(tscat(3:6),mean(DataSetsPlot{6}(:,3:6),1,"omitmissing"),...
    std(DataSetsPlot{6}(:,3:6),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[.3,.3,.3]),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{6}(:,1),1,"omitmissing"),'--','LineWidth',DL,'Color',[.3,.3,.3])
errorbar(tscat([1,2,7:end]),mean(DataSetsPlot{6}(:,[1,2,7:end]),1,"omitmissing"),...
    std(DataSetsPlot{6}(:,[1,2,7:end]),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w')
set(gca,'YLim',[3.4,5.6],'YTick',3:0.5:6),set(gca,'XTick',0:2:14,'XLim',[-0.5 12.7])
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
ylabel('Log_{10} IFN-\gamma^+ NK cells','FontSize',FS_label)
yyaxis right, hold on
plot([1:3,5,8,10,14],Transcript_NK(1,:),'k-+','LineWidth',DL*1.5,'MarkerSize',MS,'Color',[0.15  0.50  0.47],'MarkerEdgeColor',[0.15  0.50  0.47].*0.5)
plot([1:3,5,8,10,14],Transcript_NK(2,:),'k-x','LineWidth',DL*1.5,'MarkerSize',MS,'Color',[0.15  0.50  0.47].*0.7,'MarkerEdgeColor',[0.15  0.50  0.47].*0.5.*0.7)
ylim([-0.6, 1.1]),set(gca,'YTick',-0.5:0.5:1)
xlabel('Time (d)','FontSize',FS_label)
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ax=gca;ax.YAxis(1).Color=[0,0,0];ax.YAxis(2).Color=[0.15  0.50  0.47].*0.7;
fontname('Times New Roman')
ylabel('Log_{2} Change Ncr1, Tmsb15a','FontSize',FS_label)
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
ax.YAxis(2).Label.Rotation=270;
ax.YAxis(2).Label.VerticalAlignment='bottom';

subplot(2,3,4);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S2B
set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
yyaxis left, hold on
errorbar(tscat(6:end),mean(DataSetsPlot{5}(:,6:end),1,"omitmissing"),...
    std(DataSetsPlot{5}(:,6:end),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[.3,.3,.3]),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{5}(:,1),1,"omitmissing"),'--','LineWidth',DL,'Color',[.3,.3,.3])
errorbar(tscat(1:5),mean(DataSetsPlot{5}(:,1:5),1,"omitmissing"),...
    std(DataSetsPlot{5}(:,1:5),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w')
set(gca,'YLim',[2.8,7.2],'YTick',2:7),set(gca,'XTick',0:2:14,'XLim',[-0.5 12.7],'XTickLabelRotation',0)
ylabel('Log_{10} IFN-\gamma^+ T cells','FontSize',FS_label)
yyaxis right, hold on
plot([1:3,5,8,10,14],mean(Transcript_CD4,1),'k-+','LineWidth',DL*1.5,'MarkerSize',MS,'Color',[0.15  0.50  0.47],'MarkerEdgeColor',[0.15  0.50  0.47].*0.5);
ylim([-0.4, 1.4]),
xlabel('Time (d)','FontSize',FS_label)
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ax=gca;ax.YAxis(1).Color=[0,0,0];ax.YAxis(2).Color=[0.15  0.50  0.47].*0.7;
fontname('Times New Roman')
ylabel('Log_{2} Change CD4a','FontSize',FS_label)
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
ax.YAxis(2).Label.Rotation=270;
ax.YAxis(2).Label.VerticalAlignment='bottom';

subplot(2,3,5);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S2E
set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
yyaxis left, hold on
errorbar(tscat(6:end),mean(DataSetsPlot{4}(:,6:end),1,"omitmissing"),...
    std(DataSetsPlot{4}(:,6:end),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',[.3,.3,.3]),hold on
plot([-0.5,12.7],[1,1].*mean(DataSetsPlot{4}(:,1),1,"omitmissing"),'--','LineWidth',DL,'Color',[.3,.3,.3])
errorbar(tscat(1:5),mean(DataSetsPlot{4}(:,1:5),1,"omitmissing"),...
    std(DataSetsPlot{4}(:,1:5),1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS*0.7,'MarkerSize',MS*0.7,'MarkerFaceColor','w')
set(gca,'YLim',[2.8,7.2],'YTick',2:7),set(gca,'XTick',0:2:14,'XLim',[-0.5 12.7],'XTickLabelRotation',0)
ylabel('Log_{10} IFN-\gamma^+ T cells','FontSize',FS_label)
yyaxis right, hold on
plot([1:3,5,8,10,14],mean(Transcript_CD8b1,1),'k-+','LineWidth',DL*1.5,'MarkerSize',MS,'Color',[0.15  0.50  0.47],'MarkerEdgeColor',[0.15  0.50  0.47].*0.5)
ylim([0.1, 7.4]),
xlabel('Time (d)','FontSize',FS_label)
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
ax=gca;ax.YAxis(1).Color=[0,0,0];ax.YAxis(2).Color=[0.15  0.50  0.47].*0.7;
fontname('Times New Roman')
ax.YAxis(2).Label.Rotation=270;
ax.YAxis(2).Label.VerticalAlignment='bottom';
ylabel('Log_{2} Change CD8b1','FontSize',FS_label)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Figure S3: CD8+ T cell depletion data plots

[DataSetsPlot,~,tmax,tscat,DataSets_depl,tscat_depl,~,~] = LoadData();

xSize = 28; X=xSize; ySize = 6;xLeft = (xSize-xSize)/2; Y=ySize; yTop = (ySize-ySize)/2;
figure;set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
hold on;

%Figure S3A
subplot(1,3,1);hold on;set(gca,'Fontsize',FS_label);hold on;
errorbar(tscat,mean(DataSetsPlot{14},1,"omitmissing"),...
    std(DataSetsPlot{14},1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol),hold on
errorbar(tscat_depl,mean(DataSets_depl{6},1,"omitmissing"),...
    std(DataSets_depl{6},1,"omitmissing"),'ko','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Dpcol,'Color',[0.3,0.3,0.3]),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[4.8 7.2],'YTick',[5:0.5:7]);
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ylabel('Log_{10} Total NK cells');

%Figure S3B
subplot(1,3,2);hold on;set(gca,'Fontsize',FS_label);hold on;
errorbar(tscat,mean(DataSetsPlot{13},1,"omitmissing"),...
    std(DataSetsPlot{13},1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol),hold on
errorbar(tscat_depl,mean(DataSets_depl{5},1,"omitmissing"),...
    std(DataSets_depl{5},1,"omitmissing"),'ko','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Dpcol,'Color',[0.3,0.3,0.3]),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[4.8 7.2],'YTick',[5:0.5:7]);
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman')
ylabel('Log_{10} Total CD4^+ T cells');

%Figure S3C
subplot(1,3,3);hold on;set(gca,'Fontsize',FS_label);hold on;
errorbar(tscat,mean(DataSetsPlot{18},1,"omitmissing"),...
    std(DataSetsPlot{18},1,"omitmissing"),'kd','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',BaseCol),hold on
errorbar(tscat_depl,mean(DataSets_depl{2},1,"omitmissing"),...
    std(DataSets_depl{2},1,"omitmissing"),'ko','LineWidth',DL,...
    'capsize',MS,'MarkerSize',MS,'MarkerFaceColor',Dpcol,'Color',[0.3,0.3,0.3]),hold off
set(gca,'XTick',0:2:tmax,'XLim',[-0.5 12.7],'YLim',[2.8,7.4],'YTick',3:1:7);
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on
xlabel('Time (d)','FontSize',FS_label),fontname('Times New Roman');
ylabel('Log_{10} Total CD8^+ T cells');


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Functions
function [DataSetsPlot,DataSets,tmax,tscat,DepletionData,tscat_depl,WL_data,tscat_WL] = LoadData()
%%% Read initial data
DataSetsPlot = cell(24,2);
DataSetsPlot{1} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',1, 'B3:N12');  % Virus from Myers et al.
DataSetsPlot{2} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',1, 'B35:N39'); % CD8 memory from Myers et al.
DataSetsPlot{3} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',3, 'B3:N12');  % IFNg
DataSetsPlot{4} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',3, 'B35:N42'); % IFNg+ CD8 T cells
DataSetsPlot{5} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',3, 'B25:N32'); % IFNg+ CD4 T cells
DataSetsPlot{6} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',3, 'B15:N22'); % IFNg+ NK cells
DataSetsPlot{7} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',3, 'B45:N52'); % IFNg+ NK cell MFI
DataSetsPlot{8} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',3, 'B55:N62'); % IFNg+ CD4 T cell MFI
DataSetsPlot{9} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',3, 'B65:N72'); % IFNg+ CD8 T cell MFI

DataSetsPlot{13} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',4,'B17:N26'); % CD4 total
DataSetsPlot{14} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',4,'B4:N13'); % NK total

DataSetsPlot{18} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',1, 'B15:N24'); % CD8 total from Myers et al.
DataSetsPlot{19} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',1, 'B28:N32'); % CD8 effector from Myers et al.

ModifiedMFI = DataSetsPlot(7:9);
for i = 1:3
    ModifiedMFI{i} = log10(max(1,ModifiedMFI{i}));
end
ModifiedMFI{1}(:,[1,2,7:end]) = 0;
ModifiedMFI{2}(:,1:5) = 0;
ModifiedMFI{3}(:,1:5) = 0;

DataSets = cell(11,3);
% normalised dataset
DataSetsPlot{7,2} = ModifiedMFI{1};
DataSetsPlot{8,2} = ModifiedMFI{2};
DataSetsPlot{9,2} = ModifiedMFI{3};

% timing
tmax = 13;
tscat = [1/6,1:12];


% CD8 Depletion data - from  Myers et al.
DepletionData = cell(5,1);
DepletionData{1} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',2, 'B3:G6');%Virus,4reps,0-10
DepletionData{2} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',2, 'B8:G11');%CD8,4reps,0-10
DepletionData{3} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',4, 'C37:G40');%IFNg,4reps,2-10
DepletionData{5} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',4, 'B49:G52'); % CD4 tot
DepletionData{6} = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',4, 'B43:G46'); % NK tot

% other data
E4dat_high_mean = nanmean(xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',4,'B17:N26')); % CTRL CD4 T cell total 
EMem8dat = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',1, 'B35:N39'); % CD8 memory from Myers et al.
Depl_CD4_Mean = nanmean(xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',4, 'B49:G52')); 
Depl_CD8_Mean = nanmean(xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',2, 'B8:G11'));
DepletionData{9} = EMem8dat(:,1:2:11)-(nanmean(DataSetsPlot{18}(:,1:2:11))-Depl_CD8_Mean);
DepletionData{10} = DataSetsPlot{04}(:,1:2:11)-(nanmean(DataSetsPlot{18}(:,1:2:11))-Depl_CD8_Mean);
DepletionData{11} = DataSetsPlot{05}(:,1:2:11)-(E4dat_high_mean(1:2:11)-Depl_CD4_Mean);

tscat_depl = [1/6,2:2:10];

% weightloss
WL_data = zeros(4,11);
WL_data(1,:) = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',4, 'B30:L30');
WL_data(2,:) = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',4, 'B56:L56');
WL_data(3,:) = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',4, 'B31:L31');
WL_data(4,:) = xlsread('SmithLab_IFNgParadoxModeling_Data.xlsx',4, 'B57:L57');
tscat_WL = [1/6,1:10];

end

function PlotSim = WTPlot(V,tspan,tmax,T0)
init = [T0 75 zeros(1,17+20+20)];
sol = dde23(@DDE_IFNg_Mouse,V([9,12]),init,[0 tmax+0.6],[],V,17,20,20+2); %%%%%%
Ys = deval(sol, tspan);

IndCD4 = 17+20;
PlotSim = zeros(25,length(tspan));
PlotSim(1,:) = log10(max(1,Ys(4,:))); % virus
PlotSim(2,:) = log10(max(1,Ys(6,:)+V(end-1))); % CD8 T Cells
PlotSim(3,:) = log10(max(1,Ys(9,:)+Ys(10,:)+Ys(11,:)+V(end))); % IFNg
PlotSim(6,:) = log10(max(1,Ys(7,:))); % IFN
PlotSim(5,:) = log10(max(1,Ys(IndCD4,:))); % IFN CD4 
PlotSim(4,:) = log10(max(1,Ys(8,:))); % IFN NK 
PlotSim(7,:) = log10(max(1,V(end-2).*V(21).*Ys(8,:)./(V(22)+Ys(IndCD4,:)))); % Nk iMFI
PlotSim(8,:) = log10(max(1,V(end-2).*(V(25).*Ys(IndCD4,:).^2./(V(26)+Ys(IndCD4,:))))); % CD4 iMFI
PlotSim(9,:)= log10(max(1,V(end-2).*(V(27).*Ys(07,:).*Ys(3,:).*Ys(IndCD4,:)./(V(24)+Ys(IndCD4,:)) + V(28).*(Ys(7,:)).*Ys(7,:)./(V(26)+Ys(7,:))))); % CD8 iMFI

% total produced IFNg
PlotSim(11,:) = log10(max(1,V(21).*Ys(8,:)./(V(22)+Ys(IndCD4,:))+(V(25).*Ys(IndCD4,:).^2./(V(26)+Ys(IndCD4,:)))+(V(27).*Ys(07,:).*Ys(3,:).*Ys(IndCD4,:)./(V(24)+Ys(IndCD4,:)) + V(28).*(Ys(7,:)).*Ys(7,:)./(V(26)+Ys(7,:)))));
PlotSim(12,:) = log10(max(1,V(21).*Ys(8,:)./(V(22)+Ys(IndCD4,:)))); % NK cont.
PlotSim(13,:) = log10(max(1,(V(25).*Ys(IndCD4,:).^2./(V(26)+Ys(IndCD4,:))))); % CD4 cont.
PlotSim(14,:) = log10(max(1,(V(27).*Ys(07,:).*Ys(3,:).*Ys(IndCD4,:)./(V(24)+Ys(IndCD4,:)) + V(28).*(Ys(7,:)).*Ys(7,:)./(V(26)+Ys(7,:)))));% CD8 cont.

end

function PlotSim = DeplPlot(Known,CD8Depl,tspan,CD8CTRL,CD8Mem)

frac_decline=10^CD8Depl./10^CD8CTRL;
init = [Known(end-3) 75 zeros(1,17+20+20)];
sol=dde23(@(t,x,z) DDE_IFNg_Mouse(t,x,z,Known,17,20,2+20),Known([9,12]),init,[0 3]);
sol.y([6,7],end)=sol.y([6,7],end).*frac_decline;
historysol=sol;
%Run model from d3-d6
sol2=dde23(@(t,x,z) DDE_IFNg_Mouse(t,x,z,Known,17,20,2+20),Known([9,12]),historysol,[3 7]);
sol2.y([6,7],end)=sol2.y([6,7],end).*frac_decline;
historysol2=sol2;
%Run model from d6-d10
sol3=dde23(@(t,x,z) DDE_IFNg_Mouse(t,x,z,Known,17,20,2+20),Known([9,12]),historysol2,[7 tspan(end)]);
Ys = deval(sol3, tspan);
IndCD4 = 17+20;
PlotSim(1,:) = log10(max(1,Ys(4,:))); % virus
PlotSim(2,:) = log10(max(1,Ys(6,:)+10^CD8Mem*frac_decline)); % CD8 T Cells
PlotSim(3,:) = log10(max(1,Ys(9,:)+Ys(10,:)+Ys(11,:)+Known(end))); % IFNg
PlotSim(6,:) = log10(max(1,Ys(7,:))); % IFN CD8 
PlotSim(5,:) = log10(max(1,Ys(IndCD4,:))); % IFN CD4 
PlotSim(4,:) = log10(max(1,Ys(8,:))); % IFN NK
% total produced IFNg
PlotSim(11,:) = log10(max(1,Known(21).*Ys(8,:)./(Known(22)+Ys(IndCD4,:))+(Known(25).*Ys(IndCD4,:).^2./(Known(26)+Ys(IndCD4,:)))+(Known(27).*Ys(07,:).*Ys(3,:).*Ys(IndCD4,:)./(Known(24)+Ys(IndCD4,:)) + Known(28).*(Ys(7,:)).*Ys(7,:)./(Known(26)+Ys(7,:)))));

end

%% ------------------------------------------------------------------------
%  The IFN-gamma Paradox: Mechanistic Modeling Uncouples Cytokine Abundance
%  from Influenza Pathogenesis
%  Jeynes-Smith et al. | Last updated: 06 December 2026
% -------------------------------------------------------------------------