%% ------------------------------------------------------------------------ 
% The IFN-gamma Paradox: Mechanistic Modeling Uncouples Cytokine Abundance
%  from Influenza Pathogenesis
%  Authors: Jeynes-Smith  et al. 
%  
%  Figures 3, S4, S5, S6
%
%  Code Copyright (2026): Cailan Jeynes-Smith and Amber M. Smith
%  Last updated: 6 December 2026
% -------------------------------------------------------------------------

% Applies the kinetic conditions to accept the proposed virtual 
% patients, allocates each to a mild, moderate (non-ICU), or severe (ICU) 
% cohort by infected-cell AUC, and saves the result to 
% Simulated_VPC_CohortSplit.mat. Generates the cohort severity 
% distribution, cohort kinetics, and feature-versus-severity panels.

close all;
clear all;
warning off;

% colors for plotting
patient_colors = [0.5, 0.5, 0.5 %gray, 103
    0.5, 0, 0.5 %purple,107
    1, 0, 1 %magenta,110
    1, 0, 0 %red,111
    1, 0.55, 0 % darkorange,204
    0.55, 0.27, 0.07 % saddlebrown,207
    0, 0, 0.8 % mediumblue,302
    0.12, 0.56, 1 % dodgerblue,307
    0.25, 0.88, 0.82 % turquoise,308
    0.49, 0.99, 0 % lawngreen,312
    0, 0, 0];
rng(281);
RGB = patient_colors;


SF=16;MS=150;LW=1;MA=0.2;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load Human Transcriptomic and Proteomic data
IFNgProtN = readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","HospitalizedHumanOmics","Range",'B2:AJ2');
IFNgProtI = readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","HospitalizedHumanOmics","Range",'B3:AA3');
IFNgTranN = readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","HospitalizedHumanOmics","Range",'B4:DA4');
IFNgTranI = readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","HospitalizedHumanOmics","Range",'B5:X5');
IFNGRTranN = readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","HospitalizedHumanOmics","Range",'B6:DA6');
IFNGRTranI = readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","HospitalizedHumanOmics","Range",'B7:X7');

% load Human Cohort simulations
load Simulated_VPC_CohortSplit.mat

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load human patient data
AllPatientData = zeros(10,8,5);
AllPatientData(:,:,1) = readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","MildHumanPatientInfection",'Range','B3:I12');
AllPatientData(:,:,2) = readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","MildHumanPatientInfection",'Range','B15:I24');
AllPatientData(:,:,4) = readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","MildHumanPatientInfection",'Range','B39:I48');
AllPatientData(:,:,5) = readmatrix("SmithLab_IFNgParadoxModeling_Data.xlsx","Sheet","MildHumanPatientInfection",'Range','B51:I60');

% load digital twin parameters
if exist('HumanPara','var')==0
    HumanPara = readmatrix("IFNgModelParameters.xlsx","Sheet","Bruceetal_DigitalTwinParameters","Range","B2:T12");
    NumHParPats = size(HumanPara,1);
end

% load parameter fits for IFNg model humans
load MildHumanFits.mat AllHumanFits DataSets % LB NumSearch UB

% load scaling factor for plotting
load FinalHumanScaling.mat scalingN2

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Virtual patients

% add back in a baseline for effector CD8 T cells
if exist('HumanPara','var')==0
HumanPara = readmatrix("IFNgModelParameters.xlsx","Sheet","Bruceetal_DigitalTwinParameters","Range","B2:T12");
end
E0mean = mean(log10(HumanPara(1:10,1)));
E0std = std(log10(HumanPara(1:10,1)));

% load the Mild digital twin severities for classifying patients
load MildHumanSeverities.mat ALIbest
HFitCAUCI2Bounds = [log10(max(1,max(ALIbest(:,1:10:end))));
    log10(max(1,min(ALIbest(:,1:10:end))))];

% load the Mild digital Twin simulations to define lower bounds for dynamics
load MildHumanSimulations.mat HumanFit 
LB_low = min(HumanFit(:,1:100:end,[1,3,2,4,5,6,7,8,9,10]),[],1); %originally V,F,M,N,H,E,I1,I2,B,P

load Simulated_VPC_Raw.mat SimulatedResults tscat E0_Baseline
Human_Non = permute(SimulatedResults,[3,2,1]);
Human_Non = Human_Non(:,:,[1,5,6,4,3,2,7,8,9,10]);tspan=tscat;

% add back in a baseline for effector CD8 T cells 
Human_Non(:,:,6) = log10(10.^Human_Non(:,:,6)-10.^Human_Non(:,1,6)+E0_Baseline);

% Remove patients with uncharacteristic kinetics
Inds = find(all(Human_Non(:,11:10:31,1)>=0.9.*LB_low(1,2:4,1),2) ...
    & all(Human_Non(:,41:10:81,6)>=0.95.*LB_low(1,5:9,6),2) & Human_Non(:,end,6)<=6.8 ...
    & all(Human_Non(:,41:10:61,5)>=0.9.*LB_low(1,5:7,5),2) & Human_Non(:,end,5)<=6.65 & Human_Non(:,21,5)<=6 & Human_Non(:,11,5)<=5.4 ...
    & all(Human_Non(:,11:10:81,2)>=0.99.*LB_low(1,2:9,2),2) ...
    & Human_Non(:,61,4)<=0);
Human_Non = Human_Non(Inds,:,:);
RNN = 1:size(Human_Non,1);
% Remove patients with uncharacteristic kinetics based on peaks and timing
[HNEM,HNEMT]=max(Human_Non(RNN,:,6),[],2);
[HNHM,HNHMT]=max(Human_Non(RNN,:,5),[],2);
[~,HNNMT]=max(Human_Non(RNN,:,4),[],2);
[~,HNFMT]=max(Human_Non(RNN,:,3),[],2);
HNVCT=zeros(1,length(RNN));
for i = RNN,HNVCT(i)=find(squeeze(Human_Non(i,:,1)<3) & tspan>3,1,"first");end
Inds = find(HNVCT'<=HNEMT+20 & HNVCT'>=HNEMT-10 ...
    & HNEMT<=HNHMT+10 & HNEMT>=HNHMT-10 ...
    & HNEM<=HNHM+1 & HNEM>=HNHM-1 ...
    & HNNMT<=27 & HNNMT>=14 ...
    & HNFMT<=HNEMT);

Human_Non = Human_Non(Inds,:,:);
RNN = 1:size(Human_Non,1);

% AUC I2 based on mild
CAUC_HNon = squeeze(log10(max(1,cumsum(10.^Human_Non(RNN,:,8),2).*(tspan(2)-tspan(1)))));
CAUC_HNon_Upper = max(CAUC_HNon(:,end));
CAUC_HNon_Mid = mean([CAUC_HNon_Upper;HFitCAUCI2Bounds(1,end)]);

Human_Mild = Human_Non(CAUC_HNon(:,end)<=HFitCAUCI2Bounds(1,end),:,:);
RNM=1:size(Human_Mild,1);
Human_Severe = Human_Non(CAUC_HNon(:,end)>=CAUC_HNon_Mid,:,:); 
RNS=1:size(Human_Severe,1);
Human_Non = Human_Non(CAUC_HNon(:,end)>HFitCAUCI2Bounds(1,end) & CAUC_HNon(:,end)<CAUC_HNon_Mid,:,:);
RNN=1:size(Human_Non,1);

% % save cohort split for Simulate_VPC_CohortSplit.mat
%save Simulated_VPC_CohortSplit.mat Human_Mild RNM Human_Non RNN Human_Severe RNS

% Feature calculations
CAUC_HMild = squeeze(log10(cumsum(10.^Human_Mild(RNM,:,8),2).*(tspan(2)-tspan(1))));
CAUC_HNon = squeeze(log10(cumsum(10.^Human_Non(RNN,:,8),2).*(tspan(2)-tspan(1))));
CAUC_HSevere = squeeze(log10(cumsum(10.^Human_Severe(RNS,:,8),2).*(tspan(2)-tspan(1))));

MAXE_HMild = squeeze(log10(max(10.^Human_Mild(RNM,:,6),[],2)));
MAXE_HNon = squeeze(log10(max(10.^Human_Non(RNN,:,6),[],2)));
MAXE_HSevere = squeeze(log10(max(10.^Human_Severe(RNS,:,6),[],2)));

MAXN_HMild = squeeze(log10(max(10.^Human_Mild(RNM,:,4),[],2)));
MAXN_HNon = squeeze(log10(max(10.^Human_Non(RNN,:,4),[],2)));
MAXN_HSevere = squeeze(log10(max(10.^Human_Severe(RNS,:,4),[],2)));

MAXF_HMild = squeeze(log10(max(10.^Human_Mild(RNM,:,3),[],2)));
MAXF_HNon = squeeze(log10(max(10.^Human_Non(RNN,:,3),[],2)));
MAXF_HSevere = squeeze(log10(max(10.^Human_Severe(RNS,:,3),[],2)));

MAXB_HMild = squeeze(log10(max(10.^Human_Mild(RNM,:,9),[],2)));
MAXB_HNon = squeeze(log10(max(10.^Human_Non(RNN,:,9),[],2)));
MAXB_HSevere = squeeze(log10(max(10.^Human_Severe(RNS,:,9),[],2)));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Figure 3 - virtual patients

FS_label = 16; FS_axis = 16;FS_label_In = 16; 

% AUC I2
severity_Mil = CAUC_HMild(:,end);
severity_Non = CAUC_HNon(:,end);
severity_Sev = CAUC_HSevere(:,end);
SevX = [severity_Mil;severity_Non;severity_Sev];px=[5.8,10.2];
DL=1;MA=0.3;

% For omics: Time points to compare: Time = dpi*10+1
Time1 = 31; Time2 = 71; 

xSize = 28; X=xSize; ySize = 18;xLeft = (xSize-xSize)/2; Y=ySize; yTop = (ySize-ySize)/2;
figure;set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
hold on;

tmax = 10;

subplot(3,4,1);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3A virtual population 
AUCI2_BinEdges = [linspace(5.8,min(CAUC_HNon(:,end)),14),linspace(max(CAUC_HMild(:,end)),min(CAUC_HSevere(:,end)),4),linspace(max(CAUC_HNon(:,end)),9.8,5)];
AUCI2_BinEdges([15,19])=[];
histogram(CAUC_HMild(:,end),AUCI2_BinEdges(1:end-7),'FaceColor',[.2,.2,.2],'EdgeColor',[.2,.2,.2],'FaceAlpha',0.9,'LineWidth',DL)
histogram(CAUC_HNon(:,end),AUCI2_BinEdges(end-7:end-4),'FaceColor',[0.3,0.8,0.1],'EdgeColor',[0.3,0.8,0.1],'FaceAlpha',0.9,'LineWidth',DL)
histogram(CAUC_HSevere(:,end),AUCI2_BinEdges(end-4:end),'FaceColor',[0.8,0,0.5],'EdgeColor',[0.8,0,0.5],'FaceAlpha',0.9,'LineWidth',DL)
set(gca,'YLim',[-1,105],'YTick',0:20:100,'XLim',[5.7,10.3],'XTick',6:10)
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on;fontname('Times New Roman')
xlabel('Severity (Log_{10} CAUC I_2)','FontSize',SF)
ylabel('Virtual Patient Count','FontSize',SF)

subplot(3,4,2);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3B Virus
plot(tspan,squeeze(mean(Human_Mild(:,:,1))),'-','LineWidth',DL*2.5,'Color',[.2,.2,.2])
plot(tspan,squeeze(mean(Human_Non(:,:,1))),'-','LineWidth',DL*2.5,'Color',[0.3,0.8,0.1])
plot(tspan,squeeze(mean(Human_Severe(:,:,1))),'-','LineWidth',DL*2.5,'Color',[0.8,0,0.5])
set(gca,'xlim',[-0.2,tmax],'XTick',0:2:tmax)
set(gca,'YLim',[-0.2,8.2],'YTick',0:2:8),box on
set(gca,'Fontsize',FS_axis,'LineWidth',1);fontname('Times New Roman')
xlabel('Time (d)','FontSize',SF)
ylabel('Log_{10} Virus (copies/ml)','FontSize',SF)

subplot(3,4,3);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3C IFNg
plot(tspan,squeeze(mean(Human_Mild(:,:,3))),'-','LineWidth',DL*2.5,'Color',[.2,.2,.2])
plot(tspan,squeeze(mean(Human_Non(:,:,3))),'-','LineWidth',DL*2.5,'Color',[0.3,0.8,0.1])
plot(tspan,squeeze(mean(Human_Severe(:,:,3))),'-','LineWidth',DL*2.5,'Color',[0.8,0,0.5])
set(gca,'xlim',[-0.2,tmax],'XTick',0:2:tmax)
set(gca,'YLim',[-0.3,4.3],'YTick',0:4),box on
set(gca,'Fontsize',FS_axis,'LineWidth',DL);fontname('Times New Roman')
xlabel('Time (d)','FontSize',SF)
ylabel('Log_{10} IFN-\gamma (pg)','FontSize',SF)

subplot(3,4,5);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3D IFNg peak
scatter(severity_Mil,MAXF_HMild,MS*0.1,[.2,.2,.2],"filled",'o','MarkerEdgeColor',[.2,.2,.2],'LineWidth',DL,'MarkerFaceAlpha',MA)
scatter(severity_Non,MAXF_HNon,MS*0.1,[0.3,0.8,0.1],"filled",'o','MarkerEdgeColor',[0.3,0.8,0.1],'LineWidth',DL,'MarkerFaceAlpha',MA)
scatter(severity_Sev,MAXF_HSevere,MS*0.1,[0.8,0,0.5],"filled",'o','MarkerEdgeColor',[0.8,0,0.5],'LineWidth',DL,'MarkerFaceAlpha',MA)
[rho,pval]=corr(SevX,[MAXF_HMild;MAXF_HNon;MAXF_HSevere]);
[~,p1]=ttest2(MAXF_HMild,MAXF_HNon);[~,p2]=ttest2(MAXF_HMild,MAXF_HSevere);[~,p3]=ttest2(MAXF_HNon,MAXF_HSevere);
disp([rho,pval,p1,p2,p3])
[p,S]=polyfit(SevX,[MAXF_HMild;MAXF_HNon;MAXF_HSevere],1);
plot(px,polyval(p,px),'k--','LineWidth',DL*2)
set(gca,'YLim',[-0.5,12.5],'YTick',0:3:12,'XLim',[5.6,10.4],'XTick',6:10)
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on;fontname('Times New Roman')
xlabel('Severity (Log_{10} CAUC I_2)','FontSize',SF)
ylabel('Log_{10} Virus (copies/ml)','FontSize',SF)

subplot(3,4,6);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3D internalization peak
scatter(severity_Mil,MAXB_HMild,MS*0.1,[.2,.2,.2],"filled",'o','MarkerEdgeColor',[.2,.2,.2],'LineWidth',DL,'MarkerFaceAlpha',MA)
scatter(severity_Non,MAXB_HNon,MS*0.1,[0.3,0.8,0.1],"filled",'o','MarkerEdgeColor',[0.3,0.8,0.1],'LineWidth',DL,'MarkerFaceAlpha',MA)
scatter(severity_Sev,MAXB_HSevere,MS*0.1,[0.8,0,0.5],"filled",'o','MarkerEdgeColor',[0.8,0,0.5],'LineWidth',DL,'MarkerFaceAlpha',MA)
[rho,pval]=corr(SevX,[MAXB_HMild;MAXB_HNon;MAXB_HSevere]);
[~,p1]=ttest2(MAXB_HMild,MAXB_HNon);[~,p2]=ttest2(MAXB_HMild,MAXB_HSevere);[~,p3]=ttest2(MAXB_HNon,MAXB_HSevere);
disp([rho,pval,p1,p2,p3])
[p,S]=polyfit(SevX,[MAXB_HMild;MAXB_HNon;MAXB_HSevere],1);
plot(px,polyval(p,px),'k--','LineWidth',DL*2)
set(gca,'YLim',[-0.5,12.5],'YTick',0:3:12,'XLim',[5.6,10.4],'XTick',6:10)
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on;fontname('Times New Roman')
xlabel('Severity (Log_{10} CAUC I_2)','FontSize',SF)
ylabel('Log_{10} Peak Uptake (pg)','FontSize',SF)

subplot(3,4,7);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3C Production
plot(tspan,squeeze(mean(Human_Mild(:,:,10))),'-','LineWidth',DL*2.5,'Color',[.2,.2,.2])
plot(tspan,squeeze(mean(Human_Non(:,:,10))),'-','LineWidth',DL*2.5,'Color',[0.3,0.8,0.1])
plot(tspan,squeeze(mean(Human_Severe(:,:,10))),'-','LineWidth',DL*2.5,'Color',[0.8,0,0.5])
set(gca,'xlim',[-0.2,tmax],'XTick',0:2:tmax)
set(gca,'YLim',[-0.2,8.2],'YTick',0:2:8),box on
set(gca,'Fontsize',FS_axis,'LineWidth',DL);fontname('Times New Roman')
xlabel('Time (d)','FontSize',SF)
ylabel('Log_{10} Production (pg)','FontSize',SF)

subplot(3,4,9);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3E NK cell peak
scatter(severity_Mil,MAXN_HMild,MS*0.1,[.2,.2,.2],"filled",'o','MarkerEdgeColor',[.2,.2,.2],'LineWidth',DL,'MarkerFaceAlpha',MA)
scatter(severity_Non,MAXN_HNon,MS*0.1,[0.3,0.8,0.1],"filled",'o','MarkerEdgeColor',[0.3,0.8,0.1],'LineWidth',DL,'MarkerFaceAlpha',MA)
scatter(severity_Sev,MAXN_HSevere,MS*0.1,[0.8,0,0.5],"filled",'o','MarkerEdgeColor',[0.8,0,0.5],'LineWidth',DL,'MarkerFaceAlpha',MA)
[rho,pval]=corr(SevX,[MAXN_HMild;MAXN_HNon;MAXN_HSevere]);
[~,p1]=ttest2(MAXN_HMild,MAXN_HNon);[~,p2]=ttest2(MAXN_HMild,MAXN_HSevere);[~,p3]=ttest2(MAXN_HNon,MAXN_HSevere);
disp([rho,pval,p1,p2,p3])
[p,S]=polyfit(SevX,[MAXN_HMild;MAXN_HNon;MAXN_HSevere],1);
plot(px,polyval(p,px),'k--','LineWidth',DL*2,'color',0.*ones(1,3))
set(gca,'YLim',[2.7,8.3],'YTick',3:8,'XLim',[5.6,10.4],'XTick',6:10)
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on;fontname('Times New Roman')
xlabel('Severity (Log_{10} CAUC I_2)','FontSize',SF)
ylabel('Log_{10} Peak IFN-\gamma^+ NK cells','FontSize',SF)

subplot(3,4,10);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3E CD8 T cell peak
scatter(severity_Mil,MAXE_HMild,MS*0.1,[.2,.2,.2],"filled",'o','MarkerEdgeColor',[.2,.2,.2],'LineWidth',DL,'MarkerFaceAlpha',MA)
scatter(severity_Non,MAXE_HNon,MS*0.1,[0.3,0.8,0.1],"filled",'o','MarkerEdgeColor',[0.3,0.8,0.1],'LineWidth',DL,'MarkerFaceAlpha',MA)
scatter(severity_Sev,MAXE_HSevere,MS*0.1,[0.8,0,0.5],"filled",'o','MarkerEdgeColor',[0.8,0,0.5],'LineWidth',DL,'MarkerFaceAlpha',MA)
[rho,pval]=corr(SevX,[MAXE_HMild;MAXE_HNon;MAXE_HSevere]);
[~,p1]=ttest2(MAXE_HMild,MAXE_HNon);[~,p2]=ttest2(MAXE_HMild,MAXE_HSevere);[~,p3]=ttest2(MAXE_HNon,MAXE_HSevere);
disp([rho,pval,p1,p2,p3])
[p,S]=polyfit(SevX,[MAXE_HMild;MAXE_HNon;MAXE_HSevere],1);
plot(px,polyval(p,px),'k--','LineWidth',DL*2)
set(gca,'YLim',[4.7,10.5],'YTick',5:10,'XLim',[5.6,10.4],'XTick',6:10)
set(gca,'Fontsize',FS_axis,'LineWidth',DL);box on;fontname('Times New Roman')
xlabel('Severity (Log_{10} CAUC I_2)','FontSize',SF)
ylabel('Log_{10} Peak IFN-\gamma^+ T cells','FontSize',SF)

subplot(3,4,11);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3C Binding
plot(tspan,squeeze(mean(Human_Mild(:,:,9))),'-','LineWidth',DL*2.5,'Color',[.2,.2,.2])
plot(tspan,squeeze(mean(Human_Non(:,:,9))),'-','LineWidth',DL*2.5,'Color',[0.3,0.8,0.1])
plot(tspan,squeeze(mean(Human_Severe(:,:,9))),'-','LineWidth',DL*2.5,'Color',[0.8,0,0.5])
set(gca,'xlim',[-0.2,tmax],'XTick',0:2:tmax)
set(gca,'YLim',[-0.2,8.2],'YTick',0:2:8),box on
set(gca,'Fontsize',FS_axis,'LineWidth',DL);fontname('Times New Roman')
xlabel('Time (d)','FontSize',SF)
ylabel('Log_{10} Uptake (pg)','FontSize',SF)


subplot(3,4,4);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3C IFNg Proteomics
yyaxis left
boxchart(1.0.*ones(1,length(IFNgProtN)),IFNgProtN,'BoxFaceColor',[1,1,1],'BoxEdgeColor',[0.4,0.4,0.4],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.8,'BoxWidth',0.35,'WhiskerLineColor',[.4,.4,.4])
boxchart(1.4.*ones(1,length(IFNgProtI)),IFNgProtI,"BoxFaceColor",[1,1,1],'BoxEdgeColor',[0.4,0.4,0.4],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.8,'BoxWidth',0.35,'WhiskerLineColor',[.4,.4,.4])
set(gca,'ylim',[7.9,9.8],'ytick',8:0.5:10)
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
ylabel('Log_{2} Change IFNG')
yyaxis right
boxchart(2.0.*ones(1,length(RNM)),squeeze(Human_Mild(RNM,Time1,3)),'BoxFaceColor',[0.2,0.2,0.2],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(2.4.*ones(1,length(RNN)),squeeze(Human_Non(RNN,Time1,3)),'BoxFaceColor',[0.3,0.8,0.1],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(2.8.*ones(1,length(RNS)),squeeze(Human_Severe(RNS,Time1,3)),'BoxFaceColor',[0.8,0,0.5],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(3.4.*ones(1,length(RNM)),squeeze(Human_Mild(RNM,Time2,3)),'BoxFaceColor',[0.2,0.2,0.2],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(3.8.*ones(1,length(RNN)),squeeze(Human_Non(RNN,Time2,3)),'BoxFaceColor',[0.3,0.8,0.1],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(4.2.*ones(1,length(RNS)),squeeze(Human_Severe(RNS,Time2,3)),'BoxFaceColor',[0.8,0,0.5],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
set(gca,'FontSize',FS_axis,'XTick',[0.6,1,1.4,2,2.4,2.8,3.4,3.8,4.2],'XTickLabel',[],'LineWidth',DL);box on
xlim([0.3,4.5]),ylim([-1,8.4])
fontname('Times New Roman')
ax=gca;ax.YAxis(1).Color=[.4,.4,.4];ax.YAxis(2).Color=[0,0,0];
ylabel('Log_{10} IFN-\gamma (pg)','Rotation',270)


subplot(3,4,8);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3C IFNg Transcriptomics
yyaxis left
boxchart(1.0.*ones(1,length(IFNgTranN)),IFNgTranN,'BoxFaceColor',[1,1,1],'BoxEdgeColor',[0.4,0.4,0.4],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.8,'BoxWidth',0.35,'WhiskerLineColor',[.4,.4,.4])
boxchart(1.4.*ones(1,length(IFNgTranI)),IFNgTranI,"BoxFaceColor",[1,1,1],'BoxEdgeColor',[0.4,0.4,0.4],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.8,'BoxWidth',0.35,'WhiskerLineColor',[.4,.4,.4])
ylim([3.8,8.2])
ylabel('Log_{2} Change IFNG')
yyaxis right
boxchart(2.0.*ones(1,length(RNM)),squeeze(Human_Mild(RNM,Time1,10)),'BoxFaceColor',[0.2,0.2,0.2],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(2.4.*ones(1,length(RNN)),squeeze(Human_Non(RNN,Time1,10)),'BoxFaceColor',[0.3,0.8,0.1],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(2.8.*ones(1,length(RNS)),squeeze(Human_Severe(RNS,Time1,10)),'BoxFaceColor',[0.8,0,0.5],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(3.4.*ones(1,length(RNM)),squeeze(Human_Mild(RNM,Time2,10)),'BoxFaceColor',[0.2,0.2,0.2],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(3.8.*ones(1,length(RNN)),squeeze(Human_Non(RNN,Time2,10)),'BoxFaceColor',[0.3,0.8,0.1],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(4.2.*ones(1,length(RNS)),squeeze(Human_Severe(RNS,Time2,10)),'BoxFaceColor',[0.8,0,0.5],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
set(gca,'FontSize',FS_axis,'XTick',[0.6,1,1.4,2,2.4,2.8,3.4,3.8,4.2],'XTickLabel',[],'LineWidth',DL);box on
xlim([0.3,4.5]),set(gca,'ylim',[-0.3,11],'ytick',0:2:10)
fontname('Times New Roman')
ax=gca;ax.YAxis(1).Color=[.4,.4,.4];ax.YAxis(2).Color=[0,0,0];
ylabel('Log_{10} Production (pg)','Rotation',270)


subplot(3,4,12);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3C IFNgR2 Transcriptomics
yyaxis left
boxchart(1.*ones(1,length(IFNGRTranN)),IFNGRTranN,'BoxFaceColor',[1,1,1],'BoxEdgeColor',[0.4,0.4,0.4],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.8,'BoxWidth',0.35,'WhiskerLineColor',[.4,.4,.4])
boxchart(1.4.*ones(1,length(IFNGRTranI)),IFNGRTranI,"BoxFaceColor",[1,1,1],'BoxEdgeColor',[0.4,0.4,0.4],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.8,'BoxWidth',0.35,'WhiskerLineColor',[.4,.4,.4])
ylim([12.8,17.1])
ylabel('Log_{2} Change IFNGR2')
yyaxis right
boxchart(2.0.*ones(1,length(RNM)),squeeze(Human_Mild(RNM,Time1,9)),'BoxFaceColor',[0.2,0.2,0.2],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(2.4.*ones(1,length(RNN)),squeeze(Human_Non(RNN,Time1,9)),'BoxFaceColor',[0.3,0.8,0.1],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(2.8.*ones(1,length(RNS)),squeeze(Human_Severe(RNS,Time1,9)),'BoxFaceColor',[0.8,0,0.5],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(3.4.*ones(1,length(RNM)),squeeze(Human_Mild(RNM,Time2,9)),'BoxFaceColor',[0.2,0.2,0.2],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(3.8.*ones(1,length(RNN)),squeeze(Human_Non(RNN,Time2,9)),'BoxFaceColor',[0.3,0.8,0.1],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
boxchart(4.2.*ones(1,length(RNS)),squeeze(Human_Severe(RNS,Time2,9)),'BoxFaceColor',[0.8,0,0.5],'BoxEdgeColor',[0,0,0],"MarkerStyle","none",'LineWidth',DL,'BoxFaceAlpha',0.9,'BoxWidth',0.35)
set(gca,'FontSize',FS_axis,'XTick',[0.6,1,1.4,2,2.4,2.8,3.4,3.8,4.2],'XTickLabel',[],'LineWidth',DL);box on
xlim([0.3,4.5]),set(gca,'ylim',[-0.3,10.3],'YTick',0:2:10)
fontname('Times New Roman')
ax=gca;ax.YAxis(1).Color=[.4,.4,.4];ax.YAxis(2).Color=[0,0,0];
ylabel('Log_{10} Uptake (pg)','Rotation',270)


hold off;

% plots not included in publication
% Cells (CD8)
%plot(tspan,squeeze(mean(Human_Mild(:,:,6))),'-','LineWidth',DL*2.5,'Color',[.2,.2,.2])
%plot(tspan,squeeze(mean(Human_Non(:,:,6))),'-','LineWidth',DL*2.5,'Color',[0.3,0.8,0.1])
%plot(tspan,squeeze(mean(Human_Severe(:,:,6))),'-','LineWidth',DL*2.5,'Color',[0.8,0,0.5])
%set(gca,'xlim',[-0.2,tmax],'XTick',0:2:tmax)
%set(gca,'YLim',[3.8,8.2],'YTick',4:8),box on
%set(gca,'Fontsize',FS_axis,'LineWidth',DL);fontname('Times New Roman')

% Memory CD8 T cells
%plot(tspan,squeeze(mean(Human_Mild(:,:,2))),'-','LineWidth',DL*2.5,'Color',[.2,.2,.2])
%plot(tspan,squeeze(mean(Human_Non(:,:,2))),'-','LineWidth',DL*2.5,'Color',[0.3,0.8,0.1])
%plot(tspan,squeeze(mean(Human_Severe(:,:,2))),'-','LineWidth',DL*2.5,'Color',[0.8,0,0.5])
%set(gca,'xlim',[-0.2,tmax],'XTick',0:2:tmax)
%set(gca,'YLim',[3.8,9.2],'YTick',4:9),box on
%set(gca,'Fontsize',FS_axis,'LineWidth',DL);fontname('Times New Roman')

% Cells (CD4)
%plot(tspan,squeeze(mean(Human_Mild(:,:,5))),'-','LineWidth',DL*2.5,'Color',[.2,.2,.2])
%plot(tspan,squeeze(mean(Human_Non(:,:,5))),'-','LineWidth',DL*2.5,'Color',[0.3,0.8,0.1])
%plot(tspan,squeeze(mean(Human_Severe(:,:,5))),'-','LineWidth',DL*2.5,'Color',[0.8,0,0.5])
%set(gca,'xlim',[-0.2,tmax],'XTick',0:2:tmax)
%set(gca,'YLim',[3.8,8.2],'YTick',4:8),box on
%set(gca,'Fontsize',FS_axis,'LineWidth',DL);fontname('Times New Roman')

% Cells (NK)
%plot(tspan,squeeze(mean(Human_Mild(:,:,4))),'-','LineWidth',DL*2.5,'Color',[.2,.2,.2])
%plot(tspan,squeeze(mean(Human_Non(:,:,4))),'-','LineWidth',DL*2.5,'Color',[0.3,0.8,0.1])
%plot(tspan,squeeze(mean(Human_Severe(:,:,4))),'-','LineWidth',DL*2.5,'Color',[0.8,0,0.5])
%set(gca,'xlim',[-0.2,tmax],'XTick',0:2:tmax)
%set(gca,'YLim',[1.8,5.2],'YTick',2:5),box on
%set(gca,'Fontsize',FS_axis,'LineWidth',DL);fontname('Times New Roman')


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Figure S6 - virtual patient features

load DigitalTwinFeatures.mat HFEM HFEMT HFFMT HFHM HFHMT HFNCT HFNMT HFVCT % RGB

[HSEM,HSEMT]=max(Human_Severe(RNS,:,6),[],2);
[HSHM,HSHMT]=max(Human_Severe(RNS,:,5),[],2);
[~,HSFMT]=max(Human_Severe(RNS,:,3),[],2);
[~,HSNMT]=max(Human_Severe(RNS,:,4),[],2);
HSVCT=zeros(1,length(RNS));
for i = RNS,HSVCT(i)=find(squeeze(Human_Severe(i,:,1)<3) & tspan>3,1,"first");end
HSNCT=zeros(1,length(RNS));
for i = RNS,HSNCT(i)=find(squeeze(Human_Severe(i,:,4)<log10(3)) & tspan>1.5,1,"first");end
HSHET=zeros(1,length(RNS));
for i = RNS,HSHET(i)=find(squeeze(Human_Severe(i,:,5)>4),1,"first");end
[HNEM,HNEMT]=max(Human_Non(RNN,:,6),[],2);
[HNHM,HNHMT]=max(Human_Non(RNN,:,5),[],2);
[~,HNFMT]=max(Human_Non(RNN,:,3),[],2);
[~,HNNMT]=max(Human_Non(RNN,:,4),[],2);
HNVCT=zeros(1,length(RNN));
for i = RNN,HNVCT(i)=find(squeeze(Human_Non(i,:,1)<3) & tspan>3,1,"first");end
HNNCT=zeros(1,length(RNN));
for i = RNN,HNNCT(i)=find(squeeze(Human_Non(i,:,4)<log10(3)) & tspan>1.5,1,"first");end
HNHET=zeros(1,length(RNN));
for i = RNN,HNHET(i)=find(squeeze(Human_Non(i,:,5)>4),1,"first");end
[HMEM,HMEMT]=max(Human_Mild(RNM,:,6),[],2);
[HMHM,HMHMT]=max(Human_Mild(RNM,:,5),[],2);
[~,HMFMT]=max(Human_Mild(RNM,:,3),[],2);
[~,HMNMT]=max(Human_Mild(RNM,:,4),[],2);
HMVCT=zeros(1,length(RNM));
for i = RNM,HMVCT(i)=find(squeeze(Human_Mild(i,:,1)<3) & tspan>3,1,"first");end
HMNCT=zeros(1,length(RNM));
for i = RNM,HMNCT(i)=find(squeeze(Human_Mild(i,:,4)<log10(3)) & tspan>1.5,1,"first");end
HMHET=zeros(1,length(RNM));
for i = RNM,HMHET(i)=find(squeeze(Human_Mild(i,:,5)>4),1,"first");end

xSize = 28; X=xSize; ySize = 12;xLeft = (xSize-xSize)/2; Y=ySize; yTop = (ySize-ySize)/2;
figure;set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
hold on;

%Fig S6A
subplot(2,3,1);hold on;set(gca,'Fontsize',FS_label);hold on;
% Virus Timing (d) vs CD8^+ T cell Peak Timing (d)
scatter(HMVCT./10,HMEMT./10,MS*0.5,[.2,.2,.2].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[.2,.2,.2].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA),hold on
scatter(HNVCT./10,HNEMT./10,MS*0.5,[0.3,0.8,0.1].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[0.3,0.8,0.1].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA)
scatter(HSVCT./10,HSEMT./10,MS*0.5,[0.8,0,0.5].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[0.8,0,0.5].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA)
plot(3.2:0.1:7.5,4.2:0.1:8.5,'k-')
plot(4:0.1:8.5,2:0.1:6.5,'k-')
for i = [1:4,6:9]
scatter(HFVCT(i)./100,HFEMT(i)./100,MS*0.5,RGB(i,:),'filled','d','MarkerEdgeColor','k','LineWidth',LW)
end
hold off, box on
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5)
xlim([2.9,8.6]),ylim([1.9,8.6])
set(gca,'XTick',3:8)
xlabel('Virus Clearance (dpi)','FontSize',SF)
ylabel('IFN-\gamma^+ CD8^+ T cell peak (dpi)','FontSize',SF)

%Fig S6B
subplot(2,3,2);hold on;set(gca,'Fontsize',FS_label);hold on;
% CD8^+ T cell Peak Timing (d) vs CD4^+ T cell Peak Timing (d)
scatter(HMEMT./10,HMHMT./10,MS*0.5,[.2,.2,.2].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[.2,.2,.2].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA),hold on
scatter(HNEMT./10,HNHMT./10,MS*0.5,[0.3,0.8,0.1].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[0.3,0.8,0.1].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA)
scatter(HSEMT./10,HSHMT./10,MS*0.5,[0.8,0,0.5].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[0.8,0,0.5].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA)
plot(3:0.1:7,2:0.1:6,'k-'),plot(3:0.1:7,4:0.1:8,'k-')
for i = [1:4,6:9]
scatter(HFEMT(i)./100,HFHMT(i)./100,MS*0.5,RGB(i,:),'filled','d','MarkerEdgeColor','k','LineWidth',LW)
end
hold off, box on
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5)
xlim([2.4,7.3]),ylim([1.9,8.1])
ylabel('IFN-\gamma^+ CD4^+ T cell peak (dpi)','FontSize',SF)
xlabel('IFN-\gamma^+ CD8^+ T cell peak (dpi)','FontSize',SF)

%Fig S6C
subplot(2,3,3);hold on;set(gca,'Fontsize',FS_label);hold on;
% Log_{10} CD8^+ T cell Peak vs Log_{10} CD4^+ T cell Peak
scatter(HMEM,HMHM,MS*0.5,[.2,.2,.2].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[.2,.2,.2].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA),hold on
scatter(HNEM,HNHM,MS*0.5,[0.3,0.8,0.1].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[0.3,0.8,0.1].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA)
scatter(HSEM,HSHM,MS*0.5,[0.8,0,0.5].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[0.8,0,0.5].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA)
plot(5.5:0.1:8.8,4.5:0.1:7.8,'k-'),plot(5.5:0.1:8.8,6.5:0.1:9.8,'k-')
for i = [1:4,6:9]
scatter(log10(HFEM(i)),log10(HFHM(i)),MS*0.5,RGB(i,:),'filled','d','MarkerEdgeColor','k','LineWidth',LW)
end
hold off, box on
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5)
xlim([4.9,9.1]),ylim([3.9,10.1])
ylabel('Log_{10} IFN-\gamma^+ CD4^+ T cell peak','FontSize',SF)
xlabel('Log_{10} IFN-\gamma^+ CD8^+ T cell peak','FontSize',SF)

%Fig S6D
subplot(2,3,4);hold on;set(gca,'Fontsize',FS_label);hold on;
% CD8^+ T cell Peak Timing (d) vs IFN-\gamma Peak Timing (d)
scatter(HMEMT./10,HMFMT./10,MS*0.5,[.2,.2,.2].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[.2,.2,.2].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA),hold on
scatter(HNEMT./10,HNFMT./10,MS*0.5,[0.3,0.8,0.1].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[0.3,0.8,0.1].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA)
scatter(HSEMT./10,HSFMT./10,MS*0.5,[0.8,0,0.5].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[0.8,0,0.5].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA)
plot(2.5:0.1:7,2.5:0.1:7,'k-')
for i = [1:4,6:9]
scatter(HFEMT(i)./100,HFFMT(i)./100,MS*0.5,RGB(i,:),'filled','d','MarkerEdgeColor','k','LineWidth',LW)
end
hold off, box on
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5)
xlim([1.9,7.2]),ylim([-0.1,7.1])
set(gca,'XTick',2:7)
ylabel('IFN-\gamma peak (dpi)','FontSize',SF)
xlabel('IFN-\gamma^+ CD8^+ T cell peak (dpi)','FontSize',SF)

%Fig S6E
subplot(2,3,5);hold on;set(gca,'Fontsize',FS_label);hold on;
% NK cell Peak Timing (d) vs NK cell clearance Timing (d)
scatter(HMNMT./10,HMNCT./10,MS*0.5,[.2,.2,.2].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[.2,.2,.2].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA),hold on
scatter(HNNMT./10,HNNCT./10,MS*0.5,[0.3,0.8,0.1].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[0.3,0.8,0.1].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA)
scatter(HSNMT./10,HSNCT./10,MS*0.5,[0.8,0,0.5].*( 0.75 ),"filled",'o','MarkerEdgeAlpha',MA*3,'MarkerEdgeColor',[0.8,0,0.5].*( 0.75 ),'LineWidth',LW,'MarkerFaceAlpha',MA)
plot([1.4,1.4],[1.5,6],'k-'),plot([2.7,2.7],[1.5,6],'k')
for i = [1:4,6:9]
scatter(HFNMT(i)./100,HFNCT(i)./100,MS*0.5,RGB(i,:),'filled','d','MarkerEdgeColor','k','LineWidth',LW)
end
hold off, box on
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5)
xlim([0.9,3.1]),ylim([1.9,6.1])
set(gca,'XTick',1:0.5:3,'YTick',2:6,'XTickLabelRotation',0)
set(gca,'xticklabel',num2str(get(gca,'xtick')','%.1f'));
ylabel('IFN-\gamma^+ NK cell clearance (dpi)','FontSize',SF)
xlabel('IFN-\gamma^+ NK cell peak (dpi)','FontSize',SF)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Figure S5 - Virtual patient cohorts
MaxS = 10.^squeeze(max(Human_Severe(RNS,:,:),[],1))';MinS = 10.^squeeze(min(Human_Severe(RNS,:,:),[],1))';
MaxN = 10.^squeeze(max(Human_Non(RNN,:,:),[],1))';MinN = 10.^squeeze(min(Human_Non(RNN,:,:),[],1))';
MaxM = 10.^squeeze(max(Human_Mild(RNM,:,:),[],1))';MinM = 10.^squeeze(min(Human_Mild(RNM,:,:),[],1))';
tmax = 10;

SF=16;MS=150;LW=1;MA=0.2;

xSize = 21; X=xSize; ySize = 18;xLeft = (xSize-xSize)/2; Y=ySize; yTop = (ySize-ySize)/2;
figure;set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
hold on;

subplot(3,3,1);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S5A Virus
fill([tspan, flip(tspan)], [log10(max(1,MaxM(1,:))), flip(log10(max(1,MinM(1,:))))], [.2,.2,.2],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[.2,.2,.2],'LineWidth',2,'Marker','none'),hold on
fill([tspan, flip(tspan)], [log10(max(1,MaxN(1,:))), flip(log10(max(1,MinN(1,:))))], [0.3,0.8,0.1],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.3,0.8,0.1],'LineWidth',2,'Marker','none')
fill([tspan, flip(tspan)], [log10(max(1,MaxS(1,:))), flip(log10(max(1,MinS(1,:))))], [0.8,0,0.5],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.8,0,0.5],'LineWidth',2,'Marker','none')
ylim([-0.2,9.2]),xlim([-0.2,tmax]),xlabel('Time (d)'),box on
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5,'XTick',0:2:tmax,'XTickLabelRotation',0),hold off
xlabel('Time (d)','FontSize',SF)
ylabel('Log_{10} Virus (copies/ml)','FontSize',SF)

subplot(3,3,2);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S5B IFNg
fill([tspan, flip(tspan)], [log10(max(1,MaxM(3,:))), flip(log10(max(1,MinM(3,:))))], [.2,.2,.2],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[.2,.2,.2],'LineWidth',2,'Marker','none'),hold on
fill([tspan, flip(tspan)], [log10(max(1,MaxN(3,:))), flip(log10(max(1,MinN(3,:))))], [0.3,0.8,0.1],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.3,0.8,0.1],'LineWidth',2,'Marker','none')
fill([tspan, flip(tspan)], [log10(max(1,MaxS(3,:))), flip(log10(max(1,MinS(3,:))))], [0.8,0,0.5],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.8,0,0.5],'LineWidth',2,'Marker','none')
ylim([-0.3,10.3]),xlim([-0.2,tmax]),xlabel('Time (d)'),box on
set(gca,'YTick',0:2:10)
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5,'XTick',0:2:tmax,'XTickLabelRotation',0),hold off
xlabel('Time (d)','FontSize',SF)
ylabel('Log_{10} IFN-\gamma (pg)','FontSize',SF)

subplot(3,3,3);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S5C Cells (Memory)
fill([tspan, flip(tspan)], [log10(max(1,MaxM(2,:))), flip(log10(max(1,MinM(2,:))))], [.2,.2,.2],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[.2,.2,.2],'LineWidth',2,'Marker','none'),hold on
fill([tspan, flip(tspan)], [log10(max(1,MaxN(2,:))), flip(log10(max(1,MinN(2,:))))], [0.3,0.8,0.1],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.3,0.8,0.1],'LineWidth',2,'Marker','none')
fill([tspan, flip(tspan)], [log10(max(1,MaxS(2,:))), flip(log10(max(1,MinS(2,:))))], [0.8,0,0.5],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.8,0,0.5],'LineWidth',2,'Marker','none')
ylim([4.9,10.3]),xlim([-0.2,tmax]),xlabel('Time (d)'),box on
set(gca,'YTick',5:10)
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5,'XTick',0:2:tmax,'XTickLabelRotation',0),hold off
xlabel('Time (d)','FontSize',SF)
ylabel('Log_{10} Memory T cells','FontSize',SF)

subplot(3,3,4);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S5D Cells (NK)
fill([tspan, flip(tspan)], [log10(max(1,MaxM(4,:))), flip(log10(max(1,MinM(4,:))))], [.2,.2,.2],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[.2,.2,.2],'LineWidth',2,'Marker','none'),hold on
fill([tspan, flip(tspan)], [log10(max(1,MaxN(4,:))), flip(log10(max(1,MinN(4,:))))], [0.3,0.8,0.1],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.3,0.8,0.1],'LineWidth',2,'Marker','none')
fill([tspan, flip(tspan)], [log10(max(1,MaxS(4,:))), flip(log10(max(1,MinS(4,:))))], [0.8,0,0.5],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.8,0,0.5],'LineWidth',2,'Marker','none')
ylim([-0.2,8.2]),xlim([-0.2,tmax]),xlabel('Time (d)'),box on
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5,'XTick',0:2:tmax,'XTickLabelRotation',0),hold off
xlabel('Time (d)','FontSize',SF)
ylabel('Log_{10} IFN-\gamma^+ NK cells','FontSize',SF)

subplot(3,3,5);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S5E Cells (CD4)
fill([tspan, flip(tspan)], [log10(max(1,MaxM(5,:))), flip(log10(max(1,MinM(5,:))))], [.2,.2,.2],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[.2,.2,.2],'LineWidth',2,'Marker','none'),hold on
fill([tspan, flip(tspan)], [log10(max(1,MaxN(5,:))), flip(log10(max(1,MinN(5,:))))], [0.3,0.8,0.1],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.3,0.8,0.1],'LineWidth',2,'Marker','none')
fill([tspan, flip(tspan)], [log10(max(1,MaxS(5,:))), flip(log10(max(1,MinS(5,:))))], [0.8,0,0.5],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.8,0,0.5],'LineWidth',2,'Marker','none')
ylim([-0.3,10.3]),xlim([-0.2,tmax]),xlabel('Time (d)'),box on
set(gca,'YTick',0:2:10)
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5,'XTick',0:2:tmax,'XTickLabelRotation',0),hold off
xlabel('Time (d)','FontSize',SF)
ylabel('Log_{10} IFN-\gamma^+ T cells','FontSize',SF)

subplot(3,3,6);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S5F Cells (CD8)
fill([tspan, flip(tspan)], [log10(max(1,MaxM(6,:))), flip(log10(max(1,MinM(6,:))))], [.2,.2,.2],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[.2,.2,.2],'LineWidth',2,'Marker','none'),hold on
fill([tspan, flip(tspan)], [log10(max(1,MaxN(6,:))), flip(log10(max(1,MinN(6,:))))], [0.3,0.8,0.1],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.3,0.8,0.1],'LineWidth',2,'Marker','none')
fill([tspan, flip(tspan)], [log10(max(1,MaxS(6,:))), flip(log10(max(1,MinS(6,:))))], [0.8,0,0.5],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.8,0,0.5],'LineWidth',2,'Marker','none')
ylim([3.7,10.3]),xlim([-0.2,tmax]),xlabel('Time (d)'),box on
set(gca,'YTick',4:2:10)
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5,'XTick',0:2:tmax,'XTickLabelRotation',0),hold off
xlabel('Time (d)','FontSize',SF)
ylabel('Log_{10} IFN-\gamma^+ T cells','FontSize',SF)


subplot(3,3,7);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S5G Production
fill([tspan, flip(tspan)], [log10(max(1,MaxM(10,:))), flip(log10(max(1,MinM(10,:))))], [.2,.2,.2],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[.2,.2,.2],'LineWidth',2,'Marker','none'),hold on
fill([tspan, flip(tspan)], [log10(max(1,MaxN(10,:))), flip(log10(max(1,MinN(10,:))))], [0.3,0.8,0.1],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.3,0.8,0.1],'LineWidth',2,'Marker','none')
fill([tspan, flip(tspan)], [log10(max(1,MaxS(10,:))), flip(log10(max(1,MinS(10,:))))], [0.8,0,0.5],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.8,0,0.5],'LineWidth',2,'Marker','none')
xlabel('Time (d)'),xlim([-0.2,tmax]),box on,ylim([-0.2,12.2])
set(gca,'YTick',0:2:12)
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5,'XTick',0:2:tmax,'XTickLabelRotation',0)
xlabel('Time (d)','FontSize',SF)
ylabel('Log_{10} IFN-\gamma Production (pg)','FontSize',SF)

subplot(3,3,8);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig S5H Uptake
fill([tspan, flip(tspan)], [log10(max(1,MaxM(9,:))), flip(log10(max(1,MinM(9,:))))], [.2,.2,.2],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[.2,.2,.2],'LineWidth',2,'Marker','none'),hold on
fill([tspan, flip(tspan)], [log10(max(1,MaxN(9,:))), flip(log10(max(1,MinN(9,:))))], [0.3,0.8,0.1],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.3,0.8,0.1],'LineWidth',2,'Marker','none')
fill([tspan, flip(tspan)], [log10(max(1,MaxS(9,:))), flip(log10(max(1,MinS(9,:))))], [0.8,0,0.5],'LineStyle','-','FaceAlpha',0.05,'EdgeColor',[0.8,0,0.5],'LineWidth',2,'Marker','none')
xlabel('Time (d)'),xlim([-0.2,tmax]),box on,ylim([-0.2,12.2])
set(gca,'YTick',0:2:12)
fontname('Times New Roman'),set(gca,"FontSize",SF,"LineWidth",LW/1.5,'XTick',0:2:tmax,'XTickLabelRotation',0)
xlabel('Time (d)','FontSize',SF)
ylabel('Log_{10} IFN-\gamma Uptake (pg)','FontSize',SF)
hold off


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Figure 3A
SF=16;MS=150;LW=1;MA=0.2;

% Parameter Changes
NumTests = NumHParPats;
RGB = patient_colors;
T0_vals=repmat(1e7,NumTests,1);
ParaTests = repmat(DataSets{4,1},NumTests,1);
ParaTests(:,[end-1,end-3,3,1,2,4:9,end-4]) = HumanPara(:,[2,3,7:11,16:end,14]); % not fitting numlinks
BestMouseFit = DataSets{6,1};

for i = 1:NumTests
    ParaTests(i,DataSets{5,1}) = AllHumanFits{i}(1,2:end);
    ParaTests(i,13:16) = ParaTests(i,13:16).*ParaTests(i,17:20)./BestMouseFit(17:20);
    T0_vals(i) = ParaTests(i,end-3).*1;
end
ParaTests(:,32) = 10.^(log10(ParaTests(:,32)) + (log10(ParaTests(:,6))-0.971).*1);
ParaTests(:,33) = 10.^(log10(ParaTests(:,33)) + (log10(ParaTests(:,6))-0.971).*1);
ParaTests(:,28) = 10.^(log10(ParaTests(:,28)) + ((log10(ParaTests(:,8))- -1.6638)+ (log10(ParaTests(:,6))-0.971)).*0.5);
ParaTests(:,25) = 10.^(log10(ParaTests(:,25)) + ((log10(ParaTests(:,8))- -1.6638)+ (log10(ParaTests(:,6))-0.971)).*0.5);
ParaTests(:,[24,26,31,34]) = 10.^(log10(ParaTests(:,[24,26,31,34])) + 1.5 + log10(ParaTests(:,20))-3.785);
ParaTests(:,[29,30]) = 10.^(log10(ParaTests(:,[29,30])) + (log10(ParaTests(:,17))-0.1627).*0.75);

% Defining initial conditions and parameters for the model
I10=75;
tmax = 10;
tspan = 0:0.01:tmax; tsL=length(tspan);

% predefining storage
Vbest=zeros(NumTests,tsL);ALIbest=zeros(NumTests,tsL);
Eg8best=zeros(NumTests,tsL);Eg4best=zeros(NumTests,tsL);
Ngbest=zeros(NumTests,tsL);Fgbest=zeros(NumTests,tsL);
Mbest=zeros(NumTests,tsL);
I1best=zeros(NumTests,tsL);I2best=zeros(NumTests,tsL);
Binding=zeros(NumTests,tsL);Production=zeros(NumTests,tsL);

% simulate
for i = 1:NumTests
    NumLink = round(ParaTests(i,end-4));
    n=17;num1=NumLink;num2=2+round(ParaTests(i,end-4));n2=n+num1+num2;
    lags=ParaTests(i,[9,12]);
    % tic
    sol=dde23(@(t,x,z) DDE_IFNg_Human(t,x,z,ParaTests(i,:),n,num1,num2),lags,@(t) history(t,T0_vals(i),I10,0,n2),[0 tmax]);
    E8star=ParaTests(i,end-1);
    % toc
    Ys = deval(sol, tspan)';
    Eg8best(i,:) = Ys(:,7)+HumanPara(i,1);
    Eg4best(i,:) = Ys(:,n+num1);
    Ngbest(i,:) = Ys(:,8);
    Fgbest(i,:) = Ys(:,9)+Ys(:,10)+Ys(:,11);
    Vbest(i,:) = Ys(:,4);
    Mbest(i,:) = Ys(:,6)+E8star;
    I1best(i,:) = Ys(:,2);
    I2best(i,:) = Ys(:,3);
    ALIbest(i,:) = cumsum(Ys(:,3)).*(tspan(2)-tspan(1));
    Binding(i,:) = Ys(:,n+num1+1)+Ys(:,n+num1+2)+Ys(:,n+num1+3)-Ys(:,9)-Ys(:,10)-Ys(:,11);
    Production(i,:) = Ys(:,8).*(ParaTests(i,21)./(ParaTests(i,22)+Ys(:,n+num1))) + ...
            Ys(:,n+num1).*(ParaTests(i,25).*Ys(:,n+num1)./(ParaTests(i,26)+Ys(:,n+num1))) + ...
            Ys(:,7).*(ParaTests(i,27).*Ys(:,3).*Ys(:,n+num1)./(ParaTests(i,24)+Ys(:,n+num1))+ParaTests(i,28).*(Ys(:,7))./(ParaTests(i,26)+Ys(:,7)));
end
% % save human simulations and CAUC I2
HumanFit = cat(3,Vbest,Fgbest,Mbest,Ngbest,Eg4best,Eg8best,I1best,I2best,Binding,Production); % V,F,M,N,H,E,I1,I2,B,P
% save Human_Fitting_And_VPC/MildHumanSimulations.mat HumanFit tspan
% save Human_Fitting_And_VPC/MildHumanSeverities.mat ALIbest

% Plotting
MS=12;
xSize = 28; X=xSize; ySize = 11;xLeft = (xSize-xSize)/2; Y=ySize; yTop = (ySize-ySize)/2;
figure;set(gcf,'PaperPosition',[xLeft yTop xSize ySize]);set(gcf,'Position',[X Y xSize*50 ySize*55]);
hold on;

subplot(2,4,2);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3A virus
for i=[1:3,6,7,9],plot(tspan,log10(max(1,Vbest(i,:))),'-','LineWidth',DL*1,'Color',i/30+0.4.*ones(1,3)),end
i=4;plot(0:7,squeeze(AllPatientData(i,:,1)),'k^','LineWidth',1,'MarkerSize',MS,'MarkerFaceColor',RGB(i,:))
i=8;plot(0:7,squeeze(AllPatientData(i,:,1)),'k^','LineWidth',1,'MarkerSize',MS,'MarkerFaceColor',RGB(i,:))
i=4;plot(tspan,log10(max(1,Vbest(i,:))),'-','LineWidth',DL*1,'Color',RGB(i,:))
i=8;plot(tspan,log10(max(1,Vbest(i,:))),'-','LineWidth',DL*1,'Color',RGB(i,:))
ylim([-0.2,8.2])
set(gca,'FontSize',FS_axis,'xlim',[-0.4,9],'XTick',0:2:8,'XTickLabelRotation',0,'LineWidth',1);box on
fontname('Times New Roman')
xlabel('Time (d)','FontSize',FS_axis)
ylabel('Log_{10} Virus (copies/ml)','FontSize',FS_axis)

subplot(2,4,6);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3A CD8
for i=[1:3,6,7,9],plot(tspan,log10(max(1,Eg8best(i,:))),'-','LineWidth',DL*1,'Color',i/30+0.4.*ones(1,3)),end
i=4;plot(0:7,squeeze(AllPatientData(i,:,2)),'ko','LineWidth',DL,'MarkerSize',MS,'MarkerFaceColor',RGB(i,:))
i=8;plot(0:7,squeeze(AllPatientData(i,:,2)),'ko','LineWidth',DL,'MarkerSize',MS,'MarkerFaceColor',RGB(i,:))
i=4;plot(tspan,log10(max(1,Eg8best(i,:))),'-','LineWidth',DL*1,'Color',RGB(i,:))
i=8;plot(tspan,log10(max(1,Eg8best(i,:))),'-','LineWidth',DL*1,'Color',RGB(i,:))
set(gca,'FontSize',FS_axis,'xlim',[-0.4,9],'XTick',0:2:8,'XTickLabelRotation',0,'LineWidth',1,'YLim',[3.8,8.2],'YTick',4:8);box on
fontname('Times New Roman')
xlabel('Time (d)','FontSize',FS_axis)
ylabel('Log_{10} CD8^+ T cells','FontSize',FS_axis)

subplot(2,4,3);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3A CD8 memory
for i=[1:3,6,7,9],plot(tspan,log10(max(1,Mbest(i,:))),'-','LineWidth',DL*0.75,'Color',i/30+0.4.*ones(1,3)),end
i=4;plot(0:7,squeeze(AllPatientData(i,:,4)),'ks','LineWidth',DL,'MarkerSize',MS,'MarkerFaceColor',RGB(i,:))
i=8;plot(0:7,squeeze(AllPatientData(i,:,4)),'ks','LineWidth',DL,'MarkerSize',MS,'MarkerFaceColor',RGB(i,:))
i=4;plot(tspan,log10(max(1,Mbest(i,:))),'-','LineWidth',DL*1,'Color',RGB(i,:))
i=8;plot(tspan,log10(max(1,Mbest(i,:))),'-','LineWidth',DL*1,'Color',RGB(i,:))
set(gca,'FontSize',FS_axis,'xlim',[-0.4,9],'XTick',0:2:8,'XTickLabelRotation',0,'LineWidth',1,'YLim',[3.8,8.2],'YTick',4:8);box on
fontname('Times New Roman')
xlabel('Time (d)','FontSize',FS_axis)
ylabel('Log_{10} Memory T cells','FontSize',FS_axis)

subplot(2,4,4);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3A IFNg
yyaxis left
i=4;plot(0:7,squeeze(AllPatientData(i,:,5)),'kd','LineWidth',DL,'MarkerSize',MS,'MarkerFaceColor',RGB(i,:))
i=8;plot(0:7,squeeze(AllPatientData(i,:,5)),'kd','LineWidth',DL,'MarkerSize',MS,'MarkerFaceColor',RGB(i,:))
ylim(([-0.2,5.2]-scalingN2(2))./scalingN2(1))
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
set(gca,'FontSize',FS_axis,'LineWidth',1);box on
fontname('Times New Roman')
ylabel('Log_{10} IFN-\gamma (pg/ml)','FontSize',SF)
yyaxis right
for i=[1:3,6,7,9],plot(tspan,log10(max(1,Fgbest(i,:)+10^(scalingN2(1)*AllPatientData(i,1,5)+scalingN2(2)))),'-','LineWidth',DL*0.75,'Color',i/30+0.4.*ones(1,3)),end
i=4;plot(tspan,log10(max(1,Fgbest(i,:)+10^(scalingN2(1)*AllPatientData(i,1,5)+scalingN2(2)))),'-','LineWidth',DL*1,'Color',RGB(i,:))
i=8;plot(tspan,log10(max(1,Fgbest(i,:)+10^(scalingN2(1)*AllPatientData(i,1,5)+scalingN2(2)))),'-','LineWidth',DL*1,'Color',RGB(i,:))
set(gca,'FontSize',FS_axis,'xlim',[-0.4,9],'XTick',0:2:8,'XTickLabelRotation',0,'LineWidth',1,'YLim',[-0.2,5.2],'YTick',0:5);box on
ax=gca;ax.YAxis(1).Color=[0,0,0];ax.YAxis(2).Color=[0,0,0];
fontname('Times New Roman')
xlabel('Time (d)','FontSize',FS_axis)
ylabel('Log_{10} IFN-\gamma (pg)','FontSize',FS_axis)
ax=gca;
ax.YAxis(2).Label.Rotation=270;
ax.YAxis(2).Label.VerticalAlignment='bottom';

subplot(2,4,5);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3A IFNg NK cells
for i=[1:3,6,7,9],plot(tspan,log10(max(1,Ngbest(i,:))),'-','LineWidth',DL*0.75,'Color',i/30+0.4.*ones(1,3)),end
i=4;plot(tspan,log10(max(1,Ngbest(i,:))),'-','LineWidth',DL*1,'Color',RGB(i,:))
i=8;plot(tspan,log10(max(1,Ngbest(i,:))),'-','LineWidth',DL*1,'Color',RGB(i,:))
set(gca,'FontSize',FS_axis,'xlim',[-0.4,9],'XTick',0:2:8,'XTickLabelRotation',0,'LineWidth',1,'YLim',[1.8,6.2],'YTick',2:6);box on
fontname('Times New Roman')
xlabel('Time (d)','FontSize',FS_axis)
ylabel('Log_{10} IFN-\gamma^+ NK cells','FontSize',FS_axis)

subplot(2,4,7);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3A IFNg production
for i=[1:3,6,7,9],plot(tspan,log10(max(1,Production(i,:))),'-','LineWidth',DL*0.75,'Color',i/30+0.4.*ones(1,3)),end
i=4;plot(tspan,log10(max(1,Production(i,:))),'-','LineWidth',DL*1,'Color',RGB(i,:))
i=8;plot(tspan,log10(max(1,Production(i,:))),'-','LineWidth',DL*1,'Color',RGB(i,:))
set(gca,'FontSize',FS_axis,'xlim',[-0.4,9],'XTick',0:2:8,'XTickLabelRotation',0,'LineWidth',1,'YLim',[-0.2,7.2],'YTick',0:7);box on
fontname('Times New Roman')
xlabel('Time (d)','FontSize',FS_axis)
ylabel('Log_{10} IFN-\gamma Production (pg)','FontSize',FS_axis)

subplot(2,4,8);hold on;set(gca,'Fontsize',FS_label);hold on;
% Fig 3A IFNG uptake 
for i=[1:3,6,7,9],plot(tspan,log10(max(1,Binding(i,:))),'-','LineWidth',DL*0.75,'Color',i/30+0.4.*ones(1,3)),end
i=4;plot(tspan,log10(max(1,Binding(i,:))),'-','LineWidth',DL*1,'Color',RGB(i,:))
i=8;plot(tspan,log10(max(1,Binding(i,:))),'-','LineWidth',DL*1,'Color',RGB(i,:))
set(gca,'FontSize',FS_axis,'xlim',[-0.4,9],'XTick',0:2:8,'XTickLabelRotation',0,'LineWidth',1,'YLim',[-0.2,7.2],'YTick',0:7);box on
fontname('Times New Roman')
xlabel('Time (d)','FontSize',FS_axis)
ylabel('Log_{10} IFN-\gamma Uptake (pg)','FontSize',FS_axis)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Figure S4: additional human patients
MS=12;LW=3;SF=20;
figure(1006)
tiledlayout(6,3,'TileSpacing','tight','Padding','tight')
ivals = [1:3,6:7,9];
for i = 1:length(ivals)
% Virus
nexttile((i-1)*3+1), hold on
plot(0:7,squeeze(AllPatientData(ivals(i),:,1)),'k^','LineWidth',LW*0.5,'MarkerSize',MS,'MarkerFaceColor',RGB(ivals(i),:))
plot(tspan,log10(max(1,Vbest(ivals(i),:))),'-','LineWidth',LW,'Color',RGB(ivals(i),:))
ylabel('Log_{10} Virus (copies/ml)'),ylim([-0.4,8.2]),set(gca,'xlim',[-0.5,tmax+0.2],'Xtick',0:2:tmax),xlabel('Time (d)')
set(gca,'FontSize',SF,'XTickLabelRotation',0,'LineWidth',LW*0.4),fontname('Times New Roman'),box on
% Cells
nexttile((i-1)*3+2), hold on
plot(0:7,squeeze(AllPatientData(ivals(i),:,2)),'ko','LineWidth',LW*0.5,'MarkerSize',MS,'MarkerFaceColor',RGB(ivals(i),:))
plot(0:7,squeeze(AllPatientData(ivals(i),:,4)),'ks','LineWidth',LW*0.5,'MarkerSize',MS,'MarkerFaceColor',RGB(ivals(i),:).*0.8)
plot(tspan,log10(max(1,Eg8best(ivals(i),:))),'-','LineWidth',LW,'Color',RGB(ivals(i),:))
plot(tspan,log10(max(1,Mbest(ivals(i),:))),'-.','LineWidth',LW,'Color',RGB(ivals(i),:).*0.8)
ylabel('Log_{10} CD8^+ T cells'),ylim([3.8,8.2]),set(gca,'xlim',[-0.5,tmax+0.2],'Xtick',0:2:tmax),xlabel('Time (d)')
set(gca,'FontSize',SF,'XTickLabelRotation',0,'LineWidth',LW*0.4),fontname('Times New Roman'),box on
% IFNg
nexttile((i-1)*3+3), hold on
yyaxis left
plot(0:7,squeeze(AllPatientData(ivals(i),:,5)),'kd','LineWidth',LW*0.5,'MarkerSize',MS,'MarkerFaceColor',RGB(ivals(i),:))
ylim(([-0.2,4.8]-scalingN2(2))./scalingN2(1))
ylabel('Log_{10} Serum (pg/ml)')
set(gca,'yticklabel',num2str(get(gca,'ytick')','%.1f'));
set(gca,'FontSize',SF),fontname('Times New Roman')
yyaxis right
plot(tspan,log10(Fgbest(ivals(i),:)+10^(scalingN2(1)*AllPatientData(ivals(i),1,5)+scalingN2(2))),'-','LineWidth',LW,'Color','k')%scaling.*
plot(tspan,log10(Fgbest(ivals(i),:)),'-','LineWidth',LW,'Color',RGB(ivals(i),:))
ylabel('Log_{10} IFN-\gamma (pg)','Rotation',270),ylim([-0.2,4.8]),set(gca,'xlim',[-0.5,tmax+0.2],'Xtick',0:2:tmax)
ax=gca;ax.YAxis(1).Color='k';ax.YAxis(2).Color=RGB(ivals(i),:);xlabel('Time (d)')
set(gca,'FontSize',SF,'XTickLabelRotation',0,'LineWidth',LW*0.4),fontname('Times New Roman'),box on
end

% Mild Human Data Comparison - Data for Figure S6
[HFEM,HFEMT]=max(Eg8best,[],2);
[HFHM,HFHMT]=max(Eg4best,[],2);
[~,HFFMT]=max(Fgbest,[],2);
[~,HFNMT]=max(Ngbest,[],2);
HFVCT=zeros(1,11);
for i = 1:11,HFVCT(i)=find(squeeze(Vbest(i,:)<1e3) & tspan>3,1,"first");end
HFNCT=zeros(1,11);
for i = 1:11,HFNCT(i)=find(squeeze(Ngbest(i,:)<3) & tspan>1.5,1,"first");end
% save DigitalTwinFeatures.mat HFEM HFEMT HFHM HFHMT HFFMT HFNMT HFVCT HFNCT


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% history function
function x0 = history(t,T0,I10,AM0,n2)
if t<0
x0=[T0 0 zeros(1,9) AM0 0 0 0 AM0 AM0 zeros(1,n2-17)];
else
x0=[T0 I10 zeros(1,9) AM0 0 0 0 AM0 AM0 zeros(1,n2-17)];
end

end


%% ------------------------------------------------------------------------
%  The IFN-gamma Paradox: Mechanistic Modeling Uncouples Cytokine Abundance
%  from Influenza Pathogenesis
%  Jeynes-Smith et al. | Last updated: 06 December 2026
% -------------------------------------------------------------------------