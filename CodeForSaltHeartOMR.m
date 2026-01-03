clear variables
close all


for i = 1:17
    Figure1{1}{i} = ['I:\RawData\Figure1\HeartandOMR\',sprintf('Fish%1d',i)];
end

for i = 1:16
    Figure3_prop{1}{i} = ['I:\RawData\Figure3\Propranolol\Control\',sprintf('Fish%1d',i)];
end
for i = 1:16
    Figure3_prop{2}{i} = ['I:\RawData\Figure3\Propranolol\Experiment\',sprintf('Fish%1d',i)];
end

for i = 1:6
    Figure3_PGablation{1}{i} = ['I:\RawData\Figure3\Ablations\Pregang\Sham\',sprintf('Fish%1d',i)];
end
for i = 1:4
    Figure3_PGablation{2}{i} = ['I:\RawData\Figure3\Ablations\Pregang\Experiment\',sprintf('Fish%1d',i)];
end


for i = 1:5
    Figure3_VNAblation{1}{i} = ['I:\RawData\Figure3\Ablations\VagusNerve\Sham\',sprintf('Fish%1d',i)];
end
for i = 1:5
    Figure3_VNAblation{2}{i} = ['I:\RawData\Figure3\Ablations\VagusNerve\Experiment\',sprintf('Fish%1d',i)];
end

for i = 1:4
    Figure3_APAblation{1}{i} = ['I:\RawData\Figure3\Ablations\AreaPostrema\Sham\',sprintf('Fish%1d',i)];
end
for i = 1:8
    Figure3_APAblation{2}{i} = ['I:\RawData\Figure3\Ablations\AreaPostrema\Experiment\',sprintf('Fish%1d',i)];
end

for i = 1:6
    Figure4_Hyperoxia{1}{i} = ['I:\RawData\Figure4\HyperoxiaSaltOMR\',sprintf('Fish%1d',i)];
end

%% Raw
CMap = [0,0,0;1,0,0];
CMap3 = [0.7,0.7,0.7;1,0.8,0.8];
AllData = [];
BOMRThresh = 0.0;
HR_low = 2;
HR_high = 3.5;
most = 88; %normally 88
drug = input('Treatment:')
for exp =1:2
    AllFishDOD{exp} = [];
    usePaths = NodoseAb2{exp};
    BaseLineOMR{exp} = [];
    HR_omrprob = [];
    HRHist = [];
    TSS_omrprob = [];
    LatencyTSS = [];
    LatencyHR = [];
    RasterMap{exp} = [];
    HR_right_correct = [];
    HR_left_correct = [];
    HR_right_total = [];
    HR_left_total = [];
    AllSaltTriggersFill = [];
    figure(1)
    hold on
    for fish = 1:length(usePaths)
        load([usePaths{fish},'HeartData.mat'])
        try
            load([usePaths{fish},'ODs.mat'])
        end
        Early = sort(HeartData.HR(1:1000));
        BaselineHR = 0;%Early(250);
         HeartData.OMR.HR = [];
         BoutTimes = HeartData.TailTime(HeartData.LS);
         Latency = [];
         RasterMap{exp}(fish,:) = HeartData.OMR.DidStruggle(1:20);
         if exist('ODs')
         dOD = nan(1,16);
         for R = 1:16
             if ~isempty(AllBeats2{R})
                 ChangeOD = AllBeats2{R}-min(AllBeats2{R}(:,15:28),[],2);
                 if size(ChangeOD,1) > 40
                    dOD(R) = nanmedian(max(ChangeOD(:,30:35),[],2));
                 else
                     dOD(R) = nan;
                 end
                 normChangeOD = ChangeOD;%/dOD(8);
                 allMeanBeats{R,exp}(fish,:) = nanmedian(normChangeOD,1);
             else                 
                 allMeanBeats{R,exp}(fish,:) = nan(1,51);
             end
             
             AllFishDOD{exp}(fish,:) = dOD;
         end
         end
        for i = 2:length(HeartData.OMR.Time)
           HRstart = find((60*HeartData.BTs)>HeartData.OMR.Time(i),1);
           HeartData.OMR.HR(i) = nanmean(HeartData.HR((HRstart-5):(HRstart)))-BaselineHR;
           if exist('ODs')
           if HRstart < length(ChamberFill)
                HeartData.OMR.FillV(i) = nanmean(ChamberFill((HRstart-5):(HRstart)));
           end
           end
           TsinceS = HeartData.OMR.Time(i) - HeartData.Salt.Time;
           TsinceS(TsinceS < 0)= [];
           if isempty(TsinceS)
               HeartData.OMR.TimeSinceSalt(i) = nan;
           else
               HeartData.OMR.TimeSinceSalt(i) = min(TsinceS);
           end
           OMRBout = BoutTimes(find(BoutTimes >HeartData.OMR.Time(i),1));
           if ~isempty(OMRBout)
            Latency(i) = OMRBout - HeartData.OMR.Time(i);
           else
               Latency(i) = NaN;
           end
           if Latency(i) > 15
               Latency(i) = NaN;
           end
        end
       
        scatter(HeartData.OMR.HR,Latency)
        EdgeNo = 8;
        [HeartData.OMR.discHR,edges] = discretize(HeartData.OMR.HR,1:.2:HR_high );
        [HeartData.OMR.discTSS,edges2] = discretize(HeartData.OMR.TimeSinceSalt,[0:30:350]);

        for i = 1:(length(edges)-1)
            tmp = HeartData.OMR.DidStruggle(HeartData.OMR.discHR == i);
            %% FIX DIRECTIONS
            directions = HeartData.OMR.Direction(HeartData.OMR.discHR == i);
            responses = HeartData.OMR.Response(HeartData.OMR.discHR == i);
            LeftCorrect = (directions == -90) & (responses == 1);
            RightCorrect = (directions == 90) & (responses == -1);
            LeftWrong = (directions == -90) & (responses == -1);
            RightWrong = (directions == 90) & (responses == 1);
            HR_right_correct(fish,i) = (sum(RightCorrect));
            HR_right_total(fish,i) = (sum(RightCorrect)+sum(RightWrong));
            HR_left_correct(fish,i) = (sum(LeftCorrect));
            HR_left_total(fish,i) = (sum(LeftCorrect)+sum(LeftWrong));
           
            if length(tmp) > 2
                HR_omrprob(fish,i) = sum(tmp)/length(tmp);
                LatencyHR(fish,i) = nanmean(Latency(HeartData.OMR.discHR == i));
            else
                
                HR_omrprob(fish,i) = NaN;
                LatencyHR(fish,i) = NaN;
            end
            HRHist(fish,i) = sum((HeartData.OMR.discHR == i))/length((HeartData.OMR.discHR == i));
            %LatencyHR(fish,i) = nanmean(Latency(HeartData.OMR.discHR == i));
        end
        preomr = [0;0];
        %preomrl = [];
        postomr = [0;0];
        %postmorl = [];
        for i = 1:(length(edges2)-1)
            tmp = HeartData.OMR.DidStruggle(HeartData.OMR.discTSS == i);
            TSS_omrprob(fish,i) = sum(tmp)/length(tmp);
            if i <4
                preomr(1) = preomr(1) + sum(tmp);
                preomr(2) =preomr(2) + length(tmp);
            end
            
            if i >8
                postomr(1) = postomr(1) + sum(tmp);
                postomr(2) =postomr(2) + length(tmp);
            end
            TSSHist(fish,i) = nansum((HeartData.OMR.discHR == i))/length((HeartData.OMR.discHR == i));
            LatencyTSS(fish,i) = nanmean(Latency(HeartData.OMR.discTSS == i));
        end
        preomrp = preomr(1)/preomr(2);
        postomrp = postomr(1)/postomr(2);
        OMRSuppression{exp}(fish) = (preomrp-postomrp);%/postomrp;
        BaseLineOMR{exp}(fish) = nanmean(HeartData.OMR.DidStruggle(isnan(HeartData.OMR.discTSS)));
        OMRSuppression2{exp}(fish) = (preomrp-BaseLineOMR{exp}(fish));%/BaseLineOMR{exp}(fish);
    end
    
    HR_omrprob(:,sum(~isnan(HR_omrprob),1)<2) = NaN; % FIX THIS THRESHOLD FOR HIGH LOW N
    HR_omrprob((BaseLineOMR{exp} < BOMRThresh),:) = NaN;
    
    LatencyHR(:,sum(~isnan(LatencyHR),1)<2) = NaN;% FIX THIS THRESHOLD FOR HIGH LOW N
    HR_omrprob((BaseLineOMR{exp} < BOMRThresh),:) = NaN;
    
    
    figure(2)
    hold on
    for f = 1:length(usePaths)
        x = edges(1:end-1);
        x=x(~isnan(HR_omrprob(f,:)));
    plot(x,HR_omrprob(f,~isnan(HR_omrprob(f,:))),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
    end
    errorbar(edges(1:(end-1)),nanmean(HR_omrprob,1),nanstd(HR_omrprob,[],1)/sqrt(size(HR_omrprob,1)),'CapSize',0,'Color',CMap(exp,:),'LineWidth',2)
    axis([HR_low HR_high  0 1])
    xticks([.5:.5:HR_high])
    yticks([0:0.25:1])
    set(gca,'fontname','arial','fontsize',12)
    ax = gca;
    set(gca,'TickDir','out')
    h = gcf
    h.Position = [300 300 300 400]
    xlabel('Heart Rate (Hz)','HorizontalAlignment','center','FontSize',18)
    ylabel('OMR probability','HorizontalAlignment','center','FontSize',18)
    [n,p] = ttest(HR_omrprob(:,6),HR_omrprob(:,8))

     figure(11)
    hold on
    yyy = [0.55,0.9];
    for f = 1:length(usePaths)
   % plot(edges2(1:(end-1)), TSS_omrprob(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
    end
    TSS_omrprob = TSS_omrprob;%./BaseLineOMR{exp}';
    TSS_omrprob((BaseLineOMR{exp} < BOMRThresh),:) = NaN;
    [n_tss,p_tss] = ttest(TSS_omrprob(:,2),TSS_omrprob(:,11))
    errorbar(edges2(2:(end-1)),nanmean(TSS_omrprob(:,2:end),1),nanstd(TSS_omrprob(:,2:end),[],1)/sqrt(size(TSS_omrprob,1)),'CapSize',0,'Color',CMap(exp,:),'LineWidth',2)
    axis([0 360 0 1])
    xticks([0:60:360])
    yticks([0:0.25:1])
    set(gca,'fontname','arial','fontsize',12)
    ax = gca;
    set(gca,'TickDir','out')
    h = gcf
    h.Position = [300 300 300 400]
    xlabel('Time Since Threat (s)','HorizontalAlignment','center','FontSize',18)
    ylabel('OMR probability','HorizontalAlignment','center','FontSize',18)
    
    
    StarPlot(p_tss,[35,295],yyy(exp))
    
    figure(3) % Latency Figure
    hold on
    LatencyHR((BaseLineOMR{exp} < BOMRThresh),:) = NaN;
    for f = 1:length(usePaths)
    plot(edges(1:(end-1)),LatencyHR(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
    end
    errorbar(edges(1:(end-1)),nanmean(LatencyHR,1),nanstd(LatencyHR,[],1)/sqrt(size(LatencyHR,1)),'CapSize',0,'Color',CMap(exp,:),'LineWidth',2)
    axis([HR_low HR_high  0 8])
    xticks([HR_low:.5:HR_high])
    yticks([0:4:8])
    set(gca,'fontname','arial','fontsize',12)
    ax = gca;
    set(gca,'TickDir','out')
    xlabel('Heart Rate (Hz)','HorizontalAlignment','center','FontSize',18)
    ylabel('Latency (s)','HorizontalAlignment','center','FontSize',18)
    h = gcf
    h.Position = [300 300 300 400]
   
    [n,p] = ttest(HR_omrprob(:,6),HR_omrprob(:,8))

    figure(4)
    hold on
    bar(edges(1:(end-1)),nanmean(HRHist,1))
    errorbar(edges(1:(end-1)),nanmean(HRHist,1),nanstd(HRHist,[],1)/sqrt(size(HR_omrprob,1)),'CapSize',0,'Color',CMap(exp,:),'LineWidth',2)
    axis([0.5 3.5 0 1.1])
    xticks([.5:.5:3.5])
    yticks([0:0.25:1])
    set(gca,'fontname','arial','FontSize',12)
    ax = gca;
    set(gca,'TickDir','out')
    xlabel('Heart Rate (Hz)','HorizontalAlignment','center','FontSize',18)
    ylabel('Fraction of trials','HorizontalAlignment','center','FontSize',18)
    yticks([-0.5:0.5:1])
    
    if exist('ODs')
    figure(30+exp)
    hold on
    AllFishDOD{exp}([5,7],:) = [];
    diffDOD = AllFishDOD{exp}-AllFishDOD{exp}(:,9);
    normOD = diffDOD./AllFishDOD{exp}(:,9);%(AllFishDOD{exp}-AllFishDOD{exp}(:,9))./AllFishDOD{exp}(:,9);
     %bar(Targets+1,nanmean(normOD,1),'LineStyle','none','FaceColor',CMap(exp,:))
%         for j = 1:3
%             s = size(TargHR_omrprob,1);
%             scatter(j*ones(1,s)+0.1*(rand(1,s)-0.5),TargHR_omrprob(:,j),5,abs(CMap3(exp,:))/2,'filled')
%         end
        for f = 1:size(AllFishDOD{exp},1)
            plot([0,1:0.2:3.6,10],normOD(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
        end
    
    errorbar([0,1:0.2:3.6,10],nanmean(normOD,1),nanstd(normOD,[],1)/sqrt(size(normOD,1)),'CapSize',0,'Color',[0,0,0],'LineWidth',2)
   
    axis([HR_low HR_high -0.4 0.2])
    xticks([HR_low:.5:HR_high])
    %xticklabels({'Off','2 Hz','2.5 Hz'})
    %xtickangle(45)
    yticks([-0.4:0.2:0.4])
    set(gca,'fontname','arial','fontsize',12)
    ax = gca;
    set(gca,'TickDir','out')
    h = gcf
    h.Position = [300 300 300 400]
    xlabel('Heart Rate','HorizontalAlignment','center','FontSize',18)
    ylabel('% Change in OD fluctuations','HorizontalAlignment','center','FontSize',18)
    end
%     [n,p] = ttest(normOD(:,2),normOD(:,3))
%     yss = [0.6,0.4];
%     StarPlot(p,[2.1,2.9],([0.05]))
%     [n,p] = ttest(normOD(:,1),normOD(:,2))
%     yss = [0.6,0.4];
%   StarPlot(p,[1.1,1.9],([0.05]))
    %%FIX DIRECTIONS
%     figure(17)
%     hold on
%     m = nansum(HR_left_correct)./nansum(HR_left_total);
%     s = nanstd(HR_left_correct./HR_left_total,[],1)./sqrt(sum(HR_left_total>0,1));
%     m(sum(HR_left_total>0,1)<5) = nan;
%     s(sum(HR_left_total>0,1)<5) = nan;
% %     for i = 1:size(HR_right_total,1)
% %         tmp = 1-(HR_right_correct(i,:)./HR_right_total(i,:));
% %         %plot(edges(1:end-1),tmp,'--','Color',CMap3(exp,:),'LineWidth',0.5)
% %         tmp = HR_left_correct(i,:)./HR_left_total(i,:);
% %         plot(edges(1:end-1),tmp,'Color',CMap3(exp,:),'LineWidth',0.5)
% %     end
%     errorbar(edges(1:end-1),m,s,'Color',CMap(exp,:),'LineWidth',2,'CapSize',0)
%     m = 1- (nansum(HR_right_correct)./nansum(HR_right_total));
%      s = nanstd(HR_right_correct./HR_right_total,[],1)./sqrt(sum(HR_right_total>0,1));
%     m(sum(HR_right_total>0,1)<5) = nan;
%     s(sum(HR_right_total>0,1)<5) = nan;
%     errorbar(edges(1:end-1),m,s,'--','Color',CMap(exp,:),'LineWidth',2,'CapSize',0)
%     if exp == 1
%         legend('Leftward gratings','Rightward gratings')
%     end
%         
%     plot([0 3],[0.5,0.5],'--k')
%     ylabel('Fraction of turns to left','HorizontalAlignment','center','FontSize',18)
%     xlabel('Heart Rate (Hz)','HorizontalAlignment','center','FontSize',18)
%     h = gcf
%     h.Position = [300 300 300 400]
%     axis([2 3 0 1])
%     xticks([.5:.5:3.5])
%     yticks([0:0.25:1])
%     
%     set(gca,'fontname','arial','FontSize',12)
%     
     AllCorrect{exp} = nansum((HR_left_correct + HR_right_correct),2)./nansum((HR_left_total + HR_right_total),2);
    %% Normalized
    HR_omrprob = [];
    HRHist = [];
    Latency = [];
    LatencyHR = [];
    for fish = 1:length(usePaths)
        load([usePaths{fish},'HeartData.mat'])
        Early = sort(HeartData.HR(1:1500));
        BaselineHR = Early(100);
        AllBase(exp,fish) = BaselineHR;
        AllBaseOMR(exp,fish) = sum( HeartData.OMR.DidStruggle(HeartData.OMR.Time < 600))/sum((HeartData.OMR.Time < 600));
         HeartData.OMR.HR = [];

        for i = 2:length(HeartData.OMR.Time)
           HRstart = find((60*HeartData.BTs)>HeartData.OMR.Time(i),1);
           HeartData.OMR.HR(i) = nanmean(HeartData.HR((HRstart-5):(HRstart)))-BaselineHR;
           OMRBout = BoutTimes(find(BoutTimes >HeartData.OMR.Time(i),1));
           TsinceS = HeartData.OMR.Time(i) - HeartData.Salt.Time;
           TsinceS(TsinceS < 0)= [];
           if isempty(TsinceS)
               HeartData.OMR.TimeSinceSalt(i) = nan;
           else
               HeartData.OMR.TimeSinceSalt(i) = min(TsinceS);
           end
           if ~isempty(OMRBout)
            Latency(i) = OMRBout - HeartData.OMR.Time(i);
           else
               Latency(i) = NaN;
           end
           if Latency(i) > 15
               Latency(i) = NaN;
           end
        end
        EdgeNo = 8;
        [HeartData.OMR.discHR,edges] = discretize(HeartData.OMR.HR,[-0.2:.2:0.6,1]);

        for i = 1:(length(edges)-1)
            
            tmp = HeartData.OMR.DidStruggle(HeartData.OMR.discHR == i);
            if length(tmp) > 2
                HR_omrprob(fish,i) = sum(tmp)/length(tmp);
                HRHist(fish,i) = sum((HeartData.OMR.discHR == i))/length((HeartData.OMR.discHR == i));
                LatencyHR(fish,i) = nanmean(Latency(HeartData.OMR.discHR == i));
            else
                HR_omrprob(fish,i) = NaN;
                HRHist(fish,i) = NaN;
                LatencyHR(fish,i) = NaN;
            end
        end
        HR_omrprob(fish,:) = (HR_omrprob(fish,:));%-AllBaseOMR(exp,fish));
        AllData = [AllData,vertcat(HeartData.OMR.DidStruggle,HeartData.OMR.HR,HeartData.OMR.TimeSinceSalt)];
    end
    figure(5)
    hold on
    for f = 1:length(usePaths)
    plot(edges(1:(end-1)),HR_omrprob(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
    end
    errorbar(edges(1:(end-1)),nanmean(HR_omrprob,1),nanstd(HR_omrprob,[],1)/sqrt(size(HR_omrprob,1)),'CapSize',0,'Color',CMap(exp,:),'LineWidth',2)
    axis([-0.2 0.8 0 1.1])
    xticks([-0.2:0.2:.8])
    yticks([0:0.25:1])
    set(gca,'fontname','arial','FontSize',12)
    ax = gca;
    set(gca,'TickDir','out')
    h = gcf
    h.Position = [300 300 300 400]
    xlabel('Change in Heart Rate from baseline (Hz)','HorizontalAlignment','center','FontSize',18)
    ylabel('OMR response probability','HorizontalAlignment','center','FontSize',18)
    yticks([-0.5:0.5:1])
    [n,p] = ttest(HR_omrprob(:,2),HR_omrprob(:,4))

    figure(6) % Latency Figure
    hold on
    for f = 1:length(usePaths)
    plot(edges(1:(end-1)),LatencyHR(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
    end
    errorbar(edges(1:(end-1)),nanmean(LatencyHR,1),nanstd(LatencyHR,[],1)/sqrt(size(LatencyHR,1)),'CapSize',0,'Color',CMap(exp,:),'LineWidth',2)
    axis([-0.2 0.8 0 12])
    xticks([-0.2:0.2:.8])
    yticks([0:3:15])
    h = gcf
    h.Position = [300 300 300 400]
    set(gca,'fontname','arial','FontSize',12)
    ax = gca;
    set(gca,'TickDir','out')
    xlabel('Heart Rate (Hz)','HorizontalAlignment','center','FontSize',18)
    ylabel('Latency (s)','HorizontalAlignment','center','FontSize',18)
    yticks([0:4:12])

    figure(7)
    hold on
    bar(edges(1:(end-1))-0.075+exp*0.05,nanmean(HRHist,1),.25,'FaceColor',CMap3(exp,:))
    errorbar(edges(1:(end-1)),nanmean(HRHist,1),nanstd(HRHist,[],1)/sqrt(size(HR_omrprob,1)),'CapSize',0,'Color',CMap(exp,:),'LineWidth',2)
    axis([-0.3 0.8 0 1.1])
    xticks([-0.2:0.2:.8])
    yticks([0:0.25:1])
    set(gca,'fontname','arial','FontSize',12)
    ax = gca;
    set(gca,'TickDir','out')
    xlabel('Heart Rate (Hz)','HorizontalAlignment','center','FontSize',18)
    ylabel('Fraction of trials','HorizontalAlignment','center','FontSize',18)
    yticks([-0.5:0.5:1])
    %% Salt HR response
    figure(8)
    h = gcf
    hold on
    plot([-30 180],[0,0],'--k')
    AllSaltTriggers = [];
    maxTime = 300;
    for fish = 1:length(usePaths)
        load([usePaths{fish},'HeartData.mat'])
        try
            load([usePaths{fish},'ODs.mat'])
        end
        Trigger = HeartData.Salt.Time(HeartData.Salt.DidStruggle>=1);
        bTrigHeart = [];
        bTrigFill = [];
        for i = 1:(length(Trigger))
            currStart = Trigger(i);
            HeartStart = find(HeartData.BTs*60>(currStart-91),1);
            
            if (currStart+maxTime)<max(HeartData.BTs*60)
                HeartFinish = find(HeartData.BTs*60>(currStart+maxTime+1),1);
                tmpHR = HeartData.HR(HeartStart:HeartFinish);
                tmpTime = HeartData.BTs(HeartStart:HeartFinish)*60-currStart;
                if exist('ODs')
                if HeartFinish < length(ChamberFill)
                    tmpFill = ChamberFill(HeartStart:HeartFinish);
                    bTrigFill(i,:) = interp1(tmpTime,tmpFill,[-90:maxTime]);
                end
                end
                bTrigHeart(i,:) = interp1(tmpTime,tmpHR,[-90:maxTime]);
                
            else
                tmp = nan(1,size(bTrigHeart,2));
                tmpF = nan(1,size(bTrigHeart,2));
                tmpTime=HeartData.BTs(HeartStart:end)*60 - currStart;
                tmpHR=HeartData.HR(HeartStart:end);
                if exist('ODs')
                    tmpFill = ChamberFill(HeartStart:end);
                end
                tmp2 = interp1(tmpTime,tmpHR,[-90:floor(max(tmpTime))]);
                %tmpF2 = interp1(tmpTime,tmpFill(1:length(tmpTime)),[-90:floor(max(tmpTime))]);
                tmp(1:length(tmp2)) = tmp2;
                %tmpF(1:length(tmp2)) = tmpF2;
                bTrigHeart(i,:) = tmp;
                %bTrigFill(i,:) = tmpF;
                
            end
            %plot([.4*-30:.4:.4*170],bTrigHeart(i,:)- bTrigHeart(i,31),'linewidth',.5,'Color',[.7,.7,.7])
        end
        bTrigHeart = bTrigHeart - mean(bTrigHeart(:,10:40),2);
        if exist('ODs')
            bTrigFill2 = bTrigFill - mean(bTrigFill(:,10:40),2);
            bTrigFill2 = bTrigFill2./mean(bTrigFill(:,10:40),2);
            bTrigFill2(bTrigFill2 > 3) = nan;
            mF = nanmean(bTrigFill2,1);
            AllSaltTriggersFill(fish,:) = mF;
        end
        m = nanmedian(bTrigHeart,1);
        AllSaltTriggers(fish,:) = m;
        PreSalt(fish,exp) = mean(m(60:80));
        PostSalt(fish,exp) = mean(m(110:130));
        
    end
    x = [-90:maxTime];
     currC = rgb2hsv(CMap(exp,:));
    currC(:,2) = (currC(:,2))/3;
    currC = hsv2rgb(currC);
%     for i = 1:size(AllSaltTriggers,1)
%         plot(x,AllSaltTriggers(i,:),'Color',currC,'LineWidth',0.4)
%     end
    m = mean(AllSaltTriggers,1);
    s = std(AllSaltTriggers,[],1)/sqrt(size(AllSaltTriggers,1));
    ub = m + s;
    lb = m - s;
   
    %fill([x,flip(x)],[ub,flip(lb)],[.7,.7,.7],'LineStyle','none')
    if exp == 1
        fill([0 10 10 0],[-0.2 -0.2 0.5 0.5],[0.7,0.7,0.7])
    end
    plotErrorFill(AllSaltTriggers,x,CMap(exp,:),h)
    plot(x,m,'linewidth',2,'Color',CMap(exp,:))
    
    xticks([-30:60:180])
    yticks([-0.15:0.15:0.3])
    axis([-30 180 -0.25 0.5])
    yticks([-0.25:0.25:0.5])
    set(gca,'fontname','arial','FontSize',12)
    ax = gca;
    set(gca,'TickDir','out')
    ylabel('Heart Rate Change (Hz)','HorizontalAlignment','center','FontSize',18)
    xlabel('Time since threat (s)','HorizontalAlignment','center','FontSize',18)
    if exist('ODs')
        figure(19)
        m = mean(AllSaltTriggersFill,1);
        s = std(AllSaltTriggersFill,[],1)/sqrt(size(AllSaltTriggersFill,1));
        ub = m + s;
        lb = m - s;
       h = gcf
        %fill([x,flip(x)],[ub,flip(lb)],[.7,.7,.7],'LineStyle','none')
        if exp == 1
            fill([0 10 10 0],[-0.2 -0.2 0.5 0.5],[0.7,0.7,0.7])
            hold on
            plot([-30 180],[0,0],'--k')
        end
        plotErrorFill(AllSaltTriggersFill,x,CMap(exp,:),h)
        plot(x,m,'linewidth',2,'Color',CMap(exp,:))

        xticks([-30:60:180])
        yticks([-0.15:0.15:0.3])
        axis([-30 180 -0.2 0.2])
        yticks([-0.2:0.2:0.2])
        set(gca,'fontname','arial','FontSize',12)
        ax = gca;
        set(gca,'TickDir','out')
        ylabel('% Change in OD (a.u.)','HorizontalAlignment','center','FontSize',18)
        xlabel('Time since threat (s)','HorizontalAlignment','center','FontSize',18)
    end
    
    
    figure(9)
    hold on
    AllBase(AllBase ==0) = nan;
    mbase(exp) = nanmean(AllBase(exp,:),2);
    sbase(exp) = nanstd(AllBase(exp,:),[],2)/sqrt(sum(~isnan(AllBase(exp,:)),2));
    bar(exp,mbase(exp),'FaceColor',CMap(exp,:))
    figure(12)
    [~,ids] = sort(AllBase(exp,~isnan(AllBase(exp,:))));
    subplot(1,2,exp)
    imagesc(~RasterMap{exp}(ids,:))
    colormap([0,1,0;0.5,0,0.5])
    ylabel('Fish ID','HorizontalAlignment','center','FontSize',18)
    xlabel('OMR trial number','HorizontalAlignment','center','FontSize',18)
    xticks(5:20:85)
    set(gca,'fontname','arial','FontSize',12)
    
   
end
    figure(9)
    errorbar([1,2],mbase,sbase,'CapSize',0,'LineWidth',2,'Color',[0.4,0.4,0.4])
    for x = 1:2
        scatter(x,AllBase(x,:),15,CMap3(x,:),'filled')
    end
    axis([0 3 0,5])
    ylabel('Baseline Heart Rate (Hz)','HorizontalAlignment','center','FontSize',18)
    yticks([0:1:5])
    xticks([1,2])
    
    xticklabels({'Untreated',drug})
    set(gca,'fontname','arial','FontSize',12)
    [n,p] = ranksum(AllBase(1,:),AllBase(2,:));
    StarPlot(n,[1.1,1.9],3.8)
    
    figure
    for i = 1:2
    mbase2(i) = mean(BaseLineOMR{i});
    sbase2(i) = std(BaseLineOMR{i})/sqrt(length(BaseLineOMR{i}));
    end
    figure(13)
    hold on
    bar([1],mbase2(1),'FaceColor',[0,0,0])
    bar(2,mbase2(2),'FaceColor',[1,0,0])
    errorbar([1,2],mbase2,sbase2,'CapSize',0,'LineWidth',2,'Color',[0.4,0.4,0.4])
    for x = 1:2
        lll = length(BaseLineOMR{x});
        scatter(x*ones(1,lll)+0.1*(rand(1,lll)-0.5),BaseLineOMR{x},15,CMap3(x,:),'filled')
    end
    axis([0 3 0,1])
    ylabel('Baseline OMR rate (Hz)','HorizontalAlignment','center','FontSize',18)
    yticks([0:0.5:1])
    xticks([1,2])
    
    xticklabels({'Untreated',drug})
    set(gca,'fontname','arial','FontSize',12)
    [n,p] = ranksum(BaseLineOMR{1},BaseLineOMR{2});
    StarPlot(n,[1.1,1.9],0.9)
    
    
    figure(29)
    hold on
    for i = 1:2
    mPerf(i) = mean(AllCorrect{i});
    sPerf(i) = std(AllCorrect{i})/sqrt(length(AllCorrect{i}));
    end
    hold on
    bar([1],mPerf(1),'FaceColor',[0,0,0])
    bar(2,mPerf(2),'FaceColor',[1,0,0])
    errorbar([1,2],mPerf,sPerf,'CapSize',0,'LineWidth',2,'Color',[0.4,0.4,0.4])
    for x = 1:2
        lll = length(AllCorrect{x});
        scatter(x*ones(1,lll)+0.1*(rand(1,lll)-0.5),AllCorrect{x},15,CMap3(x,:),'filled')
    end
    axis([0 3 0,1])
    ylabel('Motion aligned turns','HorizontalAlignment','center','FontSize',18)
    yticks([0:0.5:1])
    xticks([1,2])
    
    xticklabels({'Untreated',drug})
    set(gca,'fontname','arial','FontSize',12)
    [n,p] = ranksum(AllCorrect{1},AllCorrect{2});
    StarPlot(n,[1.1,1.9],0.95)
    
    %%
    close all
    figure(28)
hold on
h = gcf
xs = [-0.6:0.02:0.4];
beatmap = parula(10);%[0,0,0;0.2,0.2,0.5;0.1,0.5,1];
for i = 6:13
    plotErrorFill(allMeanBeats{i,1},xs,beatmap(i-5,:),h)
end


axis([-0.6 0.4 0 0.3])
xticks([-0.6:0.2:0.4])
yticks([0:0.2:1])
set(gca,'fontname','arial','fontsize',12)
ax = gca;
set(gca,'TickDir','out')
xlabel('Pacing','HorizontalAlignment','center','FontSize',18)
ylabel('Latency (s)','HorizontalAlignment','center','FontSize',18)
h.Position = [300 300 300 400]
    %%
    figure(33)
    hold on
    UseSup = OMRSuppression;
    for i = 1:2
    UseSup{i}(isinf(UseSup{i})) = nan;
    mPerf(i) = nanmean(UseSup{i});
    sPerf(i) = nanstd(UseSup{i})/sqrt(length(UseSup{i}));
    end
    hold on
    bar([1],mPerf(1),'FaceColor',[0,0,0])
    bar(2,mPerf(2),'FaceColor',[1,0,0])
    errorbar([1,2],mPerf,sPerf,'CapSize',0,'LineWidth',2,'Color',[0.4,0.4,0.4])
    for x = 1:2
        lll = length(UseSup{x});
        scatter(x*ones(1,lll)+0.1*(rand(1,lll)-0.5),UseSup{x},15,CMap3(x,:),'filled')
    end
    axis([0 3 -0.5,0.5])
    ylabel('DOMR Probability','HorizontalAlignment','center','FontSize',18)
    yticks([-0.5:0.25:0.5])
    xticks([1,2])
    ax = gca;
    set(gca,'TickDir','out')
    h = gcf
    h.Position = [300 300 300 400]
    xticklabels({'Sham','Ablation'})
    set(gca,'fontname','arial','FontSize',12)
    [n,p] = ttest(UseSup{1});
    StarPlot(p,[1,1],0.2)
    [n,p] = ttest(UseSup{2});
    StarPlot(p,[2,2],0.2)
%%
figure(10)
hold on
Change = PostSalt - PreSalt;
m = mean(Change,1);
s = std(Change,[],1)/sqrt(size(Change,1));
bar([1,2],m,'FaceColor',[0.4,0.4,0.4])
errorbar([1,2],m,s,'k','CapSize',0,'LineWidth',2);

for i = 1:size(Change,1)
    plot(Change(i,:),'Color',[0.7,0.7,0.7])
end
axis([0 3 0 0.4])
 [n,p] = ttest(Change(:,1),Change(:,2))
xticks([1,2])
yticks([0 0.15 0.3])
xticklabels({'Pre','Post'})
ylabel('Heart Rate Change')

%%
figure
hold on
fish = 5
load([usePaths{fish},'HeartData.mat'])
Y = zeros(1,5400);
N = zeros(1,5400);
for i = 1:length(HeartData.OMR.Time)
    t = floor(HeartData.OMR.Time(i));
    HRstart = find((60*HeartData.BTs)>t,1);
    currHR = nanmean(HeartData.HR((HRstart-5):(HRstart)));
    if(HeartData.OMR.DidStruggle(i))
        Y(t:(t+7)) = currHR;
    else
        N(t:t+7) = currHR;
    end
end
SP = zeros(1,5400);
for i = 1:length(HeartData.Salt.Time)
    t = floor(HeartData.Salt.Time(i));
    SP(t:t+10) = -0.15;

end
plot(-0.5+(1:5400)/60,Y,'Color',[0.7,1,0.7],'LineWidth',0.4)
plot(-0.5+(1:5400)/60,SP+4,'Color',[1,.5,0.3],'LineWidth',0.4)
plot(-0.5+(1:5400)/60,N,'Color',[1,0.7,1],'LineWidth',0.4)
plot(-0.5+HeartData.TailTime(2:end)/60,2*mat2gray(HeartData.Tail),'k')
plot(-0.5+HeartData.BTs,HeartData.HR ,'r')
axis([0 45 0 4])
xticks([0:15:45])
yticks([0:1:4])
axis([0 45 0 4])
set(gca,'fontname','arial','FontSize',12)
ax = gca;
set(gca,'TickDir','out')
xlabel('Time (min)','HorizontalAlignment','center','FontSize',18)
ylabel('Heart Rate','HorizontalAlignment','center','FontSize',18)

%%
    SwimPower = [];
    SwimLength = [];
    Swimulus = [];
    exp = 1
    usePaths = PreGang{exp};
for fish = 1:size(usePaths,2)
    fileList = find_extension(usePaths{fish}, 'tdms');
    tdmsFileName = (fileList{1});
    [finalOutput,metaStruct] = TDMS_readTDMSFile([usePaths{fish},tdmsFileName]);
    ratio = (length(finalOutput.data{6})/length(finalOutput.data{7}));
    stimulus = reshape(finalOutput.data{6},ratio,[]);
    
    load([usePaths{fish},'HeartData.mat'])

    for i = 1:length(HeartData.LS)
        turn = HeartData.Tail(HeartData.LS(i):HeartData.LE(i));
        SwimPower{fish}(i) = (mean(diff(turn).^2));%sqrt(sum(turn.^2));
        SwimLength{fish}(i) = HeartData.LE(i)- HeartData.LS(i);
        Swimulus{fish}(i) = stimulus(1,HeartData.LS(i));
    end
    Struggle{fish} = SwimPower{fish} > 0.5;
    SaltLength{fish} = sum(stimulus(1,:)==2);
    SaltOff{fish} = sum(stimulus(1,:)~=2);
    scatter(SwimLength{fish},SwimPower{fish},15,[0,0,0],'filled')
    hold on; scatter(SwimLength{fish}(Swimulus{fish}==2),SwimPower{fish}(Swimulus{fish}==2),35,[1,0,0])
end
%%
close all
figure
PowerHist = [];
for fish = 1:size(usePaths,2)
    [n,b] = hist(SwimPower{fish},[0:0.05:2]);
    PowerHist(fish,:) = n/sum(n);
end
 plot((b),nanmean(PowerHist))
hold on
PowerHist = [];
for fish = 1:size(usePaths,2)
    [n,b] = hist(SwimPower{fish}(Swimulus{fish}==2),[0:0.05:2]);
    PowerHist(fish,:) = n/sum(n);
end
 plot((b),nanmean(PowerHist))
 %%
 figure
 hold on
 exp = 1;
for fish = 1:size(usePaths,2)
    PaceStruggle(fish) = sum(Struggle{exp,fish} & Swimulus{exp,fish}==2)/(SaltLength{exp,fish}/6000);
    PaceNoStruggle(fish) = sum(Struggle{exp,fish} & Swimulus{exp,fish}~=2)/(SaltOff{exp,fish}/6000);
end
m = [mean(PaceNoStruggle),mean(PaceStruggle)];
s = [mean(PaceNoStruggle),mean(PaceStruggle)]/sqrt(fish);
bar(2*(exp-1)+[1,2],m)
errorbar(2*(exp-1)+[1,2],m,s,'.','CapSize',0)
[n,p] = ttest(PaceNoStruggle,PaceStruggle)
StarPlot(p,[1,2],8)
ylabel('Struggle Rate (min-1)','HorizontalAlignment','center','FontSize',18)
axis([0 3 0 10])
yticks([0:2:10])
xticks([1,2])
ax = gca;
set(gca,'TickDir','out')
h = gcf
h.Position = [300 300 300 400]
xticklabels({'Water','Salt'})
set(gca,'fontname','arial','FontSize',12)