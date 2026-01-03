clear variables
close all
for i = 1:5
    Figure4_pace{1}{i} = ['I:\RawData\Figure4\Pacing\Control\',sprintf('Fish%1d',i)];
end
for i = 1:11
    Figure4_pace{2}{i} = ['I:\RawData\Figure4\Pacing\Experiment\',sprintf('Fish%1d',i)];
end

for i = 1:6
    Figure4_hyperoxiapace{1}{i} = ['I:\RawData\Figure4\Pacing\Hyperoxia\Control\',sprintf('Fish%1d',i)];
end
for i = 1:7
    Figure4_hyperoxiapace{2}{i} = ['I:\RawData\Figure4\Pacing\Hyperoxia\Experiment\',sprintf('Fish%1d',i)];
end
%% Raw
TwoStim = 1;
CMap = [0.3,0.3,0.3;0,0,1];
CMap3 = [0.7,0.7,0.7;0.8,0.8,1];
AllData = [];
BOMRThresh = 0.0;
HR_low = 1.5;
drug = input('Treatment:')
for exp =1:2
    usePaths = Pace{exp};
    BaseLineOMR{exp} = [];
    BaseLineHR2{exp} = [];
    TargHR_omrprob = [];
    HRHist = [];
    TSS_omrprob = [];
    LatencyTSS = [];
    LatencyTargHR = [];
    RasterMap{exp} = [];
     HR_right_correct = [];
    HR_left_correct = [];
    HR_right_total = [];
    HR_left_total = [];
    AllFishDOD{exp} = [];
    figure(1)
    hold on
    for fish = 1:length(usePaths)
        load([usePaths{fish},'HeartData.mat'])
        try
            load([usePaths{fish},'ODs.mat'])
        end
        Early = sort(HeartData.HR(1:1000));
        BaselineHR = 0;%Early(250);
        BaselineHR2{exp}(fish) = Early(250);
         HeartData.OMR.HR = [];
         BoutTimes = HeartData.TailTime(HeartData.LS);
         Latency = [];
         RasterMap{exp}(fish,:) = HeartData.OMR.DidStruggle(1:20);
         if exist('ODs')
             for R = 1:3
                 ChangeOD = AllBeats2{R}-min(AllBeats2{R}(:,15:25),[],2);
                 dOD(R) = median(max(ChangeOD(:,30:35),[],2));
                 normChangeOD = ChangeOD/dOD(1);
                 if (exp == 2) && (fish == 5)
                     allMeanBeats{R,exp}(fish,:) = nan;
                 else
                    allMeanBeats{R,exp}(fish,:) = median(normChangeOD);
                 end
             end
             if (exp == 2) && (fish == 5)
                 AllFishDOD{exp}(fish,:) = nan;
             else
                AllFishDOD{exp}(fish,:) = dOD;
             end
         end
        for i = 2:length(HeartData.OMR.Time)
           HRstart = find((60*HeartData.BTs)>HeartData.OMR.Time(i),1);
           HeartData.OMR.HR(i) = nanmean(HeartData.HR((HRstart-5):(HRstart)))-BaselineHR;
           TsinceS = HeartData.OMR.Time(i) - HeartData.PaceLow.Time;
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
        [HeartData.OMR.discHR,edges] = discretize(HeartData.OMR.HR,1:.2:3.2);
        [HeartData.OMR.discTSS,edges2] = discretize(HeartData.OMR.TimeSinceSalt,[0:30:350]);
        Targets = [0,1,2];
        for i = 1:(length(Targets))
            Targ =Targets(i);
            tmp = HeartData.OMR.DidStruggle(HeartData.OMR.TargetHR == Targ);
            
            directions = HeartData.OMR.Direction(HeartData.OMR.TargetHR == Targ);
            responses = HeartData.OMR.Response(HeartData.OMR.TargetHR == Targ);
            LeftCorrect = (directions == -90) & (responses == 1);
            RightCorrect = (directions == 90) & (responses == -1);
            LeftWrong = (directions == -90) & (responses == -1);
            RightWrong = (directions == 90) & (responses == 1);
            HR_right_correct(fish,i) = (sum(RightCorrect));
            HR_right_total(fish,i) = (sum(RightCorrect)+sum(RightWrong));
            HR_left_correct(fish,i) = (sum(LeftCorrect));
            HR_left_total(fish,i) = (sum(LeftCorrect)+sum(LeftWrong));
            if length(tmp) > 0
                TargHR_omrprob(fish,i) = sum(tmp)/length(tmp);
                LatencyTargHR(fish,i) = nanmean(Latency(HeartData.OMR.TargetHR == Targ));
            else
                
                TargHR_omrprob(fish,i) = NaN;
                LatencyTargHR(fish,i) = NaN;
            end
            HRHist(fish,i) = sum((HeartData.OMR.discHR == i))/length((HeartData.OMR.discHR == i));
            %LatencyHR(fish,i) = nanmean(Latency(HeartData.OMR.discHR == i));
        end
        
        for i = 1:(length(edges2)-1)
            tmp = HeartData.OMR.DidStruggle(HeartData.OMR.discTSS == i);
            TSS_omrprob(fish,i) = sum(tmp)/length(tmp);
            TSSHist(fish,i) = nansum((HeartData.OMR.discHR == i))/length((HeartData.OMR.discHR == i));
            LatencyTSS(fish,i) = nanmean(Latency(HeartData.OMR.discTSS == i));
        end
        BaseLineOMR{exp}(fish) = nanmean(HeartData.OMR.DidStruggle(isnan(HeartData.OMR.discTSS)));

    end
    % change values here to set a Fish threshold
    TargHR_omrprob(:,sum(~isnan(TargHR_omrprob),1)<0) = NaN;
    TargHR_omrprob((BaseLineOMR{exp} < BOMRThresh),:) = NaN;
    
    LatencyTargHR(:,sum(~isnan(LatencyTargHR),1)<0) = NaN;
    TargHR_omrprob((BaseLineOMR{exp} < BOMRThresh),:) = NaN;
    
    
    figure(2)
    hold on
    for f = 1:length(usePaths)
        plot(Targets+1,TargHR_omrprob(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
    end
    errorbar(Targets+1,nanmean(TargHR_omrprob,1),nanstd(TargHR_omrprob,[],1)/sqrt(size(TargHR_omrprob,1)),'CapSize',0,'Color',CMap(exp,:),'LineWidth',2)
    axis([0 4 0 1])
    xticks([1,2,3])
    xticklabels({'Off','2 Hz','2.5 Hz'})
    xtickangle(45)
    yticks([0:4:8])
    yticks([0:0.25:1])
    set(gca,'fontname','arial','fontsize',12)
    ax = gca;
    set(gca,'TickDir','out')
    h = gcf
    h.Position = [300 300 300 400]
    xlabel('Pacing','HorizontalAlignment','center','FontSize',18)
    ylabel('OMR probability','HorizontalAlignment','center','FontSize',18)
    [n,p] = ttest(TargHR_omrprob(:,2),TargHR_omrprob(:,3))
    yss = [0.6,0.4];
    StarPlot(p,[2.1,2.9],([0.8]-(exp-1)*0.3))
    [n,p] = ttest(TargHR_omrprob(:,1),TargHR_omrprob(:,2))
    yss = [0.6,0.4];
    StarPlot(p,[1.1,1.9],([0.8]-(exp-1)*0.3))
    
    figure(33+exp)
    hold on
     bar(Targets+1,nanmean(TargHR_omrprob,1),'LineStyle','none','FaceColor',CMap(exp,:))
%         for j = 1:3
%             s = size(TargHR_omrprob,1);
%             scatter(j*ones(1,s)+0.1*(rand(1,s)-0.5),TargHR_omrprob(:,j),5,abs(CMap3(exp,:))/2,'filled')
%         end
        for f = 1:length(usePaths)
            plot(Targets+1,TargHR_omrprob(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
        end
    
    errorbar(Targets+1,nanmean(TargHR_omrprob,1),nanstd(TargHR_omrprob,[],1)/sqrt(size(TargHR_omrprob,1)),'.','CapSize',0,'Color',[0,0,0],'LineWidth',2)
   
    axis([0 4 0 1])
    xticks([1,2,3])
    xticklabels({'Off','2 Hz','2.5 Hz'})
    xtickangle(45)
    yticks([0:4:8])
    yticks([0:0.25:1])
    set(gca,'fontname','arial','fontsize',12)
    ax = gca;
    set(gca,'TickDir','out')
    h = gcf
    h.Position = [300 300 300 400]
    xlabel('Pacing','HorizontalAlignment','center','FontSize',18)
    ylabel('OMR probability','HorizontalAlignment','center','FontSize',18)
    [n,p] = ttest(TargHR_omrprob(:,2),TargHR_omrprob(:,3))
    yss = [0.6,0.4];
    StarPlot(p,[2.1,2.9],([0.8]-(exp-1)*0.3))
    [n,p] = ttest(TargHR_omrprob(:,1),TargHR_omrprob(:,2))
    yss = [0.6,0.4];
    StarPlot(p,[1.1,1.9],([0.8]-(exp-1)*0.3))
    
    figure(4)
    hold on
    ChangeOMR = TargHR_omrprob(:,[2,3]) - TargHR_omrprob(:,[1]);
    bar(3*(exp-1)+[1,2],nanmean(ChangeOMR,1),'FaceColor',CMap(exp,:))
    for f = 1:length(usePaths)
        plot(3*(exp-1)+[1,2],ChangeOMR(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
    end
    
    errorbar(3*(exp-1)+[1,2],nanmean(ChangeOMR,1),nanstd(ChangeOMR,[],1)/sqrt(size(ChangeOMR,1)),'CapSize',0,'Color',[0,0,0],'LineWidth',2)
    axis([0 6 -0.5 0.5])
    xticks([1,2,4,5])
    xticklabels({'2 Hz','2.5 Hz','2 Hz','2.5 Hz'})
    xtickangle(45)
    
    yticks([-0.5:0.25:0.5])
    set(gca,'fontname','arial','fontsize',12)
    ax = gca;
    set(gca,'TickDir','out')
    h = gcf
    h.Position = [300 300 300 400]
    xlabel('Pacing','HorizontalAlignment','center','FontSize',18)
    ylabel('Change in OMR probability','HorizontalAlignment','center','FontSize',18)
    [n,p] = ttest(ChangeOMR(:,1),ChangeOMR(:,2))
    yss = [0.3,0.3];
    StarPlot(p,3*(exp-1)+[1,2],yss(exp))
    if exist('ODs')
    figure(30+exp)
    hold on
    normOD = (AllFishDOD{exp}-AllFishDOD{exp}(:,1))./AllFishDOD{exp}(:,1);
     bar(Targets+1,nanmean(normOD,1),'LineStyle','none','FaceColor',CMap(exp,:))
%         for j = 1:3
%             s = size(TargHR_omrprob,1);
%             scatter(j*ones(1,s)+0.1*(rand(1,s)-0.5),TargHR_omrprob(:,j),5,abs(CMap3(exp,:))/2,'filled')
%         end
        for f = 1:length(usePaths)
            plot(Targets+1,normOD(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
        end
    
    errorbar(Targets+1,nanmean(normOD,1),nanstd(normOD,[],1)/sqrt(size(normOD,1)),'.','CapSize',0,'Color',[0,0,0],'LineWidth',2)
   
    axis([0 4 -0.6 0.2])
    xticks([1,2,3])
    xticklabels({'Off','2 Hz','2.5 Hz'})
    xtickangle(45)
    yticks([-0.6:0.2:0.2])
    set(gca,'fontname','arial','fontsize',12)
    ax = gca;
    set(gca,'TickDir','out')
    h = gcf
    h.Position = [300 300 300 400]
    xlabel('LED Pulse Rate','HorizontalAlignment','center','FontSize',18)
    ylabel('% Change in OD fluctuations','HorizontalAlignment','center','FontSize',18)
    [n,p] = ttest(normOD(:,2),normOD(:,3))
    odps(exp,1) = p;
    yss = [0.6,0.4];
    StarPlot(p,[2.1,2.9],([0.05]))
    [n,p] = ttest(normOD(:,1),normOD(:,2))
    yss = [0.6,0.4];
    StarPlot(p,[1.1,1.9],([0.05]))
    odps(exp,2) = p;
     figure(11)
    hold on
    yyy = [0.55,0.9];
    for f = 1:length(usePaths)
   % plot(edges2(1:(end-1)), TSS_omrprob(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
    end
    end
    TSS_omrprob = TSS_omrprob;%./BaseLineOMR{exp}';
    TSS_omrprob((BaseLineOMR{exp} < BOMRThresh),:) = NaN;
    [n_tss,p_tss] = ttest(TSS_omrprob(:,2),TSS_omrprob(:,11))
    errorbar(edges2(2:(end-1)),nanmean(TSS_omrprob(:,2:end),1),nanstd(TSS_omrprob(:,2:end),[],1)/sqrt(size(TSS_omrprob,1)),'CapSize',0,'Color',CMap(exp,:),'LineWidth',2)
    axis([0 360 0 1])
    xticks([0:60:360])
    xtickangle(45)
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
    LatencyTargHR((BaseLineOMR{exp} < BOMRThresh),:) = NaN;
    for f = 1:length(usePaths)
    plot(Targets+1,LatencyTargHR(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
    end
    m = nanmean(LatencyTargHR,1);
    s = nanstd(LatencyTargHR,[],1)/sqrt(size(LatencyTargHR,1));
    errorbar(1+Targets(~isnan(m)),m(~isnan(m)),s(~isnan(m)),'CapSize',0,'Color',CMap(exp,:),'LineWidth',2)
    axis([0 4 0 12])
    xticks([1,2,3])
    xticklabels({'Off','2 Hz','2.6 Hz'})
    yticks([0:4:8])
    set(gca,'fontname','arial','fontsize',12)
    ax = gca;
    set(gca,'TickDir','out')
    xlabel('Pacing','HorizontalAlignment','center','FontSize',18)
    ylabel('Latency (s)','HorizontalAlignment','center','FontSize',18)
    h = gcf
    h.Position = [300 300 300 400]
   
    [n,p] = ttest(LatencyTargHR(:,2),LatencyTargHR(:,3))
    StarPlot(p,[2,3],[10])
    
    
    figure(5)
    hold on
    ChangeLat = LatencyTargHR(:,[2,3]) - LatencyTargHR(:,[1]);
    bar(3*(exp-1)+[1,2],nanmean(ChangeLat,1),'FaceColor',CMap(exp,:))
    for f = 1:length(usePaths)
        plot(3*(exp-1)+[1,2],ChangeLat(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
    end
    
    errorbar(3*(exp-1)+[1,2],nanmean(ChangeLat,1),nanstd(ChangeLat,[],1)/sqrt(size(ChangeLat,1)),'CapSize',0,'Color',[0,0,0],'LineWidth',2)
    axis([0 6 -2 4])
    xticks([1,2,4,5])
    xticklabels({'2 Hz','2.6 Hz','2 Hz','2.6 Hz'})
    
    yticks([-4:2:4])
    set(gca,'fontname','arial','fontsize',12)
    ax = gca;
    set(gca,'TickDir','out')
    h = gcf
    h.Position = [300 300 300 400]
    xlabel('Pacing','HorizontalAlignment','center','FontSize',18)
    ylabel('Change in Latency','HorizontalAlignment','center','FontSize',18)
    [n,p] = ttest(ChangeLat(:,1),ChangeLat(:,2))
    yss = [3,3];
    StarPlot(p,3*(exp-1)+[1,2],yss(exp))
    
    figure(17)
    hold on
    m = nansum(HR_left_correct,1)./nansum(HR_left_total),1;
    s = nanstd(HR_left_correct./HR_left_total,[],1)./sqrt(sum(HR_left_total>0,1));
    m(sum(HR_left_total>0,1)<1) = nan;
    s(sum(HR_left_total>0,1)<1) = nan;
    
    errorbar(Targets,m,s,'Color',CMap(exp,:),'LineWidth',2,'CapSize',0)
    m = 1- (nansum(HR_right_correct,1)./nansum(HR_right_total,1));
     s = nanstd(HR_right_correct./HR_right_total,[],1)./sqrt(sum(HR_right_total>0,1));
    m(sum(HR_right_total>0,1)<1) = nan;
    s(sum(HR_right_total>0,1)<1) = nan;
    errorbar(Targets,m,s,'--','Color',CMap(exp,:),'LineWidth',2,'CapSize',0)
    if exp == 1
        legend('Leftward gratings','Rightward gratings')
    end
        
    plot([0 3],[0.5,0.5],'--k')
    ylabel('Fraction of turns to left','HorizontalAlignment','center','FontSize',18)
    xlabel('Heart Rate (Hz)','HorizontalAlignment','center','FontSize',18)
    
    axis([0 3 0 1])
    xticks([.5:.5:3.5])
    yticks([0:0.25:1])

    %% Salt HR response
    figure(8)
    h = gcf
    hold on
    plot([-30 180],[0,0],'--k')
    AllPaceHighTriggers = [];
    for fish = 1:length(usePaths)
        load([usePaths{fish},'HeartData.mat'])
        
        Trigger = HeartData.PaceLow.Time/60;
        if ~isempty(Trigger)
            bTrigHeart = [];
            count = 1;
            Trigger(Trigger<1) = [];
            for i = 1:(length(Trigger)-1)
                currStart = Trigger(i);

                HeartStart_neg = find(HeartData.BTs>(currStart-1),1);
                HeartEnd = find(HeartData.BTs>(currStart+1.5),1);
                y = HeartData.HR(HeartStart_neg:HeartEnd);
                x = HeartData.BTs(HeartStart_neg:HeartEnd);
                x = x-currStart;
                x=x*60;
                xq = -60:0.5:90;
                yq = interp1(x,y,xq,'linear');
                bTrigHeart(count,:) = yq;


                HeartStart = find(HeartData.BTs>(currStart),1);
    %             if currStart > 90/60
    %             if (HeartStart+480)<length(HeartData.HR)
    %                 bTrigHeart(i,:) = HeartData.HR(((HeartStart-90):HeartStart+480));
    %             else
    %                 tmp = nan(1,size(bTrigHeart,2));
    %                 tmp2=HeartData.HR((HeartStart-90):end);
    %                 tmp(1:length(tmp2)) = tmp2;
    %                 bTrigHeart(i,:) = tmp;
    %             end
    %             else
    %                 bTrigHeart(i,1:length(((HeartStart-90):HeartStart+480))) = NaN;
    %             end
                %plot([.4*-30:.4:.4*170],bTrigHeart(i,:)- bTrigHeart(i,31),'linewidth',.5,'Color',[.7,.7,.7])
            count = count + 1;
            end

            bTrigHeart = bTrigHeart;% - median(bTrigHeart(:,10:40),2);
            m = nanmedian(bTrigHeart,1);
            AllPaceHighTriggers(fish,:) = m;
            %PrePaceHigh{exp}(fish) = mean(m(60:80));
            %PostPaceHigh{exp}(fish) = mean(m(200:220));
            PrePaceLow{exp}(fish) = median(m(10:80));
            PostPaceLow{exp}(fish) = median(m(150:300));
        end
    end
    x = [.4*-90:.4:.4*480];
     currC = rgb2hsv(CMap(exp,:));
    currC(:,2) = (currC(:,2))/3;
    currC = hsv2rgb(currC);
%     for i = 1:size(AllSaltTriggers,1)
%         plot(x,AllSaltTriggers(i,:),'Color',currC,'LineWidth',0.4)
%     end
    m = mean(AllPaceHighTriggers,1);
    s = std(AllPaceHighTriggers,[],1)/sqrt(size(AllPaceHighTriggers,1));
    
    ub = m + s;
    lb = m - s;
   
    %fill([x,flip(x)],[ub,flip(lb)],[.7,.7,.7],'LineStyle','none')
    if exp == 1
        fill([0 120 120 0],[1.5 1.5 3 3],[0.7,0.7,1])
    end
    if ~isempty(AllPaceHighTriggers)
        AllPaceHighTriggers = AllPaceHighTriggers(:,2:end);
        %fill([x,flip(x)],[ub,flip(lb)],[.7,.7,.7],'LineStyle','none')
        if size(AllPaceHighTriggers,1)==1
            plotErrorFill(bTrigHeart,xq,CMap(exp,:),h)
        else
            plotErrorFill(AllPaceHighTriggers,xq(2:end),CMap(exp,:),h)
        end
    end
    plot([-60 180],[2,2],'--k')
    %plot(x,m,'linewidth',2,'Color',CMap(exp,:)/2)
    
    xticks([-60:60:180])
    yticks([1.5:0.5:3])
    axis([-60 180 1.5 3])
    set(gca,'fontname','arial','FontSize',12)
    ax = gca;
    set(gca,'TickDir','out')
    ylabel('Heart Rate Change (Hz)','HorizontalAlignment','center','FontSize',18)
    xlabel('Time since Pacing start (s)','HorizontalAlignment','center','FontSize',18)
   if TwoStim == 1 
       figure(8)
        h = gcf
        hold on
        plot([-30 180],[0,0],'--k')
        AllPaceHighTriggers = [];
        for fish = 1:length(usePaths)
            load([usePaths{fish},'HeartData.mat'])
            Trigger = HeartData.PaceMid.Time/60;
            bTrigHeart = [];
            count = 1;
            for i = 1:(length(Trigger)-1)
                currStart = Trigger(i);

                HeartStart_neg = find(HeartData.BTs>(currStart-1),1);
                HeartEnd = find(HeartData.BTs>(currStart+1.5),1);
                y = HeartData.HR(HeartStart_neg:HeartEnd);
                x = HeartData.BTs(HeartStart_neg:HeartEnd);
                x = x-currStart;
                x=x*60;
                xq = -60:0.5:90;
                yq = interp1(x,y,xq,'linear');
                bTrigHeart(count,:) = yq;


                HeartStart = find(HeartData.BTs>(currStart),1);
    %             if currStart > 90/60
    %             if (HeartStart+480)<length(HeartData.HR)
    %                 bTrigHeart(i,:) = HeartData.HR(((HeartStart-90):HeartStart+480));
    %             else
    %                 tmp = nan(1,size(bTrigHeart,2));
    %                 tmp2=HeartData.HR((HeartStart-90):end);
    %                 tmp(1:length(tmp2)) = tmp2;
    %                 bTrigHeart(i,:) = tmp;
    %             end
    %             else
    %                 bTrigHeart(i,1:length(((HeartStart-90):HeartStart+480))) = NaN;
    %             end
                %plot([.4*-30:.4:.4*170],bTrigHeart(i,:)- bTrigHeart(i,31),'linewidth',.5,'Color',[.7,.7,.7])
            count = count + 1;
            end
            bTrigHeart = bTrigHeart;% - median(bTrigHeart(:,10:40),2);
            m = nanmedian(bTrigHeart,1);
            AllPaceHighTriggers(fish,:) = m;
            PrePaceHigh{exp}(fish) = median(m(10:80));
            PostPaceHigh{exp}(fish) = median(m(150:300));
        end
        x = [.4*-90:.4:.4*480];
         currC = rgb2hsv(CMap(exp,:));
        currC(:,2) = (currC(:,2))/3;
        currC = hsv2rgb(currC);
    %     for i = 1:size(AllSaltTriggers,1)
    %         plot(x,AllSaltTriggers(i,:),'Color',currC,'LineWidth',0.4)
    %     end
        m = mean(AllPaceHighTriggers,1);
        s = std(AllPaceHighTriggers,[],1)/sqrt(size(AllPaceHighTriggers,1));
        if size(AllPaceHighTriggers,1)==1
            s = std(bTrigHeart,[],1)/sqrt(size(bTrigHeart,1));
        end
        ub = m + s;
        lb = m - s;
        AllPaceHighTriggers = AllPaceHighTriggers(:,2:end);
        %fill([x,flip(x)],[ub,flip(lb)],[.7,.7,.7],'LineStyle','none')
        if size(AllPaceHighTriggers,1)==1
            plotErrorFill(bTrigHeart,xq,CMap(exp,:),h)
        else
            plotErrorFill(AllPaceHighTriggers,xq(2:end),CMap(exp,:),h)
        end
        plot([-60 180],[2.5, 2.5],'--k')
   end
    %plot(x,m,'linewidth',2,'Color',CMap(exp,:))
%     figure(9)
%     hold on
%     AllBase(AllBase ==0) = nan;
%     mbase(exp) = nanmean(AllBase(exp,:),2);
%     sbase(exp) = nanstd(AllBase(exp,:),[],2)/sqrt(sum(~isnan(AllBase(exp,:)),2));
%     bar(exp,mbase(exp),'FaceColor',CMap(exp,:))
%     figure(12)
%     [~,ids] = sort(AllBase(exp,~isnan(AllBase(exp,:))));
%     subplot(1,2,exp)
%     imagesc(~RasterMap{exp}(ids,:))
%     colormap([0,1,0;0.5,0,0.5])
%     ylabel('Fish ID','HorizontalAlignment','center','FontSize',18)
%     xlabel('OMR trial number','HorizontalAlignment','center','FontSize',18)
%     xticks(5:20:85)
%     set(gca,'fontname','arial','FontSize',12)
end
%%
figure(28)
hold on
h = gcf
xs = [-0.6:0.02:0.4];
beatmap = [0,0,0;0.2,0.2,0.5;0.1,0.5,1];
for i = 1:3
    plotErrorFill(allMeanBeats{i,1},xs,beatmap(i,:),h)
end


axis([-0.6 0.4 0 1])
xticks([-0.6:0.2:0.4])
yticks([0:0.2:1])
set(gca,'fontname','arial','fontsize',12)
ax = gca;
set(gca,'TickDir','out')
xlabel('Pacing','HorizontalAlignment','center','FontSize',18)
ylabel('Latency (s)','HorizontalAlignment','center','FontSize',18)
h.Position = [300 300 300 400]

figure(29)
hold on
h = gcf

for i = 1:3
    plotErrorFill(allMeanBeats{i,2},xs,beatmap(i,:),h)
end

axis([-0.6 0.4 0 1])
xticks([-0.6:0.2:0.4])
yticks([0:0.2:1])
set(gca,'fontname','arial','fontsize',12)
ax = gca;
set(gca,'TickDir','out')
xlabel('Pacing','HorizontalAlignment','center','FontSize',18)
ylabel('Latency (s)','HorizontalAlignment','center','FontSize',18)

h.Position = [300 300 300 400]
%     figure(9)
%     errorbar([1,2],mbase,sbase,'CapSize',0,'LineWidth',2,'Color',[0.4,0.4,0.4])
%     for x = 1:2
%         scatter(x,AllBase(x,:),15,CMap3(x,:),'filled')
%     end
%     axis([0 3 0,3])
%     ylabel('Baseline Heart Rate (Hz)','HorizontalAlignment','center','FontSize',18)
%     yticks([0:1:3])
%     xticks([1,2])
%     
%     xticklabels({'Untreated',drug})
%     set(gca,'fontname','arial','FontSize',12)
%     [n,p] = ranksum(AllBase(1,:),AllBase(2,:));
%     StarPlot(n,[1.1,1.9],2.8)
%     
%     figure
%     for i = 1:2
%     mbase2(i) = mean(BaseLineOMR{i});
%     sbase2(i) = std(BaseLineOMR{i})/sqrt(length(BaseLineOMR{i}));
%     end
%     figure(13)
%     hold on
%     bar([1],mbase2(1),'FaceColor',[0,0,0])
%     bar(2,mbase2(2),'FaceColor',[1,0,0])
%     errorbar([1,2],mbase2,sbase2,'CapSize',0,'LineWidth',2,'Color',[0.4,0.4,0.4])
%     for x = 1:2
%         lll = length(BaseLineOMR{x});
%         scatter(x*ones(1,lll)+0.1*(rand(1,lll)-0.5),BaseLineOMR{x},15,CMap3(x,:),'filled')
%     end
%     axis([0 3 0,1])
%     ylabel('Baseline OMR rate (Hz)','HorizontalAlignment','center','FontSize',18)
%     yticks([0:0.5:1])
%     xticks([1,2])
%     
%     xticklabels({'Untreated',drug})
%     set(gca,'fontname','arial','FontSize',12)
%     [n,p] = ranksum(BaseLineOMR{1},BaseLineOMR{2});
%     StarPlot(n,[1.1,1.9],0.9)
%%
figure(10)
hold on
yss = [2.75,2.75];
for i = 1:2
    m = [mean(PrePaceHigh{i},2),mean(PostPaceHigh{i},2)];
    s = [std(PrePaceHigh{i},[],2),std(PostPaceHigh{i},[],2)]/sqrt(size(PostPaceHigh{i},2));
    bar(2*(i-1)+[1,2],m,'FaceColor',[0.4,0.4,0.4],'FaceColor',CMap(i,:))
    errorbar(2*(i-1)+[1,2],m,s,'k','CapSize',0,'LineWidth',2);
    for j = 1:size(PostPaceHigh{i},2)
        plot(2*(i-1)+[1,2],[PrePaceHigh{i}(j),PostPaceHigh{i}(j)],'Color',CMap3(i,:))
    end
    [n,p] = ttest(PrePaceHigh{i},PostPaceHigh{i})
    StarPlot(p,2*(i-1)+[1,2],yss(i))
end
axis([0 5 1.5 3])
plot([0,5],0.5+[2,2],'--k')

xticks([1:4])
yticks([1:0.5:3])
xticklabels({'Pre','Pacing','Pre','Pacing'})
xtickangle(45)
ylabel('Heart Rate','HorizontalAlignment','center','FontSize',18)
set(gca,'fontname','arial','fontsize',12)
ax = gca;
set(gca,'TickDir','out')
h = gcf
h.Position = [300 300 300 400]

figure(19)
hold on
yss = [2.75,2.75];
for i = 1:2
    m = [mean(PrePaceLow{i},2),mean(PostPaceLow{i},2)];
    s = [std(PrePaceLow{i},[],2),std(PostPaceLow{i},[],2)]/sqrt(size(PostPaceLow{i},2));
    bar(2*(i-1)+[1,2],m,'FaceColor',[0.4,0.4,0.4],'FaceColor',CMap(i,:))
    errorbar(2*(i-1)+[1,2],m,s,'k','CapSize',0,'LineWidth',2);
    for j = 1:size(PostPaceLow{i},2)
        plot(2*(i-1)+[1,2],[PrePaceLow{i}(j),PostPaceLow{i}(j)],'Color',CMap3(i,:))
    end
    [n,p] = ttest(PrePaceLow{i},PostPaceLow{i})
    StarPlot(p,2*(i-1)+[1,2],yss(i))
end
axis([0 5 1.5 3])

plot([0,5],[2,2],'--k')
xticks([1:4])
yticks([1:0.5:3])
xticklabels({'Pre','Pacing','Pre','Pacing'})
xtickangle(45)
ylabel('Heart Rate','HorizontalAlignment','center','FontSize',18)
set(gca,'fontname','arial','fontsize',12)
ax = gca;
set(gca,'TickDir','out')
h = gcf
h.Position = [300 300 300 400]
%%
figure
hold on
fish =2
load([usePaths{fish},'HeartData.mat'])
Y = zeros(1,2700);
N = zeros(1,2700);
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

PL = zeros(1,2700);
for i = 1:length(HeartData.PaceLow.Time)
    t = floor(HeartData.PaceLow.Time(i));    
    PL(t:(t+120)) = 2;
end
for i = 1:length(HeartData.PaceMid.Time)
    t = floor(HeartData.PaceMid.Time(i));    
    PL(t:(t+120)) = 2.5;
end
PL(1:900) = 0;
SP = zeros(1,2700);
% for i = 1:length(HeartData.PaceMid.Time)
%     t = floor(HeartData.PaceMid.Time(i));
%     SP(t:t+10) = -0.15;
% 
% end
plot(-0.5+(1:length(Y))/60,Y,'Color',[0.7,1,0.7],'LineWidth',0.4)
%plot(-0.5+(1:length(SP))/60,SP+4,'Color',[1,.5,0.3],'LineWidth',0.4)
plot(-0.5+(1:length(N))/60,N,'Color',[1,0.7,1],'LineWidth',0.4)
plot(-0.5+HeartData.TailTime(2:end)/60,2*mat2gray(HeartData.Tail),'k')
plot(-0.5+HeartData.BTs,HeartData.HR ,'r')
plot(-0.5+(1:length(PL))/60,PL ,'b')
axis([0 45 0 4])
xticks([0:15:60])
yticks([0:1:4])
axis([0 60 0 4])
set(gca,'fontname','arial','FontSize',12)
ax = gca;
set(gca,'TickDir','out')
xlabel('Time (min)','HorizontalAlignment','center','FontSize',18)
ylabel('Heart Rate','HorizontalAlignment','center','FontSize',18)

%%
figure
    SwimPower = [];
    SwimLength = [];
    Swimulus = [];
for exp = 1:2
    usePaths = Pace{exp}

    for fish = 1:size(usePaths,2)
        load([usePaths{fish},'HeartData.mat'])
         SwimPower{exp,fish}(i) = [];
        SwimLength{exp,fish}(i) = [];
        Swimulus{exp,fish} = [];
        fileList = find_extension(usePaths{fish}, 'tdms');
        tdmsFileName = (fileList{1});
        [finalOutput,metaStruct] = TDMS_readTDMSFile([usePaths{fish},tdmsFileName]);
        ratio = (length(finalOutput.data{6})/length(finalOutput.data{7}));
        stimulus = reshape(finalOutput.data{6},ratio,[]);
        for i = 1:length(HeartData.LS)
            turn = HeartData.Tail(HeartData.LS(i):HeartData.LE(i));
            SwimPower{exp,fish}(i) = mean(diff(turn).^2);%sqrt(sum(turn.^2));
            SwimLength{exp,fish}(i) = HeartData.LE(i)- HeartData.LS(i);
            Swimulus{exp,fish}(i) = stimulus(2,HeartData.LS(i));
        end
        Struggle{exp,fish} = SwimPower{exp,fish} > 0.5;
        PacingLength{exp,fish} = sum(stimulus(2,:)>0);
        PacingOff{exp,fish} = sum(stimulus(2,:)==0);
        scatter(SwimLength{exp,fish},SwimPower{exp,fish},15,[0,0,0],'filled')
        hold on; scatter(SwimLength{exp,fish}(Swimulus{exp,fish}>0),SwimPower{exp,fish}(Swimulus{exp,fish}>0),35,[1,0,0])
    end
end
%%
figure 
hold on
for exp = 1:2
    for fish = 1:size(Pace{exp},2)
        PaceStruggle(fish) = sum(Struggle{exp,fish} & Swimulus{exp,fish}>0)/(PacingLength{exp,fish}/6000);
        PaceNoStruggle(fish) = sum(Struggle{exp,fish} & Swimulus{exp,fish}==0)/(PacingOff{exp,fish}/6000);
    end
    m = [mean(PaceNoStruggle),mean(PaceStruggle)];
    s = [mean(PaceNoStruggle),mean(PaceStruggle)]/sqrt(fish);
    bar(2*(exp-1)+[1,2],m)
    errorbar(2*(exp-1)+[1,2],m,s,'.','CapSize',0)
    [n,p] = ttest(PaceNoStruggle,PaceStruggle)
    StarPlot(p,2*(exp-1)+[1,2],8)
end

ylabel('Struggle Rate (min-1)','HorizontalAlignment','center','FontSize',18)
axis([0 5 0 10])
yticks([0:2:10])
xticks([1:4])
ax = gca;
set(gca,'TickDir','out')
h = gcf
h.Position = [300 300 600 400]
xticklabels({'LED off','LED on','LED off','LED on'})
set(gca,'fontname','arial','FontSize',12)
