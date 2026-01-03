clear variables
close all

for i = 1:15
    Figure3_prop{1}{i} = ['I:\RawData\Figure3\DBHOptogenetics\Control\',sprintf('Fish%1d',i)];
end
for i = 1:11
    Figure3_prop{2}{i} = ['I:\RawData\Figure3\DBHOptogenetics\Experiment\',sprintf('Fish%1d',i)];
end
%% Raw
CMap = [0,0,0;0,0,1];
CMap3 = [0.7,0.7,0.7;0.8,0.8,1];
AllData = [];
BOMRThresh = 0.0;
HR_low = 1.5;
HR_high = 3;
drug = 'DBH_opto';%input('Treatment:')
for exp =1:2
    usePaths = DBHOPTO{exp};
    BaseLineOMR{exp} = [];
    HR_omrprob = [];
    HRHist = [];
    TSS_omrprob = [];
    LatencyTSS = [];
    LatencyHR = [];
    RasterMap{exp} = [];
    figure(1)
    hold on
    for fish = 1:length(usePaths)
        load([usePaths{fish},'HeartData.mat'])
        Early = sort(HeartData.HR(1:1000));
        BaselineHR = 0;%Early(250);
         HeartData.OMR.HR = [];
         BoutTimes = HeartData.TailTime(HeartData.LS);
         Latency = [];
         RasterMap{exp}(fish,:) = HeartData.OMR.DidStruggle(1:80);
         OptoBehave{fish,exp} = [];
         OptoBehave_Control{fish,exp} = [];
         for i = 1:length(HeartData.Salt.Time)
             currS = HeartData.Salt.Time(i);
             currS_end = currS+ 30;
             afterS = HeartData.TailTime(HeartData.LS) > (currS-0);
             beforeS_end = HeartData.TailTime(HeartData.LS) < currS_end;
             withinS = afterS & beforeS_end;
             OptoBehave{fish,exp}(i) = (sum(withinS))>2;
             
             afterS = HeartData.TailTime(HeartData.LS) > (currS-30);
             beforeS_end = HeartData.TailTime(HeartData.LS) < currS;
             withinS = afterS & beforeS_end;
             OptoBehave_Control{fish,exp}(i) = (sum(withinS))>2;
             
         end
         
        for i = 2:length(HeartData.OMR.Time)
           HRstart = find((60*HeartData.BTs)>HeartData.OMR.Time(i),1);
           HeartData.OMR.HR(i) = nanmean(HeartData.HR((HRstart-5):(HRstart)))-BaselineHR;
           TsinceS = HeartData.OMR.Time(i) - HeartData.Salt.Time(~OptoBehave{fish,exp});
           TuntilS =TsinceS;
           TuntilS(TuntilS > 0) = [];
           TsinceS(TsinceS < 0)= [];
           if isempty(TsinceS)
               HeartData.OMR.TimeSinceSalt(i) = nan;
           else
               HeartData.OMR.TimeSinceSalt(i) = min(TsinceS);
           end
           if isempty(TuntilS)
               HeartData.OMR.TimeUntilSalt(i) = nan;
           else
               HeartData.OMR.TimeUntilSalt(i) = max(TuntilS);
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
        if~isempty(find(~OptoBehave{fish,exp}))
            PreOpto{exp}(fish) = sum(HeartData.OMR.DidStruggle(HeartData.OMR.TimeUntilSalt > -90))/sum(HeartData.OMR.TimeUntilSalt > -90);
            PostOpto{exp}(fish) = sum(HeartData.OMR.DidStruggle((HeartData.OMR.TimeSinceSalt < 100)&(HeartData.OMR.TimeSinceSalt > 31)))/sum((HeartData.OMR.TimeSinceSalt < 100)&(HeartData.OMR.TimeSinceSalt > 31));
        else
            PreOpto{exp}(fish) = nan;
            PostOpto{exp}(fish) = nan;
        end
        
        scatter(HeartData.OMR.HR,Latency)
        EdgeNo = 8;
        [HeartData.OMR.discHR,edges] = discretize(HeartData.OMR.HR,1:.2:HR_high );
        [HeartData.OMR.discTSS,edges2] = discretize(HeartData.OMR.TimeSinceSalt,[0:30:350]);

        for i = 1:(length(edges)-1)
            tmp = HeartData.OMR.DidStruggle(HeartData.OMR.discHR == i);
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
        
        for i = 1:(length(edges2)-1)
            tmp = HeartData.OMR.DidStruggle(HeartData.OMR.discTSS == i);
            TSS_omrprob(fish,i) = sum(tmp)/length(tmp);
            TSSHist(fish,i) = nansum((HeartData.OMR.discHR == i))/length((HeartData.OMR.discHR == i));
            LatencyTSS(fish,i) = nanmean(Latency(HeartData.OMR.discTSS == i));
        end
        BaseLineOMR{exp}(fish) = nanmean(HeartData.OMR.DidStruggle(isnan(HeartData.OMR.discTSS)));

    end
    
    HR_omrprob(:,sum(~isnan(HR_omrprob),1)<3) = NaN;
    HR_omrprob((BaseLineOMR{exp} < BOMRThresh),:) = NaN;
    
    LatencyHR(:,sum(~isnan(LatencyHR),1)<3) = NaN;
    HR_omrprob((BaseLineOMR{exp} < BOMRThresh),:) = NaN;
    
    
    figure(2)
    hold on
    for f = 1:length(usePaths)
    plot(edges(1:(end-1)),HR_omrprob(f,:),'LineWidth',0.5,'Color',abs(CMap3(exp,:)))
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
           TuntilS =TsinceS;
           TuntilS(TuntilS > 0) = [];
           TsinceS(TsinceS < 0)= [];
           if isempty(TsinceS)
               HeartData.OMR.TimeSinceSalt(i) = nan;
           else
               HeartData.OMR.TimeSinceSalt(i) = min(TsinceS);
           end
           if isempty(TuntilS)
               HeartData.OMR.TimeUntilSalt(i) = nan;
           else
               HeartData.OMR.TimeUntilSalt(i) = max(TuntilS);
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
        Trigger = HeartData.Salt.Time;
        bTrigHeart = [];
        for i = 1:(length(Trigger))
            currStart = Trigger(i);
            HeartStart = find(HeartData.BTs*60>(currStart-91),1);
            
            if (currStart+maxTime)<max(HeartData.BTs*60)
                HeartFinish = find(HeartData.BTs*60>(currStart+maxTime+1),1);
                tmpHR = HeartData.HR(HeartStart:HeartFinish);
                tmpTime = HeartData.BTs(HeartStart:HeartFinish)*60-currStart;
                bTrigHeart(i,:) = interp1(tmpTime,tmpHR,[-90:maxTime]);
            else
                tmp = nan(1,size(bTrigHeart,2));
                tmpTime=HeartData.BTs(HeartStart:end)*60 - currStart;
                tmpHR=HeartData.HR(HeartStart:end);
                tmp2 = interp1(tmpTime,tmpHR,[-90:floor(max(tmpTime))]);
                tmp(1:length(tmp2)) = tmp2;
                bTrigHeart(i,:) = tmp;
            end
            %plot([.4*-30:.4:.4*170],bTrigHeart(i,:)- bTrigHeart(i,31),'linewidth',.5,'Color',[.7,.7,.7])
        end
        bTrigHeart = bTrigHeart - median(bTrigHeart(:,10:40),2);
        m = nanmedian(bTrigHeart,1);
        AllSaltTriggers(fish,:) = m;
        PreSalt(fish,exp) = mean(m(60:80));
        PostSalt(fish,exp) = mean(m(200:220));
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
        fill([0 30 30 0],[-0.4 -0.4 0.4 0.4],[0.7,0.7,1])
    end
    plotErrorFill(AllSaltTriggers,x,CMap(exp,:),h)
    change2test{exp}(:,1) = mean(AllSaltTriggers(:,100:130),2);
    change2test{exp}(:,2) =mean(AllSaltTriggers(:,20:50),2);
    plot(x,m,'linewidth',2,'Color',CMap(exp,:))
    
    xticks([-30:60:180])
    yticks([-0.4:0.2:0.4])
    axis([-30 180 -0.4 0.4])
    set(gca,'fontname','arial','FontSize',12)
    ax = gca;
    set(gca,'TickDir','out')
    ylabel('Heart Rate Change (Hz)','HorizontalAlignment','center','FontSize',18)
    xlabel('Time since LED on (s)','HorizontalAlignment','center','FontSize',18)
    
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
    
    
    
    figure(19)
    hold on
    if exp == 1
        plot([-0.2 0.6],[0,0],'--k')
        plot([0,0],[-1,1],'--k')
    end
    scatter(mean(AllSaltTriggers(:,110:150),2),PostOpto{exp}-PreOpto{exp},30,CMap(exp,:),'filled')
    
    axis([-0.2 0.6 -0.8 0.8])
    ylabel('Change in OMR','HorizontalAlignment','center','FontSize',18)
    xlabel('Change in Heart Rate (Hz)','HorizontalAlignment','center','FontSize',18)
    xticks(-0.2:0.2:0.6)
    yticks(-0.8:0.4:0.8)
    lsline
    set(gca,'fontname','arial','FontSize',12)
end
    figure(9)
    errorbar([1,2],mbase,sbase,'CapSize',0,'LineWidth',2,'Color',[0.4,0.4,0.4])
    for x = 1:2
        scatter(x,AllBase(x,:),15,CMap3(x,:),'filled')
    end
    axis([0 3 0,3])
    ylabel('Baseline Heart Rate (Hz)','HorizontalAlignment','center','FontSize',18)
    yticks([0:1:3])
    xticks([1,2])
    
    xticklabels({'Untreated',drug})
    set(gca,'fontname','arial','FontSize',12)
    [n,p] = ranksum(AllBase(1,:),AllBase(2,:));
    StarPlot(n,[1.1,1.9],2.8)
    
    figure
    for i = 1:2
    mbase2(i) = mean(BaseLineOMR{i});
    sbase2(i) = std(BaseLineOMR{i})/sqrt(length(BaseLineOMR{i}));
    end
    figure(13)
    hold on
    bar([1],mbase2(1),'FaceColor',CMap(1,:))
    bar(2,mbase2(2),'FaceColor',CMap(2,:))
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
    % OMR Before and after
    figure(14)
    hold on
    for e = 1
        xs = 2*(e-1)+[1,2];
        currGroup = vertcat(PreOpto{e},PostOpto{e})';
        mChange = nanmean(currGroup,1);
        sChange = nanstd(currGroup,[],1)/sqrt(size(currGroup,1));
        
        for f=1:size(currGroup,1)
            plot(xs,currGroup(f,:),'LineWidth',.2,'Color',CMap3(e,:))
        end
        errorbar(xs,mChange,sChange,'LineWidth',2,'Color',CMap(e,:),'CapSize',0)
        [n,p] = signrank(currGroup(:,1)-currGroup(:,2));
        p
        StarPlot(n,[xs(1) + 0.1,xs(2)-0.1],.8)
    end
    
    ylabel('OMR Probability','HorizontalAlignment','center','FontSize',18)
    yticks([0:0.25:1])
    xticks([1,2,3,4])
    axis([0 5 0 1])
    xticklabels({'before','after','before','after'})
    xtickangle(45)
    set(gca,'fontname','arial','FontSize',12)
    
    figure(21)
    hold on
    for e = 1:2
        xs = 2*(e-1)+[2];
        currGroup = OptoBehave{:,e};
       
        mf = [];
        for f=1:10
            mf(f) = mean(OptoBehave{f,e});
        end
        m = nanmean(mf);
        s = std(mf)/sqrt(length(mf));
        
        bar(xs,m,'FaceColor',CMap(e,:))
        errorbar(xs,m,s,'LineWidth',2,'Color',CMap3(e,:))
        [n,p] = signrank(currGroup(:,1)-currGroup(:,2));
        p
        %StarPlot(n,[xs(1) + 0.1,xs(2)-0.1],.8)
    end
    
    for e = 1:2
        xs = 2*(e-1)+[1];
        %currGroup = OptoBehave_Control{:,e};
       
        mf = [];
        for f=1:10
            mf(f) = mean(OptoBehave_Control{f,e});
        end
        m = nanmean(mf);
        s = std(mf)/sqrt(length(mf));
        
        bar(xs,m,'FaceColor',CMap(e,:))
        errorbar(xs,m,s,'LineWidth',2,'Color',CMap3(e,:))
        [n,p] = signrank(currGroup(:,1)-currGroup(:,2));
        p
        %StarPlot(n,[xs(1) + 0.1,xs(2)-0.1],.8)
    end
    
    ylabel('OMR Probability','HorizontalAlignment','center','FontSize',18)
    yticks([0:0.25:1])
    xticks([1,2,3,4])
    axis([0 5 0 1])
    xticklabels({'before','after','before','after'})
    xtickangle(45)
    set(gca,'fontname','arial','FontSize',12)
    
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
fish = 14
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
    SP(t:t+30) = -0.15;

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
\
end