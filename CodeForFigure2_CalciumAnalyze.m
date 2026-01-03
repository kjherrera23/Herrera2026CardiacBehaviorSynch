clear variables
close all

HomePath = 'I:\RawData\Figure2\';

for i = 1:55
    paths{i} = [HomePath,sprintf('Fish%1d',i)];
end
load([HomePath,'MaskDatabase.mat'])
%%
for m = 1:294
    HScores{m,1} = [];
    HScores{m,2} = [];
    Peaks{m} =[];
    Traces(m).AC_CellInfo = [];
    Traces(m).C_CellInfo = [];
end
for stack = [1:55]
    load([paths{stack},'MaskedData.mat'])
    load([paths{stack},'\','HeartCellData.mat'])
    for i = 1:size(HeartCells,2)
        IDZMap(i) = size(HeartCells(1,i).dfof,1);
    end
    Zsearch = [0,cumsum(IDZMap)];
    for m = 1:294
        l = sum(~isnan(MaskedCells(m).IDs));
        if l > 20
            tmp =[];
            THRESH = 0.4; % CHANGE THRESHOLD
            for i = 1:4
                pScore = max(abs(MaskedCells(m).RScore),[],1);
                tmp(1,i) = sum((MaskedCells(m).Peak == i)& pScore>THRESH)/l;
            end
            bcells = MaskedCells(m).RScore(2,:) >0.2;
            hcells = MaskedCells(m).Peak == 1;
            Peaks{m}=vertcat(Peaks{m},tmp);
            tmp = [];
            sorted = sort(MaskedCells(m).RScore(1,MaskedCells(m).Peak == 1));%RScore(1,bcells);%sort((MaskedCells(m).RScore(8,bcells))-(MaskedCells(m).RScore(2,bcells)));
            l = sum(~isnan(MaskedCells(m).HScore));
            l2 = length(sorted);
            
            if l >20
                FivePer = l2*0.05;
                thresh1 = sorted>0;%THRESH ;
                thresh2= MaskedCells(m).Peak == 1;
                thresh3= MaskedCells(m).Peak == 3;
                BScore = MaskedCells(m).RScore(1,:);
                useThresh = thresh2;
                useScores=MaskedCells(m).HScore(useThresh);
                %useScores = BScore(useThresh);
                useError = MaskedCells(m).MSEs(1,useThresh);
                tmp(1) = -1*sum((useScores<(-1*THRESH))&(useError>THRESH))/l;%nanmedian(sorted(1:ceil(FivePer)));
                tmp(2) = sum((useScores>THRESH)&(useError>THRESH))/l;%nanmedian(sorted(floor(l2-FivePer):l2));
                                
                findHC = find((useScores>THRESH)&(useError>THRESH));
                findHAC = find((useScores<(-1*THRESH))&(useError>THRESH));
                useIDs = MaskedCells(m).IDs(useThresh);
                HC_IDs = useIDs(findHC)-1;
                HAC_IDs = useIDs(findHAC)-1;
                if ~isempty(HC_IDs)
                    for i = 1:length(HC_IDs)
                        CellInfo = [];
                        IDz = find(HC_IDs(i)<=Zsearch,1)-1;
                        winZID = HC_IDs(i)-Zsearch(IDz);
                        signal=HeartCells(IDz).dfof(winZID,:);
                        CellInfo.stack = stack;
                        CellInfo.Z = IDz;
                        CellInfo.signal = signal;
                        CellInfo.signalTime = HeartCells(IDz).CalciumTime;
                        CellInfo.HR = HeartCells(IDz).HRregress;
                        CellInfo.HRraw = HeartCells(IDz).HR;
                        CellInfo.HRTime = HeartCells(IDz).HeartTime;
                        CellInfo.Score = useError(findHC(i));
                        
                        normCal =  mat2gray(signal);
                        
                        %normHeart = mat2gray(HeartCells(IDz).HRregress);
                        normHeart = mat2gray(interp1(HeartCells(IDz).HeartTime,HeartCells(IDz).HR,HeartCells(IDz).CalciumTime));
                        Stimulus = zeros(1,1200);
                        % find normalize calcium and heart responses to
                        % Salt
                        for s=1:size(HeartCells(IDz).SaltStart,2)
                            ss = floor(HeartCells(IDz).SaltStart(s));
                            ss2 = find(HeartCells(IDz).CalciumTime>(ss),1);
                            Stimulus(ss2:min([(ss2+7),1200])) = 4;
                            ct_start= find(HeartCells(IDz).CalciumTime>(ss+10),1);
                            ct_end= find(HeartCells(IDz).CalciumTime>(ss+20),1);
                            ct_bstart = find(HeartCells(IDz).CalciumTime>(ss-20),1);
                            ct_bend = find(HeartCells(IDz).CalciumTime>(ss-10),1);
                            CellInfo.Salt_CR(s) = mean(normCal(ct_start:ct_end))-mean(normCal(ct_bstart:ct_bend));
                            
                            
                            ht_start= find(HeartCells(IDz).HeartTime>(ss+10),1);
                            ht_end= find(HeartCells(IDz).HeartTime>(ss+20),1);
                            ht_bstart = find(HeartCells(IDz).HeartTime>(ss-20),1);
                            ht_bend = find(HeartCells(IDz).HeartTime>(ss-10),1);
                            CellInfo.Salt_HR(s) = mean(normHeart(ct_start:ct_end))-mean(normHeart(ct_bstart:ct_bend));
                        end
                        % find normalize calcium and heart responses to
                        % Dark
                        for s=1:size(HeartCells(IDz).DarkStart,2)
                            ss = floor(HeartCells(IDz).DarkStart(s));
                            ss2 = find(HeartCells(IDz).CalciumTime>(ss),1);
                            Stimulus(ss2:min([(ss2+7),1200])) = 2;
                            ct_start= find(HeartCells(IDz).CalciumTime>(ss+20),1);
                            ct_end= find(HeartCells(IDz).CalciumTime>(ss+30),1);
                            ct_bstart = find(HeartCells(IDz).CalciumTime>(ss-20),1);
                            ct_bend = find(HeartCells(IDz).CalciumTime>(ss-10),1);
                            CellInfo.Dark_CR(s) = mean(normCal(ct_start:ct_end))-mean(normCal(ct_bstart:ct_bend));
                            
                            
                            ht_start= find(HeartCells(IDz).HeartTime>(ss+20),1);
                            ht_end= find(HeartCells(IDz).HeartTime>(ss+30),1);
                            ht_bstart = find(HeartCells(IDz).HeartTime>(ss-20),1);
                            ht_bend = find(HeartCells(IDz).HeartTime>(ss-10),1);
                            CellInfo.Dark_HR(s) = mean(normHeart(ct_start:ct_end))-mean(normHeart(ct_bstart:ct_bend));
                        end
                        boutTrig = [];
                        boutHeart = [];
                        for struggles = 1:length(HeartCells(IDz).TEnd)
                            ts = HeartCells(IDz).TEnd(struggles);
                            ct_ts = find(HeartCells(IDz).CalciumTime>(ts-40),1);
                            if (ct_ts+180) <= length(normCal)
                                bout_Trigger = normCal(ct_ts:(ct_ts+180));
                                bout_Heart = normHeart(ct_ts:(ct_ts+180));
                            else
                                sub = normCal(ct_ts:end);
                                bout_Trigger =[sub,nan(1,181-length(sub))];
                                sub_Heart = normHeart(ct_ts:end);
                                bout_Heart  =[sub_Heart,nan(1,181-length(sub_Heart))];
                            end
                            bas = median(bout_Trigger(1:20));
                            boutTrig = vertcat(boutTrig,bout_Trigger-bas);
                            bas_heart = median(bout_Heart(1:20));
                            boutHeart = vertcat(boutHeart,bout_Heart-bas);
                        end
                        CellInfo.boutTrig = nanmean(boutTrig,1);
                        CellInfo.boutHeart = nanmean(boutHeart,1);
                        CellInfo.CalciumTime = HeartCells(IDz).CalciumTime;
                        CellInfo.Tail = HeartCells(IDz).Tail;
                        CellInfo.TailTime = HeartCells(IDz).TailTime;
                        CellInfo.Stimulus = Stimulus;
                        
                        
                        Traces(m).C_CellInfo = vertcat(Traces(m).C_CellInfo,CellInfo);
                    end
                end
                if ~isempty(HAC_IDs)
                    for i = 1:length(HAC_IDs)
                        CellInfo = [];
                        IDz = find(HAC_IDs(i)<=Zsearch,1)-1;
                        winZID = HAC_IDs(i)-Zsearch(IDz);
                        signal=HeartCells(IDz).dfof(winZID,:);
                        CellInfo.stack = stack;
                        CellInfo.Z = IDz;
                        CellInfo.signal = signal;
                        CellInfo.signalTime = HeartCells(IDz).CalciumTime;
                        CellInfo.HR = HeartCells(IDz).HRregress;
                        CellInfo.HRraw = HeartCells(IDz).HR;
                        CellInfo.HRTime = HeartCells(IDz).HeartTime;
                        CellInfo.Score = useError(findHAC(i));
                        
                        
                        
                        normCal =  mat2gray(signal);
                        normHeart = mat2gray(HeartCells(IDz).HRregress);
                        % find normalize calcium and heart responses to
                        % Salt
                        Stimulus = zeros(1,1200);
                        for s=1:size(HeartCells(IDz).SaltStart,2)
                            ss = floor(HeartCells(IDz).SaltStart(s));
                            ss2 = find(HeartCells(IDz).CalciumTime>(ss),1);
                            Stimulus(ss2:min([(ss2+7),1200])) = 4;
                            ct_start= find(HeartCells(IDz).CalciumTime>(ss+20),1);
                            ct_end= find(HeartCells(IDz).CalciumTime>(ss+30),1);
                            ct_bstart = find(HeartCells(IDz).CalciumTime>(ss-20),1);
                            ct_bend = find(HeartCells(IDz).CalciumTime>(ss-10),1);
                            CellInfo.Salt_CR(s) = mean(normCal(ct_start:ct_end))-mean(normCal(ct_bstart:ct_bend));
                            
                            
                            ht_start= find(HeartCells(IDz).HeartTime>(ss+20),1);
                            ht_end= find(HeartCells(IDz).HeartTime>(ss+30),1);
                            ht_bstart = find(HeartCells(IDz).HeartTime>(ss-20),1);
                            ht_bend = find(HeartCells(IDz).HeartTime>(ss-10),1);
                            CellInfo.Salt_HR(s) = mean(normHeart(ct_start:ct_end))-mean(normHeart(ct_bstart:ct_bend));
                        end
                        % find normalize calcium and heart responses to
                        % Dark
                        for s=1:size(HeartCells(IDz).DarkStart,2)
                            ss = floor(HeartCells(IDz).DarkStart(s));
                            ss2 = find(HeartCells(IDz).CalciumTime>(ss),1);
                            Stimulus(ss2:min([(ss2+7),1200])) = 2;
                            ct_start= find(HeartCells(IDz).CalciumTime>(ss+20),1);
                            ct_end= find(HeartCells(IDz).CalciumTime>(ss+30),1);
                            ct_bstart = find(HeartCells(IDz).CalciumTime>(ss-20),1);
                            ct_bend = find(HeartCells(IDz).CalciumTime>(ss-10),1);
                            CellInfo.Dark_CR(s) = mean(normCal(ct_start:ct_end))-mean(normCal(ct_bstart:ct_bend));
                            
                            
                            ht_start= find(HeartCells(IDz).HeartTime>(ss+20),1);
                            ht_end= find(HeartCells(IDz).HeartTime>(ss+30),1);
                            ht_bstart = find(HeartCells(IDz).HeartTime>(ss-20),1);
                            ht_bend = find(HeartCells(IDz).HeartTime>(ss-10),1);
                            CellInfo.Dark_HR(s) = mean(normHeart(ct_start:ct_end))-mean(normHeart(ct_bstart:ct_bend));
                        end
                        % plot struggled triggered
                        boutTrig = [];
                        boutHeart = [];
                        for struggles = 1:length(HeartCells(IDz).TEnd)
                            ts = HeartCells(IDz).TEnd(struggles);
                            ct_ts = find(HeartCells(IDz).CalciumTime>(ts-40),1);
                            if (ct_ts+180) <= length(normCal)
                                bout_Trigger = normCal(ct_ts:(ct_ts+180));
                                bout_Heart = normHeart(ct_ts:(ct_ts+180));
                            else
                                sub = normCal(ct_ts:end);
                                bout_Trigger =[sub,nan(1,181-length(sub))];
                                sub_Heart = normHeart(ct_ts:end);
                                bout_Heart  =[sub_Heart,nan(1,181-length(sub_Heart))];
                            end
                            bas = median(bout_Trigger(1:20));
                            boutTrig = vertcat(boutTrig,bout_Trigger-bas);
                            bas_heart = median(bout_Heart(1:20));
                            boutHeart = vertcat(boutHeart,bout_Heart-bas);
                        end
                        CellInfo.boutTrig = nanmean(boutTrig,1);
                        CellInfo.boutHeart = nanmean(boutHeart,1);
                        CellInfo.CalciumTime = HeartCells(IDz).CalciumTime;
                        CellInfo.Tail = HeartCells(IDz).Tail;
                        CellInfo.TailTime = HeartCells(IDz).TailTime;
                        CellInfo.Stimulus = Stimulus;
                        
                        
                        Traces(m).AC_CellInfo = vertcat(Traces(m).AC_CellInfo,CellInfo);
                    end
                end
                
                
                tmp2(1) = sum((abs(MaskedCells(m).resHScore) - abs(MaskedCells(m).HScore))>0.2)/l;
                tmp2(2) = sum((abs(MaskedCells(m).resHScore) - abs(MaskedCells(m).HScore))>0.2)/l;
                
                tmp3(2)= max(MaskedCells(m).resHScore);
                tmp3(1)= -1*max(-1*MaskedCells(m).resHScore);
                
                tmp4(1) = -1*sum(MaskedCells(m).CPresHScore(useThresh)<(-1*THRESH ))/l;
                tmp4(2) = 1*sum(MaskedCells(m).CPresHScore(useThresh)>(THRESH ))/l;
                HScores{m,1} = vertcat(HScores{m,1},tmp);
                HScores{m,2} = vertcat(HScores{m,2},l);
                %HScores{m}(HScores{m} == 0) = NaN;
            end
        end
    end
end

%%
figure
RegionOffset=[];

for mask =125
    Rsq1 = []
    Offset = [];
    Offset_AC = [];
     Offset_C = [];
     AllCells = [];
      LagCorr = [];
     count = 1;
    for cell = 1:size(Traces(mask).C_CellInfo,1)
        currCell = Traces(mask ).C_CellInfo(cell);
        y = smooth(currCell.signal,3)';
        xs = currCell.HR;
        %xs2 = interp1(Traces(mask).AC_CellInfo(cell).HRTime,smooth(xs,5),Traces(mask).C_CellInfo(cell).signalTime);
        %xs2 = Traces(mask).AC_CellInfo(cell).HRTime;
        Predictors = [xs',ones(1,1200)'];
        b=Predictors(1:1199,:)\y(1:1199)';
        ytest = nansum(b.*Predictors',1);

        Rsq1(cell) = 1 - sum((y - ytest).^2)/sum((y - mean(y)).^2);
        [lagscore,lags] = xcorr(ytest,y,40,'coeff');
        [~,peakLag] = max(lagscore);
        Offset_AC(1,cell) = lags(peakLag);
        Offset(1,cell) = lags(peakLag);
        LagCorr(cell) = lagscore(peakLag);
        AllCells(count,:) = y;
        count = count + 1;
    end

%     for cell =21:24%1:size(Traces(mask).C_CellInfo,1)
%         y = smooth(Traces(mask ).C_CellInfo(cell).signal,3)';
%         currCell = Traces(mask).C_CellInfo(cell);
%         xs = currCell.HR;
%         %xs2 = interp1(currCell.HRTime,smooth(xs,5),currCell.signalTime);
%         %xs2 = currCell.HRTime;
%         Predictors = [xs',ones(1,1200)'];
%         b=Predictors(1:1199,:)\y(1:1199)';
%         ytest = nansum(b.*Predictors',1);
% 
%         Rsq1(cell) = 1 - sum((y - ytest).^2)/sum((y - mean(y)).^2);
%         [lagscore,lags] = xcorr(ytest,y,20,'coeff');
%         [~,peakLag] = max(lagscore);
%         Offset_C(cell) = lags(peakLag);
%         Offset(1,cell) = lags(peakLag);
%         LagCorr(cell) = lagscore(peakLag);
%         
%         AllCells(count,:) = y;
%         count = count + 1;
%     end
% 
%     RegionOffset{mask,1} = ([Offset_C]);
%     RegionOffset{mask,2} = ([Offset_AC]);
end
plot([1:1200],ytest)
hold on
plot([1:1200]+Offset(cell),y)
figure
hist(Offset,[-40:40])
figure
hold on
h = gcf
ct =currCell.CalciumTime;
plot(currCell.HRTime/60,mat2gray(currCell.HRraw),'Color',[0.8,0.2,0.8]);
plotErrorFill(AllCells,ct/60,[0.2,0.6,0.2],h)
plot(ct/60,currCell.Stimulus==4,'Color',[0.7,0.2,0.1])
plot(ct/60,currCell.Stimulus==2,'Color',[0.1,0.1,0.1])
plot(currCell.TailTime/60,currCell.Tail/2,'Color',[0.1,0.1,0.1])
h.Position=([0 0 1200 600])
xticks([0:15:30])
xlabel('Time (min)')

%% Scatter CR vs HR
close all
m = 125
figure
hold on
for i = 1:size(Traces(m).AC_CellInfo,1)
    scatter(Traces(m).AC_CellInfo(i).Salt_HR,Traces(m).AC_CellInfo(i).Salt_CR,5,[0.8,0.1,0.8],'filled')
end
for i = 1:size(Traces(m).C_CellInfo,1)
    scatter(Traces(m).C_CellInfo(i).Salt_HR,Traces(m).C_CellInfo(i).Salt_CR,5,[0.1,0.8,0.1],'filled')
end
axis([-1 1 -2 2])
plot([-1,1],[0,0],'--k')
plot([0,0],[-1,1],'--k')
figure
hold on
for i = 1:size(Traces(m).AC_CellInfo,1)
    scatter(Traces(m).AC_CellInfo(i).Dark_HR,Traces(m).AC_CellInfo(i).Dark_CR,5,[0.8,0.1,0.8],'filled')
end
for i = 1:size(Traces(m).C_CellInfo,1)
    scatter(Traces(m).C_CellInfo(i).Dark_HR,Traces(m).C_CellInfo(i).Dark_CR,5,[0.1,0.8,0.1],'filled')
end
axis([-1 1 -2 2])
plot([-1,1],[0,0],'--k')
plot([0,0],[-1,1],'--k')

%% BOUT TRIGGERED ACTIVITY
close all
figure
hold on
h = gcf
MaskTrigCor = [];
f = @(b,x) b(1).*exp(b(2).*x) + b(3);
x = 0:80;
for m=294
    
%     tmpB = [];
%     tmpH = [];
%     if size(Traces(m).C_CellInfo,1) > 10
%         for i= 1:size(Traces(m).C_CellInfo,1)
%             if ~isempty(Traces(m).C_CellInfo(i).boutTrig)
%                 BB = mat2gray(Traces(m).C_CellInfo(i).boutTrig);
%                 BB = BB - median(BB(10:20));
%                 BH = mat2gray(Traces(m).C_CellInfo(i).boutHeart);
%                 BH = BH - median(BH(10:20));
%                 tmpB = vertcat(tmpB,BB);
%                 tmpH = vertcat(tmpH,BH);
%             end
%             
%         end
%         
%         if ~isempty(tmpB)
%           corrBH = diag(corr(mean(tmpB,1)',mean(tmpH,1)'));
%           MaskTrigCor(m,2) = corrBH(1); 
%           
%             Predictors = [mean(tmpB,1)'];%,ones(1,181)'];
%             
%             Y = mean(tmpH,1);
%             b=max(Y(40:80))/max(Predictors(40:80));%Predictors(52:102)\Y(52:102)';
%             ytest = (b*Predictors');
%             Fit = ytest;
%             Error =((Y - ytest))/sum((Y - mean(Y)).^2);
%             MaskOffset(m,:) = Error;
%         end
%     end
    
    
    tmpB = [];
    tmpH = [];
    
    CalcTC = [];
    HeartTC = [];
    Fit = [];
    Error = [];
    useCorA = Traces(m).AC_CellInfo;
    if size(useCorA,1) > 10
      for i= 1:size(useCorA,1)
        if ~isempty(useCorA(i).boutTrig)
            BB = mat2gray(useCorA(i).boutTrig);
            BB = BB - median(BB(10:20));
            BH = mat2gray(useCorA(i).boutHeart);
            BH = BH - median(BH(10:20));
            
            Predictors = [BB'];%,ones(1,181)'];
            
            Y = BH;
            b=Predictors(52:112)\Y(52:112)';
            ytest = (b*Predictors');
            Fit_sub = ytest;
            Error_sub =((Y - ytest))/sum((Y - mean(Y)).^2);
            
            [~,peakheart] = max(BH);
            [~,peakcalc] = max(abs(BB));
            if (peakheart < 90) && (peakcalc < 90)
%                 y = BH(peakheart:(peakheart+80));
%                 tbl = table(x',y');
%                 mdl = fitnlm(tbl,f,[0,0,0]);
%                 c1 = mdl.Coefficients{:,'Estimate'};
%                 p1 = mdl.Coefficients{:,'pValue'};
%                 if abs(c1(2)) < 0.000001
%                     adfadsf
%                 end
%                 
%                 y = -1*BB(peakcalc:(peakcalc+80));
%                 tbl = table(x',y');
%                 try
%                     mdl = fitnlm(tbl,f,[0,0,0]);
%                     c2 = mdl.Coefficients{:,'Estimate'};
%                     p2 = mdl.Coefficients{:,'pValue'};
%                     if (p2(2)+p1(2)) < 0.001
%                         HeartTC = [HeartTC,c1(2)];
%                         CalcTC = [CalcTC,c2(2)];
%                     end
% 
% 
%                 end
                    tmpB = vertcat(tmpB,BB);
                    tmpH = vertcat(tmpH,BH);
                    Fit = vertcat(Fit,Fit_sub);
                    Error = vertcat(Error,Error_sub);
            end
            
            
           
        end

      end
      if ~isempty(tmpB)
%           corrBH = diag(corr(mean(tmpB,1)',mean(tmpH,1)'));
%           MaskTrigCor(m,2) = corrBH(1); 
%           
%             Predictors = [mean(tmpB,1)'];%,ones(1,181)'];
%             
%             Y = mean(tmpH,1);
%             b=Predictors(52:102)\Y(52:102)';
%             ytest = (b*Predictors');
%             Fit = ytest;
%             Error =((Y - ytest))/sum((Y - mean(Y)).^2);
%             MaskOffset(m,:) = Error;
      end
    end
end
plotErrorFill(tmpB,[-40:1.4:(1.4*152)],[0.2,0.2,0.7],h)
plotErrorFill(tmpH,0.9*[-40:1.4:(1.4*152)],[0.9,0.2,0.7],h)
plotErrorFill(Error,[-40:1.4:(1.4*152)],[0.9,0.1,0.2],h)
plotErrorFill(Fit,[-40:1.4:(1.4*152)],[0.1,0.1,0.1],h)
plot([-40 160],[0,0],'--k')
axis([-40 180 -.5 1])
xticks([-40:40:160])
yticks([-.6:0.3:0.9])
xlabel('Time from struggle (s)')
ylabel('Normalized calcium or heart rate')
% NetError = mean(abs(MaskOffset),2);
% NetError(NetError == 0) = nan;
[~,peakH] = max(tmpH,[],2);
[~,peakB] = min(tmpB,[],2);
figure
%scatter(peakB,peakH)
hist(peakB-peakH,[-90:1:90])
figure
hold on
for i = 1:33
    plot(tmpH(i,:),'r')
    plot(tmpB(i,:),'g')
    
end
%%

for m = 1:294
    
    if ~isempty(Peaks{m})
        MeanPF(m,:) = nanmean(Peaks{m},1);
        SerrorPF(m,:) = nanstd(Peaks{m},[],1)/sqrt(size(Peaks{m},1));
    end
    if ~isempty(HScores{m})
        MeanHS(m,:) = sum(HScores{m,1}.*HScores{m,2},1)/sum(HScores{m,2},1);
        %MeanHS(m,:) = nanmedian(HScores{m,1},1);
        if sum(HScores{m,1}(:,1)) < 0
            l = size(HScores{m,2},1);
            bootstrapped = zeros(1,100);
            for b = 1:1000
                list = randperm(l);
                boots = list(2:end);
                bootstrapped(b) = sum(HScores{m,1}(boots,1).*HScores{m,2}(boots),1)/sum(HScores{m,2}(boots),1);
            end
            bootstrapped = sort(bootstrapped);
            SerrorHS(m,1,1) = bootstrapped(25);
            SerrorHS(m,1,2) = bootstrapped(975);
        else
            SerrorHS(m,1,:) = 0;
        end
        if sum(HScores{m,1}(:,2)) > 0
            l = size(HScores{m,2},1);
            bootstrapped = zeros(1,100);
            for b = 1:1000
                list = randperm(l);
                boots = list(2:end);
                bootstrapped(b) = sum(HScores{m,1}(boots,2).*HScores{m,2}(boots),1)/sum(HScores{m,2}(boots),1);
            end
            bootstrapped = sort(bootstrapped);
            SerrorHS(m,2,1) = bootstrapped(25);
            SerrorHS(m,2,2) = bootstrapped(975);
        else
            SerrorHS(m,2,:) = 0;
        end
    end
    if ismember(m,[1]);%[1,81:89,94,114,275])
        MeanHS(m,:) = 0;
        SerrorHS(m,:) = 0;
        %MeanPF(m,:) =0;
        %SerrorPF(m,:) = 0;
    end
end
% 
% idm = kmeans(MaskOffset,8);
% [~,ids] = sort(sum(abs(MaskOffset),2));
% figure
% imagesc(MaskOffset(ids,:),[-0.1,0.1])
%%
close all

figure
hold on
CMap1 = [0.8,0.1,0.4;0.1,0.1,0.9;0.9,0.7,0.7;0.2,0.2,0.2];

for type = 1:4
    figure
    hold on
    bar(1:294,MeanPF(:,type),'FaceColor',CMap1(type,:),'LineStyle','none');
    errorbar(1:294,MeanPF(:,type),SerrorPF(:,type),'.','Color',[0,0,0],'CapSize',0);
    %plot(1:294,MeanPF(:,type),'Color',CMap1(type,:),'LineWidth',2);
    
    thresh = 0.2;
    
    UseTicks = find(MeanPF(:,type)>thresh);
    xticks(UseTicks)
    xticklabels({MaskDatabaseNames{UseTicks}})
    xtickangle(45)
    h = gcf;
    h.Position=([0 0 1200 800])
    axis([0 295 0 1])
    yticks([0:0.25:1])
end
% 111 = PAG; 15,39,73 = Habenula; %289 = subpallium; 125 = Area Postrema
% 3 = POA'
% 4 = pretectum?
% 50 = 'Diencephalon - Oxtl Cluster 1 in Preoptic Area'
% 62 = POA
% 64 (pre-tectal)
% 121 = 'Rhombencephalon - 6.7FDhcrtR-Gal4 Stripe 2'
% 117 = 'Rhombencephalon - 6.7FDhcrtR-Gal4 Cluster 3'
% 159 'Rhombencephalon - Glyt2 Cluster 10'
% 175 'Inferior Olive'
% 202 'Olig2'
% 216 Qrfp neuron cluster sparse (nemo?)
% 248 'Rhombencephalon - Vglut2 cluster 2'
% 254 
% 263 = Spinal Cord
% 265 = SpinalCord glyt2 stripe
[Hfreq,HeartMasks] = sort(MeanPF(:,1));
HeartMasks = flip(HeartMasks);
Hfreq = flip(Hfreq);
figure
hold on
flipSTD = (SerrorPF((HeartMasks),1));
errorbar(1:15,Hfreq(1:15),flipSTD((1:15)),'Color',[1,0.2,1],'CapSize',0)
errorbar(1:15,MeanPF(HeartMasks(1:15),2),SerrorPF(HeartMasks(1:15),2),'Color',[0.2,0.3,1],'CapSize',0)
errorbar(1:15,MeanPF(HeartMasks(1:15),3),SerrorPF(HeartMasks(1:15),3),'Color',[0.8,0.3,0],'CapSize',0)
errorbar(1:15,MeanPF(HeartMasks(1:15),4),SerrorPF(HeartMasks(1:15),4),'Color',[0.2,0.2,0.2],'CapSize',0)
xticks(1:15)
yticks([0:0.3:0.6])
axis([0 16 0 0.6])
xticklabels({MaskDatabaseNames{HeartMasks(1:15)}})
figure
hold on
CMap2 = [0.9,0.1,0.9;0.1,0.9,0.1];
for type = 1:2
     bar(1:294,MeanHS(:,type),'FaceColor',CMap2(type,:),'LineStyle','none');
    errorbar(1:294,MeanHS(:,type),SerrorHS(:,type,1),SerrorHS(:,type,2),'.','Color',CMap2(type,:)/5,'CapSize',0,'LineWidth',0.25);
   
    
    
end
thresh = 0.015;
plot([0 295],[-1*thresh,-1*thresh],'--','Color',[0.97,0.3,0.97])
plot([0 295],[1*thresh,1*thresh],'--','Color',[0.3,0.97,0.3])
UseTicks = find(sum(abs(MeanHS),2)>thresh);
xticks(UseTicks)
yticks(2*[-0.1:0.05:0.1])
xticklabels({MaskDatabaseNames{UseTicks}})
xtickangle(90)
h = gcf;
h.Position=([0 0 1200 800])
%xticks(1:294)
%xticklabelangle(45)
axis([0 295 -.2 .2])
figure
hold on
scatter(MeanHS(:,2),MeanHS(:,1))
plot([-1 1],[0,0],'--k')
plot([0,0],[-1,1],'--k')
axis([-0.3 0.3 -0.3 0.3])

%%
%addpath('C:\Users\Engert\Documents\MATLAB\SPIMAnalyzer\')
 VglutBrain = tiffread2([HomePath,'VglutRef2.tif']);
 VglutStack=cat(3,VglutBrain.data);
 VglutMask = VglutStack>7;

 for reg = 1:5
    Counts{reg} = zeros(size(VglutMask));
 end
for stack = 1:55
    stack
    load([paths{stack},'\','FishPeaks.mat'])
    load([paths{stack},'\','FishHeart.mat'])
    load([paths{stack},'\','MappedRscores.mat'])

    for reg = 1:4
        Counts{reg} = Counts{reg} + (regSCloc == reg).*(abs(MappedRScores{reg})>0.3);
    end
    Counts{5} = Counts{5} + (regSCloc > 0);
end
Eyes = ExtractMask(78,MaskDatabase);

%%
 VglutMask = VglutStack>7;
MASK = zeros(size(Eyes));
for m = [60]
    MASK = MASK + ExtractMask(m,MaskDatabase);
    MASK = MASK > 0;
end
close all
figure
se = strel('disk',10);
se2 = strel('disk',1);
VglutMask2 = permute(VglutMask,[2,1,3]);
for reg = [5,4,3,2,1]
    tmp = Counts{reg}.*VglutMask;
    tmp=tmp.*~Eyes;
    %tmp=tmp.*MASK;
    tmp = permute(tmp,[2,1,3]);
    
    
    for slice = 1:8
        subplot(8,5,5*(slice-1)+reg)
        %figure
        vglutslice = max(VglutMask2(:,:,((slice-1)*17+1):(slice*17)),[],3);
        
        vglutslice = imopen(vglutslice,se);
        oline = bwperim(vglutslice,4);
        oline = imdilate(oline,se2);
        
        if reg == 5
            tmpimage = (1-sum(tmp(:,:,((slice-1)*17+1):(slice*17))/2,3)/54);
            imshow(tmpimage-oline/2);
            NCount(:,:,slice) =sum(tmp(:,:,((slice-1)*17+1):(slice*17))/2,3);
        else
            tmp(tmp<=1) = 0; % was 0
            
            tmpimage = (sum(tmp(:,:,((slice-1)*17+1):(slice*17)),3)./NCount(:,:,slice));
            tmpimage=tmpimage.*(NCount(:,:,slice)>2);
            tmpimage=1-tmpimage;
            tmpimage(isnan(tmpimate))=1;
            imshow(tmpimage-oline);
            alltmp(:,:,slice) = tmpimage;
            colormap(pink)
        end
        %NCount(NCount == 0) = 1;
    end
 
end
   

%%

Delays = zeros(size(Eyes));
for m = [UseTicks']
    MASK = ExtractMask(m,MaskDatabase) > 0;
    Delays(MASK) = RegionOffset(m);
end
DiscDelays = discretize(Delays,[-20:2:20]);

posDelays = Delays;
posDelays(posDelays < 0) = 0;
negDelays = -1*Delays;
negDelays(negDelays < 0) = 0;
ColorDelays = zeros(size(Eyes,1),size(Eyes,2),3,size(Eyes,3));
ColorDelays(:,:,1,:) = negDelays/5;
ColorDelays(:,:,3,:) = posDelays/5;

%% Make Delay Maps

 %VglutBrain = tiffread2('T:\Dropbox\2p transfer\MasterVGlut\VglutRef2.tif');
 %VglutStack=cat(3,VglutBrain.data);
 %VglutMask = VglutStack>5;
OffSetMap = zeros(1100,621,138,'uint8');
OffSetMap2 = zeros(1100,621,138,'uint8');
for stack = 1:55
    stack
    load([paths{stack},'\','OffSet.mat'])


    
    OffSetMap = OffSetMap + uint8(regOffset<-5);
    OffSetMap2 = OffSetMap2 + uint8(regOffset>5);
end
Eyes = ExtractMask(78,MaskDatabase);
%%
AllBTrigs = [];
for m = 1:294
    if ~isempty(Traces(m).AC_CellInfo)
        tmp = vertcat(Traces(m).AC_CellInfo.boutTrig);
        AllBTrigs = vertcat(AllBTrigs,tmp);
    end
    if ~isempty(Traces(m).C_CellInfo)
        tmp = vertcat(Traces(m).C_CellInfo.boutTrig);
        AllBTrigs = vertcat(AllBTrigs,tmp);
    end
end