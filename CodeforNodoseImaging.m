clear variables
addpath('C:\Users\Engert\Documents\MATLAB\SPIMAnalyzer\MIFolder')
addpath('C:\Users\Engert\Documents\MATLAB\TSNE')
addpath('C:\Users\Engert\Documents\MATLAB\Colormaps')
addpath('C:\Users\Engert\Documents\MATLAB\SPIMAnalyzer')
addpath('C:\Users\Engert\Documents\MATLAB\TwoP\CHATA')


HomePath = 'I:\RawData\Figure5\NodoseImaging\';

for i = 1:55
    paths{i} = [HomePath,sprintf('Fish%1d',i)];
end

rightside = load([HomePath,'RightSideMasks.mat']);
leftside = load([HomePath,'LeftSideMasks.mat']);
%%
for m = 1:14
    HScores{m,1} = [];
    HScores{m,2} = [];
    Peaks{m} =[];
    Traces(m).AC_CellInfo = [];
    Traces(m).C_CellInfo = [];
end
for stack = [1:5,7:9]
    load([paths{stack},'MaskedData.mat'])
    load([paths{stack},'\','HeartCellData.mat'])
    for i = 1:size(HeartCells,2)
        IDZMap(i) = size(HeartCells(1,i).dfof,1);
    end
    Zsearch = [0,cumsum(IDZMap)];
    for m = 1:7
        l = sum(~isnan(MaskedCells(m).IDs));
        if l > 20
            tmp =[];
            
            for i = 1:7
                tmp(1,i) = sum(MaskedCells(m).Peak == i)/l;
            end
            bcells = MaskedCells(m).RScore(2,:) >0.2;
            hcells = MaskedCells(m).Peak == 1;
            Peaks{m}=vertcat(Peaks{m},tmp);
            tmp = [];
            group = 2; % CHANGE ME
            THRESH = 0.3; % CHANGE ME
            if group == 1
                ScoreType = MaskedCells(m).HScore;
            else
                if group == 2
                    ScoreType = MaskedCells(m).BScore;
                else
                    ScoreType = MaskedCells(m).BSlowScore;
                end
            end
            sorted = sort(MaskedCells(m).RScore(group,MaskedCells(m).Peak == group));%RScore(1,bcells);%sort((MaskedCells(m).RScore(8,bcells))-(MaskedCells(m).RScore(2,bcells)));
            l = sum(~isnan(MaskedCells(m).HScore));
            l2 = length(sorted);
            
            if l >20
                FivePer = l2*0.05;
                thresh1 = sorted>0;%THRESH ;
                thresh2= MaskedCells(m).Peak == 1;
                thresh3= MaskedCells(m).Peak == group;
                BScore = MaskedCells(m).RScore(1,:);
                useThresh = thresh3;
                useScores=ScoreType(useThresh);%RScore(group,useThresh);%HScore(useThresh);
                %useScores = BScore(useThresh);
                useError = MaskedCells(m).MSEs(1,useThresh);
                tmp(1) = -1*sum((useScores<(-1*THRESH))&(abs(useError)>THRESH))/l;%nanmedian(sorted(1:ceil(FivePer)));
                tmp(2) = sum((useScores>THRESH)&(abs(useError)>THRESH))/l;%nanmedian(sorted(floor(l2-FivePer):l2));
                                
                findHC = find((useScores>THRESH)&(abs(useError)>THRESH));
                findHAC = find((useScores<(-1*THRESH))&(abs(useError)>THRESH));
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
                        normHeart = mat2gray(HeartCells(IDz).HRregress);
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
                HScores{m,2} = vertcat(HScores{m,2},l); % length of all units in mask
                %HScores{m}(HScores{m} == 0) = NaN;
            end
        end
    end
end

%%
figure
RegionOffset=[];
close all
for mask = 2
    Rsq1 = []
    Offset = [];
    Offset_AC = [];
     Offset_C = [];
     AllCells = [];
     count = 1;
      s = 1;
     z = 1;
     UseTraces = Traces(mask).C_CellInfo;
     Group = find(([UseTraces.stack] == s) & ([UseTraces.Z] == z));% & [(idE==1)']);
    for cell = Group
    %1:size(Traces(mask).C_CellInfo,1)
        currCell = UseTraces(cell);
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

%     for cell =1:size(Traces(mask).C_CellInfo,1)
%         currCell = Traces(mask).C_CellInfo(cell);
%         y = smooth(currCell.signal,3)';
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
plot([1:1200],y)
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
figure
hold on
C = colormap(parula(8));
for i = 1:7
    if length(RegionOffset{i,1})>10
    [n,b] = hist(RegionOffset{i,1},[-16:1:16]);
    n = n/sum(n);
    plot(b,n,'Color',C(i,:))
    end
end
%% Scatter CR vs HR
close all
m = 1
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
AllError = [];
AllSignal = [];
AllHeart = [];
MaskIDs = [];
Delay_Table{group}=[];
for m=1:7
    dcount = 1;
UseTraces = Traces(m).C_CellInfo;    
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
    if size(UseTraces,1) >= 1
      for i= 1:size(UseTraces,1)
        if ~isempty(UseTraces(i).boutTrig)
            BB = mat2gray(UseTraces(i).boutTrig);
            BB = BB - median(BB(10:20));
            BH = mat2gray(UseTraces(i).boutHeart);
            BH = BH - median(BH(10:20));
            
            Predictors = [BB'];%,ones(1,181)'];
            
            Y = BH;
            b=Predictors(52:112)\(Y(52:112))';
            ytest = (b*Predictors');
            Fit_sub = ytest;
            Error_sub =((Y - ytest))/sum((Y - mean(Y)).^2);
            [tmp,lags] = xcorr(BH,BB,60);
            [~,tmp2] = max(tmp);
            Delay_Table{group}{m}(dcount,1) = lags(tmp2);
            Delay_Table{group}{m}(dcount,2) = UseTraces(i).stack;
            dcount = dcount+1;
            [~,peakheart] = max(BH);
            [~,peakcalc] = max(abs(BB));
            if (peakheart < 90) && (peakcalc < 180)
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
    MaskIDs = [MaskIDs,m*ones(1,size(Error,1))];
    AllError = vertcat(AllError,Error);
    AllHeart = vertcat(AllHeart,tmpH);
    AllSignal = vertcat(AllSignal,tmpB);
end
peakB = max(abs(mean(tmpB,1)));
peakH = max(abs(mean(tmpH,1)));
peakF = max(abs(mean(Fit,1)));

plotErrorFill(tmpB/peakB,[-40:1.4:(1.4*152)],[0.2,0.2,0.7],h)

plotErrorFill(Error,[-40:1.4:(1.4*152)],[0.9,0.1,0.2],h)
plotErrorFill(Fit/peakF,[-40:1.4:(1.4*152)],[0.1,0.1,0.1],h)
plotErrorFill(tmpH/peakH,[-40:1.4:(1.4*152)],[0.9,0.2,0.7],h)
plot([-40 160],[0,0],'--k')
axis([-40 160 -1.1 1.1])
xticks([-40:40:160])
yticks([-1:0.5:1])

%NetError = mean(abs(MaskOffset),2);
%NetError(NetError == 0) = nan;
[~,peakH] = max(tmpH,[],2);
[~,peakB] = min(tmpB,[],2);
figure
hist(peakB-peakH,[-180:3:180])
%% RUN AFTER ALL DELAY TABLES MADE
CMap = colormap(parula(5));
figure
hold on
DelayTally = [];
for m = [1,2,3,4,5,6,7]
    FinalTable{m} = vertcat(Delay_Table{1}{m},Delay_Table{7}{m});%,Delay_Table{7}{m});
    [n,b] = hist(-1*FinalTable{m}(:,1),-50:3:40);
    DelayTally(m,:) = n;%/sum(n);
    if ismember(m,[2,3,4,5,6])
        plot(1.4*b,DelayTally(m,:),'Color',CMap(m-1,:),'LineWidth',1);%,'LineWidth',1)
        plot(-1.4*[median(FinalTable{m}(:,1)),median(FinalTable{m}(:,1))],[0,60],'--','Color',CMap(m-1,:))
    else
        if m == 1
            c = [0,1,0];
            plot(1.4*b,DelayTally(m,:),'Color',c,'LineWidth',0.5);%,'LineWidth',0.5)
             plot(-1.4*[median(FinalTable{m}(:,1)),median(FinalTable{m}(:,1))],[0,60],'--','Color',c)
  
        else
            if m == 7
                c = [1,0,0];
                plot(1.4*b,DelayTally(m,:),'Color',c,'LineWidth',0.5);
                plot(-1.4*[median(FinalTable{m}(:,1)),median(FinalTable{m}(:,1))],[0,60],'--','Color',c)
            end
        end


    end
end
axis([-30 30 0 100])
xticks([-30:15:30])
yticks([0 50 100])
%%
figure
hold on
clustMean = [];
close all
TotEr = [];
Delay = [];
for n = 1:100
k =1;
idE = kmeans(AllError(:,16:75),k);
for i = 1:k
    USE = (idE==i)' &(MaskIDs >= 1);
    clustMean(i,:) = mean(AllError(USE,:),1);

    mS =max(abs(mean(AllSignal(USE,:),1)));
    mH =max(abs(mean(AllHeart(USE,:),1)));
    if n ==100
        figure
        hold on
        h = gcf
        plotErrorFill(AllSignal(USE,:)/mS,[-40:1.4:(1.4*152)],[0.2,0.2,0.7],h)
        plotErrorFill(AllHeart(USE,:)/mH,[-40:1.4:(1.4*152)],[0.9,0.1,0.2],h)
        plotErrorFill(2*AllError(USE,:),[-40:1.4:(1.4*152)],[0.1,0.1,0.1],h)
    end
    TotEr(i) = sum(abs(mean(AllError(USE,16:75),1)));
    plot([-40 210],[0,0],'--k')
    axis([-40 210 -1.1 1.1])
    [tmp,lags] = xcorr(mean(AllSignal(USE,:),1)',mean(AllHeart(USE,:),1)');
    [~,tmp2] = min(tmp);
    Delay(i) = lags(tmp2);
end


%%
[~,HeartClust] = min(TotEr);
HeartClust
[FT(n),FastClust] = min(Delay);
[ST(n),SlowClust] = max(Delay);
for i = 1:7
    ClustRegion(i,n) = sum((idE==HeartClust )'&(MaskIDs == i))/sum((idE==HeartClust ));
    ClustRegion_Fast(i,n) = sum((idE==FastClust)'&(MaskIDs == i))/sum((idE==FastClust));
    ClustRegion_Slow(i,n) = sum((idE==SlowClust)'&(MaskIDs == i))/sum((idE==SlowClust));
end


end
figure
imagesc(corr(clustMean(:,16:75)'))
figure
hold on
bar(1:7,mean(ClustRegion,2),'FaceColor',[0.9,0.2,0.7])
errorbar(1:7,mean(ClustRegion,2),std(ClustRegion,[],2),'ok','CapSize',0)
xticks(1:7)
xticklabels({'PLL','N1','N2','N3','N4','PG','Visceral'})
axis([0 8 0 1])
yticks([0:0.25:1])

figure
hold on
bar(1:7,mean(ClustRegion_Fast,2),'FaceColor',[0.9,0.2,0.7])
errorbar(1:7,mean(ClustRegion_Fast,2),std(ClustRegion_Fast,[],2),'ok','CapSize',0)
xticks(1:7)
xticklabels({'PLL','N1','N2','N3','N4','PG','Visceral'})
axis([0 8 0 1])
yticks([0:0.25:1])

figure
hold on
bar(1:7,mean(ClustRegion_Slow,2),'FaceColor',[0.9,0.2,0.7])
errorbar(1:7,mean(ClustRegion_Slow,2),std(ClustRegion_Slow,[],2),'ok','CapSize',0)
xticks(1:7)
xticklabels({'PLL','N1','N2','N3','N4','PG','Visceral'})
axis([0 8 0 1])
yticks([0:0.25:1])
%%
MeanPF = [];
SerrorPF = [];
for m = 1:7
    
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
                bootstrapped(b) = sum(HScores{m,1}(boots,1).*HScores{m,2}(boots),1);%/sum(HScores{m,2}(boots),1);
            end
            bootstrapped = sort(bootstrapped);
            SerrorHS(m,1,1) = bootstrapped(25);
            SerrorHS(m,1,2) = bootstrapped(975);
            SerrorHS(m,1,3) = bootstrapped(500);
        else
            SerrorHS(m,1,:) = 0;
        end
        if sum(HScores{m,1}(:,2)) > 0
            l = size(HScores{m,2},1);
            bootstrapped = zeros(1,100);
            for b = 1:1000
                list = randperm(l);
                boots = list(2:end);
                bootstrapped(b) = sum(HScores{m,1}(boots,2).*HScores{m,2}(boots),1);%/sum(HScores{m,2}(boots),1);
            end
            bootstrapped = sort(bootstrapped);
            SerrorHS(m,2,1) = bootstrapped(25);
            SerrorHS(m,2,2) = bootstrapped(975);
            SerrorHS(m,2,3) = bootstrapped(500);
        else
            SerrorHS(m,2,:) = 0;
        end
    end
%     if ismember(m,[1]);%[1,81:89,94,114,275])
%         MeanHS(m,:) = 0;
%         SerrorHS(m,:) = 0;
%         %MeanPF(m,:) =0;
%         %SerrorPF(m,:) = 0;
%     end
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
CMap1 = [0.8,0.1,0.4;0.1,0.1,0.9;0,0,0;0,0,0;0,0,0;0.9,0.7,0.7;0.2,0.2,0.2];

for type = [1:7]
    errorbar(1:7,MeanPF(:,type),SerrorPF(:,type),'Color',CMap1(type,:),'CapSize',0);
    plot(1:7,MeanPF(:,type),'Color',CMap1(type,:),'LineWidth',2);
end
xticks(1:7)
xticklabels({'PLL','N1','N2','N3','N4','PG','Visceral'})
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
errorbar(1:7,Hfreq(1:7),flipSTD((1:7)),'Color',[1,0.2,1],'CapSize',0)
errorbar(1:7,MeanPF(HeartMasks(1:7),2),SerrorPF(HeartMasks(1:7),2),'Color',[0.2,0.3,1],'CapSize',0)
errorbar(1:7,MeanPF(HeartMasks(1:7),3),SerrorPF(HeartMasks(1:7),3),'Color',[0.8,0.3,0],'CapSize',0)
errorbar(1:7,MeanPF(HeartMasks(1:7),4),SerrorPF(HeartMasks(1:7),4),'Color',[0.2,0.2,0.2],'CapSize',0)
xticks(1:7)
Labels = {'PLL','N1','N2','N3','N4','PG','Visceral'};
xticklabels(Labels(HeartMasks))
yticks([0:0.3:0.6])
axis([0 16 0 0.6])
%xticklabels({MaskDatabaseNames{HeartMasks(1:7)}})
figure
hold on
CMap2 = [0.9,0.1,0.9;0.1,0.9,0.1];
for type = 1:2
     bar(1:7,SerrorHS(:,type,3)/8,'FaceColor',CMap2(type,:),'LineStyle','none');
    errorbar(1:7,SerrorHS(:,type,3)/8,SerrorHS(:,type,1)/8,SerrorHS(:,type,2)/8,'.','Color',CMap2(type,:)/5,'CapSize',0,'LineWidth',0.25);
   
    
    
end

plot([0 8],[-1*thresh,-1*thresh],'--','Color',[0.97,0.3,0.97])
plot([0 8],[1*thresh,1*thresh],'--','Color',[0.3,0.97,0.3])
UseTicks = find(sum(abs(MeanHS),2)>=0);
xticks(1:7)
yticks([-5:5:20])
xticklabels({'PLL','N1','N2','N3','N4','PG','Visceral'})
xtickangle(90)
h = gcf;
h.Position=([0 0 400 400])
%xticks(1:294)
%xticklabelangle(45)
axis([0 8 -5 20])
ylabel('Number of HR-related cells/fish')
figure
hold on
scatter(MeanHS(:,2),MeanHS(:,1))
plot([-1 1],[0,0],'--k')
plot([0,0],[-1,1],'--k')
axis([-0.3 0.3 -0.3 0.3])

%%
% 
%  VglutBrain = tiffread2('T:\Dropbox\2p transfer\MasterVGlut\VglutRef2.tif');
%  VglutStack=cat(3,VglutBrain.data);
%  VglutMask = VglutStack>7;
left = [2,3,8];
right = [1,4,5,7,9];
AllRightMask = zeros(1536,1536,46);
AllLeftMask = zeros(1536,1536,46);
for i = 1:7
    if i == 7 
        rightside.NodoseMasks{i}.mask(:,:,9) = 0;
        leftside.NodoseMasks{i}.mask(:,:,8) = 0;
    end
    AllRightMask = AllRightMask + rightside.NodoseMasks{i}.mask;
    AllLeftMask = AllLeftMask + leftside.NodoseMasks{i}.mask;
end

 for reg = 1:5
    Counts{reg} = zeros(size(AllLeftMask));
 end
 
for stack = right
    stack
    load([paths{stack},'\','FishPeaks.mat'])
    load([paths{stack},'\','FishHeart.mat'])
    load([paths{stack},'\','MappedRscores.mat'])
    regcount = 1;
    for reg = [1,2,5,7]
        Counts{regcount} = Counts{regcount} + (regSCloc == reg).*(abs(MappedRScores{reg})>0.3);
        regcount = regcount+1;
    end
    Counts{5} = Counts{5} + (regSCloc > 0);
end

rside = imread([HomePath,'RightSideProjection.tif']);
lside = imread([HomePath,'LeftSideProjection.tif']);

%%
 AllMask2 = AllRightMask>0;
% MASK = zeros(size(Eyes));
% for m = [60]
%     MASK = MASK + ExtractMask(m,MaskDatabase);
%     MASK = MASK > 0;
% end
close all
figure
se = strel('disk',10);
se2 = strel('disk',4);
% VglutMask2 = permute(VglutMask,[2,1,3]);
for reg = [5,1:4,6]
    if reg ~= 6
        tmp = Counts{reg}.* AllMask2 ;
    end
    %tmp=tmp.*~Eyes;
    %tmp=tmp.*MASK;
    %tmp = permute(tmp,[2,1,3]);
    
    
    for slice = 1
        %subplot(1,6,reg)
        figure
        vglutslice = max(AllMask2 (:,:,((slice-1)*46+1):(slice*46)),[],3);
        
        vglutslice = imopen(vglutslice,se);
        oline = bwperim(vglutslice,4);
        oline = imdilate(oline,se2);
        
        if reg == 5
            tmpimage = (1-sum(tmp(:,:,((slice-1)*46+1):(slice*46))/26,3));
            imshow(tmpimage-oline/2);
            NCount(:,:,slice) =sum(tmp(:,:,((slice-1)*46+1):(slice*46)),3);
        else
            if reg == 6
                nodoline2 = zeros(size(rside),'uint8');
                for i = 1:7
                    nodoslice = (max(leftside.NodoseMasks{i}.mask,[],3));

                    nodoslice = imopen(nodoslice,se);
                    nodoline = bwperim(nodoslice,4);
                    nodoline = imdilate(nodoline,se2);
                    nodoline2 = nodoline2 + uint8(100*nodoline);
                    
                end
                imshow(lside+nodoline2)
            else
            
                tmp(tmp<1) = 0;

                tmpimage = (sum(tmp(:,:,((slice-1)*46+1):(slice*46)),3))/15;%./NCount(:,:,slice));
                tmpimage=tmpimage;%.*(NCount(:,:,slice)>2);
                tmpimage=tmpimage;
                imshow(tmpimage+oline);
                alltmp(:,:,slice) = tmpimage;
                colormap(pink)
            end
        end
        NCount(NCount == 0) = 1;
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
