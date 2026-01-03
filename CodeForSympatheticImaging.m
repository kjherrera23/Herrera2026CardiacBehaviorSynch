HomePath = 'I:\RawData\Figure3\SympatheticImaging\WildType\';

for i = 1:4
    paths{i} = [HomePath,sprintf('Fish%1d',i)];
end

HomePath = 'I:\RawData\Figure3\SympatheticImaging\Propranolol\';

for i = 1:3
    paths{i} = [HomePath,sprintf('Fish%1d',i)];
end
%%
AllHeart = [];
AllTrig = [];
for stack = 1:4
pathname = paths{stack};
load([pathname,'\','PlaneData.mat'])
allZScores{stack} = [];
allZShuffle{stack} = [];
AllAntScores{stack}= [];
AllAntShuffle{stack} = [];
AllPostScores{stack}= [];
AllPostShuffle{stack} = [];
IntraPostScores{stack} = [];
IntraAntScores{stack} = [];
AllCrossScores{stack} = [];
load([pathname,'\','PosteriorMask.mat'])
load([pathname,'\','AnteriorMask.mat'])
for Z = 1:length(PlaneData)
    AntTrig{Z} = [];
    PostTrig{Z} = [];
    if ~isempty(PlaneData(Z).bTrigHR)
        AllHeart = vertcat(AllHeart,mat2gray(PlaneData(Z).bTrigHR-mean(PlaneData(Z).bTrigHR(1:10))));
        AllTrig = vertcat(AllTrig,mat2gray(mean(PlaneData(Z).bTrigHeart,1)));
    end
    allZScores{stack} = vertcat(allZScores{stack},PlaneData(Z).ScoreVals);
    allZShuffle{stack} = vertcat(allZShuffle{stack},PlaneData(Z).ShuffleVals);
    AnteriorCells = unique(Anterior(:,:,Z).*(PlaneData(Z).CellLocs));
    AnteriorCells(AnteriorCells == 0) = [];
    PosteriorCells = unique(Posterior(:,:,Z).*(PlaneData(Z).CellLocs));
    PosteriorCells(PosteriorCells == 0) = [];
    AllAntScores{stack}= [AllAntScores{stack},PlaneData(Z).ScoreVals(AnteriorCells)'];
    AllPostScores{stack}= [AllPostScores{stack},PlaneData(Z).ScoreVals(PosteriorCells)'];
    
    AllAntShuffle{stack}= [AllAntShuffle{stack},PlaneData(Z).ShuffleVals(AnteriorCells)'];
    AllPostShuffle{stack}= [AllPostShuffle{stack},PlaneData(Z).ShuffleVals(PosteriorCells)'];
    
    AntSignal = PlaneData(Z).Cells(AnteriorCells,:);
    PostSignal = PlaneData(Z).Cells(PosteriorCells,:);
    if ~isempty(PlaneData(Z).bTrigHeart)
        AntTrig{Z} = PlaneData(Z).bTrigHeart(AnteriorCells,:);
        PostTrig{Z} = PlaneData(Z).bTrigHeart(PosteriorCells,:);
    end
    for i = 1:(size(AntSignal,1)-1)
        for j = (i+1):size(AntSignal,1)
            currScore = corr(AntSignal(i,:)',AntSignal(j,:)');
            IntraAntScores{stack} = [IntraAntScores{stack},currScore];
        end
    end
    
    for i = 1:(size(PostSignal,1)-1)
        for j = (i+1):size(PostSignal,1)
            currScore = corr(PostSignal(i,:)',PostSignal(j,:)');
            IntraPostScores{stack} = [IntraPostScores{stack},currScore];
        end
    end
    
    for i = 1:size(PostSignal)
        for j = 1:size(AntSignal)
            currScore = corr(PostSignal(i,:)',AntSignal(j,:)');
            AllCrossScores{stack} = [AllCrossScores{stack},currScore];
        end
    end
end

[n,b] = hist(allZScores{stack},[-1:0.05:1]);
nAll(stack,:) = n/sum(n);
end
figure
hold on
bar(b,mean(nAll),'FaceColor',[0.5,0.5,0.5])
errorbar(b,mean(nAll),std(nAll)/sqrt(5),'Color',[0,0,0],'CapSize',0)

figure
hold on
h = gcf
plotErrorFill(AllTrig,[-15:100],[0.3,1,0.3],h)
plotErrorFill(AllHeart,[-15:100],[0.8,0.2,0.8],h)

%%
figure
hold on
TotalAnt = [];
TotalPost = [];

TotalAntShuffle = [];
TotalPostShuffle = [];
for i = 1:4;
m1(i) = mean(AllAntScores{i});
m2(i) = mean(AllPostScores{i});
TotalAnt = [TotalAnt,AllAntScores{i}];
TotalPost = [TotalPost,AllPostScores{i}];

TotalAntShuffle = [TotalAntShuffle,AllAntShuffle{i}];
TotalPostShuffle = [TotalPostShuffle,AllPostShuffle{i}];
x=2*i +[0,0.5];
Violin(AllAntScores{i},x(1))
Violin(AllPostScores{i},x(2))
end
%bar([1,2],[mean(m1),mean(m2)],'FaceColor',[0.5,0.5,0.5]);
%errorbar([1,2],[mean(m1),mean(m2)],[std(m1),std(m2)]/sqrt(5),'Color',[0.2,0.2,0.2],'CapSize',0,'LineWidth',2);
for i = 1:4
    plot([1,2],[m1(i),m2(i)],'Color',[0.8,0.8,0.8])
end
%xticks([1,2])
%xticklabels({'Anterior','Posterior'})
figure
hold on
plot([0,6],[0,0],'--k')

Violin(TotalAnt,1,'ViolinColor',[1,0,0])
Violin(TotalAntShuffle,2,'ViolinColor',[0.5,0.5,0.5])
Violin(TotalPost,4,'ViolinColor',[1,0,0])
Violin(TotalPostShuffle,5,'ViolinColor',[0.5,0.5,0.5])
axis([0 6 -1 1])
xticks([1.5,4.5])
yticks([-1:0.5:1])
h = gcf
h.Position = [300 300 300 400]
set(gca,'fontname','arial','FontSize',12)
ax = gca;
set(gca,'TickDir','out')
xticklabels({'Anterior ganglia','Posterior ganglia'})
ylabel('Correlation with Heart Rate','HorizontalAlignment','center','FontSize',18)
%%
figure
hold on
for i = 1:4;
m1(i) = median(IntraAntScores{i});
m2(i) = median(IntraPostScores{i});
m3(i) = median(AllCrossScores{i});
end
bar([1,2,3],[mean(m1),mean(m2),mean(m3)],'FaceColor',[0.5,0.5,0.5]);
errorbar([1,2,3],[mean(m1),mean(m2),mean(m3)],[std(m1),std(m2),std(m3)]/sqrt(5),'Color',[0.2,0.2,0.2],'CapSize',0,'LineWidth',2);
for i = 1:4
    plot([1,2,3],[m1(i),m2(i),m3(i)],'Color',[0.8,0.8,0.8])
end
xticks([1,2,3])
xticklabels({'Anterior','Posterior','Cross'})
%%
figure
hold on
for i = 1:5;
m1(i) = mean(AllAntScores{i});
m2(i) = mean(AllPostScores{i});
end
bar([1,2],[mean(m1),mean(m2)],'FaceColor',[0.5,0.5,0.5]);
errorbar([1,2],[mean(m1),mean(m2)],[std(m1),std(m2)]/sqrt(5),'Color',[0.2,0.2,0.2],'CapSize',0,'LineWidth',2);
for i = 1:5
    plot([1,2],[m1(i),m2(i)],'Color',[0.8,0.8,0.8])
end
xticks([1,2])
xticklabels({'Anterior','Posterior'})
%%
figure;hold on; 
Z =2
CMap = colormap(magma(100));
[~,ids] = sort(PlaneData(Z).ScoreVals);
for i = 1:size(PlaneData(Z).Cells,1)
    sc = PlaneData(Z).ScoreVals(ids(i));
    sc = ceil(100*sc);
    if sc<=0;
        sc = 1;
    end
    if ~isnan(sc)
        plot(PlaneData(Z).Time,i+mat2gray(PlaneData(Z).Cells(ids(i),:)),'Color',CMap(sc,:))
    end
end

plot(PlaneData(Z).Time,-1+mat2gray(PlaneData(Z).HR))
figure
imagesc(PlaneData(Z).HeartScore,[0,1])
colormap(magma)

figure
FixedFrame = importdata([paths{stack},'\',sprintf('fixedstack                   %d.mat',Z)]);
imagesc((FixedFrame - 102)/115,[0,1])
colormap(gray)