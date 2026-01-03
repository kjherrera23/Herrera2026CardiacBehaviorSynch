clear variables
HomePath = 'I:\RawData\Figure5\APPaceAndImaging\';

for i = 1:5
    APPace{i} = [HomePath,'Experiment\',sprintf('Fish%1d',i)];
end
for i = 1:3
    APControl{i} = [HomePath,'Control\',sprintf('Fish%1d',i)];
end

HomePath = 'I:\RawData\Figure3\SympatheticImaging\WildType\';
for i = 1:4
    NodosePace{i} = [HomePath,'Experiment\',sprintf('Fish%1d',i)];
end
for i = 1:2
    NodoseControl{i} = [HomePath,'Control\',sprintf('Fish%1d',i)];
end
%%
Scores_Exp = [];
FracActive_Exp = [];
paths = APPace;
for fish = 1:length(paths)
    tmp = [];
    L = [];
    for Z = 1:3
        filename = sprintf('Scores%03d.mat',Z);
        if exist([paths{fish},filename])
            load([paths{fish},filename])
            Scores_Exp = vertcat(Scores_Exp,Scores(Scores(:,1)>-100,:));
            L(Z) = size(Scores,1);
            for j = 1:3
                tmp(Z,j) = sum(Scores(:,j) > 3);
                
            end
        end
        
    end
    FracActive_Exp = vertcat(FracActive_Exp,sum(tmp,1)/sum(L));
end

Scores_Ctl = [];
FracActive_Ctl = [];
paths = APControl;
for fish = [20,53,54]
    tmp = [];
    L = [];
    for Z = 1:3
        filename = sprintf('Scores%03d.mat',Z);
        if exist([paths{fish},filename])
            load([paths{fish},filename])
            Scores_Ctl = vertcat(Scores_Ctl,Scores(Scores(:,1)>-100,:));
            L(Z) = size(Scores,1);
            for j = 1:3
                tmp(1,j) = sum(Scores(:,j) > 3);
            end
            
        end
    end
    FracActive_Ctl = vertcat(FracActive_Ctl,sum(tmp,1)/sum(L));
end
figure
hold on
for i = 1:size(FracActive_Exp,1)
    plot(FracActive_Exp(i,:),'LineWidth',0.5,'Color',[0.6,0.6,1])
end
for i = 1:size(FracActive_Ctl,1)
    plot(FracActive_Ctl(i,:),'LineWidth',0.5,'Color',[0.8,0.8,0.8])
end
errorbar(mean(FracActive_Exp,1),std(FracActive_Exp,1)/sqrt(3),'Color',[0.2,0.2,1])

errorbar(mean(FracActive_Ctl,1),std(FracActive_Ctl,1)/sqrt(2),'Color',[0.2,0.2,0.2])
xticks([1,2,3])
xticklabels({'"Fear" tachycardia','2 Hz Pacing','2.5 Hz Pacing'})
xtickangle(45)
yticks([0:0.2:0.4])
set(gca,'fontname','arial','FontSize',12)
axis([0 4 0 0.4])
ylabel('Fraction of AP responding','HorizontalAlignment','center','FontSize',18)
ActiveSomewhere = sum(Scores_Exp>3,2) > 0;
figure
scatter(Scores_Exp(ActiveSomewhere,1),Scores_Exp(ActiveSomewhere,3),10,'filled')
hold on
plot([0,0],[-10,30],'--k')
plot([-10,30],[0,0],'--k')
axis([-10 30 -10 30])
xticks([-10:10:30])
yticks([-10:10:30])
xlabel('Natural Tachycardia Response')
ylabel('2.5 Hz Pacing')
figure
scatter(Scores_Exp(ActiveSomewhere,2),Scores_Exp(ActiveSomewhere,3),10,'filled')
hold on
plot([0,0],[-10,30],'--k')
plot([-10,30],[0,0],'--k')
axis([-10 30 -10 30])
xticks([-10:10:30])
yticks([-10:10:30])
xlabel('2 Hz Pacing')
ylabel('2.5 Hz Pacing')
%%
figure(1)
hold on
plot([0 4],[0,0],'--k')
for i = 1:3
    Violin(Scores_Exp(:,i),i)
end
ylabel('AP Calcium Response (exp)','HorizontalAlignment','center','FontSize',18)
yticks([-5:5:15])
xticks([1,2,3])
xticklabels({'"Fear" tachycardia','2 Hz Pacing','2.5 Hz Pacing'})
xtickangle(45)
set(gca,'fontname','arial','FontSize',12)
axis([0 4 -5 20])
figure(2)
hold on
plot([0 4],[0,0],'--k')
for i = 1:3
    Violin(Scores_Ctl(:,i),i)
end
ylabel('AP Calcium Response (control)','HorizontalAlignment','center','FontSize',18)
yticks([-5:5:15])
xticks([1,2,3])
xticklabels({'"Fear" tachycardia','2 Hz Pacing','2.5 Hz Pacing'})
xtickangle(45)
axis([0 4 -5 20])
set(gca,'fontname','arial','FontSize',12)