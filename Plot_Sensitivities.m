function Plot_Sensitivities
clear all; close all;

Names = {'f1g1' 'f3g1' 'f1g2' 'f3g2' 'f1g3' 'f3g3' 'f1g4' 'f3g4' 'f2' ...   % 1-9
              'fs1g1' 'fs3g1' 'fs1g2' 'fs3g2' 'fs1g4' 'fs3g4' 'fs2' ...     % 10-16
              'alpha_1' 'lrr_1' 'rm_1' 'alpha_2' 'lrr_2' 'rm_2' ...         % 17-22
              'alpha_4' 'lrr_4' 'rm_4' 'beta' 'p0'}; 

N = length(Names);
Iterations = 1;
SensScale = 1;
for i = 1:Iterations
    s = strcat('SensOut_Sham_',num2str(i),'.mat');
    %s = strcat('SensOut_2_',num2str(i),'.mat');
    load(s);
    %ranked classical sensitivities 
    [M,N] = size(sens);
    for j = 1:N 
        sens_norm(j)=norm(sens(:,j),2); 
    end
    [Rsens,Isens] = sort(sens_norm,'descend');
    sensRank(:,i) = Rsens./Rsens(1);
    SensScale = max(Rsens(1),SensScale);
    sensNorm(:,i) = sens_norm;
    sensIdxs(:,i) = Isens;
    parsAll(:,i)  = exp(pars);
end

for i = 1:Iterations
    figure(4);hold on;
    h=semilogy(sensNorm(sensIdxs(:,1),i)./SensScale,'x');
    set(h,'linewidth',4);
    set(h,'Markersize',16);
    set(gca,'Fontsize',16);
    grid on;
    ylabel('Sensitivities');
    xlabel('Parameters')
    xticks(1:N);
    xticklabels(Names(sensIdxs(:,1)));
    xlim([1 length(pars)])
    xtickangle(45);
end

IDX = sensIdxs([1:5 7:end],1);
figure(5);hold on;
h = boxplot(log(sensNorm(IDX,:)'/SensScale));
set(gca,'fontsize',16)
xlabel('Parameters')
xticks(1:length(Names)-1);
xticklabels(Names(IDX));
xlim([0.5 length(Names)-0.5])
xtickangle(45);

parsScale = max(parsAll');
figure(6);hold on;
h = boxplot(parsAll'./parsScale);
set(gca,'fontsize',16)
grid on;
xlabel('Parameters')
ylabel('Values Scaled')
xticks(1:length(Names));
xticklabels(Names);
xlim([0.5 length(Names)+0.5])
ylim([0.9 1.02])
xtickangle(45);
