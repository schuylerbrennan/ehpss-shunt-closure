function Plot_Sensitivities_compare
clear all;


Names = {'f1g1' 'f3g1' 'f1g2' 'f3g2' 'f1g3' 'f3g3' 'f1g4' 'f3g4' 'f2' ...   % 1-9
              'fs1g1' 'fs3g1' 'fs1g2' 'fs3g2' 'fs1g4' 'fs3g4' 'fs2' ...          %10-16
              'alpha_1' 'lrr_1' 'rm_1' 'alpha_2' 'lrr_2' 'rm_2' ...              %17-22
              'alpha_4' 'lrr_4' 'rm_4' 'beta' 'p0'}; 
N = length(Names);



SensScale = 1;
    s1 = strcat('SensOut_COA_',num2str(18),'.mat');
    load(s1);
    %ranked classical ssensitivities 
    [M,N] = size(sens);
    for j = 1:N 
        sens_norm(j)=norm(sens(:,j),2); 
    end
    [Rsens1,Isens1] = sort(sens_norm,'descend');
    sensRank1 = Rsens1./Rsens1(1);
    SensScale1 = Rsens1(1);
    sensNorm1 = sens_norm;
    parsAll1  = exp(pars);

     %ranked classical sensitivities 
    s2 = strcat('SensOut_COA_',num2str(19),'.mat');
    load(s2);
    [M,N] = size(sens);
    for j = 1:N 
        sens_norm(j)=norm(sens(:,j),2); 
    end
    [Rsens2,Isens2] = sort(sens_norm,'descend');
    sensRank2 = Rsens2./SensScale1;
    sensNorm2 = sens_norm;
    parsAll2  = exp(pars);
    
    parsAll1 - parsAll2 %check it if equal to 0


    figure;
    h1=semilogy(sensNorm1(Isens1)./SensScale1,'ro');
    hold on 
    h2=semilogy(sensNorm2(Isens1)./SensScale1,'bx');
    set(h1,'LineWidth',2,'MarkerSize',12);
    set(h2,'LineWidth',3,'MarkerSize',12);
    set(gca,'Fontsize',16);
    grid on; 
    ylabel('Sensitivities');
    xlabel('Parameters')
    xticks(1:N);
    xticklabels(Names(Isens1));
    legend('Forward','Central')
    xlim([1 length(pars)])
    xtickangle(45);


    % 
    % figure(11);clf;
    % h1=semilogy(sensNorm1(Isens1)./SensScale1,'bx');
    % h2=semilogy(sensNorm2(Isens1)./SensScale1,'rx');
    % set(h1,'linewidth',4);
    % set(h2,'Markersize',16);
    % set(gca,'Fontsize',16);
    % grid on;
    % ylabel('Sensitivities');
    % xlabel('Parameters')
    % xticks(1:N);
    % xticklabels(Names(Isens1));
    % legend('Forward','Central')
    % xlim([1 length(pars)])
    % xtickangle(45);



