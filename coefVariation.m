% Get parameters postoptimization

clear; 
close all;

pars_names = {'f1g1' 'f3g1' 'f1g2' 'f3g2' 'f1g3' 'f3g3' 'f1g4' 'f3g4' 'f2' ...   % 1-9
              'fs1g1' 'fs3g1' 'fs1g2' 'fs3g2' 'fs1g4' 'fs3g4' 'fs2' ...          %10-16
              'alpha_1' 'lrr_1' 'rm_1' 'alpha_2' 'lrr_2' 'rm_2' ...              %17-22
              'alpha_4' 'lrr_4' 'rm_4' 'beta' 'p0'};                             %23-27

INDMAP     = [2 4 6 8 11 13 15 16 17 20 23 27];
pars_names = pars_names(INDMAP);
Npars      = length(INDMAP);

Npars

for k=1:8
   s = strcat('Optimized_',num2str(k),'.mat');
   load(s);
  
   xL = [1:size(histout,1)];

   parsnom(k,:) = exp(x0);
   pars(k,:)    = exp(xopt);
   
   grad = history.hist;
   parshist = cell2mat(xhist);
 
   for i = 1:Npars
     figure(100); hold on;
        subplot(4,4,i)
        plot(xL,exp(parshist(i,:)),'*-','linewidth',2);hold on;
        plot(xL,exp(data.u(INDMAP(i)))*ones(size(xL)),'r-','linewidth',2); hold on;
        plot(xL,exp(data.l(INDMAP(i)))*ones(size(xL)),'r-','linewidth',2);
        title(pars_names(i));
        set(gca,'fontsize',16);
        grid on;
   end
   figure(200); hold on;
   plot(xL,grad(:,1),'*-','linewidth',3);
   set(gca,'fontsize',16)
   title('Gradient')
   grid on;
   %pause;
end
figure(200)
print -dpng Gradiet.png

figure(100)
print -dpng Iterations.png

for i = 1:Npars
    mean_pars_opt(i) = mean(pars(:,i));
    mean_pars_nom(i) = mean(exp(x0(i)));
    sd_pars_opt(i)   = std(pars(:,i));
end
    
CoV = sd_pars_opt./mean_pars_opt;
 
xNp = [1:Npars];

f = figure(300); clf;
h = plot(xNp,CoV,'x','Markersize',10,'linewidth',3);
set(gca,'FontSize',18);
title('All pars');
xticks(1:length(pars_names));
set(gca,'XTickLabel',pars_names,'TickLabelInterpreter','latex','fontsize',18);
xtickangle(45);
grid on;
ylabel('Coeff Var')
xlim([1 Npars]);
print -dpng CoefVar.png
%xlim([0 1.5]);

