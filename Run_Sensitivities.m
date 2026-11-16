function [Sens,pars] = Run_Sensitivities(Name,rt,randomize,id,kus)

routFlag = 1; % 0 max min, 1 time-series

[data]  = DefineProblem(Name,kus); 
 
data.id = 0;

Names = {'f1g1','f3g1','f1g2','f3g2','f1g3','f3g3','f1g4','f3g4','f2'... 
         'fs1g1','fs3g1','fs1g2','fs3g2','fs1g4','fs3g4','fs2' ... 
         'alpha_1','lrr_1','rm_1','alpha_2','lrr_2','rm_2','alpha_4','lrr_4','rm_4','beta','p0'};

%Solve the model compute flows and pressures in vessels with data
%evaluate at nominal parameters. 
pars_base = exp(data.allpars)';

if randomize == 0
    F     = ones(size(rt))*0.05;
    pars  = log(pars_base.*(1+F.*rt)); % Vary parametes by 10 (recall rt ranges from -1 to 1)%    
else
    pars = log(pars_base);
end

s = strcat('Parameters_',num2str(id),'.mat');
save(s,'pars');

%Sens = senseq(pars,data);
Sens = senseq_2(pars,data);


%sens_cen = senseq_central(pars', data);   % central difference

% Compute 2-norms
% [M,N] = size(sens);
% sens_norm     = zeros(1, N);
% sens_cen_norm = zeros(1, N);
% for i = 1:N 
%     sens_norm(i)     = norm(sens(:,i), 2); 
%     sens_cen_norm(i) = norm(sens_cen(:,i), 2); 
% end

% Sort by descending forward norm
% [Rsens, Isens] = sort(sens_norm, 'descend');
% Rsens_cen = sens_cen_norm(Isens); 
% 
% % Save
% save(strcat('Sens_', Name, '.mat'), 'sens', 'sens_cen', 'Rsens', 'Rsens_cen', 'Isens', 'pars');

% Plot
% figure(2); clf;
% h1 = semilogy(Rsens./max(Rsens), 'x', 'LineWidth', 4, 'MarkerSize', 16);
% hold on;
% h2 = semilogy(Rsens_cen./max(Rsens_cen), 'o', 'LineWidth', 2, 'MarkerSize', 10);
% set([h1,h2],'linewidth',4);
% set(gca, 'FontSize', 16);
% ylabel('Normalized Sensitivities');
% xlabel('Parameters');
% legend('Forward Diff', 'Central Diff', 'Location', 'best');
% grid on;
% xticks(1:N);
% xticklabels(Names(Isens));
% xtickangle(65);
% xlim([1 N]);
% 
