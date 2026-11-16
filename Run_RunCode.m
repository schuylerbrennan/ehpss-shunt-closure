k_tilde = 1;
%k_tilde = [1 10 10];
%k_tilde = linspace(0,20,5);

for k = 1:length(k_tilde)
    K_utv = k_tilde(k);

    DefineProblem('COA', K_utv);  
    RunCode('Run','COA',1003,K_utv);   
    RunCode('Plot','COA',1003,K_utv);  
   
end

%labels = arrayfun(@(x) sprintf('f3g4 = %.2f', x), k_tilde, 'UniformOutput', false);
legend_fig = 2;
for fig_num = 2:6
    figure(fig_num);
    all_lines = findobj(gca, 'Type', 'line');
    model_lines = [];
    for j = 1:length(all_lines)
        if strcmp(all_lines(j).Marker, 'none')
            model_lines = [model_lines; all_lines(j)];
        end
    end
    
    model_lines = flipud(model_lines);
    % legend(model_lines, labels, 'Location', 'best');
    % if fig_num == legend_fig
    %     legend(model_lines, labels, 'Location', 'best');
    % end
end
