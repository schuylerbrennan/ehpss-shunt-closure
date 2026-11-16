rads = load('./radius_time_101.2d');

iterations = numel(rads)/21;

for j = 1:21
    for i=1:iterations
        figure(j);
        plot(i, rads((i-1)*21 + j)/rads(j), 'bo', 'MarkerSize', 5, 'LineWidth', 1);
        yline(1, '--');

        if j == 15
            ylim([0 5]);
        else
            ylim([0 4]);
        end
        
        xlabel('Iteration');
        ylabel('Relative radius');
        title(j-1);
        hold on;
        set(gca,'fontsize',32)
        grid on;
        box on;
    end
end