%% Plot the results at beginning and end of each vessel
function Plot_Model_Data(filename,Name,kus)

% note that the code is set up to only turn one option on at a time

plot_over_time  = 0;   % set to 0 to plot flow and pressure for one cardiac cycle, ...
                       % make 1 to plot over long time periods (weeks)
 
create_new_nrrd = 0;   % set to 1 if you want to generate a new nrrd file, otherwise leave as 0
make_boxplots   = 0;   % set to 1 to plot boxplots, otherwise leave as 0

% loads data
data   = DefineProblem(Name,kus, 'Plot');
outdat = load(filename);

% generates plotting data
tper     = data.Period;
plot_pts = data.plts;
t        = linspace(0,tper,plot_pts);
tdat     = data.tdat;

% Calls gnuplot extract outputs from the file outdat
[~,~,p,q,a,c] = gnuplot(outdat);
size(p)

% calculates how many hours were included in the simulation
hours_included = round((length(q)+1)/plot_pts);

% Vessel lengths and radii
L    = round(data.lengths,1)';
NVes = length(L);
Rin  = round(data.rin,2)';

% each vector p,q,a,c contains pressure as a function of time
% saved at the beginning (25% in), middle (50% in), 
% and end (75% in) of each vessel 

%EHPSS network
%PPV GDV SV      Shunt                         PV
% 0   1   2   3    4   5  6  7  8  9  10 11 12 13 14 15 16 17 18 19 20  % First Quarter
%21  22  23  24   25  26 27 28 29 30  31 32 33 34 35 36 37 38 39 40 41 %  Middle


%EHPSS network (No Shunt)
%PPV GDV SV                                   PV               
% 0   1   2   3   4   5   6  7  8  9  10  11  12 13 14 15 16 17 18  % First Quarter
% 19 20  21  22  23  24  25 26 27 28  29  30  31 32 33 34 35 36 37  %  Middle


%Healthy network
%PPV SV  GDV                                                           PV
% 0   1   2   3    4   5  6  7  8  9  10 11 12 13 14 15 16 17 18 19 20 21 22 23 % First Quarter
%24  25  26  27   28  29 30 31 32 33  34 35 36 37 38 39 40 41 42 43 44 45 46 47 %  Middle


 % Chooses which vessels we plot 
iPortal = NVes + 13 + 1;
iUn     = NVes + 1 + 1;
iShunt  = NVes + 4 +1;
iPor    = NVes + 14 + 1;
iCon    = NVes + 18 + 1;
iTerm   = NVes + 9 +1;
 
% picks color for plots
color = 'm';

% sets the hour you plot results for, e.g., set hours = 0 to plot results
% for the initial configuration, set hours = 2 to plot results after one
% day of the simulation (hemodynamics are only saved at 12 hour intervals)
hours = 0;

if (plot_over_time == 0)
    
    start = (plot_pts-1)*hours + 1;
    plot_range = start:(start+plot_pts-2);
    
    pPortal = [p(plot_range,iPortal)' p(start,iPortal)]';
    aPortal = [a(plot_range,iPortal)'  a(start,iPortal)]'; 
    qPortal = [q(plot_range,iPortal)'  q(start,iPortal)]'; 
    qPortal_mean  = (trapz(t, qPortal)/tper)*ones(size(t))/1000*60 ;
    
    pUn = [p(plot_range,iUn)' p(start,iUn)]';
    aUn = [a(plot_range,iUn)'  a(start,iUn)]'; 
    qUn = [q(plot_range,iUn)'  q(start,iUn)]'; 
    qUn_mean  = (trapz(t, qUn)/tper)*ones(size(t))/1000 * 60 ;
    
    pShunt = [p(plot_range,iShunt)' p(start,iShunt)]';
    aShunt = [a(plot_range,iShunt)'  a(start,iShunt)]'; 
    qShunt = [q(plot_range,iShunt)'  q(start,iShunt)]'; 
    qShunt_mean  = (trapz(t, qShunt)/tper)*ones(size(t))/1000*60 ;
    
    pPor = [p(plot_range,iPor)' p(start,iPor)]';
    aPor = [a(plot_range,iPor)'  a(start,iPor)]'; 
    qPor = [q(plot_range,iPor)'  q(start,iPor)]'; 
    qPor_mean  = (trapz(t, qPor)/tper)*ones(size(t))/1000*60 ;

    pCon = [p(plot_range,iCon)' p(start,iCon)]';
    aCon = [a(plot_range,iCon)'  a(start,iCon)]'; 
    qCon = [q(plot_range,iCon)'  q(start,iCon)]'; 
    qCon_mean  = (trapz(t, qCon)/tper)*ones(size(t))/1000*60 ;
    
    pTerm = [p(plot_range,iTerm)' p(start,iTerm)]';
    aTerm = [a(plot_range,iTerm)'  a(start,iTerm)]'; 
    qTerm = [q(plot_range,iTerm)'  q(start,iTerm)]'; 
    qTerm_mean  = (trapz(t, qTerm)/tper)*ones(size(t))/1000*60 ;
    
    for i=NVes+1:NVes+NVes
        qtemp = [q(plot_range,i)'  q(1,i)]'; 
        qvec_mean(i-NVes,:)  = (trapz(t, qtemp)/tper)*ones(size(t)) ;
    end

elseif (create_new_nrrd == 1)

    start = (plot_pts-1)*hours + 1;
    plot_range = start:(start+plot_pts-2);

    for k = 1:NVes

        aNew = [a(plot_range,k)'  a(start,k)]'; 
        aNew_mean = (trapz(t, aNew)/tper)*ones(size(t));
        new_areas(k) = aNew_mean(1);

    end

    Rnew = sqrt(new_areas./pi);
    writematrix(Rnew, 'RNew_101_4weeks.txt');

elseif (plot_over_time == 1)

    for k = 1:hours_included

        start = (plot_pts-1)*(k-1) + 1;
        plot_range = start:(start+plot_pts-2);
        
        pPortal = [p(plot_range,iPortal)' p(start,iPortal)]';
        aPortal = [a(plot_range,iPortal)'  a(start,iPortal)]'; 
        qPortal = [q(plot_range,iPortal)'  q(start,iPortal)]'; 
        qPortal_mean  = (trapz(t, qPortal)/tper)*ones(size(t)) /1000*60;
        aPortal_mean = (trapz(t, aPortal)/tper)*ones(size(t));
        aPortal_time(k) = aPortal_mean(1);
        qPortal_time(k) = qPortal_mean(1);
        
        pUn = [p(plot_range,iUn)' p(start,iUn)]';
        aUn = [a(plot_range,iUn)'  a(start,iUn)]'; 
        qUn = [q(plot_range,iUn)'  q(start,iUn)]'; 
        qUn_mean  = (trapz(t, qUn)/tper)*ones(size(t)) /1000 * 60;
        aUn_mean = (trapz(t, aUn)/tper)*ones(size(t));
        aUn_time(k) = aUn_mean(1);
        qUn_time(k) = qUn_mean(1);
        
        pShunt = [p(plot_range,iShunt)' p(start,iShunt)]';
        aShunt = [a(plot_range,iShunt)'  a(start,iShunt)]'; 
        qShunt = [q(plot_range,iShunt)'  q(start,iShunt)]'; 
        qShunt_mean  = (trapz(t, qShunt)/tper)*ones(size(t))/1000*60 ;
        qShunt_time(k) = qShunt_mean(1);
        aShunt_mean = (trapz(t, aShunt)/tper)*ones(size(t));
        aShunt_time(k) = aShunt_mean(1);
        
        pPor = [p(plot_range,iPor)' p(start,iPor)]';
        aPor = [a(plot_range,iPor)'  a(start,iPor)]'; 
        qPor = [q(plot_range,iPor)'  q(start,iPor)]'; 
        qPor_mean  = (trapz(t, qPor)/tper)*ones(size(t))/1000*60 ;
        qPor_time(k) = qPor_mean(1);
        aPor_mean = (trapz(t, aPor)/tper)*ones(size(t));
        aPor_time(k) = aPor_mean(1);
        
        pCon = [p(plot_range,iCon)' p(start,iCon)]';
        aCon = [a(plot_range,iCon)'  a(start,iCon)]'; 
        qCon = [q(plot_range,iCon)'  q(start,iCon)]'; 
        qCon_mean  = (trapz(t, qCon)/tper)*ones(size(t))/1000*60 ;
        qCon_time(k) = qCon_mean(1);
        aCon_mean = (trapz(t, aCon)/tper)*ones(size(t));
        aCon_time(k) = aCon_mean(1);
        
        pTerm = [p(plot_range,iTerm)' p(start,iTerm)]';
        aTerm = [a(plot_range,iTerm)'  a(start,iTerm)]'; 
        qTerm = [q(plot_range,iTerm)'  q(start,iTerm)]'; 
        qTerm_mean  = (trapz(t, qTerm)/tper)*ones(size(t))/1000*60 ;
        qTerm_time(k) = qTerm_mean(1);
        aTerm_mean = (trapz(t, aTerm)/tper)*ones(size(t));
        aTerm_time(k) = aTerm_mean(1);

    end

end

%% Plotting code

% plots flow and pressure over once cardiac cycle
if plot_over_time ~= 1
    figure(1);hold on;
    plot(t, pPortal, color, t+t(end), pPortal, color, 'LineWidth',3)
    title('Vessel 13 Pressure')
    xlabel("Time (s)")
    ylabel("Pressure (mmHg)")
    set(gca,'fontsize',32)
    grid on;
    box on;
    
    figure(2);hold on;
    plot(t, qPortal, color, t+t(end), qPortal, color, 'LineWidth',3)
    title('Vessel 13 Flow')
    xlabel("Time (s)")
    ylabel("Flow (mL/s)")
    set(gca,'fontsize',32)
    grid on;
    box on;

    figure(3);hold on;
    plot(t, pUn, color, t+t(end), pUn, color, 'LineWidth',3)
    title('Vessel 1 Pressure')
    xlabel("Time (s)")
    ylabel("Pressure (mmHg)")
    set(gca,'fontsize',32)
    grid on;
    box on;
    
    figure(4);hold on;
    plot(t, qUn, color, t+t(end), qUn, color, 'LineWidth',3)
    title('Vessel 1 Flow')
    xlabel("Time (s)")
    ylabel("Flow (mL/s)")
    set(gca,'fontsize',32)
    grid on;
    box on;
    
    
    figure(5);hold on;
    plot(t, pShunt, color, t+t(end), pShunt, color, 'LineWidth',3)
    title('Vessel 4 Pressure')
    xlabel("Time (s)")
    ylabel("Pressure (mmHg)")
    set(gca,'fontsize',32)
    grid on;
    box on;
    
    figure(6);hold on;
    plot(t, qShunt, color, t+t(end), qShunt, color, 'LineWidth',3)
    title('Vessel 4 Flow')
    xlabel("Time (s)")
    ylabel("Flow (mL/s)")
    set(gca,'fontsize',32)
    grid on;
    box on;
    
    figure(7);hold on;
    plot(t, pPor, color, t+t(end), pPor, color, 'LineWidth',3)
    title('Vessel 14 Pressure')
    xlabel("Time (s)")
    ylabel("Pressure (mmHg)")
    set(gca,'fontsize',32)
    grid on;
    box on;

    figure(8);hold on;
    plot(t, qPor, color, t+t(end), qPor, color, 'LineWidth',3)
    title('Vessel 14 Flow')
    xlabel("Time (s)")
    ylabel("Flow (mL/s)")
    set(gca,'fontsize',32)
    grid on;
    box on;
    
    figure(9);hold on;
    plot(t, pCon, color, t+t(end), pCon, color, 'LineWidth',3)
    title('Vessel 18 Pressure')
    xlabel("Time (s)")
    ylabel("Pressure (mmHg)")
    set(gca,'fontsize',32)
    grid on;
    box on;
    
    figure(10);hold on;
    plot(t, qCon, color, t+t(end), qCon, color, 'LineWidth',3)
    title('Vessel 18 Flow')
    xlabel("Time (s)")
    ylabel("Flow (mL/s)")
    set(gca,'fontsize',32)
    grid on;
    box on;

    figure(11);hold on;
    plot(t, pTerm, color, t+t(end), pTerm, color, 'LineWidth',3)
    title('Vessel 9 Pressure')
    xlabel("Time (s)")
    ylabel("Pressure (mmHg)")
    set(gca,'fontsize',32)
    grid on;
    box on;
    
    figure(12);hold on;
    plot(t, qTerm, color, t+t(end), qTerm, color, 'LineWidth',3)
    title('Vessel 9 Flow')
    xlabel("Time (s)")
    ylabel("Flow (mL/s)")
    set(gca,'fontsize',32)
    grid on;
    box on;

    delete(findall(0,'Type','legend'));
    set(findall(0,'Type','axes'),'XGrid','off','YGrid','off','ZGrid','off');
    delete(findall(0,'Type','title'));
    
    set(findall(0,'Type','axes'), 'XLim', [0 tper*2]);

end


% plots changes in relative radius and flow over time (hours to weeks)
if(plot_over_time ==1)

    h = 1; % this should match the n++ you chose when running the fluids code

    figure(1);hold on;
    plot(0:h:hours_included-1, qPortal_time./qPortal_time(1), color, 'LineWidth', 3, 'Marker', 'o')
    plot(0:h:hours_included-1, sqrt(aPortal_time/pi)./sqrt(aPortal_time(1)/pi), 'r', 'LineWidth', 3, 'Marker', 'o')
    title('Vessel 13')
    xlabel("Time (hr)")
    ylabel("Flow (mL/s)")
    xlim([0 hours_included])
    set(gca,'fontsize',32)
    grid off;
    box on;

    figure(2);hold on;
    plot(0:h:hours_included-1, qUn_time./qUn_time(1), color, 'LineWidth', 3, 'Marker', 'o')
    plot(0:h:hours_included-1, sqrt(aUn_time/pi)/sqrt(aUn_time(1)/pi), 'r', 'LineWidth', 3, 'Marker', 'o')
    title('Vessel 1')
    xlabel("Time (hr)")
    ylabel("Flow (mL/s)")
    xlim([0 hours_included])
    set(gca,'fontsize',32)
    grid off;
    box on;

    figure(3);hold on;
    plot(0:h:hours_included-1, qShunt_time./qShunt_time(1), color, 'LineWidth', 3, 'Marker', 'o')
    plot(0:h:hours_included-1, sqrt(aShunt_time/pi)./sqrt(aShunt_time(1)/pi), 'r', 'LineWidth', 3, 'Marker', 'o')
    title('Vessel 4')
    xlabel("Time (hr)")
    ylabel("Flow (mL/s)")
    xlim([0 hours_included])
    set(gca,'fontsize',32)
    grid off;
    box on;

    figure(4);hold on;
    plot(0:h:hours_included-1, qPor_time./qPor_time(1), color, 'LineWidth', 3, 'Marker', 'o')
    plot(0:h:hours_included-1, sqrt(aPor_time/pi)./sqrt(aPor_time(1)/pi), 'r', 'LineWidth', 3, 'Marker', 'o')
    title('Vessel 14')
    xlabel("Time (hr)")
    ylabel("Flow (mL/s)")
    xlim([0 hours_included])
    set(gca,'fontsize',32)
    grid off;
    box on;

    figure(5);hold on;
    plot(0:h:hours_included-1, qCon_time./abs(qCon_time(1)), color, 'LineWidth', 3, 'Marker', 'o')
    plot(0:h:hours_included-1, sqrt(aCon_time/pi)./sqrt(aCon_time(1)/pi), 'r', 'LineWidth', 3, 'Marker', 'o')
    title('Vessel 18')
    xlabel("Time (hr)")
    ylabel("Flow (mL/s)")
    xlim([0 hours_included])
    set(gca,'fontsize',32)
    grid off;
    box on;

    figure(6);hold on;
    plot(0:h:hours_included-1, qTerm_time./qTerm_time(1), color, 'LineWidth', 3, 'Marker', 'o')
    plot(0:h:hours_included-1, sqrt(aTerm_time/pi)./sqrt(aTerm_time(1)/pi), 'r', 'LineWidth', 3, 'Marker', 'o')
    title('Vessel 9')
    xlabel("Time (hr)")
    ylabel("Flow (mL/s)")
    xlim([0 hours_included])
    set(gca,'fontsize',32)
    grid off;
    box on;

end


if (make_boxplots == 1)

    % loads radii of the healthy network
    healthy_data = load("FluidInput_Healthy.mat");
    healthy_radii = healthy_data.Data.rin;

    % loads radii of the original EHPSS network
    EHPSS_data = load("FluidInput_EHPSS.mat");
    old_radii = EHPSS_data.Data.rin;

    % loads final radii of the current run
    run_num = extractBetween(filename, "output_", ".2df");
    rfile = "RNew_" + run_num + ".txt";
    new_radii = load(rfile);

    % terminal radii
    box_matrix1 = [healthy_radii(4:5); healthy_radii(7); healthy_radii(9:11); ...
        healthy_radii(13); old_radii(7:8); old_radii(10:11); new_radii(7:8); ...
        new_radii(10:11)];

    %vessels feeding the lobes
    box_matrix2 = [healthy_radii(6); healthy_radii(14:15);healthy_radii(17);...
        healthy_radii(12);healthy_radii(24); old_radii(6); old_radii(4);...
        old_radii(18); old_radii(9); old_radii(12:13);...
        new_radii(6); new_radii(4); new_radii(18); new_radii(9); new_radii(12:13)];

    box_matrix = [box_matrix1; box_matrix2];
   
    
    g_combined = [repmat({'Healthy'}, 7, 1); 
         repmat({'EHPSS pre-surgery'}, 4, 1);
         repmat({'EHPSS post-surgery'}, 4, 1);
         repmat({'Healthy1'}, 6, 1);
         repmat({'EHPSS pre-surgery1'}, 6, 1);
         repmat({'EHPSS post-surgery1'}, 6, 1)];

    pos = [1; 1.8; 3; 3.8; 5; 5.8]; 

    figure;
    h = boxplot(box_matrix, g_combined,'Positions', pos', ...
        'GroupOrder', {'Healthy1', 'Healthy', 'EHPSS pre-surgery1', 'EHPSS pre-surgery', 'EHPSS post-surgery1', 'EHPSS post-surgery'});
    set(gca, 'XTick', [1.4, 3.4, 5.4], 'XTickLabel', {'Healthy', 'EHPSS pre-surgery', 'EHPSS post-surgery'});
    xlim([0.2, 6.6]);
    set(h, 'LineWidth', 2);
    grid on;


end 
