clear all; close all;

s    = strcat('FluidInput_','COA','.mat');
load(s);

id = 1003;
dims   = readmatrix('Dimensions.txt');          
termID = readmatrix('terminal_vessels.txt');    
stiff  = readmatrix(sprintf('stiffness_%d.txt', id));  
ST     = readmatrix(sprintf('STpars_%d.txt', id));  
nT = numel(termID);

Group1 = data.TerminalGroups.Group1; 

Rin1  = dims(Group1 + 1, 2);
Rout1 = dims(Group1 + 1, 3);
rmin1 = 0.01;

% Large-vessel params (Group 1)
f1g1 = 1e6;  f2g1 = 25;  f3g1 = 1.68E+05;

Eh1 = @(r) f1g1.*exp(-f2g1.*r) + f3g1;
Et1    = Eh1(Rout1);
% ---- Choose a different small-vessel decay fs2_1 (your knob) ----
fs2_1 = 25;
aL = exp(-f2g1*Rout1);
aS = exp(-fs2_1*Rout1);
fs1_1 = (f1g1 * f2g1 / fs2_1) * exp( (fs2_1 - f2g1) * Rout1 );
fs3_1 = Et1 - fs1_1 * aS

eps_pos = 1e-12;
if fs1_1 <= 0
    warning('fs1_1 <= 0; increase fs2_1 or check inputs'); 
    fs1_1 = eps_pos;
end
if fs3_1 <= 0
    warning('fs3_1 <= 0; increase fs2_1 or check inputs'); 
    fs3_1 = eps_pos;
end
% Small-side law with different (fs1,fs2,fs3) but same Et1 at Rout1
Eh1_small = @(r) fs1_1.*exp(-fs2_1.*r) + fs3_1;

rl1 = linspace(Rin1,  Rout1, 200);     
rs1 = linspace(Rout1, rmin1, 400);  

Eh_large1  = Eh1(rl1);
Eh_small1  = Eh1_small(rs1);                 

figure('Color','w'); hold on; grid on; box on;
plot(rl1, Eh_large1, 'b', 'LineWidth', 2);
plot(rs1, Eh_small1, 'b--', 'LineWidth', 2);
plot([Rin1 Rout1 rmin1], Eh1([Rin1 Rout1 rmin1]), 'ko', 'MarkerSize', 6);
xlabel('r_0 (cm)');
ylabel('E_h(r_0)  (g/s^2·cm)');
title(sprintf('Group 1: Vessel %d  (Large → Small Continuity)', i));
legend('Large vessel','Small vessel','Rin/Rout/rmin','Location','best');


Group2 = data.TerminalGroups.Group2; 
rmin2 = 0.001;
f1g2 = 1e6;         f2g2 = 25;          f3g2 = 1.46E+05; 

for v= 1:numel (Group2)
    i = Group2(v);
    Rin2  = dims(Group2(v) + 1, 2);
    Rout2 = dims(Group2(v) + 1, 3);
    Eh2 = @(r) f1g2.*exp(-f2g2.*r) + f3g2;
    Et2    = Eh2(Rout2);
    fs2_2 = 24.9;
    aS2 = exp(-fs2_2*Rout2);
    fs1_2 = (f1g2 * f2g2 / fs2_2) * exp( (fs2_2 - f2g2) * Rout2 );
    fs3_2 = Et2 - fs1_2 * aS2
    Eh2_small = @(r) fs1_2.*exp(-f2g2.*r) + f3g2;

    rl2 = linspace(Rin2,  Rout2, 200);     
    rs2 = linspace(Rout2, rmin2, 400);     
    Eh_large2  = Eh2(rl2);
    Eh_small2  = Eh2_small(rs2); 
     
    figure('Color','w'); hold on; grid on; box on;
    plot(rl2, Eh_large2, 'r',  'LineWidth', 2);
    plot(rs2, Eh_small2, 'r--','LineWidth', 2);
    plot([Rin2 Rout2 rmin2], Eh2([Rin2 Rout2 rmin2]), 'ko', 'MarkerSize', 6);

    xlabel('r_0 (cm)');
    ylabel('E_h(r_0)  (g/s^2·cm)');
    title(sprintf('Group 2: Vessel %d  (Large → Small Continuity)', i));
    legend('Large vessel','Small vessel','Rin/Rout/rmin','Location','best');
end


Group4 = data.TerminalGroups.Group4; 
rmin4 = 0.001;
f1g4 = 1e6;         f2g4 = 25;          f3g4 = 2.15E+05;       

for v= 1:numel (Group4)
    i = Group4(v);
    Rin4  = dims(Group4(v) + 1, 2);
    Rout4 = dims(Group4(v) + 1, 3);

    Eh4 = @(r) f1g4.*exp(-f2g4.*r) + f3g4;
    Et4    = Eh4(Rout4);

    fs2_4 = 25;
    aS4 = exp(-fs2_4*Rout4);
    fs1_4 = (f1g4 * f2g4 / fs2_4) * exp( (fs2_4 - f2g4) * Rout4 )
    fs3_4 = Et4 - fs1_4 * aS4
    Eh4_small = @(r) fs1_4.*exp(-f2g4.*r) + f3g4;

    rl4 = linspace(Rin4,  Rout4, 200);     
    rs4 = linspace(Rout4, rmin4, 400);     
    Eh_large4  = Eh4(rl4);
    Eh_small4  = Eh4_small(rs4); 
  
    figure('Color','w'); hold on; grid on; box on;
    plot(rl4, Eh_large4, 'r',  'LineWidth', 2);
    plot(rs4, Eh_small4, 'r--','LineWidth', 2);
    plot([Rin4 Rout4 rmin4], Eh4([Rin4 Rout4 rmin4]), 'ko', 'MarkerSize', 6);

    xlabel('r_0 (cm)');
    ylabel('E_h(r_0)  (g/s^2·cm)');
    title(sprintf('Group 2: Vessel %d  (Large → Small Continuity)', i));
    legend('Large vessel','Small vessel','Rin/Rout/rmin','Location','best');
end




% clear all; close all;
% 
% s    = strcat('FluidInput_','SHAM','.mat');
% load(s);
% 
% id = 107;
% dims   = readmatrix('Dimensions.txt');          
% termID = readmatrix('terminal_vessels.txt');    
% stiff  = readmatrix(sprintf('stiffness_%d.txt', id));  
% ST     = readmatrix(sprintf('STpars_%d.txt', id));  
% nT = numel(termID);
% 
% % for k = 1:nT
% %     i   = termID(k);                 
% %     rin  = dims(i+1, 2);  
% %     rt  = dims(i+1, 3);              
% % end
% 
% Group1 = data.TerminalGroups.Group1;   
% Rin1  = dims(Group1 + 1, 2);
% Rout1 = dims(Group1 + 1, 3);
% rmin1 = 0.01;
% 
% f1g1 = 1e6;         
% f2g1 = 25;          
% f3g1 = 2.5e5;  
% 
% Eh1 = @(r) f1g1.*exp(-f2g1.*r) + f3g1;
% rl1 = linspace(Rin1,  Rout1, 200);     
% rs1 = linspace(Rout1, rmin1, 400);     
% Eh_large1  = Eh1(rl1);
% Eh_small1  = Eh1(rs1);                 
% 
% figure('Color','w'); hold on; grid on; box on;
% plot(rl1, Eh_large1, 'b', 'LineWidth', 2);
% plot(rs1, Eh_small1, 'b--', 'LineWidth', 2);
% plot([Rin1 Rout1 rmin1], Eh1([Rin1 Rout1 rmin1]), 'ko', 'MarkerSize', 6);
% xlabel('r_0 (cm)');
% ylabel('E_h(r_0)  (g/s^2·cm)');
% title(sprintf('Group 1: Vessel %d  (Large → Small Continuity)', i));
% legend('Large vessel','Small vessel','Rin/Rout/rmin','Location','best');
% 
% 
% Group2 = data.TerminalGroups.Group2; 
% rmin2 = 0.001;
% f1g2 = 1e6;         
% f2g2 = 25;          
% f3g2 = 2.5e5;       
% 
% Eh2 = @(r) f1g2.*exp(-f2g2.*r) + f3g2;
% 
% for v= 1:numel (Group2)
%     i = Group2(v);
%     Rin2  = dims(Group2(v) + 1, 2);
%     Rout2 = dims(Group2(v) + 1, 3);
%     rl2 = linspace(Rin2,  Rout2, 200);     
%     rs2 = linspace(Rout2, rmin2, 400);     
%     Eh_large2  = Eh2(rl2);
%     Eh_small2  = Eh2(rs2); 
% 
%     figure('Color','w'); hold on; grid on; box on;
%     plot(rl2, Eh_large2, 'r',  'LineWidth', 2);
%     plot(rs2, Eh_small2, 'r--','LineWidth', 2);
%     plot([Rin2 Rout2 rmin2], Eh2([Rin2 Rout2 rmin2]), 'ko', 'MarkerSize', 6);
% 
%     xlabel('r_0 (cm)');
%     ylabel('E_h(r_0)  (g/s^2·cm)');
%     title(sprintf('Group 2: Vessel %d  (Large → Small Continuity)', i));
%     legend('Large vessel','Small vessel','Rin/Rout/rmin','Location','best');
% end
% 
% 
% Group4 = data.TerminalGroups.Group4; 
% rmin4 = 0.001;
% f1g4 = 1e6;         
% f2g4 = 25;          
% f3g4 = 4.3e5;       
% Eh4 = @(r) f1g4.*exp(-f2g4.*r) + f3g4;
% 
% for v= 1:numel (Group4)
%     i = Group4(v);
%     Rin4  = dims(Group4(v) + 1, 2);
%     Rout4 = dims(Group4(v) + 1, 3);
%     rl4 = linspace(Rin4,  Rout4, 200);     
%     rs4 = linspace(Rout4, rmin4, 400);     
%     Eh_large4  = Eh4(rl4);
%     Eh_small4  = Eh4(rs4); 
% 
%     figure('Color','w'); hold on; grid on; box on;
%     plot(rl4, Eh_large4, 'r',  'LineWidth', 2);
%     plot(rs4, Eh_small4, 'r--','LineWidth', 2);
%     plot([Rin4 Rout4 rmin4], Eh4([Rin4 Rout4 rmin4]), 'ko', 'MarkerSize', 6);
% 
%     xlabel('r_0 (cm)');
%     ylabel('E_h(r_0)  (g/s^2·cm)');
%     title(sprintf('Group 2: Vessel %d  (Large → Small Continuity)', i));
%     legend('Large vessel','Small vessel','Rin/Rout/rmin','Location','best');
% end


% clear all; close all;
% 
% s    = strcat('FluidInput_','COA','.mat');
% load(s);
% 
% id = 1003;
% dims   = readmatrix('Dimensions.txt');          
% termID = readmatrix('terminal_vessels.txt');    
% stiff  = readmatrix(sprintf('stiffness_%d.txt', id));  
% ST     = readmatrix(sprintf('STpars_%d.txt', id));  
% nT = numel(termID);
% 
% Group1 = data.TerminalGroups.Group1; 
% 
% Rin1  = dims(Group1 + 1, 2);
% Rout1 = dims(Group1 + 1, 3);
% rmin1 = 0.01;
% 
% f1g1 = 1e6;         
% f2g1 = 25;          
% f3g1 = 2.5e5;  
% 
% Eh1 = @(r) f1g1.*exp(-f2g1.*r) + f3g1;
% Et1    = Eh1(Rout1);
% 
% if Et1 <= f3g1
%         fs3_1 = 0.99 * Et1;   
%     else
%         fs3_1 = f3g1;         
% end
% 
% fs1_1  = (Et1 - fs3_1) * exp(f2g1 * Rout1);
% Eh1_small = @(r) fs1_1.*exp(-f2g1.*r) + f3g1;
% 
% rl1 = linspace(Rin1,  Rout1, 200);     
% rs1 = linspace(Rout1, rmin1, 400);     
% Eh_large1  = Eh1(rl1);
% Eh_small1  = Eh1_small(rs1);                 
% 
% figure('Color','w'); hold on; grid on; box on;
% plot(rl1, Eh_large1, 'b', 'LineWidth', 2);
% plot(rs1, Eh_small1, 'b--', 'LineWidth', 2);
% plot([Rin1 Rout1 rmin1], Eh1([Rin1 Rout1 rmin1]), 'ko', 'MarkerSize', 6);
% xlabel('r_0 (cm)');
% ylabel('E_h(r_0)  (g/s^2·cm)');
% title(sprintf('Group 1: Vessel %d  (Large → Small Continuity)', i));
% legend('Large vessel','Small vessel','Rin/Rout/rmin','Location','best');
% 
% 
% Group2 = data.TerminalGroups.Group2; 
% rmin2 = 0.001;
% f1g2 = 1e6;         
% f2g2 = 25;          
% f3g2 = 2.5e5;       
% 
% for v= 1:numel (Group2)
%     i = Group2(v);
%     Rin2  = dims(Group2(v) + 1, 2);
%     Rout2 = dims(Group2(v) + 1, 3);
%     Eh2 = @(r) f1g2.*exp(-f2g2.*r) + f3g2;
%     Et2    = Eh2(Rout2);
% 
%     if Et2 <= f3g2
%         fs3_2 = 0.99 * Et2;   
%     else
%         fs3_2 = f3g2;         
%     end
% 
%     fs1_2  = (Et2 - fs3_2) * exp(f2g2 * Rout2);
%     Eh2_small = @(r) fs1_2.*exp(-f2g2.*r) + f3g2;
% 
%     rl2 = linspace(Rin2,  Rout2, 200);     
%     rs2 = linspace(Rout2, rmin2, 400);     
%     Eh_large2  = Eh2(rl2);
%     Eh_small2  = Eh2_small(rs2); 
% 
%     figure('Color','w'); hold on; grid on; box on;
%     plot(rl2, Eh_large2, 'r',  'LineWidth', 2);
%     plot(rs2, Eh_small2, 'r--','LineWidth', 2);
%     plot([Rin2 Rout2 rmin2], Eh2([Rin2 Rout2 rmin2]), 'ko', 'MarkerSize', 6);
% 
%     xlabel('r_0 (cm)');
%     ylabel('E_h(r_0)  (g/s^2·cm)');
%     title(sprintf('Group 2: Vessel %d  (Large → Small Continuity)', i));
%     legend('Large vessel','Small vessel','Rin/Rout/rmin','Location','best');
% end
% 
% 
% Group4 = data.TerminalGroups.Group4; 
% rmin4 = 0.001;
% f1g4 = 1e6;         
% f2g4 = 25;          
% f3g4 = 4.3e5;       
% 
% for v= 1:numel (Group4)
%     i = Group4(v);
%     Rin4  = dims(Group4(v) + 1, 2);
%     Rout4 = dims(Group4(v) + 1, 3);
% 
%     Eh4 = @(r) f1g4.*exp(-f2g4.*r) + f3g4;
%     Et4    = Eh4(Rout2);
% 
%     if Et4 <= f3g4
%         fs3_4 = 0.99 * Et4;   
%     else
%         fs3_4 = f3g4;         
%     end
% 
%     fs1_4  = (Et4 - fs3_4) * exp(f2g4 * Rout2);
%     Eh4_small = @(r) fs1_4.*exp(-f2g4.*r) + f3g4;
% 
%     rl4 = linspace(Rin4,  Rout4, 200);     
%     rs4 = linspace(Rout4, rmin4, 400);     
%     Eh_large4  = Eh4(rl4);
%     Eh_small4  = Eh4_small(rs4); 
% 
%     figure('Color','w'); hold on; grid on; box on;
%     plot(rl4, Eh_large4, 'r',  'LineWidth', 2);
%     plot(rs4, Eh_small4, 'r--','LineWidth', 2);
%     plot([Rin4 Rout4 rmin4], Eh4([Rin4 Rout4 rmin4]), 'ko', 'MarkerSize', 6);
% 
%     xlabel('r_0 (cm)');
%     ylabel('E_h(r_0)  (g/s^2·cm)');
%     title(sprintf('Group 2: Vessel %d  (Large → Small Continuity)', i));
%     legend('Large vessel','Small vessel','Rin/Rout/rmin','Location','best');
% end
% 
% 
% 
% 
% % 
% % s    = strcat('FluidInput_','SHAM','.mat');
% % load(s);
% % L    = round(data.lengths,1)';
% % Rin  = round(data.rin,2)';
% % Rout = round(data.rout,2)';
% % 
% % r0v = linspace(min(Rin), max(Rin), 100);
% % r0d = sort(Rin);
% % 
% % fs1g1 =1e+6; 
% % fs1g2 =1e+6;
% % fs1g4 =1e+6;
% % 
% % fs2= 25; 
% % 
% % fs3g1=3.5e5;
% % fs3g2=5.5e5;
% % fs3g4=1e6;
% % 
% % Eh1 = fs1g1 .* exp(-fs2 .* r0v) + fs3g1;   
% % Eh2 = fs1g2 .* exp(-fs2 .* r0v) + fs3g2;   
% % Eh4 = fs1g4 .* exp(-fs2 .* r0v) + fs3g4;   
% % 
% % figure(8); clf
% % plot(r0v,Eh1,'b','LineWidth',3); hold on
% % plot(r0v,Eh2,'g','LineWidth',3);
% % plot(r0v,Eh4,'m','LineWidth',3);
% % 
% % Eh_d1 = fs1g1 .* exp(-fs2 .* r0d) + fs3g1;   
% % Eh_d2 = fs1g2 .* exp(-fs2 .* r0d) + fs3g2;   
% % Eh_d4 = fs1g4 .* exp(-fs2 .* r0d) + fs3g4;   
% % 
% % plot(r0d,Eh_d1,'r*','LineWidth',2);
% % plot(r0d,Eh_d2,'ko','LineWidth',2);
% % plot(r0d,Eh_d4,'cs','LineWidth',2);
% % 
% % set(gca,'FontSize',16)
% % xlabel('r_0 (cm)')
% % ylabel('E_h(r_0)  (g/s^2·cm)')
% % title('Small-vessel stiffness (E_h vs r_0)')
% % grid on
% % hold off
