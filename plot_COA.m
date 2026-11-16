%% Plot the results at beginning and end of each vessel

s1    = strcat('FluidInput_','COA','.mat');
load(s1);
Dataout = data;
arg = 1003;
filename = strcat('output_', num2str(arg), '.2d');

fin = [1003];
rin = [0.35];
for i = 1
    s = strcat('output_',num2str(fin(i)),'.2d');
    data = load(s);

   % Vessel lengths
    L    = round(Dataout.lengths,1)';
    NVes = length(L);
    Rin  = round(Dataout.rin,2)';
    plot_pts      = 256;
    t             = linspace(0,0.6,plot_pts+1);

   % Calls gnuplot extract outputs from the file outdat
   [~,~,p,q,a,c] = gnuplot(data);
   %  Ascending aorta middle 
    iAAO  = NVes + Dataout.AAoID+1;
    % Brachiocephalic artery
    iBS   = NVes + Dataout.BrachID+1; 
    % Left carotid artery
    iLCA  = NVes + Dataout.CarotidID+1;
    % Left subclavian artery
    iLSC  = NVes + Dataout.SubclavID+1;
    % Desending aorta 
    iDAO  = 2*NVes + Dataout.DescAoID+1; % why I use here 2*NVes???

    pAAO = [p(:,iAAO)'  p(1,iAAO)]'; % Ascending aorta 
    aAAO = [a(:,iAAO)'  a(1,iAAO)]'; 
    qAAO = [q(:,iAAO)'  q(1,iAAO)]';  
    qAAO_mean  = (trapz(t, qAAO)/tper)*ones(size(t)); 
    qAAOd      = data.flowd(:,1);   
    qAAOd_mean = data.flowdm(:,1);
    
    pBS = [p(:,iBS)'  p(1,iBS)]'; % Brachiocephalic artery
    aBS = [a(:,iBS)'  a(1,iBS)]'; 
    qBS = [q(:,iBS)'  q(1,iBS)]';
    qBS_mean  = (trapz(t,qBS)/tper)*ones(size(t));
    qBSd      = data.flowd(:,2);
    qBSd_mean = data.flowdm(:,2);
    
    pLCA = [p(:,iLCA)'  p(1,iLCA)]'; % Left carotid artery
    aLCA = [a(:,iLCA)'  a(1,iLCA)]'; 
    qLCA = [q(:,iLCA)'  q(1,iLCA)]';
    qLCA_mean  = (trapz(t, qLCA)/tper)*ones(size(t));
    qLCAd      = data.flowd(:,3);
    qLCAd_mean = data.flowdm(:,3);
      
    pLSC = [p(:,iLSC)'  p(1,iLSC)]'; % Left subclavian artery
    aLSC = [a(:,iLSC)'  a(1,iLSC)]'; 
    qLSC = [q(:,iLSC)'  q(1,iLSC)]';
    qLSC_mean  = (trapz(t, qLSC)/tper)*ones(size(t));
    qLSCd      = data.flowd(:,4);
    qLSCd_mean = data.flowdm(:,4);
       
    pDAO = [p(:,iDAO)'  p(1,iDAO)]'; % Descending aorta beginning
    aDAO = [a(:,iDAO)'  a(1,iDAO)]';
    qDAO = [q(:,iDAO)'  q(1,iDAO)]';
    qDAO_mean   = (trapz(t, qDAO)/tper)*ones(size(t));
    qDAOd       = data.flowd(:,5);
    qDAOd_mean  = data.flowdm(:,5);
    
    % Pressure data
    pDAOdM = data.pressured(1)*ones(size(tdat));
    pDAOdm = data.pressured(2)*ones(size(tdat));


   p7b = [p(:,7)' p(1,7)]';
   a7b = [a(:,7)' a(1,7)]';
   q7b = [q(:,7)' q(1,7)]';

   p7m = [p(:,24)'  p(1,24)]';
   a7m = [a(:,24)'  a(1,24)]';
   q7m = [q(:,24)'  q(1,24)]';
    
   pulsep(i) = max(p7m) - min(p7m);
   sysp(i)   = max(p7m);
   diap(i)   = min(p7m);
   meanp(i)  = mean(p7m);
   pulsef(i) = max(q7m) - min(q7m);
   sysf(i)   = max(q7m);
   diaf(i)   = min(q7m);
   meanq(i)  = mean(q7m);
    
   pulsea(i) = max(a7m) - min(a7m);
   sysa(i)   = max(a7m);
   diaa(i)   = min(a7m);
   meana(i)  = mean(a7m);

   p7e = [p(:,41)'  p(1,41)]';
   a7e = [a(:,41)'  a(1,41)]'; 
   q7e = [q(:,41)'  q(1,41)]';

   figure(1); hold on;
   subplot(2,2,1); hold on;
   plot(t,p7m,'linewidth',3);
   set(gca,'fontsize',24);
   set(gcf,'color',[1 1 1]);
   ylabel("p (mmHg)");
   xlabel("time (s)");
   grid on;
   subplot(2,2,2); hold on;
   plot(t,a7m,'linewidth',3);
   set(gca,'fontsize',24);
   xlabel("time (s)");
   ylabel("A (cm^2)");
   grid on;
   subplot(2,2,3); hold on;
   plot(a7m,p7m,'linewidth',3);
   set(gca,'fontsize',24);
   xlabel("A (cm^2)");
   ylabel("p (mmHg)");
   xlim([0.82 1.03])
   grid on;
   legend('0.35','0.4','0.5','0.6','0.7','0.8','0.9','0.98');
   
   clear p q a c p7m s;

end

subplot(2,2,4)
plot(rin, pulsep,'*-','linewidth',3);
ylabel('pp')
xlabel('rin (cm)')
set(gca,'fontsize',24);
xlim([0.35 1])
grid on;

print -depsc2 AorticCoarctationControl;

s = strcat('pu_ALL_control_AC35.2d');
data = load(s);
[~,~,p,q,a,c] = gnuplot(data);
plot_pts  = 256;
tACnarrow = linspace(0,0.6,plot_pts+1);
p7mACnarrow = [p(:,24)'  p(1,24)]';
a7mACnarrow = [a(:,24)'  a(1,24)]';
q7mACnarrow = [q(:,24)'  q(1,24)]';

s = strcat('pu_ALL_control_AC10.2d');
data = load(s);
[~,~,p,q,a,c] = gnuplot(data);
plot_pts  = 256;
tACwide = linspace(0,0.6,plot_pts+1);
p7mACwide = [p(:,24)'  p(1,24)]';
a7mACwide = [a(:,24)'  a(1,24)]';   
q7mACwide = [q(:,24)'  q(1,24)]';

save ACsims.mat tACnarrow p7mACnarrow a7mACnarrow q7mACnarrow ...
                tACwide   p7mACwide a7mACwide q7mACwide;
    
 