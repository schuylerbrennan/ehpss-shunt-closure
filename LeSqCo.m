function [rout] = LeSqCo(flowd, flowdm, flows, flowsm, presd, press, tdat, tsim)
                 
%extract is the 'flow' output of ExtractModelOpt, extractm is the 'flowm'
%output of the same function

Max_flow_dat   = max(flowd);
min_flow_dat   = flowd(1,:);
mean_flow_dat  = mean(flowdm);

Max_flow_sim   = max(flows);
min_flow_sim   = flows(1,:);
mean_flow_sim  = mean(flowsm);

Max_pres_dat   = max(presd);
min_pres_dat   = min(presd);
pp_pres_dat    = Max_pres_dat-min_pres_dat;
pm             = (Max_pres_dat+min_pres_dat)/2;

Max_pres_sim   = press(1);
min_pres_sim   = press(2);
pp_pres_sim    = press(1)-press(2);

qBS_d  = interp1(tsim,flows(:,1)',tdat);
qLCA_d = interp1(tsim,flows(:,2)',tdat);
qLSC_d = interp1(tsim,flows(:,3)',tdat);
qDAO_d = interp1(tsim,flows(:,4)',tdat);

% figure(300);
% subplot(2,2,1)
% plot(tdat,qBS_d,tdat,flowd(:,1)');
% subplot(2,2,2)
% plot(tdat,qLCA_d,tdat,flowd(:,2)')
% subplot(2,2,3)
% plot(tdat,qLSC_d,tdat,flowd(:,3)')
% subplot(2,2,4)
% plot(tdat,qDAO_d,tdat,flowd(:,4)')

r_qBS  = (qBS_d  - flowd(:,1)')./(max(flowd(:,1))-flowd(1,1));
r_qLCA = (qLCA_d - flowd(:,2)')./(max(flowd(:,2))-flowd(1,2));
r_qLSC = (qLSC_d - flowd(:,3)')./(max(flowd(:,3))-flowd(1,3));
r_DAO  = (qDAO_d - flowd(:,4)')./(max(flowd(:,4))-flowd(1,4));
%disp([max(r_qBS) max(r_qLCA) max(r_qLSC) max(r_DAO)]);

% qDAO_d
% flowd(:,4)
% figure(1000)
% plot(qDAO_d); hold on;
% plot(flowd(:,4))

% figure(302)
% subplot(2,2,1)
% plot(tdat,r_qBS);
% subplot(2,2,2)
% plot(tdat,r_qLCA)
% subplot(2,2,3)
% plot(tdat,r_qLSC)
% subplot(2,2,4)
% plot(tdat,r_DAO)

r_flow_Max  = (Max_flow_dat -Max_flow_sim) ./mean_flow_dat;
r_flow_min  = (min_flow_dat -min_flow_sim) ./mean_flow_dat;
r_flow_mean = (mean_flow_dat-mean_flow_sim)./mean_flow_dat;

r_pres_Max  = (Max_pres_dat-Max_pres_sim)./pm;
r_pres_min  = (min_pres_dat-min_pres_sim)./pm;
r_pres_pp   = (pp_pres_dat-pp_pres_sim)./pm;

%disp([Max_pres_dat Max_pres_sim min_pres_dat min_pres_sim pm])
% Max and min
rout1 = [r_flow_Max r_flow_min 10*r_pres_pp 10*r_pres_Max 10*r_pres_min]/sqrt(11);

% Continuous + Max and min
N      = length(qBS_d);
rout2  = [r_qBS r_qLCA r_qLSC r_DAO]/sqrt(4*length(r_qBS));
rout   = [rout1 rout2];

% figure(302)
% subplot(2,2,1)
% plot(tdat,r_qBS);
% subplot(2,2,2)
% plot(tdat,r_qLCA)
% subplot(2,2,3)
% plot(tdat,r_qLSC)
% subplot(2,2,4)
% plot(tdat,r_DAO)
% pause(1);

end