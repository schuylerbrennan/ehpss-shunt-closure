function [pressure, flow, flowm] = ExtractModelOpt(data,id)

s = strcat('output_',num2str(id),'.2d');
outdata = load(s); 

tper  = data.Period;
plts  = data.plts;
tsim  = linspace(0,tper,plts+1);

[~,~,p,q,~,~] = gnuplot(outdata);

NVes = data.tot_ves;

%  Ascending aorta middle 
iAAO  = NVes+ data.AAoID+1;
% Brachiocephalic artery
iBS   = NVes+ data.BrachID+1; 
% Left carotid artery
iLCA  = NVes+data.CarotidID+1;
% Left subclavian artery
iLSC  = NVes+data.SubclavID+1;
% Desending aorta 
iDAO  = NVes+data.DescAoID+1;

% Brachiocephalic artery
qBS = [q(:,iBS)'  q(1,iBS)]';
qBS_mean = (trapz(tsim,qBS)/tper)*ones(size(tsim));

% Left carotid artery
qLCA = [q(:,iLCA)'  q(1,iLCA)]';
qLCA_mean = (trapz(tsim, qLCA)/tper)*ones(size(tsim));

% left subclavian artery 
qLSC = [q(:,iLSC)'  q(1,iLSC)]';
qLSC_mean = (trapz(tsim, qLSC)/tper)*ones(size(tsim));

% descending aorta 
qDAO = [q(:,iDAO)'  q(1,iDAO)]';
qDAO_mean = (trapz(tsim, qDAO)/tper)*ones(size(tsim));

% presure
pDAO  = [p(:,iDAO)'  p(1,iDAO)]'; % Descending aorta pressure
pDAOM = max(pDAO);  % Descending aorta pressure max
pDAOm = min(pDAO);  % Descending aorta pressure min

pressure  = [pDAOM pDAOm]; 
flow      = [qBS,qLCA,qLSC,qDAO]; % Brachiocephalic, Carotid, Subclavian, Descending Aorta
flowm     = [qBS_mean',qLCA_mean',qLSC_mean',qDAO_mean'];
end