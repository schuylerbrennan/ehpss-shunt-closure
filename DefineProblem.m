

% Sets up the network and local parameter values
function data = DefineProblem(Name,kus, run_type) %% Scaling inflow

% Load input from geometry code
s    = strcat('FluidInput_',Name,'.mat');
load(s);

% Length of cardiac cycle (note also has to be entered in sor06.h)
Period      = 0.46;
data.Period = Period;

%%EHPSS NETWORK ALTERATIONS
Data.lengths(1) = Data.lengths(1)*2;
Data.rin(5) = 0.2182;
Data.rout(5) = Data.rin(5);

% Number of inflow vessels
data.tot_root = numel(Data.RootVes);

data.tmstps = 8192;

% 512 spatial plotting points 
data.plts   = 512/2/2;
tplts       = linspace(0,Period,data.plts+1);
data.tplts  = tplts;

% Inflow waveform
Qdat = 0.11*load('QNew_smooth.dat')./60;
Qdat = downsample(Qdat, 4);
avg = (Qdat(1) + Qdat(end))/2;
Qdat(1) = avg;
Qdat(end) = avg;


tdat        = linspace(0,Period,length(Qdat));
CO          = trapz(tdat,Qdat)/tdat(end)/1000*60;

dlmwrite('Qin.dat',Qdat,'delimiter','\t')   
data.tsim   = tdat;
data.Qdat   = Qdat;
data.CO     = CO;

data.tdat   = tdat;

% Pressure data
MaxPressure     = 8.24;
minPressure     = 6.4;
data.pressured  = [MaxPressure;minPressure];

% Number of points per vessel (cm, spatial resolution) 
num_pts         = 10;
data.num_pts    = num_pts;

% Vessel lengths and radius (cm - precision one decimal)
L    = round(Data.lengths,1)';
data.lengths = L;


Rin  = round(Data.rin,2)';
Rout = round(Data.rout,2)';
data.rin = Rin;
data.rout = Rout;


% Vessel angles for upright and exercise
ves_angle     = repelem(90,length(L));

% Number of vessels and terminals
data.tot_ves  = length(L);
data.tot_term = length(Data.TermVes);

% Write all this information to file. 
%data.connectivity (4,4)=0;
dlmwrite('connectivity.txt',Data.connectivity,'\t');
dlmwrite('terminal_vessels.txt',Data.TermVes,'\t');
dim_mat = [L; Rin; Rout]';
dlmwrite('Dimensions.txt',dim_mat,'\t');
dlmwrite('Angle.txt', ves_angle, '\t');

% Tapering coefficients
k1 = zeros(size(L));
k2 = zeros(size(L));
k3 = Rout;

Tapering = Data.TaperIDs;
if ~isempty(Tapering)
    Tapering = sortrows(Tapering,1);
end
for i = 1:size(Tapering,1)
  ID = Tapering(i)+1;   
  k1(ID)  = Tapering(i,2);
  k2(ID)  = Tapering(i,3);
  k3(ID)  = Tapering(i,4);
end

TR = [k1; k2; k3]'; % vector with tapering factors for each vessel, 
                    % for straight vessels k1 = k2 = 0 and k3 = Rout.
data.TR = TR;
dlmwrite('TRpars.txt',TR,'delimiter','\t');


% Nominal parameter values 

% Large vessel stiffness
f1_base = 2e+6;  % g/cm/s^2
f2_base = 25;    % 1/cm
f3_base = 3E+06; % g/cm/s^2 

f1g1 = f1_base;  % g/cm/s^2 
f2g1 = f2_base;  % 1/cm
f3g1 = f3_base;  % g/cm/s^2


% Structured tree stiffness parameters
fs1g1  = 2e+6;   % g/cm/s^2 
fs2g1  = 35;     % 1/cm
fs3g1  = 2e+6;   % g/cm/s^2 


total_vessels = numel(data.rin);
G1ID       = [0:total_vessels-1]+1;   % All vessels are in group 1
data.G1ID  = G1ID;



%%Global p0
p0      = 0; 

% Small vessel group 1 (descending aorta) G1TID
alpha_1 = 0.9;
beta_1   = 0.6;
lrr_1   = 24;
rm_1    = 0.01;


G1TID = Data.TermVes;
data.G1TID = G1TID;

% Parameter vector
allpars = [f1g1  f2g1  f3g1        ...   % 1-3 (large vessels)
           fs1g1 fs1g1 fs1g1       ...   % 4-6 (small vessels)
           alpha_1 beta_1 lrr_1 rm_1 p0];  % 7-11

% Lower and upper bounds for optimization
l = 0.25*allpars;
l(7)  = 0.75; % Alpha1 > Beta1
l(8)  = 0.5;  % Beta1

u = 3*allpars;
u(7) = 0.93;  % Alpha1 > Beta1
u(8) = 0.93;  % Beta1

data.allpars  = log(allpars);
data.l        = log(l); 
data.u        = log(u); 
data.DIFF_INC = 0.0001;

if strcmp(run_type, 'Run')

    data.is_shunt = input('Is there a shunt in this network? Please answer y or n: ', 's');
    if (data.is_shunt == 'y')
        data.shunt_ID = input('What is the shunt ID? Please answer with 0 indexing: ');
        data.run_time = input('How long do you want to run the simulation? Please answer in hours: ');
    else
        data.shunt_ID = 1e6;
        data.run_time = 1;
    end

end

% List parameter names in same order as allpars
param_names = ["f1g1","f2g1","f3g1", ...
               "fs1g1","fs2g1","fs3g2", ...
               "alpha_1","beta_1","lrr_1","rm_1","p0"];
Table = table(param_names(:), allpars(:), 'VariableNames', {'Parameter','Value'});
save('allpars_table.mat', 'Table')


