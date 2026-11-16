% Solves the 1D model with the given parameters and returns pressure and flow
% signals in vessels with data
function [call] = SolveModel(pars,data,id)

input_parameters = exp(pars); 

% Large parameter set (1 group)
% allpars = ["f1g1","f2g1","f3g1", ...                    %1-3
%                "fs1g1","fs2g1","fs3g2", ...             %4-6
%                "alpha_1","beta_1","lrr_1","rm_1","p0"]; %7-11

f1   = zeros(data.tot_ves,1);
f2   = zeros(data.tot_ves,1);
f3   = zeros(data.tot_ves,1);

% Group 1 
f1(data.G1ID) = input_parameters(1); 
f2(data.G1ID) = input_parameters(2);
f3(data.G1ID) = input_parameters(3);
p0            = input_parameters(11);


% Small vessel stiffness
% Structured tree parameters (alpha and beta) index corresponds to terminal vector

% Beta is the same for all vessels
alphas = input_parameters(7).*ones(data.tot_term,1);
betas  = input_parameters(8).*ones(data.tot_term,1);
lrr    = input_parameters(9).*ones(data.tot_term,1);
rm     = input_parameters(10).*ones(data.tot_term,1);
fs1    = input_parameters(4).*ones(data.tot_term,1);
fs2    = input_parameters(5).*ones(data.tot_term,1);
fs3    = input_parameters(6).*ones(data.tot_term,1);


stiff = [f1 f2 f3];
ST    = [alphas betas lrr rm fs1 fs2 fs3];

dlmwrite(strcat('stiffness_',num2str(id),'.txt'),stiff,'delimiter','\t');
dlmwrite(strcat('STpars_',num2str(id),'.txt'),ST,'delimiter','\t');

%% Solve the equations
 
%Network properties
parsv    = [data.tot_ves data.tot_term data.num_pts id p0 data.Period data.tmstps data.plts data.tot_root  data.shunt_ID   data.run_time];% total_sten]; 
           %[1                2              3        4 5      6          7          8             9              10             11     ]
str_pars = mat2str(parsv);
call     = unix(sprintf('./sor06 %s',str_pars(2:end-1)));

end

