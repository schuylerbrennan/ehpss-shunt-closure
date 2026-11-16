function history = CallOptimizer(x0,optlow,opthi,data,id)

data.id = id;
x0 = x0';
opthi = opthi';
optlow = optlow';

s = strcat('Parameters_',num2str(id),'.mat');
save(s,'x0');

% LM Kelley
% optimization information
maxiter = 50;        % max number of iterations        
mode    = 2;         % Performs Levenberg-Marquart optimization
nu0     = 1.d-1;     % Regularization parameter
[xopt, histout, costdata, jachist, xhist, rout, sc] = ...
    newlsq_v2(x0,'opt_wrap',1.d-4,maxiter,mode,nu0,...
              opthi,optlow,data);
history.x      = xhist;
history.hist   = histout;

s = strcat('Optimized_',num2str(id),'.mat');
save(s);

% 
Names = {'f1g1','f3g1','f1g2','f3g2','f1g3','f3g3','f1g4','f3g4','f2', ...
         'fs1g1','fs3g1','fs1g2','fs3g2','fs1g4','fs3g4','fs2', ...
         'alpha_1','lrr_1','rm_1','alpha_2','lrr_2','rm_2', ...
         'alpha_4','lrr_4','rm_4','beta','p0'};

fullpars = data.allpars;      % log of all 28 parameters
fullpars(data.INDMAP) = xopt; % replace only optimized entries
params = exp(fullpars(:));    % now it's full length and consistent

T = table(Names(:), params, 'VariableNames', {'Parameter', 'Value'});
save('optimized_parameters.mat', 'T');  


end

