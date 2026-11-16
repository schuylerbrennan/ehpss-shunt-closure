%% Run an optimization on certain parameters with the 1-sided, systemic model
function Run_Optimization(INDMAP,nrun,Name,randomize)

% Clear workspace and compile c and fortran code
!chmod +x sor06
!make clean
!make

[data] = DefineProblem(Name,0);

% pars_names = {'f1g1' 'f3g1' 'f1g2' 'f3g2' 'f1g3' 'f3g3' 'f1g4' 'f3g4' 'f2' ...   % 1-9
%               'fs1g1' 'fs3g1' 'fs1g2' 'fs3g2' 'fs1g4' 'fs3g4' 'fs2' ...  %10-16
%               'alpha_1' 'lrr_1' 'rm_1' 'alpha_2' 'lrr_2' 'rm_2' 'alpha_4' 'lrr_4' 'rm_4' 'beta' 'p0'}; %17-27


data.INDMAP = INDMAP;
optpars = exp(data.allpars(INDMAP));

for i = 1:length(INDMAP)
   low(i)  = exp(data.l(INDMAP(i)))';
   up(i)   = exp(data.u(INDMAP(i)))';
   pard(i) = up(i)-low(i);
end


rng('Shuffle');
rt = -1+2*rand(length(INDMAP),nrun);
%rt(10,:) = 0; 
F  = 0.05;
if randomize == 1
    for i = 1:nrun
        for j = 1:length(INDMAP)
            parsnew(j,i) = optpars(j).*(1+F*rt(j,i)); % Other parameters
            %disp([INDMAP(j) low(j) parsnew(j,i) optpars(j) up(j)])
            %pause;
            if parsnew(j,i) < low(j)
                 disp(strcat('pars below lower bound i=',num2str(i),' j=',num2str(j)))
                 disp([INDMAP(j) low(j) parsnew(j,i) optpars(j) up(j)])
                 pause(10);
                 parsnew(j,i) = low(j)+1e-6;
            end
            if parsnew(j,i)>up(j)
                 disp(strcat('pars above upper bound i=',num2str(i),'j=',num2str(j)))
                 disp([INDMAP(j) low(j) parsnew(j,i) optpars(j) up(j)])
                 pause(10);
                 parsnew(j,i) = up(j)-1e-6;
            end
        end
    end
else
    parsnew = optpars';
end

s = strcat('ParametersAll.mat');
save(s,'parsnew');

parsnew = log(parsnew)';
low = log(low);
up  = log(up);

%% Call optimizer
delete(gcp('nocreate'))
parpool('local', nrun)
%tic()

% Currently parameters are not scaled
parfor id=1:nrun
  pars = parsnew(id,:);
  history(id) = CallOptimizer(pars,low,up,data,id);
end
%time = toc();
