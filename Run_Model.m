function Run_Model(opt,id,Name,kus)

!chmod +x sor06
!make clean
!make

data = DefineProblem(Name, kus, 'Run');

if opt == 1
    pars = data.allpars;
    s = strcat('optimized_',num2str(id),'.mat');
    load(s);
    INDMAP = data.INDMAP;
    pars(INDMAP) = xopt;
else 
    pars  = data.allpars;
end

pass = SolveModel(pars,data,id);

sout = strcat('ModelPred_',num2str(id),'.mat');
save(sout);

 