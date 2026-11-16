%--------------------------------------------------------------------------
%Used to fix some parameters and let the others vary (INDMAP) before
%solving equations
%--------------------------------------------------------------------------

function [rout,J] = model_wrap(pars,data)

tpars = data.allpars;
tpars(data.INDMAP) = pars;

[rout,J] = ComputeLeastSquaresCost(tpars,data);

end
