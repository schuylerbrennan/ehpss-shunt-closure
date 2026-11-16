%--------------------------------------------------------------------------
%Computes the sensitivity matrix dy/dpars.
%For relative sensitivity matrix dy/dlog(pars) = dy/dpars*pars, set 
%pars = log(pars) in DriverBasic_sens.
%--------------------------------------------------------------------------

function [sens] = senseq(pars,data)
  [y]    = ComputeLeastSquaresCost(pars,data);
  [sens] = diffjac(pars,@myfun,y,data);
 

function y = myfun(pars,data)

  [y] = ComputeLeastSquaresCost(pars,data);

    
function [jac] = diffjac(x,f,f0,data)

n = length(x);
jac = zeros(length(f0), n);
for j = 1:n
    zz = zeros(n,1);
    zz(j) = 1;
    jac(:,j) = dirder(x,zz,f,f0,data);
end

function z = dirder(x,w,f,f0,data)

epsnew = data.DIFF_INC;

del = x+epsnew*w;
f1  = feval(f,del,data);
z   = (f1 - f0)/epsnew;

