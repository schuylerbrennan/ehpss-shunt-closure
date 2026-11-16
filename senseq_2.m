%--------------------------------------------------------------------------
%Computes the sensitivity matrix dy/dpars.
%For relative sensitivity matrix dy/dlog(pars) = dy/dpars*pars, set 
%pars = log(pars) in DriverBasic_sens.
%--------------------------------------------------------------------------

function [sens] = senseq_2(pars,data)

  [y]    = ComputeLeastSquaresCost(pars,data);
  [sens] = diffjac(pars,@myfun,y,data);


function y = myfun(pars,data)

  [y] = ComputeLeastSquaresCost(pars,data);

    
function [jac] = diffjac(x,f,f0,data)
% Compute a forward difference dense Jacobian f'(x), return lu factors.
%
% uses dirder
%
% C. T. Kelley, April 1, 2003
%
% This code comes with no guarantee or warranty of any kind.
%
%
% inputs:
%          x, f = point and function
%          f0   = f(x), preevaluated

n = length(x);
jac = zeros(length(f0), n);
for j = 1:n
    zz = zeros(n,1);
    zz(j) = 1;
    jac(:,j) = dirder(x,zz,f,f0,data);
end

function z = dirder(x,w,f,f0,data)
% Compute a finite difference directional derivative.
% Approximate f'(x) w
% 
% C. T. Kelley, April 1, 2003
%
% This code comes with no guarantee or warranty of any kind.
%
% function z = dirder(x,w,f,f0)
%
% inputs:
%           x, w = point and direction
%           f = function
%           f0 = f(x), in nonlinear iterations
%                f(x) has usually been computed
%                before the call to dirder

% Hardwired difference increment.
epsnew = data.DIFF_INC;
n = length(x);

% scale the step
if norm(w) == 0
    z = zeros(n,1);
return
end

% % Now scale the difference increment.
xs=(x'*w)/norm(w);
if xs ~= 0.d0
    epsnew=epsnew*max(abs(xs),1.d0)*sign(xs);
end
epsnew=epsnew/norm(w);

% del and f1 could share the same space if storage
% is more important than clarity.
delp = x+epsnew*w;
delm = x-epsnew*w;
fp  = feval(f,delp,data);
fm  = feval(f,delm,data);
z   = (fp - fm)/2/epsnew;

% %Relative sensitivity
% gh = find(w == 1);
% z = z*x(gh)./f0;

