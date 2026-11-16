

%--------------------------------------------------------------------------
% Computes the sensitivity matrix dy/dpars using central differences.
% For relative sensitivities dy/dlog(pars) = dy/dpars .* pars,
% use log(pars) in DriverBasic_sens.
%--------------------------------------------------------------------------

function [sens] = senseq_central(pars, data)
    [y]    = ComputeLeastSquaresCost(pars, data);
    [sens] = diffjac(pars, @myfun, data);
end

function y = myfun(pars, data)
    y = ComputeLeastSquaresCost(pars, data);
end

function [jac] = diffjac(x, f, data)
    n = length(x);
    f0 = f(x, data);  % Needed to determine output size
    jac = zeros(length(f0), n);

    for j = 1:n
        zz = zeros(n,1);
        zz(j) = 1;
        jac(:,j) = dirder(x, zz, f, data);
    end
end


function z = dirder(x, w, f, data)
    epsnew = data.DIFF_INC;

    if norm(w) == 0
        z = zeros(length(x), 1);
        return
    end

    del_plus  = x + epsnew * w;
    del_minus = x - epsnew * w;

    f1 = f(del_plus, data);
    f2 = f(del_minus, data);

    z = (f1 - f2) / (2 * epsnew);
end