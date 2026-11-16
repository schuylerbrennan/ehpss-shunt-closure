clear all;

load ('SensOut_Sham_1.mat');

% Parameter vector
Names = {'f1g1' 'f3g1' 'f1g2' 'f3g2' 'f1g3' 'f3g3' 'f1g4' 'f3g4' 'f2' ...   % 1-9
         'fs1g1' 'fs3g1' 'fs1g2' 'fs3g2' 'fs1g4' 'fs3g4' 'fs2' ...          %10-16
         'alpha_1' 'lrr_1' 'rm_1' 'alpha_2' 'lrr_2' 'rm_2' ...              %17-22
         'alpha_4' 'lrr_4' 'rm_4' 'beta' 'p0'}; 


% Typically you cannot do both f1 (fs1) and f3 (fs3)
% Also you can usually only do one of the parameters alpha, beta, lrr
% Not quite sure what about p0 (it has a big effect on the diastolic
% pressure value)
INDMAP = [2 4 6 8 9 11 13 15 16 17 20 23 27];
        
S = sens(:,INDMAP); 
[m,n] = size(S);

A  = transpose(S)*S;
Ai = inv(A);
D  = diag(Ai);

disp('condition number of A = transpose(S)S and S');
disp([ cond(A) cond(S) ] );

[a,b] = size(Ai);
for i = 1:a
     for j = 1:b
         r(i,j)=Ai(i,j)/sqrt(Ai(i,i)*Ai(j,j)); % covariance matrix
     end
end

rn = triu(r,1); % extract upper triangular part of the matrix
[i,j] = find(abs(rn)>0.9 ); 
% parameters with a value bigger than 0.85 are correlated
                                
disp('correlated parameters');
for k = 1:length(i)
    disp([INDMAP(i(k)),INDMAP(j(k)),rn(i(k),j(k))]);
end

% SVD-QR
DIFF_INC = 1e-4;
[U,Si,V] = svd(S, 0);                    % SVD decomposition
svals=diag(Si);                          % Store singular values

NormSV = svals./svals(1);                % Normalize vector with singular values and prints them
numopt = max(find(NormSV > DIFF_INC));   % Returns largest index of elements whose normalized singular value is greater than 10*DIFF_INC
                                         % Returns the number of parameters that can be estimated, note given that DIFF_INC = sqrt(ODE_TOL), 
                                         % then sensitivities are accuratly computed (using finite differences) to order DIFF_INC, 
                                         % in fact they are O(DIFF_INC) [big O], i.e. sensitivites accurate to some constant
                                         % multiplied by DIFF_INC, we set the bound at 10*DIFF_INC

[q,r,imap] = qr(V(:,1:numopt)',0);       % Perform the QR factorization to get the permutation matrix, Find economoy-sized QR factorization on the first numopt columns

disp('subset:');
INDMAP(imap(1:numopt))



