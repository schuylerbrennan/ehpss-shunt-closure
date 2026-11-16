function smoothflowdata

    load Flow_AAo.mat;
    tdat = linspace(0,0.5,length(AoAscs));
    AoAscs(end) = AoAscs(1);
    time = linspace(0,0.5,8193);
    q_ao = interp1(tdat, AoAscs, time);

    % Define hyperparameters for the periodic kernel
    sigma_f = 1;     % Signal variance
    ell     = 0.5;   % Length scale
    p       = 0.5;   % Period of the main component (e.g., 1/frequency)
    
    L       = length(time); 
    % Construct the covariance matrix for the training data
    K_train = periodicKernel(time, time, sigma_f, ell, p);
    
    % Add noise variance (epsilon) for numerical stability and observation noise
    epsilon = 1e-6; % Small value for numerical stability
    sigma_n = 0.1; % Noise variance
    K_train_noisy = K_train + sigma_n^2 * eye(L+1) + epsilon * eye(L+1);
    
    size(K_train)
    % Predict new points (e.g., the same time points for smoothing)
    t_predict = t; 
    
    % Construct the cross-covariance matrix
    K_cross = periodicKernel(t_predict, t, sigma_f, ell, p);
    
    % Calculate the mean and covariance of the predictions
    mu_predict = K_cross * (K_train_noisy \ q_ao'); 
    cov_predict = periodicKernel(t_predict, t_predict, sigma_f, ell, p) - K_cross * (K_train_noisy \ K_cross');
    
    % Extract the diagonal for the variance
    var_predict = diag(cov_predict);
    
    % Plot the results
    figure;
    plot(t, q_ao, 'b.', 'DisplayName', 'Noisy Data');
    hold on;
    plot(t,y_true,'c','linewidth',2)
    plot(t_predict, mu_predict, 'r-', 'LineWidth', 2, 'DisplayName', 'Smoothed (GP Mean)');
    plot(t_predict, mu_predict + 2*sqrt(var_predict), 'r--', 'DisplayName', '95% Confidence Interval');
    plot(t_predict, mu_predict - 2*sqrt(var_predict), 'r--');
    legend('show');
    xlabel('Time');
    ylabel('Amplitude');
    title('Periodic Waveform Smoothing with Gaussian Process');
    grid on;

end 

function K = periodicKernel(x1, x2, sigma_f, ell, p)
    % x1, x2: input vectors
    % sigma_f: signal variance
    % ell: length scale
    % p: period
    
    % Ensure x1 and x2 are column vectors
    x1 = x1(:);
    x2 = x2(:);

    % Calculate the difference
    diff_x = bsxfun(@minus, x1, x2');
    
    % Apply the periodic transformation
    sin_term = sin(pi * diff_x / p);
    
    % Calculate the squared exponential part
    K = sigma_f^2 * exp(-2 * sin_term.^2 / ell^2);
end