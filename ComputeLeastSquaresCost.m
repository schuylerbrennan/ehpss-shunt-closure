function [rout,J] = ComputeLeastSquaresCost(optpars,data)

  % Get objective function
  id = data.id;
  
  [pass] = SolveModel(optpars,data,id);
  
  if pass == 0
     [pres_sim, flow_sim, flowm_sim] = ExtractModelOpt(data,id);
  
     % we are given entire time series for flow
     % and only max and min points for pressure
     % maxFlow = max(flow, [], 2) or 2 here depending on the size of the data
     % maxPressure, minPressure
     
     flow_dat  = data.flowd(:,2:end);
     flowm_dat = data.flowdm(:,2:end);
     pres_dat  = data.pressured';
     tdat      = data.tdat;
     tsim      = data.tplts;
     rout      = LeSqCo(flow_dat, flowm_dat, flow_sim, flowm_sim, pres_dat, pres_sim, tdat, tsim);
     rout      = rout';
        
     J = rout'*rout;
     %disp([J])
  else
     disp('model not working')
     J = 10^10;
    % disp('Model simulation failed - returning penalty cost')
    % 
    % % CRITICAL FIX: Always return valid rout with proper dimensions
    % % Estimate expected size from data
    % n_time_pts = size(data.flowd, 1);
    % 
    % % Size from LeSqCo: 11 summary stats + 4*n_time_pts time series
    % expected_size = 11 + 4 * n_time_pts;
    % 
    % % Return large residuals (not cost directly)
    % rout = 100 * ones(expected_size, 1);  % Large but finite residuals
    % J = rout' * rout;  % This will be ~1e6
    % 
    % fprintf('Penalty: J = %.3e, |rout| = %d\n', J, length(rout));



  end  
  
end

