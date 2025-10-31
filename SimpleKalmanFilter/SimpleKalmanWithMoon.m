function estimate = SimpleKalmanWithMoon(r)
    %
    %
    persistent A H Q R 
    persistent x P
    persistent firstRun
    persistent G;
    persistent M;
    
    
    if isempty(firstRun)
      dt = 0.5;
      M = 5.972e24;
      G = 6.67430e-11;
      A = [1, dt; -(G*M*dt/r^3), 1]; % State transition matrix
      H = [1, 0]; % Measurement matrix
      
      Q = diag([0.005, 0.005]);        % Process noise covariance
      R = 100;                % Measurement noise variance
    
      x = [0; 0];         % Initial state estimate
      P =  [1 0; 0 1];    % Initial error covariance
      
      firstRun = true;      % First run flag
    end
    
    % Kalman algorithm:
    % Prediction Step
    xp = A*x;           % Prediction of estimate
    Pp = A*P*A' + Q;    % Prediction of error cov
    
    % Update Step
    K = Pp * H' / (H * Pp * H' + R);    % Kalman gain
    x = xp + K * (r - H * xp);          % Updated state estimate
    P = Pp - K * H * Pp;                % Updated error covariance
    
    estimate = x;            % Return the state estimate
end