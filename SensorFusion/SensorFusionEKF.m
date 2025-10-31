function x = SensorFusionEKF(r_meas, ang_vel, signal_meas)
    persistent z Q R G M DT SIGNAL_K
    persistent x_est P firstRun

    if isempty(firstRun)
        G = 6.67430e-11;          % Gravitational constant
        M = 5.972e24;             % Mass of Earth
        DT = 1.0;                 % Time step (1 second)
        SIGNAL_K = 5.0e18;        % Signal strength constant provided

        
    

        % Process and measurement noise covariances (tunable)
        Q = diag([1e3, 1e2, 1e-6]);         % Process noise covariance
        R = diag([1e6, 1e-8, 1e12]);        % Measurement noise covariance

        % Initial state [distance; radial velocity; angular velocity]
        x_est = [r_meas; 0; ang_vel];
        P = eye(3) * 1e6;

        firstRun = true;
    end

    % Measurement vector (distance, angular velocity, signal strength)
    z = [r_meas; ang_vel; signal_meas];

    % Current state estimates
    r = x_est(1); 
    dr = x_est(2); 
    dtheta = x_est(3);

    % Prediction Step
    ar = -G * M / r^2 + r * dtheta^2;
    atheta = -2 * dr * dtheta / r;

    x_pred = [
        r + dr * DT;
        dr + ar * DT;
        dtheta + atheta * DT
    ];

    % Jacobian of the system model (state transition)
    F = [
        1, DT, 0;
        (2*dtheta^2 + 2*G*M/r^3)*DT, 1, 2*r*dtheta*DT;
        (2*dr*dtheta/r^2)*DT, (-2*dtheta/r)*DT, 1 - (2*dr/r)*DT
    ];

    % Predicted covariance
    P_pred = F * P * F' + Q;

    % Measurement Model (Sensor Fusion: distance, angular velocity, signal strength)
    h = [
        x_pred(1);
        x_pred(3);
        SIGNAL_K / x_pred(1)^2
    ];

    % Measurement Jacobian
    H = [
        1, 0, 0;
        0, 0, 1;
        -2*SIGNAL_K/x_pred(1)^3, 0, 0
    ];

    % Measurement residual
    y = z - h;

    % Residual covariance
    S = H * P_pred * H' + R;

    % Kalman Gain
    K = P_pred * H' / S;

    % Update state and covariance
    x_est = x_pred + K * y;
    P = (eye(3) - K * H) * P_pred;

    x = x_est;
end
