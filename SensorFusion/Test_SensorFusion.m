clear; 
close all;

% Distance plot setup
figure();
hold on;
h_true = plot(nan, nan, 'g-', 'DisplayName', 'True Distance', 'LineWidth', 1.5); hold on;
h_meas = plot(nan, nan, 'b.', 'DisplayName', 'Measured Distance', 'MarkerSize', 10);
h_est = plot(nan, nan, 'r-', 'DisplayName', 'Estimated Distance', 'LineWidth', 1.5);
xlabel('Time (s)'); 
ylabel('Distance (m)');
title('EKF - Real-Time Distance Estimation'); 
legend; 
grid on;
hold off;

% Velocity plot setup
figure();
hold on;
dtheta_est = plot(nan, nan, 'c-', 'DisplayName', 'Estimated Angular Velocity', 'LineWidth', 1.5);
dtheta_true = plot(nan, nan, 'm--', 'DisplayName', 'True Angular Velocity', 'LineWidth', 1.5);
xlabel('Time (s)'); 
ylabel('Velocity (rad/s)');
title('EKF - Angular Velocity Estimation'); 
legend; 
grid on;
hold off;

figure();
hold on;
v_radial = plot(nan, nan, 'k-', 'DisplayName', 'Estimated Radial Velocity', 'LineWidth', 1.5);
xlabel('Time (s)'); 
ylabel('Velocity (m/s)');
title('EKF - Velocity Estimation'); 
legend; 
grid on;

buffer_size = 2000;
time_buffer = nan(1, buffer_size);
true_buffer = nan(1, buffer_size);
meas_buffer = nan(1, buffer_size);
est_buffer = nan(1, buffer_size);
vr_buffer = nan(1, buffer_size);
dtheta_est_buffer = nan(1, buffer_size);
dtheta_true_buffer = nan(1, buffer_size);

idx = 1;

while true
    % Get sensor measurements
    [r_meas, true_dist, ang_vel, signal_meas, timestamp] = get_data_from_server();
    
    if isnan(r_meas)
        disp('Server connection lost - stopping acquisition');
        break;
    end
    
    % EKF estimation
    x = SensorFusionEKF(r_meas, ang_vel, signal_meas);
    
    % Extract estimated states
    est_r = x(1);
    est_dr = x(2);
    est_dtheta = x(3);

    % Buffer update
    current_idx = mod(idx-1, buffer_size)+1;
    time_buffer(current_idx) = timestamp;
    true_buffer(current_idx) = true_dist;
    meas_buffer(current_idx) = r_meas;
    est_buffer(current_idx) = est_r;
    vr_buffer(current_idx) = est_dr;
    dtheta_est_buffer(current_idx) = est_dtheta;
    dtheta_true_buffer(current_idx) = ang_vel;
    

    [sorted_times, sort_order] = sort(time_buffer);

    % Plot updated data
    set(h_true, 'XData', sorted_times, 'YData', true_buffer(sort_order));
    set(h_meas, 'XData', sorted_times, 'YData', meas_buffer(sort_order));
    set(h_est, 'XData', sorted_times, 'YData', est_buffer(sort_order));

    set(v_radial, 'XData', sorted_times, 'YData', vr_buffer(sort_order));
    set(dtheta_est, 'XData', sorted_times, 'YData', dtheta_est_buffer(sort_order));
    set(dtheta_true, 'XData', sorted_times, 'YData', dtheta_true_buffer(sort_order));

    drawnow limitrate;
    idx = idx + 1;
    pause(0.01);
end
