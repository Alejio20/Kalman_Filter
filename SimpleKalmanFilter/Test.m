clear;
close all;

figure;
hold on;
h_true = plot(nan, nan, 'g-', 'DisplayName', 'True Distance', 'LineWidth', 1.5);
h_meas = plot(nan, nan, 'b.', 'DisplayName', 'Raw Measurements', 'MarkerSize', 10);
h_est = plot(nan, nan, 'r-', 'DisplayName', 'Distance Estimate', 'LineWidth', 1.5);

xlabel('Time (s)');
ylabel('Distance (m)');
title('Real-Time Se nsor Data Filtering');
legend('Location', 'northwest');
grid on;
hold off;


figure;
v_est = plot(nan, nan, 'k-', 'DisplayName', 'Velocity Estimate', 'LineWidth', 1.5);

xlabel('Time (s)');
ylabel('Velocity (m/s)');
title('Real-Time Sensor Data Filtering');
legend('Location', 'northwest');
grid on;


buffer_size = 100;
time_buffer = nan(1, buffer_size);
true_buffer = nan(1, buffer_size);
meas_buffer = nan(1, buffer_size);
est_buffer = nan(1, buffer_size);
v_buffer = nan(1, buffer_size);


idx = 1;
while true
    [r, true_dist, ang_vel, ~, timestamp] = get_data_from_server();
    if isnan(r)
        disp('Server connection lost - stopping acquisition');
        break;
    end
    
    kf_state = SimpleKalman(r);
    estimated_dist = kf_state(1, 1);
    estimated_vel = kf_state(2, 1);
    
    current_idx = mod(idx-1, buffer_size) + 1;
    time_buffer(current_idx) = timestamp;
    true_buffer(current_idx) = true_dist;
    meas_buffer(current_idx) = r;
    est_buffer(current_idx) = estimated_dist;
    v_buffer(current_idx) = estimated_vel;
    
    % Sort by time (handle potential wrap-around)
    [sorted_times, sort_order] = sort(time_buffer);
    
    % Update plots
    set(h_true, 'XData', sorted_times, 'YData', true_buffer(sort_order));
    set(h_meas, 'XData', sorted_times, 'YData', meas_buffer(sort_order));
    set(h_est, 'XData', sorted_times, 'YData', est_buffer(sort_order));
    set(v_est, 'XData', sorted_times, 'YData', v_buffer(sort_order));
    
    
    drawnow limitrate;
    idx = idx + 1;
    pause(0.01);
end