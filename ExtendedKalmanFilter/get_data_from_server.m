% Function to fetch data from the server
function [r, true_dist, ang_vel, signal, timestamp] = get_data_from_server()
    try
        data = webread('http://127.0.0.1:8080/data');
        r = data.distance;
        true_dist = data.true_distance;
        ang_vel = data.angular_velocity;
        signal = data.signal_strength;
        timestamp = data.timestamp;
    catch e
        r = NaN; true_dist = NaN; ang_vel = NaN; signal = NaN; timestamp = NaN;
        disp(['Error fetching data: ', e.message]);
    end
end
