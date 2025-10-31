function x = ExtendedKalman(z, t)
%EXTENDEDKALMAN  Range‑only EKF with SG‑filtered derivative, adaptive timestep and Joseph update.
%   x = ExtendedKalman(z, t) propagates the Extended Kalman Filter using
%   the latest scalar range measurement z (metres) that arrived at absolute
%   time stamp t (seconds).  The sample interval DT is inferred from the
%   difference between successive time stamps, eliminating any hard‑coded
%   cadence.
%
%   State vector: x = [r; dr; dtheta]
%       r       : radial distance (m)
%       dr      : radial velocity (m/s)
%       dtheta  : angular velocity (rad/s)
%
%   Compared with the original implementation, the following upgrades were
%   applied:
%     • 3‑point Savitzky‑Golay (SG) smoothing of the range stream before
%       finite‑difference, greatly reducing derivative noise.
%     • Automatic timestep detection – the filter tracks variable‑rate data
%       without clock drift.
%     • Joseph‑form covariance update to guarantee that P remains
%       positive‑semi‑definite under finite precision.
%     • Numeric guard on |dtheta| to prevent runaway angular rates.
%
%   NOTE  Test_ekf.m (or your own caller) must now pass the measurement time
%   stamp as the second argument, e.g.  x = ExtendedKalman(r, timestamp).
%   A minimal two‑line patch is given at the end of this file.

%% --------------- Persistents --------------------------------------------
    persistent Q R_r R_dr G M
    persistent x_est P
    persistent firstRun
    persistent z_hist t_prev DT
    persistent z_smooth_prev

%% --------------- Initialisation -----------------------------------------
    if isempty(firstRun)
        % Physical constants (SI units)
        G  = 6.67430e-11;            % gravitational constant (m^3 kg^-1 s^-2)
        M  = 5.972e24;               % Earth mass (kg)
        DT = 0.5;                    % provisional until two timestamps seen

        % Noise covariances (== *placeholder* – tune from flight logs!)
        Q          = diag([1e3 1e-8 1e-9]);  % process
        R_r        = 1e12;                  % range measurement
        R_dr       = 1e12;                  % range‑rate measurement

        % First state guess from very first reading
        r0         = max(abs(z), 1e-3);
        dtheta0    = sqrt(G*M/r0^3);
        x_est      = [r0; 0; dtheta0];
        P          = eye(3) * R_r;

        % History buffers for SG derivative
        z_hist          = z;        % start with single sample
        z_smooth_prev   = z;        % trivial smooth value
        t_prev          = t;        % store timestamp

        firstRun = true;
    end

%% --------------- Time step ----------------------------------------------
    if nargin < 2 || isempty(t)
        warning("ExtendedKalman:TimestampMissing", ...
                "No time stamp supplied – falling back to last DT = %.3f s", DT);
    else
        DT = max(t - t_prev, eps);  % keep DT > 0, eps ~ 2e‑16
    end
    t_prev = t;                     % for next call

%% --------------- Numerical guards ---------------------------------------
    EPS_R        = 1e-3;            % 1 mm radius floor
    DTHETA_MAX   = 10;              % rad/s cap (≈ 95 deg/s)

%% --------------- Unpack current estimate --------------------------------
    r      = x_est(1);
    dr     = x_est(2);
    dtheta = x_est(3);

%% --------------- Prediction step ----------------------------------------
    r_safe = max(abs(r), EPS_R);

    ar     = -G * M / r_safe^2 + r_safe * dtheta^2;   % radial acceleration
    atheta = -2 * dr * dtheta / r_safe;               % angular acceleration

    x_pred = [
        r      + dr     * DT;
        dr     + ar     * DT;
        dtheta + atheta * DT
    ];

    % State‑transition Jacobian
    F = [
        1, DT, 0;
        ((2*G*M / r_safe^3) + dtheta^2) * DT, 1, 2 * r_safe * dtheta * DT;
        ((2 * dr * dtheta) / r_safe^2) * DT, -(2 * dtheta / r_safe) * DT, 1 - (2 * dr / r_safe) * DT
    ];

    if any(~isfinite(F), "all"),  F = eye(3);  end

    P_pred = F * P * F' + Q;

%% --------------- SG‑smoothed range‑rate ---------------------------------
    % Maintain a rolling 3‑sample window – newest sample at the end.
    if numel(z_hist) == 3
        z_hist = [z_hist(2:3) ; z];
    else
        z_hist(end+1,1) = z;
    end

    have_dr_meas = (numel(z_hist) == 3);
    if have_dr_meas
        % First‑order (linear) SG smoothing coefficients for window 3:
        % [1/3 1/3 1/3]
        z_smooth      = mean(z_hist);
        dr_meas       = (z_smooth - z_smooth_prev) / DT;
        z_smooth_prev = z_smooth;
    else
        dr_meas = NaN;  % unavailable yet
    end

%% --------------- Measurement vector -------------------------------------
    if have_dr_meas && isfinite(dr_meas)
        z_vec = [z; dr_meas];       % 2×1 measurement
        h     = [x_pred(1); x_pred(2)];
        H     = [1 0 0; 0 1 0];
        R     = diag([R_r, R_dr]);
    else
        z_vec = z;                  % scalar measurement
        h     = x_pred(1);
        H     = [1 0 0];
        R     = R_r;
    end

%% --------------- Measurement update (Joseph form) -----------------------
    y = z_vec - h;                  % innovation
    S = H * P_pred * H' + R;        % innovation covariance
    K = P_pred * H' / S;            % Kalman gain

    x_est = x_pred + K * y;         % a posteriori state
    I3    = eye(3);
    P     = (I3 - K*H) * P_pred * (I3 - K*H)' + K * R * K';

%% --------------- Extra numeric guards -----------------------------------
    % Keep radius strictly positive‑finite
    if abs(x_est(1)) < EPS_R,  x_est(1) = sign(x_est(1)) * EPS_R;  end

    % Prevent runaway angular velocity (helps stabilise SG window too)
    if abs(x_est(3)) > DTHETA_MAX
        x_est(3) = sign(x_est(3)) * DTHETA_MAX;
    end

%% --------------- Output --------------------------------------------------
    x = x_est;
end

%% ------------------------------------------------------------------------
%%  Patch for Test_ekf.m (lines ~45 & 94)
%% ------------------------------------------------------------------------
% 1. Before the while‑loop, add:
%     prev_t = NaN;
%
% 2. Inside the loop, *after* receiving the new time stamp and *before*
%    calling the EKF, replace the old call with:
%     if isnan(prev_t)
%         x = ExtendedKalman(r, timestamp);  % will auto‑use last DT
%     else
%         x = ExtendedKalman(r, timestamp);
%     end
%     prev_t = timestamp;
%
% That is literally the only change required – the new EKF handles Δt
% internally, and every other plot/update line remains untouched.
