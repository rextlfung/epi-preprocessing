function [best_delay, report] = calibrate_delay(cfg, delay_range, wrap_thresh)
%CALIBRATE_DELAY  Automated cfg.delay tuning from odd/even ghost-correction diagnostics.
%
%   [best_delay, report] = calibrate_delay(cfg, delay_range, wrap_thresh)
%
%   Automates the manual "adjust cfg.delay until the odd/even phase-vs-x plot
%   stops wrapping" procedure. hmriutils.epi.getoephase fits a constant +
%   linear model to the raw (unwrapped-along-x) odd/even phase difference and
%   explicitly assumes no phase wrap (see NB comment in that file); once the
%   k-space delay is far enough off that the true phase ramp exceeds +/-pi
%   within the object support, that fit becomes unreliable. This function:
%     1. Sweeps delay_range and, for each value, counts adjacent-pixel phase
%        jumps > wrap_thresh in the object support (a direct wrap detector,
%        mirroring visual inspection of phase(x)).
%     2. Among delays with zero detected wraps, picks the one whose fitted
%        linear term a(2) is closest to zero -- a properly time-aligned
%        trajectory should leave only a constant (coil/RF) phase offset, no
%        residual spatial ramp.
%
%   Only needs the noise and calibration scans (no GRE/smaps), so it's cheap
%   to sweep. Raw (uncompressed) coil data is used -- coil compression
%   preserves the odd/even phase content, so it isn't needed for this
%   diagnostic.
%
%   Inputs
%   ------
%   cfg          Per-sequence config struct (from set_seq_paths)
%   delay_range  Candidate delays to sweep, in samples (default: -6:0.05:6)
%   wrap_thresh  abs(diff(phase)) threshold in rad flagging a wrap (default: pi)
%
%   Outputs
%   -------
%   best_delay   Recommended value for cfg.delay
%   report       Table with columns delay, a1, a2, wrap_count

run(cfg.fn.params);  % Loads Nfid-independent params (Nx, ETL, fov, ...)

for p = cfg.addpaths
    addpath(p{1});
end

% Resolve kxoe filename now that Nx is available from params.m (mirrors preprocess.m)
cfg.fn.kxoe = fullfile(cfg.seqdir, sprintf('kxoe%d.mat', Nx));

if nargin < 2 || isempty(delay_range)
    delay_range = -6:0.05:6;
end
if nargin < 3 || isempty(wrap_thresh)
    wrap_thresh = pi;
end

%% Noise scan (for whitening only)
ksp_noise = single(orc_read(cfg.fn.noise));
[Nfid, Ncoils, ~] = size(ksp_noise);
ksp_noise = permute(ksp_noise, [1 3 2]);
ksp_noise = reshape(ksp_noise, [], 1, 1, Ncoils);

%% Calibration data, whitened (no coil compression needed for this diagnostic)
ksp_cal_raw = single(orc_read(cfg.fn.cal));
assert(size(ksp_cal_raw, 1) == Nfid, ...
    'calibrate_delay: Calibration Nfid (%d) != noise Nfid (%d) — wrong noise file?', ...
    size(ksp_cal_raw, 1), Nfid);

ksp_cal = bart('whiten -n', ...
    reshape(permute(ksp_cal_raw, [1 3 2]), Nfid, [], 1, Ncoils), ksp_noise);
clear ksp_cal_raw;
ksp_cal = squeeze(ksp_cal);
ksp_cal = permute(ksp_cal, [1 3 2]);  % → [Nfid, Ncoils, N_cal]

ksp_cal  = reshape(permute(ksp_cal, [1 3 2]), Nfid, ETL, [], Ncoils);  % → [Nfid, ETL, N_cal/ETL, Ncoils]
ETL_even = ETL - mod(ETL, 2);
ksp_cal  = ksp_cal(:, 1:ETL_even, :, :);

%% Base trajectory (cycles/cm)
load(cfg.fn.kxoe, 'kxo', 'kxe');
kxo0 = kxo / 100;
kxe0 = kxe / 100;

%% Sweep
Ndelay     = numel(delay_range);
a1         = zeros(Ndelay, 1);
a2         = zeros(Ndelay, 1);
wrap_count = zeros(Ndelay, 1);

fprintf('calibrate_delay [%s]: sweeping %d delay value(s)...\n', cfg.seqname, Ndelay);
for i = 1:Ndelay
    t_iter = tic;
    d = delay_range(i);
    kxo = interp1(1:Nfid, kxo0, (1:Nfid) - 0.5 - d, 'linear', 'extrap');
    kxe = interp1(1:Nfid, kxe0, (1:Nfid) - 0.5 - d, 'linear', 'extrap');

    oephase_data = hmriutils.epi.rampsampepi2cart(ksp_cal, kxo, kxe, Nx, fov(1)*100, 'nufft');
    oephase_data = ifftshift(ifft(fftshift(oephase_data), Nx, 1));

    [a, th] = hmriutils.epi.getoephase(squeeze(mean(oephase_data, 3)), false);
    a1(i) = a(1);
    a2(i) = a(2);

    % Wrap detection: central x rows (object support, excluding edge
    % background as getoephase itself does), later/more-stable echo-pair
    % columns (matches the subset getoephase's own fit uses).
    rows = round(Nx/4) + 1 : round(3*Nx/4);
    cols = floor(size(th, 2)/2) + 1 : size(th, 2);
    d_th = diff(th(rows, cols), 1, 1);
    wrap_count(i) = sum(abs(d_th(:)) > wrap_thresh);

    fprintf('  [%d/%d] delay=%.3f  a2=%.4f  wraps=%d  (%.2f s)\n', ...
        i, Ndelay, d, a2(i), wrap_count(i), toc(t_iter));
end

report = table(delay_range(:), a1, a2, wrap_count, ...
    'VariableNames', {'delay', 'a1', 'a2', 'wrap_count'});

safe = wrap_count == 0;
if ~any(safe)
    warning('calibrate_delay: no candidate delay in range had zero wraps; widen delay_range.');
    [~, idx] = min(wrap_count);
else
    idx_candidates = find(safe);
    [~, rel] = min(abs(a2(idx_candidates)));
    idx = idx_candidates(rel);
end
best_delay = delay_range(idx);

fprintf('calibrate_delay [%s]: best delay = %.3f samples  (a2 = %.4f rad/fov, wrap_count = %d)\n', ...
    cfg.seqname, best_delay, a2(idx), wrap_count(idx));
end
