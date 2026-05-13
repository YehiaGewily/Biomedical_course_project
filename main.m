%% =========================================================================
%  ECG Signal Processing Project — Biomedical Engineering
%  Intelligent Diagnostic Support & Follow-Up System
%  Alexandria University — Computer and Systems Engineering
%  =========================================================================
%  Dataset: ECG-ID Database (PhysioNet), 20s recording, Fs = 500 Hz
%  Channel 1 = RAW,  Channel 2 = Filtered (reference)
%  =========================================================================
clc; clear; close all;

%% ======================== OUTPUT FOLDER =================================
out_dir = 'figures';

if ~exist(out_dir, 'dir'), mkdir(out_dir); end
fig_num = 0;  % auto-incrementing figure counter

%% ======================== LOAD DATA =====================================
folder= 'dataset';
filename = fullfile(folder , 'Record2.mat');          
data     = load(filename);

% The .mat file may store the signal under different variable names.
% so this block auto-detects the first 2-column numeric matrix it finds.
fields = fieldnames(data);
signal = [];
for k = 1:numel(fields)
    v = data.(fields{k});
    if isnumeric(v) && size(v,2) >= 2
        signal = v;
        fprintf('Loaded variable: %s  (%d samples x %d channels)\n', ...
                fields{k}, size(v,1), size(v,2));
        break;
    end
end
if isempty(signal)
    error('Could not find a 2-column numeric variable in %s', filename);
end

ecg_raw      = signal(:,1);      % Channel 1 — RAW
ecg_filtered = signal(:,2);      % Channel 2 — Filtered (for comparison)

Fs  = 500;                       % Sampling frequency (Hz)
N   = length(ecg_raw);           % Number of samples
t   = (0:N-1) / Fs;              % Time vector (seconds)
ecg = ecg_raw;                   % Working copy

fprintf('Duration : %.2f s  |  Samples : %d  |  Fs : %d Hz\n', N/Fs, N, Fs);

%% ====================== PART 1 =========================================
%  Removing Low-Frequency Muscle Movement Artefacts (High-Pass @ 0.5 Hz)
%  ========================================================================
fprintf('\n--- Part 1: Removing low-frequency muscle signals ---\n');

E = fft(ecg);                    % FFT of raw ECG
f = (0:N-1) * (Fs/N);            % Frequency axis

% --- Build symmetric high-pass mask (keeps impulse response real) --------
f_cutoff_hp = 0.5;               % Cut-off frequency (Hz)
mask_hp = ones(N,1);
mask_hp(f < f_cutoff_hp)                = 0;   % Zero positive low freqs
mask_hp(f > (Fs - f_cutoff_hp))         = 0;   % Zero negative low freqs (mirror)

E_filtered = E .* mask_hp;
ecg1 = real(ifft(E_filtered));   % real() removes residual imaginary noise

% --- Verify filter has a real impulse response ---------------------------
h_hp = ifft(mask_hp);

fig_num = fig_num + 1;
figure('Name','Part 1 — Impulse Response Check','NumberTitle','off');
subplot(2,1,1);
plot(real(h_hp));
title('Real Part of High-Pass Filter Impulse Response');
xlabel('Samples'); ylabel('Amplitude');
subplot(2,1,2);
plot(imag(h_hp));
title('Imaginary Part of High-Pass Filter Impulse Response');
xlabel('Samples'); ylabel('Amplitude');
sgtitle('Part 1: Impulse Response — Imaginary Part \approx 0 Confirms Real Filter');
save_ecg_figure(fig_num, out_dir, 'P1_Impulse_Response');
fprintf('Max |imag| of impulse response: %.12f  (approx 0 => real)\n', max(abs(imag(h_hp))));

% --- High-Pass filtering plots -------------------------------------------
fig_num = fig_num + 1;
figure('Name','Part 1 — High-Pass Filtering','NumberTitle','off');
subplot(3,1,1);
plot(t, ecg); title('Original Raw ECG'); xlabel('Time (s)'); ylabel('Amplitude (V)');
subplot(3,1,2);
plot(t, ecg1); title('ECG after HP filter (ecg1) — muscle artefact removed');
xlabel('Time (s)'); ylabel('Amplitude (V)');
subplot(3,1,3);
plot(t, ecg - ecg1); title('Removed Component (ecg - ecg1)');
xlabel('Time (s)'); ylabel('Amplitude (V)');
sgtitle('Part 1: Removing Low-Frequency Muscle Signals');
save_ecg_figure(fig_num, out_dir, 'P1_HighPass_Filtering');

% --- Discussion Q: What if we zero only positive frequencies? ------------
mask_asym = ones(N,1);
mask_asym(f < f_cutoff_hp) = 0;           % Only positive side
E_asym = E .* mask_asym;
ecg1_asym = ifft(E_asym);                 % Will be COMPLEX

fprintf('Max imaginary part (asymmetric filter) : %.6f\n', max(abs(imag(ecg1_asym))));
fprintf('  -> Zeroing only positive freqs breaks conjugate symmetry,\n');
fprintf('     producing complex output (non-real impulse response).\n');

% --- Discussion Plot: FFT effect of removing negative mirror or not -------
% Correct symmetric filtering removes low-frequency components from both
% positive and negative frequency sides.
% Wrong asymmetric filtering removes only the positive low-frequency side.

f_shift = (-floor(N/2):ceil(N/2)-1) * (Fs/N);

E_shift_original = fftshift(E);
E_shift_sym      = fftshift(E_filtered);
E_shift_asym     = fftshift(E_asym);

mask_shift_sym   = fftshift(mask_hp);
mask_shift_asym  = fftshift(mask_asym);

fig_num = fig_num + 1;
figure('Name','Part 1 — Negative Mirror Frequency Effect','NumberTitle','off');

subplot(4,1,1);
plot(f_shift, abs(E_shift_original));
title('Original ECG FFT Spectrum');
xlabel('Frequency (Hz)');
ylabel('|E(f)|');
xlim([-5 5]);
grid on;

subplot(4,1,2);
plot(f_shift, mask_shift_sym, 'LineWidth', 1.2);
title('Correct Symmetric HP Mask: Removes Both Positive and Negative Low Frequencies');
xlabel('Frequency (Hz)');
ylabel('Mask');
xlim([-5 5]);
ylim([-0.1 1.1]);
grid on;

subplot(4,1,3);
plot(f_shift, mask_shift_asym, 'LineWidth', 1.2);
title('Wrong Asymmetric HP Mask: Removes Positive Low Frequencies Only');
xlabel('Frequency (Hz)');
ylabel('Mask');
xlim([-5 5]);
ylim([-0.1 1.1]);
grid on;

subplot(4,1,4);
plot(f_shift, abs(E_shift_sym), 'LineWidth', 1.1);
hold on;
plot(f_shift, abs(E_shift_asym), '--', 'LineWidth', 1.1);
title('Filtered FFT Comparison: Symmetric vs Asymmetric');
xlabel('Frequency (Hz)');
ylabel('|Filtered FFT|');
legend('Symmetric filtering', 'Asymmetric filtering');
xlim([-5 5]);
grid on;

sgtitle('Part 1: Effect of Removing the Negative Frequency Mirror');
save_ecg_figure(fig_num, out_dir, 'P1_Negative_Mirror_Effect');

fprintf('Max imaginary part (symmetric filter)  : %.12f\n', max(abs(imag(ecg1))));
fprintf('Max imaginary part (asymmetric filter) : %.12f\n', max(abs(imag(ecg1_asym))));

% --- Discussion Q: Cutoff at 2 Hz instead of 0.5 Hz ---------------------
mask_hp2 = ones(N,1);
mask_hp2(f < 2)          = 0;
mask_hp2(f > (Fs - 2))   = 0;
ecg1_2Hz = real(ifft(E .* mask_hp2));

fig_num = fig_num + 1;
figure('Name','Part 1 — Cutoff Comparison','NumberTitle','off');
subplot(2,1,1);
plot(t, ecg1); title('HP cutoff = 0.5 Hz'); xlabel('Time (s)'); ylabel('V');
subplot(2,1,2);
plot(t, ecg1_2Hz); title('HP cutoff = 2 Hz — P-wave / baseline distortion');
xlabel('Time (s)'); ylabel('V');
sgtitle('Part 1: Effect of Higher Cutoff on ECG Morphology');
save_ecg_figure(fig_num, out_dir, 'P1_Cutoff_Comparison');

%% ====================== PART 2 =========================================
%  Removing 50 Hz Power-Line Interference (Notch Filter)
%  ========================================================================
fprintf('\n--- Part 2: Removing 50 Hz interference ---\n');

% --- Design IIR Notch Filter ---------------------------------------------
f_notch = 50;                    % Notch frequency (Hz)
BW      = f_notch / 35;          % Bandwidth (Q ~ 35)
Wo      = f_notch / (Fs/2);      % Normalised frequency (correct)

[b_notch, a_notch] = iirnotch(Wo, BW/(Fs/2));

ecg2 = filtfilt(b_notch, a_notch, ecg1);  % Zero-phase filtering

% --- Frequency-domain verification ---------------------------------------
E1 = fft(ecg1);
E2 = fft(ecg2);
f_plot = f(1:floor(N/2)+1);

fig_num = fig_num + 1;
figure('Name','Part 2 — Notch Filter','NumberTitle','off');
subplot(3,1,1);
plot(t, ecg1); hold on; plot(t, ecg2);
title('Before & After 50 Hz Notch'); xlabel('Time (s)'); ylabel('V');
legend('ecg1','ecg2');
subplot(3,1,2);
plot(f_plot, abs(E1(1:length(f_plot))));
title('Spectrum BEFORE notch'); xlabel('Freq (Hz)'); ylabel('|X(f)|');
xlim([0 100]);
subplot(3,1,3);
plot(f_plot, abs(E2(1:length(f_plot))));
title('Spectrum AFTER notch — 50 Hz removed'); xlabel('Freq (Hz)'); ylabel('|X(f)|');
xlim([0 100]);
sgtitle('Part 2: 50 Hz Notch Filter');
save_ecg_figure(fig_num, out_dir, 'P2_Notch_Filter');

% --- Discussion Q: Wrong normalisation iirnotch(50/Fs, BW) --------------
fprintf('Correct: iirnotch(50/(Fs/2), BW)  =>  Wo = %.4f\n', Wo);
fprintf('Wrong  : iirnotch(50/Fs,    BW)   =>  Wo = %.4f  (notch at %.1f Hz instead!)\n', ...
        50/Fs, (50/Fs)*(Fs/2));

% --- Discussion Plot: Correct vs Wrong Notch Normalisation ---------------
% Correct normalisation uses Fs/2 because MATLAB digital filter frequencies
% are normalised to the Nyquist frequency, not the sampling frequency.
% Wrong normalisation shifts the notch from 50 Hz to 25 Hz.

Wo_correct = 50 / (Fs/2);     % Correct: notch at 50 Hz
Wo_wrong   = 50 / Fs;         % Wrong: MATLAB interprets this as 25 Hz

BW_norm = BW / (Fs/2);

[b_notch_correct, a_notch_correct] = iirnotch(Wo_correct, BW_norm);
[b_notch_wrong,   a_notch_wrong]   = iirnotch(Wo_wrong,   BW_norm);

% Frequency response of both filters
[H_correct, w_resp] = freqz(b_notch_correct, a_notch_correct, 4096, Fs);
[H_wrong,   ~]      = freqz(b_notch_wrong,   a_notch_wrong,   4096, Fs);

fig_num = fig_num + 1;
figure('Name','Part 2 — Correct vs Wrong Notch Normalisation','NumberTitle','off');

subplot(2,1,1);
plot(w_resp, abs(H_correct), 'LineWidth', 1.2);
hold on;
plot(w_resp, abs(H_wrong), '--', 'LineWidth', 1.2);
xline(50, ':', '50 Hz target');
xline(25, ':', '25 Hz wrong notch');
title('Magnitude Response: Correct vs Wrong Notch Filter');
xlabel('Frequency (Hz)');
ylabel('|H(f)|');
legend('Correct: Wo = 50/(Fs/2)', 'Wrong: Wo = 50/Fs');
xlim([0 100]);
ylim([0 1.1]);
grid on;

subplot(2,1,2);
plot(w_resp, 20*log10(abs(H_correct) + eps), 'LineWidth', 1.2);
hold on;
plot(w_resp, 20*log10(abs(H_wrong) + eps), '--', 'LineWidth', 1.2);
xline(50, ':', '50 Hz target');
xline(25, ':', '25 Hz wrong notch');
title('Magnitude Response in dB');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
legend('Correct notch at 50 Hz', 'Wrong notch at 25 Hz');
xlim([0 100]);
ylim([-80 5]);
grid on;

sgtitle('Part 2: Effect of Wrong Frequency Normalisation in iirnotch');
save_ecg_figure(fig_num, out_dir, 'P2_Wrong_Normalisation_Response');

% ---Apply wrong notch to ECG and compare spectra ---------------
ecg2_wrong = filtfilt(b_notch_wrong, a_notch_wrong, ecg1);
E2_wrong = fft(ecg2_wrong);

fig_num = fig_num + 1;
figure('Name','Part 2 — ECG Spectrum Correct vs Wrong Notch','NumberTitle','off');

subplot(3,1,1);
plot(f_plot, abs(E1(1:length(f_plot))));
title('Before Notch');
xlabel('Frequency (Hz)');
ylabel('|X(f)|');
xlim([0 100]);
grid on;

subplot(3,1,2);
plot(f_plot, abs(E2(1:length(f_plot))));
title('After Correct Notch: 50 Hz Removed');
xlabel('Frequency (Hz)');
ylabel('|X(f)|');
xlim([0 100]);
grid on;

subplot(3,1,3);
plot(f_plot, abs(E2_wrong(1:length(f_plot))));
title('After Wrong Notch: 25 Hz Removed Instead of 50 Hz');
xlabel('Frequency (Hz)');
ylabel('|X(f)|');
xlim([0 100]);
grid on;

sgtitle('Part 2: ECG Spectrum Effect of Wrong Notch Normalisation');
save_ecg_figure(fig_num, out_dir, 'P2_Wrong_Normalisation_ECG_Spectrum');



% --- Discussion Q: Interference at 49 Hz instead of 50 Hz ---------------
t_demo = (0:N-1)'/Fs;
ecg_49Hz = ecg1 + 0.05*sin(2*pi*49*t_demo);  % Simulate 49 Hz noise
ecg_49_filtered = filtfilt(b_notch, a_notch, ecg_49Hz);

fig_num = fig_num + 1;
figure('Name','Part 2 — 49 Hz Mismatch','NumberTitle','off');
subplot(2,1,1);
plot(t, ecg_49Hz); title('ECG with 49 Hz interference');
xlabel('Time (s)'); ylabel('V');
subplot(2,1,2);
plot(t, ecg_49_filtered);
title('After 50 Hz Notch — 49 Hz residual remains');
xlabel('Time (s)'); ylabel('V');
sgtitle('Part 2: Notch Mismatch Demonstration');
save_ecg_figure(fig_num, out_dir, 'P2_49Hz_Mismatch');

%% ====================== PART 3 =========================================
%  Increasing Signal-to-Noise Ratio (Low-Pass Filter)
%  ========================================================================
fprintf('\n--- Part 3: Increasing SNR ---\n');

% --- Try multiple cutoff frequencies -------------------------------------
cutoffs = [15, 25, 40, 70, 100];

fig_num = fig_num + 1;
figure('Name','Part 3 — LP Cutoff Comparison','NumberTitle','off');
for i = 1:length(cutoffs)
    fc = cutoffs(i);
    [b_lp, a_lp] = butter(4, fc/(Fs/2), 'low');
    ecg_lp = filtfilt(b_lp, a_lp, ecg2);

    subplot(length(cutoffs), 1, i);
    plot(t, ecg_lp);
    title(sprintf('LP cutoff = %d Hz', fc));
    xlabel('Time (s)'); ylabel('V');
end
sgtitle('Part 3: Effect of Different Low-Pass Cutoff Frequencies');
save_ecg_figure(fig_num, out_dir, 'P3_LP_Cutoff_Comparison');

% --- Choose best compromise (40 Hz preserves QRS, reduces noise) ---------
fc_best = 40;
[b_lp, a_lp] = butter(4, fc_best/(Fs/2), 'low');
ecg3 = filtfilt(b_lp, a_lp, ecg2);

% --- Compute SNR ---------------------------------------------------------
% NOTE: Since the true clean ECG is unknown, the removed high-frequency
% component (ecg2 - ecg3) is treated as an estimated noise component.
noise_est = ecg2 - ecg3;
SNR_before = 10*log10( sum(ecg2.^2) / sum(noise_est.^2) );
fprintf('Estimated SNR (ecg2 vs removed HF noise): %.2f dB\n', SNR_before);
fprintf('  (True clean signal unknown — SNR is an approximation.)\n');

% --- Demonstrate a bad cutoff (too low — kills QRS) ----------------------
[b_bad, a_bad] = butter(4, 5/(Fs/2), 'low');
ecg_bad = filtfilt(b_bad, a_bad, ecg2);

fig_num = fig_num + 1;
figure('Name','Part 3 — Good vs Bad Cutoff','NumberTitle','off');
subplot(3,1,1);
plot(t, ecg2); title('ecg2 (after notch)'); xlabel('Time (s)'); ylabel('V');
subplot(3,1,2);
plot(t, ecg3); title(sprintf('ecg3 — LP @ %d Hz (good)', fc_best));
xlabel('Time (s)'); ylabel('V');
subplot(3,1,3);
plot(t, ecg_bad); title('LP @ 5 Hz — QRS peaks destroyed');
xlabel('Time (s)'); ylabel('V');
sgtitle('Part 3: Good vs Bad Low-Pass Cutoff');
save_ecg_figure(fig_num, out_dir, 'P3_Good_vs_Bad_Cutoff');

% --- Zoom on one period & label ECG intervals ----------------------------
[~, locs_temp] = findpeaks(ecg3, 'MinPeakHeight', 0.5*max(ecg3), ...
                           'MinPeakDistance', round(0.5*Fs));

if numel(locs_temp) >= 2
    centre = locs_temp(2);
elseif numel(locs_temp) == 1
    centre = locs_temp(1);
else
    centre = [];
    warning('No clear R peak found for single-beat plot.');
end

if ~isempty(centre)
    win = round(0.4*Fs);
    idx  = max(1,centre-win):min(N,centre+win);

    fig_num = fig_num + 1;
    figure('Name','Part 3 — Single Beat','NumberTitle','off');
    plot(t(idx), ecg3(idx), 'b', 'LineWidth', 1.2); hold on;
    title('One Period of Filtered ECG (ecg3) — Identify Intervals');
    xlabel('Time (s)'); ylabel('Amplitude (V)');
    text(t(centre), ecg3(centre)*1.05, 'R', 'FontWeight','bold','Color','r');
    legend('ecg3');
    save_ecg_figure(fig_num, out_dir, 'P3_Single_Beat_Intervals');
end

%% ====================== PART 4 =========================================
%  Heart Rate Using Autocorrelation
%  ========================================================================
fprintf('\n--- Part 4: Heart rate via autocorrelation ---\n');

% --- Autocorrelation (normalised) ----------------------------------------
[acf3, lags3] = xcorr(ecg3, 'coeff');
tau3 = lags3 / Fs;

% Heart rate range: 40–200 BPM  =>  period 0.3–1.5 s
min_lag = round(0.3 * Fs);
max_lag = round(1.5 * Fs);

zero_idx = find(lags3 == 0);
search_start = zero_idx + min_lag;
search_end   = zero_idx + max_lag;
acf_search   = acf3(search_start:search_end);
tau_search   = tau3(search_start:search_end);

[pk_val, pk_idx] = findpeaks(acf_search, 'SortStr','descend', 'NPeaks', 1);
if ~isempty(pk_idx)
    RR_interval = tau_search(pk_idx);
    HR_filtered = 60 / RR_interval;
    fprintf('Heart Rate (ecg3, filtered) : %.1f BPM  (R-R = %.3f s)\n', ...
            HR_filtered, RR_interval);
else
    HR_filtered = NaN;
    fprintf('Could not detect heart rate from ecg3.\n');
end

% --- Same on raw signal --------------------------------------------------
[acf_raw, lags_raw] = xcorr(ecg, 'coeff');
tau_raw = lags_raw / Fs;
acf_raw_search = acf_raw(search_start:search_end);
tau_raw_search = tau_raw(search_start:search_end);

[pk_val_r, pk_idx_r] = findpeaks(acf_raw_search, 'SortStr','descend', 'NPeaks', 1);
if ~isempty(pk_idx_r)
    RR_raw = tau_raw_search(pk_idx_r);
    HR_raw = 60 / RR_raw;
    fprintf('Heart Rate (raw ECG)        : %.1f BPM  (R-R = %.3f s)\n', HR_raw, RR_raw);
end

% --- Plots ---------------------------------------------------------------
fig_num = fig_num + 1;
figure('Name','Part 4 — Autocorrelation','NumberTitle','off');
subplot(2,1,1);
plot(tau3, acf3); xlim([-2 2]);
title('Autocorrelation of ecg3 (filtered)'); xlabel('\tau (s)'); ylabel('R(\tau)');
hold on;
if ~isempty(pk_idx)
    plot(RR_interval, pk_val, 'rv','MarkerSize',10,'MarkerFaceColor','r');
    legend('ACF', sprintf('1st peak @ %.3f s => %.0f BPM', RR_interval, HR_filtered));
end

subplot(2,1,2);
plot(tau_raw, acf_raw); xlim([-2 2]);
title('Autocorrelation of raw ECG'); xlabel('\tau (s)'); ylabel('R(\tau)');
sgtitle('Part 4: Heart Rate via Autocorrelation');
save_ecg_figure(fig_num, out_dir, 'P4_Autocorrelation');

% --- Discussion Q: unnormalised xcorr ------------------------------------
[acf_un, lags_un] = xcorr(ecg3);
fprintf('\nUnnormalised ACF peak value: %.2f  (vs normalised max = 1.0)\n', max(acf_un));
fprintf('  -> Without normalisation the scale is arbitrary; MinPeakHeight\n');
fprintf('     thresholds become unreliable, causing false / missed peaks.\n');
% --- Discussion Plot 1: Normalised vs Unnormalised ACF -------------------
% Normalised ACF has a fixed scale, with maximum around 1.
% Unnormalised ACF depends on signal amplitude and length.

tau_un = lags_un / Fs;

fig_num = fig_num + 1;
figure('Name','Part 4 — Normalised vs Unnormalised ACF','NumberTitle','off');

subplot(2,1,1);
plot(tau3, acf3, 'LineWidth', 1.1);
title('Normalised Autocorrelation using xcorr(ecg3, ''coeff'')');
xlabel('\tau (s)');
ylabel('Normalised R(\tau)');
xlim([-2 2]);
grid on;

subplot(2,1,2);
plot(tau_un, acf_un, 'LineWidth', 1.1);
title('Unnormalised Autocorrelation using xcorr(ecg3)');
xlabel('\tau (s)');
ylabel('Unnormalised R(\tau)');
xlim([-2 2]);
grid on;

sgtitle('Part 4 Discussion: Effect of Autocorrelation Normalisation');
save_ecg_figure(fig_num, out_dir, 'P4_Normalised_vs_Unnormalised_ACF');

% --- Discussion Q: no search range limit ---------------------------------
[acf_full_search, ~] = findpeaks(acf3(zero_idx:end), 'SortStr','descend','NPeaks',1);
fprintf('Without limiting the search range, findpeaks may return the\n');
fprintf('  global max at lag=0 or a peak outside physiological HR range.\n');
% --- Discussion Plot 2: Effect of Physiological Search Range -------------
% The largest autocorrelation value is at lag = 0 because the signal is
% identical to itself there. For heart-rate estimation, lag = 0 must be
% ignored, and the search must be limited to a physiological range.

fig_num = fig_num + 1;
figure('Name','Part 4 — Autocorrelation Search Range','NumberTitle','off');

plot(tau3, acf3, 'LineWidth', 1.1);
hold on;

% Highlight physiological search range: 0.3 to 1.5 seconds
xline(0.3, 'g--', '0.3 s = 200 BPM', 'LineWidth', 1.1);
xline(1.5, 'g--', '1.5 s = 40 BPM', 'LineWidth', 1.1);

% Mark zero lag
xline(0, 'k--', 'Lag = 0', 'LineWidth', 1.1);

% Mark detected HR peak
if ~isempty(pk_idx)
    plot(RR_interval, pk_val, 'rv', ...
        'MarkerSize', 10, 'MarkerFaceColor', 'r');
end

title('Why the Autocorrelation Search Range Must Be Limited');
xlabel('\tau (s)');
ylabel('Normalised R(\tau)');
xlim([0 2]);
grid on;

if ~isempty(pk_idx)
    legend('ACF', 'Min allowed lag', 'Max allowed lag', 'Zero lag', ...
           sprintf('Detected R-R = %.3f s, HR = %.1f BPM', RR_interval, HR_filtered), ...
           'Location', 'best');
else
    legend('ACF', 'Min allowed lag', 'Max allowed lag', 'Zero lag', ...
           'Location', 'best');
end

sgtitle('Part 4 Discussion: Physiological Search Range for Heart Rate');
save_ecg_figure(fig_num, out_dir, 'P4_Search_Range_Discussion');

%% ====================== PART 5 =========================================
%  QRS Detection — Pan-Tompkins Algorithm
%  ========================================================================
fprintf('\n--- Part 5: QRS Detection (Pan-Tompkins) ---\n');

% --- Step 1: Band-pass filter (5–15 Hz) ----------------------------------
[b_bp, a_bp] = butter(2, [5 15]/(Fs/2), 'bandpass');
ecg_bp = filtfilt(b_bp, a_bp, ecg3);

% --- Step 2: Differentiation ---------------------------------------------
ecg_diff = diff(ecg_bp);
ecg_diff = [ecg_diff; ecg_diff(end)];

% --- Step 3: Squaring ----------------------------------------------------
ecg_sq = ecg_diff .^ 2;

% --- Step 4: Moving-average integration ----------------------------------
win_size = round(0.150 * Fs);
ma_filter = ones(1, win_size) / win_size;
ecg_ma = conv(ecg_sq, ma_filter, 'same');

% --- Step 5: Adaptive thresholding & peak detection ----------------------
threshold = 0.4 * max(ecg_ma);
[pks, qrs_locs] = findpeaks(ecg_ma, 'MinPeakHeight', threshold, ...
                             'MinPeakDistance', round(0.3*Fs));

% --- Step 6: Refine QRS envelope peaks to actual R-peak locations --------
r_locs = zeros(size(qrs_locs));
search_win = round(0.08 * Fs);

for i = 1:length(qrs_locs)
    idx1 = max(1, qrs_locs(i) - search_win);
    idx2 = min(N, qrs_locs(i) + search_win);
    [~, local_idx] = max(ecg3(idx1:idx2));
    r_locs(i) = idx1 + local_idx - 1;
end

fprintf('Detected %d QRS complexes in %.1f s\n', length(r_locs), N/Fs);
if numel(r_locs) >= 2
    HR_qrs = 60 / mean(diff(r_locs)/Fs);
    fprintf('Average HR from refined R peaks: %.1f BPM\n', HR_qrs);
else
    fprintf('Not enough R peaks detected to calculate HR.\n');
end

% --- Plot Pan-Tompkins stages -------------------------------------------
fig_num = fig_num + 1;
figure('Name','Part 5 — Pan-Tompkins Stages','NumberTitle','off');
subplot(5,1,1); plot(t, ecg3); title('ecg3 (input)');
xlabel('Time (s)'); ylabel('V');
subplot(5,1,2); plot(t, ecg_bp); title('Band-pass (5–15 Hz)');
xlabel('Time (s)'); ylabel('V');
subplot(5,1,3); plot(t, ecg_diff); title('Differentiated');
xlabel('Time (s)'); ylabel('V');
subplot(5,1,4); plot(t, ecg_sq); title('Squared');
xlabel('Time (s)'); ylabel('V');
subplot(5,1,5); plot(t, ecg_ma); hold on;
plot(t(qrs_locs), ecg_ma(qrs_locs), 'rv', 'MarkerSize', 8);
yline(threshold, 'r--');
title('Moving Average + Detected Peaks'); xlabel('Time (s)');
legend('MA output','QRS','Threshold');
sgtitle('Part 5: Pan-Tompkins Algorithm Stages');
save_ecg_figure(fig_num, out_dir, 'P5_PanTompkins_Stages');

% --- Mark refined R-peaks on filtered ECG and raw ECG --------------------
fig_num = fig_num + 1;
figure('Name','Part 5 — QRS on Signals','NumberTitle','off');
subplot(2,1,1);
plot(t, ecg3, 'b'); hold on;
plot(t(r_locs), ecg3(r_locs), 'rv', 'MarkerSize', 10, 'MarkerFaceColor','r');
title('Refined R-Peak Detections on Filtered ECG (ecg3)');
xlabel('Time (s)'); ylabel('V'); legend('ecg3','R-peaks');

subplot(2,1,2);
plot(t, ecg, 'b'); hold on;
plot(t(r_locs), ecg(r_locs), 'rv', 'MarkerSize', 10, 'MarkerFaceColor','r');
title('Refined R-Peak Detections on Raw ECG');
xlabel('Time (s)'); ylabel('V'); legend('Raw ECG','R-peaks');
sgtitle('Part 5: QRS Detection Results — Filtered vs Raw');
save_ecg_figure(fig_num, out_dir, 'P5_RPeaks_on_Signals');

% --- Discussion Q: Window size effect ------------------------------------
win_sizes = [round(0.050*Fs), round(0.150*Fs), round(0.400*Fs)];
win_labels = {'50 ms (too small)', '150 ms (optimal)', '400 ms (too large)'};

fig_num = fig_num + 1;
figure('Name','Part 5 — Window Size Effect','NumberTitle','off');
for i = 1:3
    ma_f = ones(1, win_sizes(i)) / win_sizes(i);
    ecg_ma_i = conv(ecg_sq, ma_f, 'same');
    th_i = 0.4 * max(ecg_ma_i);
    [~, locs_i] = findpeaks(ecg_ma_i, 'MinPeakHeight', th_i, ...
                             'MinPeakDistance', round(0.3*Fs));
    subplot(3,1,i);
    plot(t, ecg_ma_i); hold on;
    plot(t(locs_i), ecg_ma_i(locs_i), 'rv', 'MarkerSize', 8);
    yline(th_i, 'r--');
    title(sprintf('%s — %d detections', win_labels{i}, length(locs_i)));
    xlabel('Time (s)');
end
sgtitle('Part 5: Effect of Moving Average Window Size');
save_ecg_figure(fig_num, out_dir, 'P5_Window_Size_Effect');

% --- Run Pan-Tompkins on raw ECG for comparison --------------------------
ecg_bp_raw  = filtfilt(b_bp, a_bp, ecg);
ecg_diff_r  = diff(ecg_bp_raw); ecg_diff_r = [ecg_diff_r; ecg_diff_r(end)];
ecg_sq_r    = ecg_diff_r .^ 2;
ecg_ma_r    = conv(ecg_sq_r, ma_filter, 'same');
th_raw      = 0.4 * max(ecg_ma_r);
[~, qrs_raw] = findpeaks(ecg_ma_r, 'MinPeakHeight', th_raw, ...
                          'MinPeakDistance', round(0.3*Fs));
fprintf('QRS on raw ECG: %d detections  |  On filtered: %d detections\n', ...
        length(qrs_raw), length(r_locs));

%% ====================== COMPARISON WITH FILTERED CHANNEL ================
fig_num = fig_num + 1;
figure('Name','Raw vs Reference Filtered','NumberTitle','off');
subplot(2,1,1);
plot(t, ecg3); title('Our Processed Signal (ecg3)');
xlabel('Time (s)'); ylabel('V');
subplot(2,1,2);
plot(t, ecg_filtered); title('Dataset Filtered Channel (reference)');
xlabel('Time (s)'); ylabel('V');
sgtitle('Comparison: Our Processing vs Dataset Reference');
save_ecg_figure(fig_num, out_dir, 'P0_Comparison_vs_Reference');

%% ======================== SUMMARY =======================================
fprintf('\n=== Processing Complete ===\n');
fprintf('All %d figures saved to ./%s/ as PNG (300 dpi).\n', fig_num, out_dir);
fprintf('\nFigure order for report:\n');
fprintf('  Fig_01  —  Part 1: Impulse Response Check\n');
fprintf('  Fig_02  —  Part 1: High-Pass Filtering (raw vs ecg1)\n');
fprintf('  Fig_03  —  Part 1: Cutoff Comparison (0.5 Hz vs 2 Hz)\n');
fprintf('  Fig_04  —  Part 2: Notch Filter + Spectrum\n');
fprintf('  Fig_05  —  Part 2: 49 Hz Mismatch Demo\n');
fprintf('  Fig_06  —  Part 3: LP Cutoff Comparison (15-100 Hz)\n');
fprintf('  Fig_07  —  Part 3: Good vs Bad Cutoff\n');
fprintf('  Fig_08  —  Part 3: Single Beat with Intervals\n');
fprintf('  Fig_09  —  Part 4: Autocorrelation (filtered + raw)\n');
fprintf('  Fig_10  —  Part 5: Pan-Tompkins Stages\n');
fprintf('  Fig_11  —  Part 5: R-Peaks on Filtered & Raw ECG\n');
fprintf('  Fig_12  —  Part 5: Window Size Effect\n');
fprintf('  Fig_13  —  Comparison: Our Processing vs Reference\n');