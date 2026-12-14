eegEC = load('EEG_EC_Group5.mat');
eegEO = load('EEG_EO_Group5.mat');

fs = 250; % Hertz
delta_t = 30; % Seconds
time_axis = 1:delta_t*fs;
channelsEC = [44, 48, 25, 5]; % In order: [TP7, TP8, Oz, Fz]
channelsEO = [44, 48, 25, 5]; % In order: [TP7, TP8, Oz, Fz]

%% Part (a) (i)
% Signal and spectra plots
function[]=plotSignalAndSpectra(eeg, channels, fs, time_axis)
t = (time_axis - 1) / fs;
figure

% Time series plots
subplot(3, 4, 1)
plot(t, eeg.ALLEEG.data(channels(1),time_axis));
title("Channel TP7 (Left temporal lobe)")
xlabel("Time (s)")

subplot(3, 4, 2)
plot(t, eeg.ALLEEG.data(channels(2),time_axis));
title("Channel TP8 (Right temporal lobe)")
xlabel("Time (s)")

subplot(3, 4, 3)
plot(t, eeg.ALLEEG.data(channels(3),time_axis));
title("Channel Oz (Occipital lobe)")
xlabel("Time (s)")

subplot(3, 4, 4)
plot(t, eeg.ALLEEG.data(channels(4),time_axis));
title("Channel Fz (Frontal lobe)")
xlabel("Time (s)")

% Periodogram plots
subplot(3, 4, 5)
[pxx, f] = periodogram(eeg.ALLEEG.data(channels(1),time_axis), [], [], fs);
plot(f, pxx);
title("Periodogram of channel TP7 (Left temporal lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

subplot(3, 4, 6)
[pxx, f] = periodogram(eeg.ALLEEG.data(channels(2),time_axis), [], [], fs);
plot(f, pxx);
title("Periodogram of channel TP8 (Right temporal lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

subplot(3, 4, 7)
[pxx, f] = periodogram(eeg.ALLEEG.data(channels(3),time_axis), [], [], fs);
plot(f, pxx);
title("Periodogram of channel Oz (Occipital lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

subplot(3, 4, 8)
[pxx, f] = periodogram(eeg.ALLEEG.data(channels(4),time_axis), [], [], fs);
plot(f, pxx);
title("Periodogram of channel Fz (Frontal lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

% Welch's method plots
subplot(3, 4, 9)
[pxx, f] = pwelch(eeg.ALLEEG.data(channels(1),time_axis), [], [], [], fs);
plot(f, pxx);
title("Welch's PSD estimate of channel TP7 (Left temporal lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

subplot(3, 4, 10)
[pxx, f] = pwelch(eeg.ALLEEG.data(channels(2),time_axis), [], [], [], fs);
plot(f, pxx);
title("Welch's PSD estimate of channel TP8 (Right temporal lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

subplot(3, 4, 11)
[pxx, f] = pwelch(eeg.ALLEEG.data(channels(3),time_axis), [], [], [], fs);
plot(f, pxx);
title("Welch's PSD estimate of channel Oz (Occipital lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

subplot(3, 4, 12)
[pxx, f] = pwelch(eeg.ALLEEG.data(channels(4),time_axis), [], [], [], fs);
plot(f, pxx);
title("Welch's PSD estimate of channel Fz (Frontal lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log
end

plotSignalAndSpectra(eegEC, channelsEC, fs, time_axis);
plotSignalAndSpectra(eegEO, channelsEO, fs, time_axis);

%% Part (a) (ii)
% PSD approximation with different time windows
channel = 5; % Fz
times = [10, 20, 30, 40, 50, 120];

function[]=plotPSDForInterval(eeg, timeSeconds, channel, channelName, subplotRow, totalRows, fs)
time_axis = 1:timeSeconds*fs;
subplot(totalRows, 1, subplotRow);
[pxx, f] = pwelch(eeg.ALLEEG.data(channel, time_axis), [], [], [], fs);
plot(f, pxx)
title("Welch's PSD estimate of channel " + channelName + " with \Deltat=" + timeSeconds + " s")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log
end

figure
totalRows = numel(times);
for k = 1:totalRows
    plotPSDForInterval(eegEO, times(k), channel, "Fz (Frontal lobe)", k, totalRows, fs)
end



%% Part (b)
delta_pass = [0.5, 4];
theta_pass = [4, 8];
alpha_pass = [8, 15];
beta_pass = [15, 32];
gamma_pass = [32, 45];

function[]=plotFilterAndBand(eeg, timeSeconds, channel, channelName, componentName, fs, cutoffs, subplotRow, totalRows, name)
delta_f = max(0.25*cutoffs(1), 2.0); % As recommended by Widmann et al. (2015)
if cutoffs(1) - delta_f/2 <= 0
    fc = (cutoffs(2) + delta_f/2) / (fs/2); % Per Widmann et al. (2015), use a lowpass filter for delta component
else
    fc = [cutoffs(1) - delta_f/2, cutoffs(1) + delta_f/2]; % Adjust cutoffs for MATLAB's default filter behaviour
end

M = ceil(3.3 * fs / delta_f); % Round M to nearest whole value
M = M + mod(M, 2); % Ensure M is even
b = fir1(M, fc / (fs/2));
y = filtfilt(b, 1, double(eeg.ALLEEG.data(channel, :)));

% Plot magnitude response
subplot(totalRows, 3, (subplotRow-1)*3 + 1)
[H, f] = freqz(b, 1, [], fs);
mag = 20*log10(abs(H));
plot(f, mag)
title("Magnitude response of filter for " + componentName + " component, applied on channel " + channelName)
xlabel('Frequency (Hz)')
ylabel('Gain (dB)')
% Plot phase response
subplot(totalRows, 3, (subplotRow-1)*3 + 2)
phase = rad2deg(unwrap(angle(H)));
plot(f, phase)
title("Phase response of filter for " + componentName + " component, applied on channel " + channelName)
xlabel('Frequency (Hz)')
ylabel('Phase (deg)')
% Plot `timeSeconds`-long preview of the filtered signal
subplot(totalRows, 3, (subplotRow-1)*3 + 3)
nSamples = timeSeconds * fs;
t = (0:nSamples - 1) / fs;
plot(t, y(1:nSamples), 'DisplayName', name)
title("Resulting signal for " + componentName + " component from channel " + channelName)
xlabel('Time (s)')
ylabel('Amplitude')
legend
hold on
end
% Eyes open
figure
plotFilterAndBand(eegEO, 30, 5, "Fz (Frontal lobe)", "\delta", fs, delta_pass, 1, 5, "EO")
plotFilterAndBand(eegEO, 30, 5, "Fz (Frontal lobe)", "\theta", fs, theta_pass, 2, 5, "EO")
plotFilterAndBand(eegEO, 30, 5, "Fz (Frontal lobe)", "\alpha", fs, alpha_pass, 3, 5, "EO")
plotFilterAndBand(eegEO, 30, 5, "Fz (Frontal lobe)", "\beta", fs, beta_pass, 4, 5, "EO")
plotFilterAndBand(eegEO, 30, 5, "Fz (Frontal lobe)", "\gamma", fs, gamma_pass, 5, 5, "EO")
% Eyes closed
plotFilterAndBand(eegEC, 30, 5, "Fz (Frontal lobe)", "\delta", fs, delta_pass, 1, 5, "EC")
plotFilterAndBand(eegEC, 30, 5, "Fz (Frontal lobe)", "\theta", fs, theta_pass, 2, 5, "EC")
plotFilterAndBand(eegEC, 30, 5, "Fz (Frontal lobe)", "\alpha", fs, alpha_pass, 3, 5, "EC")
plotFilterAndBand(eegEC, 30, 5, "Fz (Frontal lobe)", "\beta", fs, beta_pass, 4, 5, "EC")
plotFilterAndBand(eegEC, 30, 5, "Fz (Frontal lobe)", "\gamma", fs, gamma_pass, 5, 5, "EC")