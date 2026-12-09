eegEC = load('EEG_EC_Group5.mat');
eegEO = load('EEG_EO_Group5.mat');

fs = 250; % Hertz
delta_t = 30; % Seconds
time_axis = 1:delta_t*fs;

%% Part (a)
channelsEC = [11, 22, 16, 2]; % In order: [temporal left, temporal left, occipital, frontal]
channelsEO = [11, 22, 16, 2]; % In order: [temporal left, temporal left, occipital, frontal]

% Signal and spectra plots
function[]=plotSignalAndSpectra(eeg, channels, fs, time_axis)
t = (time_axis - 1) / fs;
figure

% Time series plots
subplot(3, 4, 1)
plot(t, eeg.ALLEEG.data(channels(1),time_axis));
title("Channel 11 (Left temporal lobe)")
xlabel("Time (s)")

subplot(3, 4, 2)
plot(t, eeg.ALLEEG.data(channels(2),time_axis));
title("Channel 22 (Right temporal lobe)")
xlabel("Time (s)")

subplot(3, 4, 3)
plot(t, eeg.ALLEEG.data(channels(3),time_axis));
title("Channel 16 (Occipital lobe)")
xlabel("Time (s)")

subplot(3, 4, 4)
plot(t, eeg.ALLEEG.data(channels(4),time_axis));
title("Channel 2 (Frontal lobe)")
xlabel("Time (s)")

% Periodogram plots
subplot(3, 4, 5)
[pxx, f] = periodogram(eeg.ALLEEG.data(channels(1),time_axis), [], [], fs);
plot(f, pxx);
title("Periodogram of channel 11 (Left temporal lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

subplot(3, 4, 6)
[pxx, f] = periodogram(eeg.ALLEEG.data(channels(2),time_axis), [], [], fs);
plot(f, pxx);
title("Periodogram of channel 22 (Right temporal lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

subplot(3, 4, 7)
[pxx, f] = periodogram(eeg.ALLEEG.data(channels(3),time_axis), [], [], fs);
plot(f, pxx);
title("Periodogram of channel 16 (Occipital lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

subplot(3, 4, 8)
[pxx, f] = periodogram(eeg.ALLEEG.data(channels(4),time_axis), [], [], fs);
plot(f, pxx);
title("Periodogram of channel 2 (Frontal lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

% Welch's method plots
subplot(3, 4, 9)
[pxx, f] = pwelch(eeg.ALLEEG.data(channels(1),time_axis), [], [], [], fs);
plot(f, pxx);
title("Welch's PSD estimate of channel 11 (Left temporal lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

subplot(3, 4, 10)
[pxx, f] = pwelch(eeg.ALLEEG.data(channels(2),time_axis), [], [], [], fs);
plot(f, pxx);
title("Welch's PSD estimate of channel 22 (Right temporal lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

subplot(3, 4, 11)
[pxx, f] = pwelch(eeg.ALLEEG.data(channels(3),time_axis), [], [], [], fs);
plot(f, pxx);
title("Welch's PSD estimate of channel 16 (Occipital lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log

subplot(3, 4, 12)
[pxx, f] = pwelch(eeg.ALLEEG.data(channels(4),time_axis), [], [], [], fs);
plot(f, pxx);
title("Welch's PSD estimate of channel 2 (Frontal lobe)")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log
end

plotSignalAndSpectra(eegEC, channelsEC, fs, time_axis);
plotSignalAndSpectra(eegEO, channelsEO, fs, time_axis);

% PSD approximation with different time windows

%% Part (b)
delta_pass = [0.5, 4];
theta_pass = [4, 8];
alpha_pass = [8, 15];
beta_pass = [15, 32];
gamma_pass = [32, 45];