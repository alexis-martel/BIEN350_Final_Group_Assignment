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
