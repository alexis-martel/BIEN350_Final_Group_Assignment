CBF_ABP = load('CBF_BP_sample.mat');
Mean_CBF_ABP = load('MEAN_CBF_ABP_sample.mat');
abp = CBF_ABP.bp;
cbf = CBF_ABP.cbf;

fs = 200;

%Part a: Time Series
abp = resample(abp, 200, 500);
t_abp = (0:numel(abp)-1)' / fs;
t_cbf = (0:numel(cbf)-1)' / fs;
figure;
plot(t_abp, zscore(abp)); hold on;
plot(t_cbf, zscore(cbf)); hold off;
xlim([0 5]);
xlabel('Time (s)');
ylabel('Normalized Amplitude (z-score)')
title('Normalized ABP and CBFV Time Series Data')
legend('ABP (mm Hg)', 'CBFV (cm/s)');
grid on;


% Part a: Spectra
figure;
subplot(2,1,1);
[pxx_abp, f_abp] = pwelch(abp, [], [], [], fs);
plot(f_abp, 10*log10(pxx_abp));
xlim([0 10]);
xlabel('Frequency (Hz)');
ylabel('Power/Frequency (dB/Hz)');
title("ABP PSD with Welch's Method");
grid on;

subplot(2,1,2);
[pxx_Cbf, f_Cbf] = pwelch(cbf, [], [], [], fs);
plot(f_Cbf, 10*log10(pxx_Cbf));
xlim([0 10]);
xlabel('Frequency (Hz)');
ylabel('Power/Frequency (dB/Hz)');
title("CBFV PSD with Welch's Method");
grid on;

%Part b: Filter 
[A,B,C,D] = butter(5,[0.5 10]/(fs/2)); %Want to preserve waveform shape and amplitude for cross-correlation to work
sos = ss2sos(A,B,C,D); %convert state space representation to second-order sections for better stability
abpFiltered = filtfilt(sos, 1, abp);
cbfFiltered = filtfilt(sos, 1, cbf);
% Plot filtered ABP and CBFV signals
figure;
plot(t_abp, abpFiltered); hold on;
plot(t_cbf, cbfFiltered); hold off;
xlim([100 120]);
xlabel('Time (s)');
ylabel('Filtered Amplitude');
legend('Filtered ABP', 'Filtered CBFV');
title('Filtered ABP and CBFV Signals')
grid on;
% Compute cross correlation between filtered ABP and CBFV signals
[c, lag] = xcorr(abpFiltered, cbfFiltered, 'normalized');
figure;
plot(lag/fs, c);
xlabel('Lag (s)');
ylabel('Normalized Cross-Correlation');
title('Cross-Correlation of Filtered ABP and CBFV');
grid on;
[peakCorrelation, peakIndex] = max(c);
peakLag = lag(peakIndex) / fs; % peakLag = 0.0650 seconds

%plot spectra of filtered ABP and CBFV signals
figure;
subplot(2,1,1);
[pxx_abpFiltered, f_abpFiltered] = pwelch(abpFiltered, [], [], [], fs);
plot(f_abpFiltered, 10*log10(pxx_abpFiltered));
xlim([0.5 10]);
xlabel('Frequency (Hz)');
ylabel('Power/Frequency (dB/Hz)');
title("Filtered ABP PSD with Welch's Method");
grid on;
subplot(2,1,2);
[pxx_cbfFiltered, f_cbfFiltered] = pwelch(cbfFiltered, [], [], [], fs);
plot(f_cbfFiltered, 10*log10(pxx_cbfFiltered));
xlim([0.5 10]);
xlabel('Frequency (Hz)');
ylabel('Power/Frequency (dB/Hz)');
title("Filtered CBFV PSD with Welch's Method");
grid on;