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
plot(f, 10*log10(pxx_abp));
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