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
legend('ABP', 'CBFV');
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
plot(f_Cbf, 10*log10(pxx_Cbf), 'Color','#D95319');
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
plot(t_abp, zscore(abpFiltered)); hold on;
plot(t_cbf, zscore(cbfFiltered)); hold off;
xlim([100 120]);
xlabel('Time (s)');
ylabel('Normalized Amplitude (z-score)');
legend('Filtered ABP', 'Filtered CBFV');
title('Filtered ABP and CBFV Signals')
grid on;
% Compute cross correlation between filtered ABP and CBFV signals
maxlag = 2*fs; %restrict the plot to +-2 second since 1 heart beat is ~1 s
[c, lag] = xcorr(abpFiltered, cbfFiltered, maxlag, 'normalized');
[peakC, idx] = max(c);
peakLag = lag(idx)/fs;
%display(peakLag); peakLag = 0.0650 s
figure;
plot(lag/fs, c);
xlabel('Lag (s)');
ylabel('Normalized Cross-Correlation');
title('Cross-Correlation of Filtered ABP and CBFV');
grid on;

% Part b: Plot spectra of filtered ABP and CBFV signals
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
plot(f_cbfFiltered, 10*log10(pxx_cbfFiltered),'Color','#D95319');
xlim([0.5 10]);
xlabel('Frequency (Hz)');
ylabel('Power/Frequency (dB/Hz)');
title("Filtered CBFV PSD with Welch's Method");
grid on;

% Part c: Extract 6 minutes
mean_abp = Mean_CBF_ABP.mean_abp;
mean_cbf = Mean_CBF_ABP.mean_cbf;
segmentLength = 6*60*1; % 6 *60s * 1 Hz (360 samples, 6 min at 1Hz)
startIndex = 2*segmentLength + 1;
endIndex = 3*segmentLength;
meanAbpSegment = mean_abp(startIndex:endIndex);
meanCbfSegment = mean_cbf(startIndex:endIndex);
tMean = (startIndex-1: endIndex-1); % start at t = 720s, end at t = 1079s --> 360 points (6 min)
figure;
plot(tMean, meanAbpSegment); hold on;
plot(tMean, meanCbfSegment); hold off;
xlim([startIndex-1 endIndex-1]);
xlabel('Time (s)'); ylabel('Variability Amplitude')
legend('Mean ABP', 'Mean CBFV', 'Location', 'southwest');
title('Six-Minute Segment of Variability ABP and CBFV Signals');
grid on;

%Part c: 6 min segment spectra
figure;
[pxxMeanAbp, fMean] = pwelch(meanAbpSegment, [], [], [], 1);
plot(fMean, 10*log10(pxxMeanAbp));
hold on;
[pxxMeanCbf, fMeanCbf] = pwelch(meanCbfSegment, [], [], [], 1);
plot(fMeanCbf, 10*log10(pxxMeanCbf));
title('Spectra of Six-Minute ABP and CBFV Signals'); grid on;
xlim([0 0.5]); %Since the fs = 1Hz then we can only see spectrum up to 0.5 Hz
xlabel('Frequency (Hz)'); ylabel('Power/Frequency (dB/Hz)');
legend('Mean ABP', 'Mean CBFV', 'Location', 'best');
hold off;
% Part c: Coherence for 6 minute segment
[coherence, coherenceFrequency] = mscohere(meanAbpSegment, meanCbfSegment, [], [], [], 1);
figure;
plot(coherenceFrequency, coherence);
xlim([0 0.5]); ylim([0 1]);
xlabel('Frequency (Hz)'); ylabel('Magnitude-Squared Coherence');
title('Coherence Between Spectra of Six-minute ABP and CBFV Signals');
grid on;

% Part d: Estimate frequency response for three segments
[transferFunction, responseFrequency] = tfestimate(meanAbpSegment, meanCbfSegment, [], [], [], 1);
secondStartIndex = 4*segmentLength + 1;
secondEndIndex = 5*segmentLength;
secondAbpSegment = mean_abp(secondStartIndex:secondEndIndex);
secondCbfSegment = mean_cbf(secondStartIndex:secondEndIndex);
tMean2 = (secondStartIndex-1: secondEndIndex-1);
[secondTransferFunction, secondResponseFrequency] = tfestimate(secondAbpSegment, secondCbfSegment, [], [], [], 1);
thirdStartIndex = 5*segmentLength + 1;
thirdEndIndex = 6*segmentLength;
thirdAbpSegment = mean_abp(thirdStartIndex:thirdEndIndex);
thirdCbfSegment = mean_cbf(thirdStartIndex:thirdEndIndex);
tMean3 = (thirdStartIndex-1: thirdEndIndex-1);
[thirdTransferFunction, thirdResponseFrequency] = tfestimate(thirdAbpSegment, thirdCbfSegment, [], [], [], 1);

% Part d: Plot frequency responses for three segments
figure;
subplot(2,1,1);
plot(responseFrequency, 20*log10(abs(transferFunction)), 'DisplayName','1st Segment');
hold on;
plot(secondResponseFrequency, 20*log10(abs(secondTransferFunction)),'DisplayName','2nd Segment');
hold on;
plot(thirdResponseFrequency, 20*log10(abs(thirdTransferFunction)),'DisplayName','3rd Segment');
xlim([0 0.5]); grid on;
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
title('Estimated ABP-to-CBFV Magnitude Response for 3 Time Segments');
legend('Location', 'southwest');
hold off;
subplot(2,1,2);
plot(responseFrequency, unwrap(angle(transferFunction)) * 180/pi, 'DisplayName','1st Segment');
hold on;
plot(secondResponseFrequency, unwrap(angle(secondTransferFunction)) * 180/pi, 'DisplayName','2nd Segment');
hold on;
plot(thirdResponseFrequency, unwrap(angle(thirdTransferFunction)) * 180/pi, 'DisplayName','3rd Segment');
xlim([0 0.5]); grid on;
xlabel('Frequency (Hz)'); ylabel('Phase (degrees)');
title('Estimated ABP-to-CBFV Phase Response for 3 Time Segments');
legend('Location', 'southwest');
hold off;

% Part e: Calculate ifft of segments
% Part e: First segment
N  = min(numel(abp), numel(cbf));
transferFunction_full = [transferFunction; conj(transferFunction(end-1:-1:2))]; % tfestimate returns onesided signal so I need to form a 2 sided spectrum
impulseResponse1 = ifft(transferFunction_full, 'symmetric');
h = circshift(impulseResponse1, N/2); % lag 0 now at index N/2+1
mean_cbf_output1 = conv(meanAbpSegment, h, 'same');
figure;
subplot(3,1,1);
plot(tMean,mean_cbf_output1, 'DisplayName', 'Predicted CBFV'); hold on;
plot(tMean, meanCbfSegment, 'DisplayName', 'Actual CBFV'); hold off;
xlim([startIndex-1 endIndex-1]);
xlabel('Time (s)'); ylabel('Variability Amplitude')
legend('Location', 'southwest');
title('Predicted vs. Actual CBFV for First Six Minute Segment');
grid on;

% Part e: Second segment
secondTransferFunction_full = [secondTransferFunction; conj(secondTransferFunction(end-1:-1:2))]; % tfestimate returns onesided signal so I need to form a 2 sided spectrum
impulseResponse2 = ifft(secondTransferFunction_full, 'symmetric');
h2 = circshift(impulseResponse2, N/2); % lag 0 now at index N/2+1
mean_cbf_output2 = conv(secondAbpSegment, h2, 'same');
subplot(3,1,2);
plot(tMean2, mean_cbf_output2, 'DisplayName', 'Predicted CBFV'); hold on;
plot(tMean2, secondCbfSegment, 'DisplayName', 'Actual CBFV'); hold off;
xlabel('Time (s)'); ylabel('Variability Amplitude');
legend('Location', 'southwest');
xlim([secondStartIndex-1 secondEndIndex-1]);
title('Predicted vs. Actual CBFV for Second Six-Minute Segment');
grid on;

%Part e: Third segment
thirdTransferFunction_full = [thirdTransferFunction; conj(thirdTransferFunction(end-1:-1:2))]; % tfestimate returns onesided signal so I need to form a 2 sided spectrum
impulseResponse3 = ifft(thirdTransferFunction_full, 'symmetric');
h3 = circshift(impulseResponse3, N/2); % lag 0 now at index N/2+1
mean_cbf_output3 = conv(thirdAbpSegment, h3, 'same');
subplot(3,1,3);
plot(tMean3, mean_cbf_output3, 'DisplayName', 'Predicted CBFV'); hold on;
plot(tMean3, thirdCbfSegment, 'DisplayName', 'Actual CBFV'); hold off;
xlabel('Time (s)'); ylabel('Variability Amplitude');
legend('Location', 'southwest');
xlim([thirdStartIndex-1 thirdEndIndex-1]);
title('Predicted vs. Actual CBFV for Third Six-Minute Segment');
grid on;