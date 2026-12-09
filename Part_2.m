CBF_ABP = load('CBF_BP_sample.mat');
Mean_CBF_ABP = load('MEAN_CBF_ABP_sample.mat');

%Part a
abp_data = CBF_ABP.bp;
cbf_data = CBF_ABP.cbf;
abp_data = resample(abp_data, 200, 500);
figure;
plot(zscore(abp_data));
hold on;
xlim([0 1000]);
plot(zscore(cbf_data));
legend('ABP (mm Hg)', 'CBFV (cm/s)');
hold off;


