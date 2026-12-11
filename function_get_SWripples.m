% This function loads neuralynx data (LFP and Event timestams) and detects
% ripples based on the parameters determined by the get_ripples_modified function

% If ripple detection for recordings is not good, most important is to
% check (and change) the parameters for the z-scoring of noise and for the
% negative peak detection. If the electrode is perfectly in S.pyr., the
% z-score there has to be close to 1. 

function function_get_SWripples(fullFileName, startPath)
%% 

% Change directory to the start path
cd(startPath);

% fullFilePath is the full path to your data file
[startPath, folderName, ~] = fileparts(fullFileName); 

% Read the LFP data
[Timestamp, ChannelNumber, SampleFrequency, NumberOfValidSamples, Samples, Header] = Nlx2MatCSC(fullFileName, [1 1 1 1 1], 1, 1, []);

% Read the LFP
L = readCSC(fullFileName);

LFP = downsample(L.samp, 64); % Downsample LFP to 500 Hz

% Read ADBitVolts from the header
ADBitVolts = readCSCheader(fullFileName);
LFP = LFP * 10^6 * ADBitVolts; % Scale LFP into uV

% Get the LFP start time in seconds (according to machine clock during recordings)
LFP_start_ts = L.ts(1) * 10^-6; 

% Create time in seconds in the proper sampling rate
LFP_ts = (LFP_start_ts:1/500:((length(LFP)/500) + LFP_start_ts) - 1/500)'; % This function is "hardcoded", 500 is the downsampled sampling rate


% Subtract LFP_start_ts from all values in LFP_ts
LFP_ts_from_0 = LFP_ts - LFP_start_ts;

%% 

% Define the sampling rate (assume 500 Hz for this example)
fs = 500;

% Step 1: Z-score normalization to detect outliers
zscored_LFP = zscore(LFP);
zscore_threshold = 3; % Threshold for outliers (tweak as needed)
 % outliers = abs(zscored_LFP) > zscore_threshold; % detects outliers
% positive and negative of the z score value
outliers = zscored_LFP > zscore_threshold; % detects outliers
% only in the positive direction of the z score threshold


% Step 2: Expand noisy regions (0.5 seconds before and after)
window_size = round(0.05 * fs); % Half a second
noisy_regions = conv(double(outliers), ones(1, 2 * window_size + 1), 'same') > 0;

% Step 3: Replace noisy regions with NaN
denoised_signal = LFP;
denoised_signal(noisy_regions) = NaN;

% Step 4: Interpolate over NaN values
nan_indices = isnan(denoised_signal);
if all(nan_indices)
    error('The entire signal is NaN. Interpolation cannot proceed.');
end
interp_signal = denoised_signal;
interp_signal(nan_indices) = interp1(find(~nan_indices), ...
    denoised_signal(~nan_indices), find(nan_indices), 'linear', 'extrap');

% Ensure no remaining NaN values after interpolation
if any(isnan(interp_signal))
    error('Interpolation failed to resolve all NaN values in the signal.');
end

% Step 5: Apply a low-pass filter to smooth the signal
fc = 249; % Cutoff frequency for low-pass filter (adjust as needed)
[b, a] = butter(4, fc / (fs / 2), 'low'); % 4th order Butterworth filter
filtered_signal = filtfilt(b, a, interp_signal); % Apply low-pass filter

% Plot results for visualization
figure;
subplot(3, 1, 1); plot(LFP); title('Original Signal');
subplot(3, 1, 2); plot(interp_signal); title('Interpolated Signal');
subplot(3, 1, 3); plot(filtered_signal); title('Filtered Signal');

linkaxes(findall(gcf,'Type','axes'), 'x');




%% 

% % Define the base path (adjust this to your actual path)
% basePath = 'W:\AG-Beck\Andr\Pattern Separation\PatternSeparation\short trials\Neuralynx data\PV IRES Cre ChR2inPVMSneurons\1091\2022-04-06_12-32-30';
basePath = startPath;

%% loading the event file and finding the time stamps for the behaviorally relevant sessions, e.g. sleep1 
%  to endsleep, begin1 to TTL pulse and so on

% lets get the event file to find the SD start
[EV_ts EVstring]=Nlx2MatEV('Events.nev',[1 0 0 0 1],0,1); % If you get an error here, make sure that the directory all the way on top is the path to the folder you are interested in!

EV_ts = EV_ts*10^-6; %put into seconds
EV_ts_from_0 = EV_ts-LFP_start_ts; % now EV_ts fit to the timestamps of LFP_ts_from_0

% Find the indices of all five epochs ("sleep1, "begin1" ...) in EV_string
index_begin1 = find(strcmp(EVstring, 'begin1'), 1);
index_begin2 = find(strcmp(EVstring, 'begin2'), 1);
index_sleep1 = find(strcmp(EVstring, 'sleep1'), 1);
index_sleep2 = find(strcmp(EVstring, 'sleep2'), 1);
index_intertrial1 = find(strcmp(EVstring, 'intertrial1'), 1);

% Get the timestamps for "sleep1" and its subsequent event
if ~isempty(index_sleep1)
    sleep1 = EV_ts(index_sleep1);
    sleep1 = sleep1-LFP_start_ts; %sets time of event begin1 to clocktime starting at 0
    if index_sleep1 < length(EV_ts)
        endsleep1 = EV_ts(index_sleep1 + 1);
        endsleep1 = endsleep1-LFP_start_ts;
    end
else
    disp('Event "sleep1" not found in EV_string.');
end 

% Get the timestamps for "begin1" and its subsequent event
if ~isempty(index_begin1)
    begin1 = EV_ts(index_begin1);
    begin1 = begin1-LFP_start_ts; %sets time of event begin1 to clocktime starting at 0
    if index_begin1 < length(EV_ts)
        endbegin1 = EV_ts(index_begin1 + 1);
        endbegin1 = endbegin1-LFP_start_ts;
    end
else
    disp('Event "begin1" not found in EV_string.');
end

% Get the timestamps for "intertrial1" and its subsequent event
if ~isempty(index_intertrial1)
   intertrial1 = EV_ts(index_intertrial1);
    intertrial1 = intertrial1-LFP_start_ts; %sets time of event begin1 to clocktime starting at 0
    if index_intertrial1 < length(EV_ts)
        endintertrial1 = EV_ts(index_intertrial1 + 1);
        endintertrial1 = endintertrial1-LFP_start_ts;
    end
else
    disp('Event "intertrial" not found in EV_string.');
end


% Get the timestamps for "begin2" and its subsequent event
if ~isempty(index_begin2)
    begin2 = EV_ts(index_begin2);
    begin2 = begin2-LFP_start_ts;
    if index_begin2 < length(EV_ts)
        endbegin2 = EV_ts(index_begin2 + 1);
        endbegin2 = endbegin2-LFP_start_ts;
    end
else
    disp('Event "begin2" not found in EV_string.');
end

% Get the timestamps for "sleep2" and its subsequent event
if ~isempty(index_sleep2)
    sleep2 = EV_ts(index_sleep2);
    sleep2 = sleep2-LFP_start_ts; %sets time of event begin1 to clocktime starting at 0
    if index_sleep2 < length(EV_ts)
        endsleep2 = EV_ts(index_sleep2 + 1);
        endsleep2 = endsleep2-LFP_start_ts;
    end
else
    disp('Event "sleep2" not found in EV_string.');
end


%% 

% Use the LFP data and timestamps you've prepared
lfp = filtered_signal; % Your LFP data
timestamps = LFP_ts_from_0; % Your timestamps

% Set whether to plot the results and save the .mat file
plotYN = true;
saveMat = false;


% This is a modified version of bz_FindRipple.m code 
% KurtGolcuk, 08.08.2020, kgolcuk@gmail.com, UniBonn

% % Settings
% basePath = '';  % Set base path
% lfp = [];  % Load LFP data
% timestamps = [];  % Load corresponding timestamps
plotYN = 1;  % Set to 1 to plot
saveMat = 0;  % Set to 1 to save results
parms = [];  % Set parameter struct or leave empty for defaults

%% Set bandpass filter parameters
Fs = 500;  % Sampling Frequency
Fstop1 = 145; % First Stopband Frequency
Fpass1 = 150; % First Passband Frequency
Fpass2 = 245; % Second Passband Frequency
Fstop2 = 250; % Second Stopband Frequency

% Get FIR filter coefficients
Hd = bpfirpm(Fs, Fstop1, Fpass1, Fpass2, Fstop2); % pre-designed FIR bandpass filter 

%% Define your epoch boundaries
% Ensure all epoch timestamps are defined before running this script
epochBoundaries = [
    endsleep1, begin1;
    endbegin1, intertrial1;
    endintertrial1, begin2;
    endbegin2, sleep2
];

% Sort boundaries to ensure chronological order
epochBoundaries = sortrows(epochBoundaries);

% Normalize the squared signal as before
Fs = 500; % Sampling Frequency
Hd = bpfirpm(Fs, 145, 150, 245, 250); % Pre-designed FIR bandpass filter
signal = filtfilt(Hd.Numerator, 1, lfp); % Filter signal

% Square the signal and compute the normalized RMS power
squaredSignal = signal.^2;
winsize = 20; % 10 ms
movRMSw = sqrt(movmean(squaredSignal, winsize));
normalizedSquaredSignal = zscore(movRMSw.^2);

% Set normalized signal to zero between epochs (to exclude noise periods
% from mouse handeling)
for i = 1:size(epochBoundaries, 1)
    % Find indices corresponding to the start and end of each boundary
    startIdx = find(timestamps >= epochBoundaries(i, 1), 1, 'first');
    endIdx = find(timestamps <= epochBoundaries(i, 2), 1, 'last');
    
    if ~isempty(startIdx) && ~isempty(endIdx)
        normalizedSquaredSignal(startIdx:endIdx) = 0; % Set to zero in the interval
    end
end

%% Set detector parameters
if isempty(parms)
    ripfreq = [Fpass1 Fpass2];
    ripthresh = [3 5];  % Thresholds for ripple start and end detection
    ripdur = [30 100];  % Ripple duration limits in ms
    minRippleDuration = 20;
else
    ripdur = parms.ripdur;
    ripfreq = parms.ripfreq;
    ripthresh = parms.ripthresh;
    frequency = parms.frequency;
    minRippleDuration = parms.minRippleDuration;
end

minInterRippleInterval = ripdur(1);
maxRippleDuration = ripdur(2);
lowThresholdFactor = ripthresh(1);
highThresholdFactor = ripthresh(2);

%% Detect ripple periods by thresholding normalized squared signal
thresholded = normalizedSquaredSignal > lowThresholdFactor;
start = find(diff(thresholded) > 0);
stop = find(diff(thresholded) < 0);

% Ensure proper ripple event detection
if length(stop) == length(start)-1
    start = start(1:end-1);
end
if length(stop)-1 == length(start)
    stop = stop(2:end);
end
if start(1) > stop(1)
    stop(1) = [];
    start(end) = [];
end
firstPass = [start, stop];

if isempty(firstPass)
    disp('Detection by thresholding failed');
    return
else
    disp(['After detection by thresholding: ' num2str(length(firstPass)) ' events.']);
end

%% Merge ripples if inter-ripple period is too short
minInterRippleSamples = minInterRippleInterval / 1000 * Fs;
secondPass = [];
ripple = firstPass(1, :);
for i = 2:size(firstPass, 1)
    if firstPass(i, 1) - ripple(2) < minInterRippleSamples
        ripple = [ripple(1), firstPass(i, 2)];
    else
        secondPass = [secondPass; ripple];
        ripple = firstPass(i, :);
    end
end
secondPass = [secondPass; ripple];

if isempty(secondPass)
    disp('Ripple merge failed');
    return
else
    disp(['After ripple merge: ' num2str(length(secondPass)) ' events.']);
end

%% Discard ripples with a peak power < highThresholdFactor
thirdPass = [];
peakNormalizedPower = [];
for i = 1:size(secondPass, 1)
    [maxValue, ~] = max(normalizedSquaredSignal(secondPass(i, 1):secondPass(i, 2)));
    if maxValue > highThresholdFactor
        thirdPass = [thirdPass; secondPass(i, :)];
        peakNormalizedPower = [peakNormalizedPower; maxValue];
    end
end

if isempty(thirdPass)
    disp('Peak thresholding failed.');
    return
else
    disp(['After peak thresholding: ' num2str(length(thirdPass)) ' events.']);
end

%% Detect negative peak position for each ripple
peakPosition = zeros(size(thirdPass, 1), 1);
for i = 1:size(thirdPass, 1)
    [~, minIndex] = min(signal(thirdPass(i, 1):thirdPass(i, 2)));
    peakPosition(i) = minIndex + thirdPass(i, 1) - 1;
end

% Discard ripples based on duration
ripples = [timestamps(thirdPass(:, 1)), timestamps(peakPosition), ...
           timestamps(thirdPass(:, 2)), peakNormalizedPower];
duration = ripples(:, 3) - ripples(:, 1);
ripples(duration > maxRippleDuration / 1000, :) = NaN;
ripples(duration < minRippleDuration / 1000, :) = NaN;
ripples = ripples(all(~isnan(ripples), 2), :);

detected_ripples = ripples;

disp(['After duration test: ' num2str(size(ripples, 1)) ' events.']);



%% Z-score filtering for negative peaks based on detected ripples
zscore_lfp = zscore(lfp); % Z-score of LFP signal
samplingRate = 500;  % LFP signal sampling rate in Hz
finalValidRipples = [];  % Array to store valid ripples after filtering

for i = 1:size(detected_ripples, 1)
    % Extract start, peak position, and end from detected_ripples (in time)
    startTime = detected_ripples(i, 1);
    peakTime = detected_ripples(i, 2);
    endTime = detected_ripples(i, 3);
    
    % Convert start, peak, and end times to sample indices
    startSample = round(startTime * samplingRate);
    peakSample = round(peakTime * samplingRate);
    endSample = round(endTime * samplingRate);

    % Ensure the indices are within the bounds of the LFP signal
    startSample = max(1, startSample);
    peakSample = max(1, peakSample);
    endSample = min(length(lfp), endSample);

    % Find the index of the peak (minimum) within the LFP signal segment
    [~, minIndex] = min(lfp(startSample:endSample));  % Find minimum (negative peak) in the segment
    peakPosition = minIndex + startSample - 1;  % Correct the index to match the full signal

    % Check if the Z-score at the peak position is below the threshold 
    if zscore_lfp(peakPosition) < -3 % Adapt the threshold for z-scoring here
        finalValidRipples = [finalValidRipples; detected_ripples(i, :)];  % Add valid ripple to the output array
    end
end

% Display results
if isempty(finalValidRipples)
    disp('No valid ripples found based on negative peak Z-score in raw LFP.');
else
    disp(['After Z-score check: ' num2str(size(finalValidRipples, 1)) ' valid ripple events.']);
end

%% Plot results
if plotYN == 1
    figure;
    
    subplot(2, 1, 1);
    plot(timestamps, lfp, 'b');
    xlabel('Time (s)');
    ylabel('LFP Signal');
    title('LFP Signal vs. Time');
    grid on;
    
    subplot(2, 1, 2);
    plot(timestamps, zscore_lfp, 'r');
    hold on;
    
    for i = 1:length(peakPosition)
        if zscore_lfp(peakPosition(i)) < -3
            plot(timestamps(peakPosition(i)), zscore_lfp(peakPosition(i)), 'bo', 'MarkerSize', 6, 'LineWidth', 2);
        end
    end
    
    yline(-3, '--k', 'LineWidth', 1.5);
    xlabel('Time (s)');
    ylabel('Z-scored LFP');
    title('Z-scored LFP vs. Time with Detected Negative Peaks');
    grid on;
    
    linkaxes(findall(gcf, 'Type', 'axes'), 'x');
    sgtitle('LFP and Z-scored LFP with Detected Negative Peaks');
end

%% Save results if required
if saveMat == 1
    save(fullfile(basePath, 'ripples.mat'), 'ripples');
end
%% 


% Initialize ripples as a struct
ripples = struct();

% Assuming finalValidRipples contains the detected ripples
ripples.timestamps = finalValidRipples(:, [1 3]);  % Start and stop times 
ripples.peaks = finalValidRipples(:, 3);           % Peak times
ripples.peakNormedPower = finalValidRipples(:, 4); % Peak normalized power

% Now access the ripple start timestamps
ripple_starts = ripples.timestamps(:, 1);

% Define the epochs based on the markers
sleep1_mask = (ripple_starts >= sleep1) & (ripple_starts < endsleep1);
begin1_mask = (ripple_starts >= begin1) & (ripple_starts < endbegin1);
intertrial1_mask = (ripple_starts >= intertrial1) & (ripple_starts < endintertrial1);
begin2_mask = (ripple_starts >= begin2) & (ripple_starts < endbegin2);
sleep2_mask = (ripple_starts >= sleep2) & (ripple_starts < endsleep2);

% Count the number of ripples in each epoch
num_ripples_sleep1 = sum(sleep1_mask);
num_ripples_begin1 = sum(begin1_mask);
num_ripples_intertrial1 = sum(intertrial1_mask);
num_ripples_begin2 = sum(begin2_mask);
num_ripples_sleep2 = sum(sleep2_mask);

% Calculate the duration of each epoch
duration_sleep1 = endsleep1 - sleep1;
duration_begin1 = endbegin1 - begin1;
duration_intertrial1 = endintertrial1 - intertrial1;
duration_begin2 = endbegin2 - begin2;
duration_sleep2 = endsleep2 - sleep2;

% Compute the ripple frequency for each epoch
ripple_freq_sleep1 = num_ripples_sleep1 / duration_sleep1;
ripple_freq_begin1 = num_ripples_begin1 / duration_begin1;
ripple_freq_intertrial1 = num_ripples_intertrial1 / duration_intertrial1;
ripple_freq_begin2 = num_ripples_begin2 / duration_begin2;
ripple_freq_sleep2 = num_ripples_sleep2 / duration_sleep2;

% Store the ripple frequencies in a single variable
ripple_frequencies = [ripple_freq_sleep1, ripple_freq_begin1, ripple_freq_intertrial1, ripple_freq_begin2, ripple_freq_sleep2];

% Display the results
disp('Ripple Frequencies for each epoch:');
disp(ripple_frequencies);

% Store the ripple frequencies in a single variable
ripple_frequencies = struct(...
    'Sleep1', ripple_freq_sleep1, ...
    'Begin1', ripple_freq_begin1, ...
    'Intertrial1', ripple_freq_intertrial1, ...
    'Begin2', ripple_freq_begin2, ...
    'Sleep2', ripple_freq_sleep2);

%%  Calculates ripple durations and saves them as variables

% Assuming ripples.timestamps, sleep1_mask, begin1_mask, intertrial1_mask, begin2_mask, and sleep2_mask are defined

% Calculate ripple durations
ripple_start_times = ripples.timestamps(:, 1);
ripple_end_times = ripples.timestamps(:, 2);
ripple_durations = ripple_end_times - ripple_start_times;

% Create a new variable with start, end, and duration
ripple_info = [ripple_start_times, ripple_end_times, ripple_durations];

% Initialize structures to store ripple info for each time mask
ripple_info_sleep1 = [];
ripple_info_begin1 = [];
ripple_info_intertrial1 = [];
ripple_info_begin2 = [];
ripple_info_sleep2 = [];

% Assign ripple info to each mask
ripple_info_sleep1 = ripple_info(sleep1_mask == 1, :);
ripple_info_begin1 = ripple_info(begin1_mask == 1, :);
ripple_info_intertrial1 = ripple_info(intertrial1_mask == 1, :);
ripple_info_begin2 = ripple_info(begin2_mask == 1, :);
ripple_info_sleep2 = ripple_info(sleep2_mask == 1, :);

% Calculate average ripple duration for each mask
avg_ripple_duration_sleep1 = mean(ripple_info_sleep1(:, 3));
avg_ripple_duration_begin1 = mean(ripple_info_begin1(:, 3));
avg_ripple_duration_intertrial1 = mean(ripple_info_intertrial1(:, 3));
avg_ripple_duration_begin2 = mean(ripple_info_begin2(:, 3));
avg_ripple_duration_sleep2 = mean(ripple_info_sleep2(:, 3));

% Store results in a structure
ripple_stats.sleep1.avg_duration = avg_ripple_duration_sleep1;
ripple_stats.sleep1.info = ripple_info_sleep1;
ripple_stats.begin1.avg_duration = avg_ripple_duration_begin1;
ripple_stats.begin1.info = ripple_info_begin1;
ripple_stats.intertrial1.avg_duration = avg_ripple_duration_intertrial1;
ripple_stats.intertrial1.info = ripple_info_intertrial1;
ripple_stats.begin2.avg_duration = avg_ripple_duration_begin2;
ripple_stats.begin2.info = ripple_info_begin2;
ripple_stats.sleep2.avg_duration = avg_ripple_duration_sleep2;
ripple_stats.sleep2.info = ripple_info_sleep2;

% Display the average ripple durations
disp('Average ripple durations:');
disp(['Sleep1: ', num2str(avg_ripple_duration_sleep1)]);
disp(['Begin1: ', num2str(avg_ripple_duration_begin1)]);
disp(['Intertrial1: ', num2str(avg_ripple_duration_intertrial1)]);
disp(['Begin2: ', num2str(avg_ripple_duration_begin2)]);
disp(['Sleep2: ', num2str(avg_ripple_duration_sleep2)]);


%% 

% Save the variables containing the ripple info (start and end times, and
% frequencies per subsession
save('SWripple_data.mat', 'ripple_frequencies', 'ripple_stats');
%% 

% PLot ripple durations

% Create a cell array to store ripple durations for each mask
ripple_durations_all = {
    ripple_info_sleep1(:, 3), 'Sleep1';
    ripple_info_begin1(:, 3), 'Begin1';
    ripple_info_intertrial1(:, 3), 'Intertrial1';
    ripple_info_begin2(:, 3), 'Begin2';
    ripple_info_sleep2(:, 3), 'Sleep2';
};

% Create dot plot
figure;
hold on;
colors = lines(5); % 5 different colors
for i = 1:size(ripple_durations_all, 1)
    durations = ripple_durations_all{i, 1};
    group = ripple_durations_all{i, 2};
    scatter(repmat(i, size(durations)), durations, [], colors(i, :), 'filled');
end
hold off;

% Customize the plot
xticks(1:5);
xticklabels({'Sleep1', 'Begin1', 'Intertrial1', 'Begin2', 'Sleep2'});
xlabel('Time Epoch');
ylabel('Ripple Duration (s)');
% Set the title of the figure as the folder name
% title(['Ripple Durations for Different Time Epochs: ', startPath, ' : ', folderName]);
grid on;


%% Plot Ripples

% Define the sampling frequency (make sure to use the correct value)
Fs = 500; % Adjust this to the correct sampling rate of your downsampled LFP data

% Parameters for bandpass filter
bpFilt = designfilt('bandpassiir', 'FilterOrder', 4, ...
         'HalfPowerFrequency1', 100, 'HalfPowerFrequency2', 250, ...
         'SampleRate', Fs);

% Apply bandpass filter to the LFP signal
LFP_filtered = filtfilt(bpFilt, lfp);


%% 

% Create a figure with three subplots
figure;

% First subplot: Bandpass-filtered LFP signal with ripples
subplot(4, 1, 1);
hold on;
plot(LFP_ts_from_0, LFP_filtered, 'k');
for i = 1:size(ripples.timestamps, 1)
    ripple_start = ripples.timestamps(i, 1);
    ripple_end = ripples.timestamps(i, 2);
    ripple_mask = (LFP_ts_from_0 >= ripple_start) & (LFP_ts_from_0 <= ripple_end);
    plot(LFP_ts_from_0(ripple_mask), LFP_filtered(ripple_mask), 'r', 'LineWidth', 2);
end
xlabel('Time (s)');
ylabel('Bandpass-filtered LFP signal (uV)');
ylim([-400, 400]);
xline(begin1, 'k', 'LineWidth', 2);
xline(endbegin1, 'k', 'LineWidth', 2);
xline(begin2, 'k', 'LineWidth', 2);
xline(endbegin2, 'k', 'LineWidth', 2);
% title(['Detected Ripples in Bandpass-filtered (100-250 Hz) LFP Signal: ', startPath, ' : ', folderName]);
hold off;

% Second subplot: Normalized Squared Signal

%%  set bandpass filter params 
Fs = 500;  % Sampling Frequency
% Fs = 2048;
Fstop1 = 95;      % First Stopband Frequency
Fpass1 = 100;     % First Passband Frequency
Fpass2 = 245;     % Second Passband Frequency
Fstop2 = 250;     % Second Stopband Frequency

% get FIR filter coefficients
Hd = bpfirpm(Fs,Fstop1,Fpass1,Fpass2, Fstop2); % pre-designed FIR equiripple bandpass filter 
%% get filtered lfp, rms and power of the lfp 
% filtered signal
signal = filtfilt(Hd.Numerator,1,lfp);
frequency = Fs;
% timestamps = xlfp0;
% square signal
squaredSignal = signal.^2;
% get RMS power with moving mean for a winsize (in samples)
winsize = 20;% 50/Fs = 10 ms  
movRMSw = sqrt(movmean(squaredSignal, winsize));
% normalized RMS power
% normalizedSquaredSignal  = zscore(movRMSw.^2); % zscore(squaredSignal);


subplot(4, 1, 2);
hold on;
plot(LFP_ts_from_0, normalizedSquaredSignal, 'b');
for i = 1:size(ripples.timestamps, 1)
    ripple_start = ripples.timestamps(i, 1);
    ripple_end = ripples.timestamps(i, 2);
    ripple_mask = (LFP_ts_from_0 >= ripple_start) & (LFP_ts_from_0 <= ripple_end);
    plot(LFP_ts_from_0(ripple_mask), normalizedSquaredSignal(ripple_mask), 'r', 'LineWidth', 2);
end
xlabel('Time (s)');
ylabel('Normalized Squared Signal');
title('Normalized Squared Signal');
xline(begin1, 'k', 'LineWidth', 2);
xline(endbegin1, 'k', 'LineWidth', 2);
xline(begin2, 'k', 'LineWidth', 2);
xline(endbegin2, 'k', 'LineWidth', 2);
hold off;


% Third subplot: Unfiltered LFP trace with ripples
% subplot(4, 1, 3);
% hold on;
% plot(LFP_ts_from_0, LFP, 'k');
% for i = 1:size(ripples.timestamps, 1)
%     ripple_start = ripples.timestamps(i, 1);
%     ripple_end = ripples.timestamps(i, 2);
%     ripple_mask = (LFP_ts_from_0 >= ripple_start) & (LFP_ts_from_0 <= ripple_end);
%     plot(LFP_ts_from_0(ripple_mask), LFP(ripple_mask), 'r', 'LineWidth', 2);
% end

% Third subplot: Unfiltered LFP trace with ripples
subplot(4, 1, 3);
hold on;
plot(LFP_ts_from_0, LFP, 'k');
for i = 1:size(detected_ripples, 1)
    ripple_start = detected_ripples(i, 1);
    ripple_end = detected_ripples(i, 3);
    ripple_mask = (LFP_ts_from_0 >= ripple_start) & (LFP_ts_from_0 <= ripple_end);
    plot(LFP_ts_from_0(ripple_mask), LFP(ripple_mask), 'r', 'LineWidth', 2);
end

xlabel('Time (s)');
ylabel('Unfiltered LFP signal (uV)');
title('Detected Ripples in Unfiltered LFP Signal');
xline(begin1, 'k', 'LineWidth', 2);
xline(endbegin1, 'k', 'LineWidth', 2);
xline(begin2, 'k', 'LineWidth', 2);
xline(endbegin2, 'k', 'LineWidth', 2);
hold off;

% Fourth subplot: Ripples passing negative peak detection
subplot(4, 1, 4);
hold on;
plot(LFP_ts_from_0, LFP, 'k');
for i = 1:size(finalValidRipples, 1)  % Use the ripples that passed the negative peak detection
    ripple_start = finalValidRipples(i, 1);
    ripple_end = finalValidRipples(i, 3);
    ripple_mask = (LFP_ts_from_0 >= ripple_start) & (LFP_ts_from_0 <= ripple_end);
    plot(LFP_ts_from_0(ripple_mask), LFP(ripple_mask), 'g', 'LineWidth', 2);  % Use green to indicate valid ripples
end
xlabel('Time (s)');
ylabel('Unfiltered LFP signal (uV)');
title('Ripples Passing Negative Peak Detection');
xline(begin1, 'k', 'LineWidth', 2);
xline(endbegin1, 'k', 'LineWidth', 2);
xline(begin2, 'k', 'LineWidth', 2);
xline(endbegin2, 'k', 'LineWidth', 2);
hold off;

% Link the x-axes of both subplots
linkaxes(findall(gcf,'Type','axes'), 'x');

% Adjust the overall figure
sgtitle('LFP and Normalized Squared Signal with Detected Ripples');

hold off;

saveas(gcf, 'SWR_plot');
saveas(gcf, 'SWR_plot', 'png');