function function_wavelets_per_LFP_band
% Loading the data
% Change directory to the start path
cd(startPath);

% % If you want to use it outside of the function, uncomment the following
% % section
% % Define the filename and start path
% % filename = 'path_to_your_file.ncs';
% startPath = 'W:\AG-Beck\André\Pattern Separation\PatternSeparation\short trials\Neuralynx data\1419\2021-11-18_09-13-44';
% fileFilter = '*.ncs';
% 
% %% 
% 
% % Open a file selection dialog box with custom filter and start path
% [filename, filepath] = uigetfile(fullfile(startPath, fileFilter), 'Select a Neuralynx .ncs file');
% 
% % Check if the user clicked the Cancel button
% if isequal(filename, 0)
%     disp('User selected Cancel');
%     return;
% else
%     % Full file path
%     fullFileName = fullfile(filepath, filename);
%     disp(['User selected: ', fullFileName]);
% end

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
LFP_ts = (LFP_start_ts:1/500:((length(LFP)/500) + LFP_start_ts) - 1/500)';


% Subtract LFP_start_ts from all values in LFP_ts
LFP_ts_from_0 = LFP_ts - LFP_start_ts;


%% loading the event file and finding the time stamps for the behaviorally relevant sessions, e.g. sleep1 
%  to endsleep, begin1 to TTL pulse and so on

% lets get the event file to find the SD start
[EV_ts EVstring]=Nlx2MatEV('Events.nev',[1 0 0 0 1],0,1);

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


%% Define your epoch boundaries and exclude signal between epochs (where mice are moved)


timestamps = LFP_ts_from_0; % Your timestamps


% Ensure all epoch timestamps are defined before running this script
epochBoundaries = [
    endsleep1, begin1;
    endbegin1, intertrial1;
    endintertrial1, begin2;
    endbegin2, sleep2
];

% Sort boundaries to ensure chronological order
epochBoundaries = sortrows(epochBoundaries);

% Set normalized signal to zero between epochs (to exclude noise periods
% from mouse handeling)
for i = 1:size(epochBoundaries, 1)
    % Find indices corresponding to the start and end of each boundary
    startIdx = find(timestamps >= epochBoundaries(i, 1), 1, 'first');
    endIdx = find(timestamps <= epochBoundaries(i, 2), 1, 'last');
    
    if ~isempty(startIdx) && ~isempty(endIdx)
        LFP(startIdx:endIdx) = 0; % Set to zero in the interval
    end
end




%% Exclude signal that exceeds a certain z-score (to remove noise artifacts in LFP)

fs = 500; % Downsampled frequency

% Denoise signal
% Step 1: Z-score normalization to detect outliers
zscored_LFP = zscore(LFP);
zscore_threshold = 10; % Threshold for outliers (tweak as needed)
outliers = abs(zscored_LFP) > zscore_threshold; % detects outliers
% positive and negative of the z score value
% outliers = zscored_LFP > zscore_threshold; % detects outliers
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

%% Wavelet analysis

% Perform CWT
[cwt_coeffs, freq] = cwt(interp_signal, 'amor', fs);
power_matrix = abs(cwt_coeffs); % or use .^2 for power
cwt_power = power_matrix;

% Time vector
duration = length(interp_signal) / fs;
nTimePoints = size(cwt_power, 2);
time_vector = linspace(0, duration, nTimePoints);

% Frequency band definitions
band_defs = {
    'Theta',       freq >= 5   & freq <= 12;
    'Beta',        freq >= 15  & freq <= 25;
    'SlowGamma',   freq >= 28  & freq <= 48;
    'MidGamma',    freq >= 55  & freq <= 98;
    'FastGamma',   freq >= 102 & freq <= 148
};

z_thresh = 3; % z-score threshold
highZEvents = struct(); % to store event start/end times

% --- Create figure ---
figure;
subplot(6, 1, 1);
plot(time_vector, interp_signal(1:length(time_vector)), 'k');
title('Raw LFP');
ylabel('Amplitude (\muV)');
xlabel('Time (s)');

% Calculates the start and endtimes of epochs above z-score
for i = 1:size(band_defs, 1)
    band_name = band_defs{i, 1};
    band_mask = band_defs{i, 2};

    % Compute average power in this band over time
    band_power = mean(cwt_power(band_mask, :), 1);

    % Z-score the power trace
    band_z = (band_power - mean(band_power)) / std(band_power);

    % Detect points above threshold
    isHigh = band_z > z_thresh;

    % Find rising and falling edges of high segments
    edges = diff([0, isHigh, 0]);  % Pad with zeros to catch start/end
    event_starts = find(edges == 1);
    event_ends = find(edges == -1) - 1;

    % Sanity check and align vectors
    nEvents = min(length(event_starts), length(event_ends));
    if nEvents > 0
        % Convert to seconds and pair into nx2 matrix
        starts_in_sec = time_vector(event_starts(1:nEvents));
        ends_in_sec   = time_vector(event_ends(1:nEvents));
        highZEvents.(band_name) = [starts_in_sec(:), ends_in_sec(:)];
    else
        highZEvents.(band_name) = zeros(0,2);  % Empty matrix if no events
    end


    % Plot
    subplot(6, 1, i + 1);
    plot(time_vector, band_power, 'b'); hold on;
    plot(time_vector(isHigh), band_power(isHigh), 'ro', 'MarkerSize', 4);
    title([band_name, ' - Peaks > z = ', num2str(z_thresh)]);
    ylabel('Power');
end

xlabel('Time (s)');
linkaxes(findall(gcf,'Type','axes'), 'x');
sgtitle('LFP + Band Power + Peak Detection');

wavelet_event_timestamps = highZEvents;

%% Calculate frequencies of wavelet events per session (sleep1, begin1, ...)

% --- Define behavioral epochs as [start, end] in seconds ---
epoch_labels = {'sleep1', 'begin1', 'intertrial1', 'begin2', 'sleep2'};
epoch_ranges = [
    sleep1, endsleep1;
    begin1, endbegin1;
    intertrial1, endintertrial1;
    begin2, endbegin2;
    sleep2, endsleep2
];

% Initialize result structure
wavelet_frequencies = struct();

% Loop through each frequency band
band_names = fieldnames(highZEvents);
for b = 1:numel(band_names)
    band = band_names{b};
    event_times = highZEvents.(band);  % Nx2 matrix: start and end times

    % Initialize substructure for this band
    wavelet_frequencies.(band) = struct();

    % Loop through behavioral epochs
    for e = 1:size(epoch_ranges, 1)
        label = epoch_labels{e};
        epoch_start = epoch_ranges(e, 1);
        epoch_end   = epoch_ranges(e, 2);
        epoch_duration = epoch_end - epoch_start;

        % Count number of events whose start falls inside the epoch
        nEvents = sum(event_times(:,1) >= epoch_start & event_times(:,1) <= epoch_end);

        % Frequency = events / duration (events per second)
        if epoch_duration > 0
            freq_per_sec = nEvents / epoch_duration;
        else
            freq_per_sec = NaN;  % avoid divide-by-zero if bad input
        end

        % Store in structure
        wavelet_frequencies.(band).(label) = freq_per_sec;
    end
end

%% Calculates the average duration of wavelet events
% Initialize structure for storing average event durations
wavelet_event_durations = struct();

% Loop through each frequency band
for b = 1:numel(band_names)
    band = band_names{b};
    event_times = highZEvents.(band);  % Nx2 matrix: start and end times

    % Initialize substructure for this band
    wavelet_event_durations.(band) = struct();

    % Loop through behavioral epochs
    for e = 1:size(epoch_ranges, 1)
        label = epoch_labels{e};
        epoch_start = epoch_ranges(e, 1);
        epoch_end   = epoch_ranges(e, 2);

        % Find events that start within this epoch
        isInEpoch = event_times(:,1) >= epoch_start & event_times(:,1) <= epoch_end;

        % Calculate duration (end - start) of those events
        durations = event_times(isInEpoch, 2) - event_times(isInEpoch, 1);

        % Store average duration, or NaN if none found
        if ~isempty(durations)
            wavelet_event_durations.(band).(label) = mean(durations);
        else
            wavelet_event_durations.(band).(label) = NaN;
        end
    end
end

%% Save variables and mat figure of marked wavelet events

save_filename = fullfile(startPath, 'wavelet_analysis_results.mat');

% Save the desired variables
save(save_filename, ...
    'wavelet_event_timestamps', ...
    'wavelet_frequencies', ...
    'wavelet_event_durations', ...
    'cwt_power');

%% Save figure

saveas(gcf, fullfile(startPath, 'wavelet_bandpower_peaks.fig'));
end

