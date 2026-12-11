%% This function can get gamma or all other epochs by adapting the parameters below



function function_get_theta(fullFileName, startPath)
%% 

%% Adjustable parameters 

% % for delta
% Fstop1 = 1;      % First Stopband Frequency
% Fpass1 = 2;     % First Passband Frequency
% Fpass2 = 4;     % Second Passband Frequency
% Fstop2 = 5;     % Second Stopband Frequency
% 
% ripdur = [500 2000]; %in ms, was 20 200 for gamma
% mingammaDuration = 500; % was 20 for gamma

% for theta
Fstop1 = 4;      % First Stopband Frequency
Fpass1 = 5;     % First Passband Frequency
Fpass2 = 12;     % Second Passband Frequency
Fstop2 = 13;     % Second Stopband Frequency

ripdur = [100 5000]; %in ms, was 20 200 for gamma
mingammaDuration = 100; % was 20 for gamma





% Change directory to the start path
cd(startPath);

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

%% Filter signal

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


% % Display the results
% disp(['sleep1: ', num2str(sleep1)]);
% disp(['endsleep1: ', num2str(endsleep1)]);
% disp(['begin1: ', num2str(begin1)]);
% disp(['endbegin1: ', num2str(end1)]);
% disp(['intertrial1: ', num2str(intertrial1)]);
% disp(['endintertrial1: ', num2str(endintertrial1)]);
% disp(['begin2: ', num2str(begin2)]);
% disp(['endbegin2: ', num2str(end2)]);
% disp(['sleep2: ', num2str(sleep2)]);
% disp(['endsleep2: ', num2str(endsleep2)]);


%% 

% % Plot the LFP 
% figure;
% plot(LFP_ts_from_0, LFP, 'k');
% xlabel('Time (s)');
% ylabel('LFP signal (uV)');
% title('LFP');
% % Add vertical lines for events
% xline(begin1, 'g', 'LineWidth', 2);
% xline(endbegin1, 'g', 'LineWidth', 2);
% xline(begin2, 'b', 'LineWidth', 2);
% xline(endbegin2, 'b', 'LineWidth', 2);
% % text((begin1 - LFP_start_ts + endbegin1 - LFP_start_ts)/2, max(LFP) * 1.1, '30 Hz opto stim', 'HorizontalAlignment', 'center', 'Color', 'r', 'FontSize', 12);
% % text((begin2 - LFP_start_ts + endbegin2 - LFP_start_ts)/2, max(LFP) * 1.1, '30 Hz opto stim', 'HorizontalAlignment', 'center', 'Color', 'b', 'FontSize', 12);

%% 

% % Define the base path (adjust this to your actual path)
% basePath = 'W:\AG-Beck\Andr\Pattern Separation\PatternSeparation\short trials\Neuralynx data\PV IRES Cre ChR2inPVMSneurons\1091\2022-04-06_12-32-30';
basePath = startPath;

% Use the LFP data and timestamps you've prepared
lfp = filtered_signal; % Your LFP data
timestamps = LFP_ts_from_0; % Your timestamps

% Set whether to plot the results and save the .mat file
plotYN = true;
saveMat = false;

% Call the getgammas function
% [gamma, signal] = getgamma_modified(basePath, lfp, timestamps, plotYN, saveMat);

%%  set bandpass filter params 


Fs = 500;  % Sampling Frequency
% Fs = 2048;
% Fstop1 = 25;      % First Stopband Frequency
% Fpass1 = 29;     % First Passband Frequency
% Fpass2 = 45;     % Second Passband Frequency
% Fstop2 = 49;     % Second Stopband Frequency

% Fstop1 = 1;      % First Stopband Frequency
% Fpass1 = 2;     % First Passband Frequency
% Fpass2 = 4;     % Second Passband Frequency
% Fstop2 = 5;     % Second Stopband Frequency

% get FIR filter coefficients
Hd = bpfirpm(Fs,Fstop1,Fpass1,Fpass2, Fstop2); % pre-designed FIR equigamma bandpass filter 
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
normalizedSquaredSignal  = zscore(movRMSw.^2); % zscore(squaredSignal);

%% Set noise values in normalized signal values to 0 at times between session epochs (e.g. between endsleep1 and begin1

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

% % Normalize the squared signal as before
% Fs = 500; % Sampling Frequency
% Hd = bpfirpm(Fs, 145, 150, 245, 250); % Pre-designed FIR bandpass filter
% signal = filtfilt(Hd.Numerator, 1, lfp); % Filter signal
% 
% % Square the signal and compute the normalized RMS power
% squaredSignal = signal.^2;
% winsize = 20; % 10 ms
% movRMSw = sqrt(movmean(squaredSignal, winsize));
% normalizedSquaredSignal = zscore(movRMSw.^2);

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




%% set detector params
sd =[]; 

if nargin < 6 || isempty(parms)
    
    ripfreq = [Fpass1 Fpass2];
    % ripfreq = [30 90]; % for gamma
    % ripthresh = [2 5]; %min std, max std
    ripthresh = [3 5]; %min std for gamma start detection, std for end or gamma detection
    % ripdur = [500 2000]; %in ms, was 20 200 for gamma
    % mingammaDuration = 500; % was 20 for gamma
    
else

    ripdur =  parms.ripdur;
    ripfreq = parms.ripfreq;
    ripthresh = parms.ripthresh;
    frequency = parms.frequency;
    mingammaDuration = parms.mingammaDuration;
end
%check for parms and set default values


minIntergammaInterval = ripdur(1);
maxgammaDuration = ripdur(2);
lowThresholdFactor =ripthresh(1);
highThresholdFactor =ripthresh(2);

disp(['Expected frequency range: ', num2str(Fpass1), ' - ', num2str(Fpass2)])
disp(['Used frequency range: ', num2str(ripfreq)])

%% Detect gamma periods by thresholding normalized squared signal
thresholded = normalizedSquaredSignal > lowThresholdFactor;
start = find(diff(thresholded)>0);
stop = find(diff(thresholded)<0);
% Exclude last gamma if it is incomplete
if length(stop) == length(start)-1
	start = start(1:end-1);
end
% Exclude first gamma if it is incomplete
if length(stop)-1 == length(start)
    stop = stop(2:end);
end
% Correct special case when both first and last gammas are incomplete
if start(1) > stop(1)
	stop(1) = [];
	start(end) = [];
end
firstPass = [start,stop];
if isempty(firstPass)
	disp('Detection by thresholding failed');
	return
else
	disp(['After detection by thresholding: ' num2str(length(firstPass)) ' events.']);
end
%%
% Merge gammas if inter-gamma period is too short
minIntergammaSamples = minIntergammaInterval/1000*frequency;
secondPass = [];
gamma = firstPass(1,:);
for i = 2:size(firstPass,1)
	if firstPass(i,1) - gamma(2) < minIntergammaSamples
		% Merge
		gamma = [gamma(1) firstPass(i,2)];
	else
		secondPass = [secondPass ; gamma];
		gamma = firstPass(i,:);
	end
end
secondPass = [secondPass ; gamma];
if isempty(secondPass)
	disp('gamma merge failed');
	return
else
	disp(['After gamma merge: ' num2str(length(secondPass)) ' events.']);
end
%%
% Discard gammas with a peak power < highThresholdFactor
thirdPass = [];
peakNormalizedPower = [];
for i = 1:size(secondPass,1)
	[maxValue,maxIndex] = max(normalizedSquaredSignal([secondPass(i,1):secondPass(i,2)]));
	if maxValue > highThresholdFactor
		thirdPass = [thirdPass ; secondPass(i,:)];
		peakNormalizedPower = [peakNormalizedPower ; maxValue];
	end
end
if isempty(thirdPass)
	disp('Peak thresholding failed.');
	return
else
	disp(['After peak thresholding: ' num2str(length(thirdPass)) ' events.']);
end
%%
% Detect negative peak position for each gamma
peakPosition = zeros(size(thirdPass,1),1);
for i=1:size(thirdPass,1)
	[minValue,minIndex] = min(signal(thirdPass(i,1):thirdPass(i,2)));
	peakPosition(i) = minIndex + thirdPass(i,1) - 1;
end

% Discard gammas that are way too long
gammas = [timestamps(thirdPass(:,1)) timestamps(peakPosition) ...
           timestamps(thirdPass(:,2)) peakNormalizedPower];
duration = gammas(:,3)-gammas(:,1);
gammas(duration>maxgammaDuration/1000,:) = NaN;
%disp(['After duration test: ' num2str(size(gammas,1)) ' events.']);

% Discard gammas that are too short
gammas(duration<mingammaDuration/1000,:) = NaN;
gammas = gammas((all((~isnan(gammas)),2)),:);

disp(['After duration test: ' num2str(size(gammas,1)) ' events.']);

% %% calculate gamma magnitude the area under normalized power
% ripMag=[];
% for ii = 1:size(gammas,1)
% indx =(normalizedSquaredSignal(floor(gammas(ii,1)*Fs):floor(gammas(ii,3)*Fs),1)>lowThresholdFactor);
% smag = normalizedSquaredSignal(floor(gammas(ii,1)*Fs):floor(gammas(ii,3)*Fs),1);
% ripMag(ii,:) =sum(smag(indx));
% % ripMagInt(ii,:) =trapz(smag(indx));
% end

% % Calculate gamma magnitude the area under normalized power
% ripMag = [];
% numSamples = length(normalizedSquaredSignal); % Get the number of samples in the normalizedSquaredSignal
% 
% for ii = 1:size(gammas, 1)
%     % Calculate start and end indices
%     startIndex = max(1, floor(gammas(ii, 1) * Fs));
%     endIndex = min(numSamples, floor(gammas(ii, 3) * Fs));
% 
%     % Ensure indices are within bounds
%     if startIndex <= endIndex
%         % Extract the segment of the normalized squared signal
%         segment = normalizedSquaredSignal(startIndex:endIndex, 1);
% 
%         % Calculate the indices where the signal is above the low threshold
%         indx = (segment > lowThresholdFactor);
% 
%         % Calculate the magnitude
%         ripMag(ii, :) = sum(segment(indx));
%     else
%         % If indices are out of bounds, set the magnitude to NaN
%         ripMag(ii, :) = NaN;
%     end
% end

%% get spectrogram plot
% params.afterdsrate = 25;
% params.minNyquist = 8; % at least this many samples for the highest frequency requested
% params.smoothingWin = 2;
% params.freqRes = 10;
% [SPG, tw, fw,bandSpecgramFun] = specgramwwd(lfp, 2000, 100, 250,params);

% %% plot results
% if plotYN ==1
%     figure()
% 
% %     suptitle(basePath)
% 
%     nPlots = 4;
%     sp1=subplot(nPlots,1,1);
%     plot(timestamps,lfp);axis tight
%     hold on
%     title('raw LFP')
% 
%     sp2=subplot(nPlots,1,2);
%     plot(timestamps,signal);axis tight
%     hold on
%     title('filtered LFP')
% 
%     sp3=subplot(nPlots,1,3);
%     plot(timestamps,normalizedSquaredSignal);axis tight
%     hold on
%     title('power')
% 
%     % ylim([0 highThresholdFactor*2.1]);
% 
%     for i = 2:nPlots
%         subplot(nPlots,1,i);
% 
%         %         hold on;
%         yLim = ylim;
%         for j=1:size(gammas,1)
%             plot([gammas(j,1) gammas(j,1)],yLim,'r-');
%             plot([gammas(j,2) gammas(j,2)],yLim,'k-');
%             plot([gammas(j,3) gammas(j,3)],yLim,'r-');
% 
%             if i == 3
% 
%                 plot([gammas(j,1) gammas(j,3)],[gammas(j,4) gammas(j,4)],'c-');
% 
%             end
%         end
% 
%         if mod(i,3) == 0
% 
%             plot(xlim,[lowThresholdFactor lowThresholdFactor],'g','linestyle','--');
%             plot(xlim,[highThresholdFactor highThresholdFactor],'k-');
%         end
% 
%     end
% 
%     ylim(sp3,[0 highThresholdFactor*2.1]);
% 
%     sp4=subplot(nPlots,1,4);
%     pcolor(tw,fw,10*log10(SPG)); shading("interp"); colormap jet
%     title('spectrogram')
%     ylabel('Hz')
%     xlabel('time/s')
%     hold on
%     for j=1:size(gammas,1)
%             plot([gammas(j,1) gammas(j,1)],[80, 100],'r-');  
%             plot([gammas(j,3) gammas(j,3)],[80, 100],'r-');
%     end
%     ylim(sp4,[80 250]);
%     % linkaxes([sp1,sp2,sp3, sp4],'x');
% end

%% BUZCODE Struct Output
rips = gammas; clear gammas

gammas.timestamps = rips(:,[1 3]);
gammas.peaks = rips(:,2);            %peaktimes? could also do these as timestamps and then gammas.ints for start/stops?
gammas.peakNormedPower = rips(:,4);  %amplitudes?
gammas.stdev = sd;
% gammas.normedPowerMag = ripMag;

%%

%The detectorinto substructure
detectorinfo.detectorname = 'getgammas';
detectorinfo.detectiondate = date;
detectorinfo.detectionintervals = [ ];
detectorinfo.detectionparms.ripdur = ripdur;
detectorinfo.detectionparms.passband = ripfreq;
detectorinfo.detectionparms.thresholds = ripthresh;
detectorinfo.detectionparms.frequency = frequency;
%Put it into the gammas structure
gammas.detectorinfo = detectorinfo;

% Calculate gamma frequencies

gamma_starts = gammas.timestamps(:, 1);

% Define the epochs based on the markers
sleep1_mask = (gamma_starts >= sleep1) & (gamma_starts < endsleep1);
begin1_mask = (gamma_starts >= begin1) & (gamma_starts < endbegin1);
intertrial1_mask = (gamma_starts >= intertrial1) & (gamma_starts < endintertrial1);
begin2_mask = (gamma_starts >= begin2) & (gamma_starts < endbegin2);
sleep2_mask = (gamma_starts >= sleep2) & (gamma_starts < endsleep2);

% Count the number of gammas in each epoch
num_gammas_sleep1 = sum(sleep1_mask);
num_gammas_begin1 = sum(begin1_mask);
num_gammas_intertrial1 = sum(intertrial1_mask);
num_gammas_begin2 = sum(begin2_mask);
num_gammas_sleep2 = sum(sleep2_mask);

% Calculate the duration of each epoch
duration_sleep1 = endsleep1 - sleep1;
duration_begin1 = endbegin1 - begin1;
duration_intertrial1 = endintertrial1 - intertrial1;
duration_begin2 = endbegin2 - begin2;
duration_sleep2 = endsleep2 - sleep2;

% Compute the gamma frequency for each epoch
gamma_freq_sleep1 = num_gammas_sleep1 / duration_sleep1;
gamma_freq_begin1 = num_gammas_begin1 / duration_begin1;
gamma_freq_intertrial1 = num_gammas_intertrial1 / duration_intertrial1;
gamma_freq_begin2 = num_gammas_begin2 / duration_begin2;
gamma_freq_sleep2 = num_gammas_sleep2 / duration_sleep2;

% Store the gamma frequencies in a single variable
gamma_frequencies = [gamma_freq_sleep1, gamma_freq_begin1, gamma_freq_intertrial1, gamma_freq_begin2, gamma_freq_sleep2];

% Display the results
disp('gamma Frequencies for each epoch:');
disp(gamma_frequencies);

% Store the gamma frequencies in a single variable
gamma_frequencies = struct(...
    'Sleep1', gamma_freq_sleep1, ...
    'Begin1', gamma_freq_begin1, ...
    'Intertrial1', gamma_freq_intertrial1, ...
    'Begin2', gamma_freq_begin2, ...
    'Sleep2', gamma_freq_sleep2);

%%  Calculates gamma durations and saves them as variables

% Assuming gamma.timestamps, sleep1_mask, begin1_mask, intertrial1_mask, begin2_mask, and sleep2_mask are defined

% Calculate gamma durations
gamma_start_times = gammas.timestamps(:, 1);
gamma_end_times = gammas.timestamps(:, 2);
gamma_durations = gamma_end_times - gamma_start_times;

% Create a new variable with start, end, and duration
gamma_info = [gamma_start_times, gamma_end_times, gamma_durations];

% Initialize structures to store gamma info for each time mask
gamma_info_sleep1 = [];
gamma_info_begin1 = [];
gamma_info_intertrial1 = [];
gamma_info_begin2 = [];
gamma_info_sleep2 = [];

% Assign gamma info to each mask
gamma_info_sleep1 = gamma_info(sleep1_mask == 1, :);
gamma_info_begin1 = gamma_info(begin1_mask == 1, :);
gamma_info_intertrial1 = gamma_info(intertrial1_mask == 1, :);
gamma_info_begin2 = gamma_info(begin2_mask == 1, :);
gamma_info_sleep2 = gamma_info(sleep2_mask == 1, :);

% Calculate average gamma duration for each mask
avg_gamma_duration_sleep1 = mean(gamma_info_sleep1(:, 3));
avg_gamma_duration_begin1 = mean(gamma_info_begin1(:, 3));
avg_gamma_duration_intertrial1 = mean(gamma_info_intertrial1(:, 3));
avg_gamma_duration_begin2 = mean(gamma_info_begin2(:, 3));
avg_gamma_duration_sleep2 = mean(gamma_info_sleep2(:, 3));

% Store results in a structure
gamma_stats.sleep1.avg_duration = avg_gamma_duration_sleep1;
gamma_stats.sleep1.info = gamma_info_sleep1;
gamma_stats.begin1.avg_duration = avg_gamma_duration_begin1;
gamma_stats.begin1.info = gamma_info_begin1;
gamma_stats.intertrial1.avg_duration = avg_gamma_duration_intertrial1;
gamma_stats.intertrial1.info = gamma_info_intertrial1;
gamma_stats.begin2.avg_duration = avg_gamma_duration_begin2;
gamma_stats.begin2.info = gamma_info_begin2;
gamma_stats.sleep2.avg_duration = avg_gamma_duration_sleep2;
gamma_stats.sleep2.info = gamma_info_sleep2;

% Display the average gamma durations
disp('Average gamma durations:');
disp(['Sleep1: ', num2str(avg_gamma_duration_sleep1)]);
disp(['Begin1: ', num2str(avg_gamma_duration_begin1)]);
disp(['Intertrial1: ', num2str(avg_gamma_duration_intertrial1)]);
disp(['Begin2: ', num2str(avg_gamma_duration_begin2)]);
disp(['Sleep2: ', num2str(avg_gamma_duration_sleep2)]);


%% 

% Save the variables containing the gamma info (start and end times, and
% frequencies per subsession
save('theta_data.mat', 'gamma_frequencies', 'gamma_stats');
%% 

% PLot gamma durations

% Create a cell array to store gamma durations for each mask
gamma_durations_all = {
    gamma_info_sleep1(:, 3), 'Sleep1';
    gamma_info_begin1(:, 3), 'Begin1';
    gamma_info_intertrial1(:, 3), 'Intertrial1';
    gamma_info_begin2(:, 3), 'Begin2';
    gamma_info_sleep2(:, 3), 'Sleep2';
};

% % Create dot plot
% figure;
% hold on;
% colors = lines(5); % 5 different colors
% for i = 1:size(gamma_durations_all, 1)
%     durations = gamma_durations_all{i, 1};
%     group = gamma_durations_all{i, 2};
%     scatter(repmat(i, size(durations)), durations, [], colors(i, :), 'filled');
% end
% hold off;
% 
% % Customize the plot
% xticks(1:5);
% xticklabels({'Sleep1', 'Begin1', 'Intertrial1', 'Begin2', 'Sleep2'});
% xlabel('Time Epoch');
% ylabel('gamma Duration (s)');
% title('gamma Durations for Different Time Epochs');
% grid on;


%% Plot gammas

% Define the sampling frequency (make sure to use the correct value)
Fs = 500; % Adjust this to the correct sampling rate of your downsampled LFP data

% % Parameters for bandpass filter
% bpFilt = designfilt('bandpassiir', 'FilterOrder', Fpass1, ...
%          'HalfPowerFrequency1', 2, 'HalfPowerFrequency2', Fpass2, ...
%          'SampleRate', Fs);

% % Apply bandpass filter to the LFP signal
% LFP_filtered = filtfilt(bpFilt, LFP);

LFP_filtered = signal;

% % Create a figure for the original LFP signal with gammas
% figure;
% hold on;
% plot(LFP_ts_from_0, LFP, 'k');
% for i = 1:size(gammas.timestamps, 1)
%     gamma_start = gammas.timestamps(i, 1);
%     gamma_end = gammas.timestamps(i, 2);
%     gamma_mask = (LFP_ts_from_0 >= gamma_start) & (LFP_ts_from_0 <= gamma_end);
%     plot(LFP_ts_from_0(gamma_mask), LFP(gamma_mask), 'r', 'LineWidth', 2);
% end
% xlabel('Time (s)');
% ylabel('LFP signal (uV)');
% title('Detected gammas in Original LFP Signal');
% hold off;
% 
% % Create a figure for the bandpass-filtered LFP signal with gammas
% figure;
% hold on;
% plot(LFP_ts_from_0, LFP_filtered, 'k');
% for i = 1:size(gammas.timestamps, 1)
%     gamma_start = gammas.timestamps(i, 1);
%     gamma_end = gammas.timestamps(i, 2);
%     gamma_mask = (LFP_ts_from_0 >= gamma_start) & (LFP_ts_from_0 <= gamma_end);
%     plot(LFP_ts_from_0(gamma_mask), LFP_filtered(gamma_mask), 'r', 'LineWidth', 2);
% end
% xlabel('Time (s)');
% ylabel('Bandpass-filtered LFP signal (uV)');
% title('Detected gammas in Bandpass-filtered (100-250 Hz) LFP Signal');
% hold off;

%% 

%% 

% Create a figure with three subplots
figure;

% First subplot: Bandpass-filtered LFP signal with gammas
subplot(3, 1, 1);
hold on;
plot(LFP_ts_from_0, LFP_filtered, 'k');
for i = 1:size(gammas.timestamps, 1)
    gamma_start = gammas.timestamps(i, 1);
    gamma_end = gammas.timestamps(i, 2);
    gamma_mask = (LFP_ts_from_0 >= gamma_start) & (LFP_ts_from_0 <= gamma_end);
    plot(LFP_ts_from_0(gamma_mask), LFP_filtered(gamma_mask), 'r', 'LineWidth', 2);
end
xlabel('Time (s)');
ylabel('Bandpass-filtered LFP signal (uV)');
ylim([-400, 400]);
xline(begin1, 'k', 'LineWidth', 2);
xline(endbegin1, 'k', 'LineWidth', 2);
xline(begin2, 'k', 'LineWidth', 2);
xline(endbegin2, 'k', 'LineWidth', 2);
title('Detected gammas in Bandpass-filtered (100-250 Hz) LFP Signal');
hold off;

% Second subplot: Normalized Squared Signal

%%  set bandpass filter params 
% Fs = 500;  % Sampling Frequency
% % Fs = 2048;
% Fstop1 = 1;      % First Stopband Frequency
% Fpass1 = 2;     % First Passband Frequency
% Fpass2 = 4;     % Second Passband Frequency
% Fstop2 = 5;     % Second Stopband Frequency
% 
% 
% % get FIR filter coefficients
% Hd = bpfirpm(Fs,Fstop1,Fpass1,Fpass2, Fstop2); % pre-designed FIR equigamma bandpass filter 
% %% get filtered lfp, rms and power of the lfp 
% % filtered signal
% signal = filtfilt(Hd.Numerator,1,LFP);
% frequency = Fs;
% % timestamps = xlfp0;
% % square signal
% squaredSignal = signal.^2;
% % get RMS power with moving mean for a winsize (in samples)
% winsize = 20;% 50/Fs = 10 ms  
% movRMSw = sqrt(movmean(squaredSignal, winsize));
% % normalized RMS power
% normalizedSquaredSignal  = zscore(movRMSw.^2); % zscore(squaredSignal);


subplot(3, 1, 2);
hold on;
plot(LFP_ts_from_0, normalizedSquaredSignal, 'b');
for i = 1:size(gammas.timestamps, 1)
    gamma_start = gammas.timestamps(i, 1);
    gamma_end = gammas.timestamps(i, 2);
    gamma_mask = (LFP_ts_from_0 >= gamma_start) & (LFP_ts_from_0 <= gamma_end);
    plot(LFP_ts_from_0(gamma_mask), normalizedSquaredSignal(gamma_mask), 'r', 'LineWidth', 2);
end
xlabel('Time (s)');
ylabel('Normalized Squared Signal');
title('Normalized Squared Signal');
xline(begin1, 'k', 'LineWidth', 2);
xline(endbegin1, 'k', 'LineWidth', 2);
xline(begin2, 'k', 'LineWidth', 2);
xline(endbegin2, 'k', 'LineWidth', 2);
hold off;


% Third subplot: Unfiltered LFP trace with gammas
subplot(3, 1, 3);
hold on;
plot(LFP_ts_from_0, LFP, 'k');
for i = 1:size(gammas.timestamps, 1)
    gamma_start = gammas.timestamps(i, 1);
    gamma_end = gammas.timestamps(i, 2);
    gamma_mask = (LFP_ts_from_0 >= gamma_start) & (LFP_ts_from_0 <= gamma_end);
    plot(LFP_ts_from_0(gamma_mask), LFP(gamma_mask), 'r', 'LineWidth', 2);
end
xlabel('Time (s)');
ylabel('Unfiltered LFP signal (uV)');
title('Detected gammas in Unfiltered LFP Signal');
xline(begin1, 'k', 'LineWidth', 2);
xline(endbegin1, 'k', 'LineWidth', 2);
xline(begin2, 'k', 'LineWidth', 2);
xline(endbegin2, 'k', 'LineWidth', 2);
hold off;


% Link the x-axes of both subplots
linkaxes(findall(gcf,'Type','axes'), 'x');

% Adjust the overall figure
sgtitle('LFP and Normalized Squared Signal with Detected gammas');

hold off;

savefig('epochs_theta.fig');

pause(1); % Wait for 20 seconds
close(gcf); % Close the current figure
end