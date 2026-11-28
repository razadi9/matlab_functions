function spec = funSpectrogram(x, fs, window, noverlap, nfft, fRange)
% FUNSPECTROGRAM Calculate trial-wise power spectrograms using the
% short-time Fourier transform (STFT).
%
%   Inputs:
%       x        - Signal matrix (time points x trials).
%       fs       - Sampling frequency in Hz (default: 1000).
%       window   - Window length in samples (default: 100).
%       noverlap - Number of overlapping samples (default: 90%).
%       nfft     - FFT length (default: max(256,2^nextpow2(window))).
%       fRange   - Frequency range in Hz (default: [2 150]).
%
%   Outputs:
%       spec.P           - Power spectral density
%                          (frequencies x time bins x trials).
%       spec.f           - Frequency vector in Hz.
%       spec.t           - Window center times in seconds.
%       spec.INonOverlap - Logical indices of non-overlapping windows.
%       spec.fs          - Sampling frequency in Hz.
%       spec.window      - Window length in samples.
%       spec.noverlap    - Number of overlapping samples.
%       spec.nfft        - FFT length.
%       spec.fRange      - Requested frequency range in Hz.
%       spec.nStep       - Step size in samples.
%
%   Examples:
%       spec = funSpectrogram(lfp);
%       spec = funSpectrogram(lfp,1000,100,90,256,[2 150]);
%       P = spec.P(:,spec.INonOverlap,:);
%
%   Notes:
%       Spectral power is stored in single precision to reduce
%       memory and storage requirements.
%       No baseline normalization is applied.
%       Time is relative to the beginning of the input signal.
%       Non-overlapping windows may have gaps if the window length
%       is not divisible by the step size.
%       Increasing nfft improves frequency sampling but does not
%       improve the intrinsic frequency resolution.
%
%   Author: Reza Azadi
%   Created: 2026-11-28

%% Default parameters
if nargin < 2
    fs = 1000;
end

if nargin < 3
    window = 100;
end

if nargin < 4
    noverlap = min(round(window*0.9),window-1);
end

if nargin < 5
    nfft = max(256,2^nextpow2(window));
end

if nargin < 6
    fRange = [2 150];
end

%% Initialize variables
nTrials = size(x,2);

% Calculate the first trial to determine output dimensions
[~,f,t,P] = spectrogram(x(:,1),window,noverlap,nfft,fs);

% Select frequencies of interest
Ifreq = f >= fRange(1) & f <= fRange(2);
f = f(Ifreq);

% Preallocate power spectrograms in single precision
specPower = nan(numel(f),numel(t),nTrials,'single');
specPower(:,:,1) = single(P(Ifreq,:));

%% Calculate spectrograms
for iTrial = 2:nTrials

    [~,~,~,P] = spectrogram(x(:,iTrial), ...
        window,noverlap,nfft,fs);

    specPower(:,:,iTrial) = single(P(Ifreq,:));

end

%% Identify non-overlapping windows
nStep = window - noverlap;
nSkip = ceil(window/nStep);

INonOverlap = false(size(t));
INonOverlap(1:nSkip:end) = true;

%% Store spectrogram data
spec.P = specPower;
spec.f = f;
spec.t = t;
spec.INonOverlap = INonOverlap;

%% Store metadata
spec.fs = fs;
spec.window = window;
spec.noverlap = noverlap;
spec.nfft = nfft;
spec.fRange = fRange;
spec.nStep = nStep;

end