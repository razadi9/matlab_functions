function spec = funSpectrogram(x, fs, window, noverlap, nfft, tOnset, fRange)

if nargin < 2
    fs = 1000;
end
if nargin < 3
    window = 100;
end
if nargin < 4
    noverlap = round(window*0.9);
end
if nargin < 5
    nfft = max(256,2^nextpow2(window));
end
if nargin < 6
    tOnset = 0.2;
end
if nargin < 7
    fRange = [2 150];
end

nTrials = size(x,2);

[~,f,t,P] = spectrogram(x(:,1),window,noverlap,nfft,fs);

Ifreq = f >= fRange(1) & f <= fRange(2);

f = f(Ifreq);
t = t - tOnset;

specPower = nan(numel(f),numel(t),nTrials,'single');
specPower(:,:,1) = single(P(Ifreq,:));

for iTrial = 2:nTrials

    [~,~,~,P] = spectrogram(x(:,iTrial), ...
        window,noverlap,nfft,fs);

    specPower(:,:,iTrial) = single(P(Ifreq,:));

end

nStep = window - noverlap;
nSkip = ceil(window/nStep);

INonOverlap = false(size(t));
INonOverlap(1:nSkip:end) = true;

spec.P = specPower;
spec.f = f;
spec.t = t;
spec.INonOverlap = INonOverlap;

spec.fs = fs;
spec.window = window;
spec.noverlap = noverlap;
spec.nfft = nfft;

end