% Quarter-Wavelength Transmission Line S-Parameter Analysis

% SETUP
fcen = 2.4e9; % Center frequency (Hz)
range = 0.5; % Decimal range around center frequency (e.g., 0.5 for ±50%)
numFreq = 1000; % Number of frequency points
eps_r = 1.0; % Relative permittivity
c0 = 3.0e8; % Speed of light in a vaccuum (m/s)

fmin = fcen - range * fcen;
fmax = fcen + range * fcen;
v_phase = c0 / sqrt(eps_r);
tLength = v_phase / (4 * fcen); % Quarter-wavelength at center frequency

tLineData = zeros(2, 2, numFreq);
freqRange = linspace(fmin, fmax, numFreq);

% MAIN
for idx = 1:numFreq
    tLineSResponse = sMatrix(calculateTheta(freqRange(idx), v_phase, tLength));
    tLineData(:, :, idx) = tLineSResponse;
end

% ANALYSIS
s12_mag_dB = 20 * log10(abs(squeeze(tLineData(1, 2, :))));
s12_phase_deg = unwrap(angle(squeeze(tLineData(1, 2, :)))) * (180 / pi);
figure(1);
plot(freqRange, s12_mag_dB);
ylim([0, 1]);
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
title('S12 Magnitude');
grid on;
figure(2);
plot(freqRange, s12_phase_deg);
xlabel('Frequency (Hz)');
ylabel('Phase (degrees)');
title('S12 Phase');
grid on;

s12_at_fcen = interp1(freqRange, squeeze(tLineData(1, 2, :)), fcen);
fprintf('S12 at center frequency (%.2f GHz): %.4f + j%.4f\n', fcen/1e9, real(s12_at_fcen), imag(s12_at_fcen));

% FUNCTIONS
function theta = calculateTheta(freq, v_phase, tLength)
    wavelength = v_phase / freq;
    theta = (2 * pi * tLength) / wavelength;
end

function tLineS = sMatrix(electricalLength)
    s11 = 0;
    s12 = exp(-1j * electricalLength); % s12 = s21
    s22 = 0;
    tLineS = [s11, s12; s12, s22];
end