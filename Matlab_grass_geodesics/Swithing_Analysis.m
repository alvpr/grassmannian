
clear ll
close all
clc
%% ================================================================
%  Truncated RRC pulse + ideal rectangular frequency-domain filter
%
%  1) Generate RRC pulse g(t)
%  2) Truncate it to [-T/2, T/2]
%  3) Normalize truncated pulse to unit energy: g_hat(t)
%  4) Apply ideal rectangular frequency-domain filter
%  5) Estimate filtering loss:
%
%     L_P = -10 log10( integral |g_hat_f(t)|^2 dt )
%
%  6) Estimate residual ISI using a matched filter to g_hat_f(t)
% ================================================================

%% Parameters

T     = 1;          % Symbol period
sps   = 512;        % Samples per symbol
Fs    = sps/T;      % Sampling frequency
dt    = 1/Fs;

alpha = 0.2;       % RRC roll-off factor

betaB = (1+alpha)/2;       % Normalized one-sided filter bandwidth: B_c T
Bc    = betaB/T;    % One-sided cutoff frequency

span  = 16;         % RRC generation span in symbols

padFactor = 32;     % Zero-padding factor for ideal filtering

Kisi = 100;           % Number of nearest ISI terms on each side

%% Time axis for original pulse

t = (-span*T/2 : dt : span*T/2-dt);
N = length(t);

%% Generate RRC pulse g(t)

g = rrc_pulse(t, T, alpha);

%% Switch truncation and normalization

w = double(abs(t) <= T/2);

g_hat = g .* w;

E_before = sum(abs(g_hat).^2)*dt;
g_hat = g_hat / sqrt(E_before);

E_norm = sum(abs(g_hat).^2)*dt;

fprintf('\n==================== NORMALIZATION ====================\n');
fprintf('Energy of g_hat before filtering = %.12f\n', E_norm);

%% Ideal rectangular frequency-domain filtering
%
% H(f) = 1, |f| <= Bc
%      = 0, otherwise
%
% The zero-padding is used to reduce circular-convolution artifacts.

Np = padFactor*N;

g_pad = zeros(1, Np);

startIdx = floor((Np - N)/2) + 1;
g_pad(startIdx:startIdx+N-1) = g_hat;

t_pad = ((0:Np-1) - Np/2)*dt;
f_pad = (-Np/2:Np/2-1)*(Fs/Np);

H = double(abs(f_pad) <= Bc);

G_pad  = fftshift(fft(g_pad));
Gf_pad = G_pad .* H;

g_f_pad = real(ifft(ifftshift(Gf_pad)));

%% Filtering loss

E_after = sum(abs(g_f_pad).^2)*dt;

L_P_dB = -10*log10(E_after);

fprintf('\n==================== FILTERING LOSS ====================\n');
fprintf('Energy after filtering = %.12f\n', E_after);
fprintf('Filtering loss L_P     = %.6f dB\n', L_P_dB);

%% In-window energy after filtering
%
% This is not the true filter loss.
% It measures how much of the filtered pulse energy remains inside
% the original switch interval [-T/2, T/2].

idxWindow = abs(t_pad) <= T/2;

E_in_window = sum(abs(g_f_pad(idxWindow)).^2)*dt;
L_window_dB = -10*log10(E_in_window);

%% Matched-filter ISI estimate using g_hat_f(t)
%
% d_k = int g_hat_f(t-kT) g_hat_f^*(t) dt / int |g_hat_f(t)|^2 dt
%
% rho_ISI approx 2 sum_{k=1}^{Kisi} |d_k|^2

kVals = -Kisi:Kisi;
d = zeros(size(kVals));

for ii = 1:length(kVals)
    k = kVals(ii);

    shifted = interp1(t_pad, g_f_pad, t_pad - k*T, 'linear', 0);

    d(ii) = sum(shifted .* conj(g_f_pad))*dt / E_after;
end

idx0 = find(kVals == 0);
d0 = d(idx0);

rho_ISI = 2*sum(abs(d(kVals > 0)).^2);
rho_ISI_dB = 10*log10(rho_ISI + eps);

fprintf('\n==================== MATCHED-FILTER ISI ================\n');
fprintf('Desired normalized tap d_0 = %.12f\n', real(d0));
fprintf('rho_ISI using +/- %d symbols = %.6e\n', Kisi, rho_ISI);
fprintf('rho_ISI                     = %.6f dB\n', rho_ISI_dB);

% fprintf('\nISI taps:\n');
% fprintf('k\tRe{d_k}\t\tAbs{d_k}\n');
% for ii = 1:length(kVals)
%     fprintf('%+d\t%.6e\t%.6e\n', ...
%         kVals(ii), real(d(ii)), abs(d(ii)));
% end

%% Spectra for plotting

Nfft = Np;
f = f_pad;

G_plot  = G_pad;
Gf_plot = Gf_pad;

eps_dB = 1e-14;

%% Plot: time-domain pulse before and after filtering

figure;
plot(t_pad/T, g_f_pad, 'LineWidth', 1.4); hold on;
plot(t/T, g_hat, '--', 'LineWidth', 1.2);
xline(-0.5, ':', 'HandleVisibility', 'off');
xline( 0.5, ':', 'HandleVisibility', 'off');
grid on;
xlabel('t/T');
ylabel('Amplitude');
title('Truncated RRC Before and After Ideal Rectangular Filtering');
legend({'$\hat{g}_f(t)$', '$\hat{g}(t)$'}, ...
       'Interpreter', 'latex', ...
       'Location', 'Best');
xlim([-6 6]);

%% Plot: zoomed time-domain pulse

figure;
plot(t_pad/T, g_f_pad, 'LineWidth', 1.4); hold on;
plot(t/T, g_hat, '--', 'LineWidth', 1.2);
xline(-0.5, ':', 'HandleVisibility', 'off');
xline( 0.5, ':', 'HandleVisibility', 'off');
grid on;
xlabel('t/T');
ylabel('Amplitude');
title('Zoomed Time-Domain Pulse');
legend({'$\hat{g}_f(t)$', '$\hat{g}(t)$'}, ...
       'Interpreter', 'latex', ...
       'Location', 'Best');
xlim([-1.5 1.5]);

%% Plot: spectrum before and after filtering

figure;
plot(f*T, 20*log10(abs(G_plot)/max(abs(G_plot)) + eps_dB), ...
     'LineWidth', 1.2); hold on;
plot(f*T, 20*log10(abs(Gf_plot)/max(abs(G_plot)) + eps_dB), ...
     'LineWidth', 1.2);
xline(betaB, '--', 'HandleVisibility', 'off');
xline(-betaB, '--', 'HandleVisibility', 'off');
grid on;
xlabel('fT');
ylabel('Magnitude [dB]');
title('Spectrum Before and After Ideal Rectangular Filtering');
legend({'$\hat{G}(f)$', '$\hat{G}_f(f)$'}, ...
       'Interpreter', 'latex', ...
       'Location', 'Best');
ylim([-120 5]);
xlim([-5 5]);

%% Plot: ideal rectangular filter response

figure;
plot(f*T, H, 'LineWidth', 1.4);
grid on;
xlabel('fT');
ylabel('H(f)');
title('Ideal Rectangular Frequency Response');
xlim([-2 2]);
ylim([-0.1 1.1]);

%% Plot: matched-filter ISI taps

figure;
stem(kVals, abs(d), 'filled', 'LineWidth', 1.3);
grid on;
xlabel('Symbol-spaced delay k');
ylabel('|d_k|');
title('Matched-Filter ISI Taps');
xlim([min(kVals)-1 max(kVals)+1]);

%% ================================================================
%  Local function: RRC pulse
% ================================================================

function p = rrc_pulse(t, T, alpha)
% Root-raised-cosine pulse.
%
% alpha: roll-off factor
% T:     symbol period
%
% The pulse is generated in continuous-time form and sampled on t.

    x = t/T;
    p = zeros(size(x));

    if alpha == 0
        p = sinc(x) / sqrt(T);
        return;
    end

    for n = 1:length(x)

        xn = x(n);

        if abs(xn) < 1e-12

            p(n) = (1 + alpha*(4/pi - 1)) / sqrt(T);

        elseif abs(abs(xn) - 1/(4*alpha)) < 1e-8

            p(n) = (alpha/sqrt(2*T)) * ...
                   ((1 + 2/pi)*sin(pi/(4*alpha)) + ...
                    (1 - 2/pi)*cos(pi/(4*alpha)));

        else

            numerator = sin(pi*xn*(1-alpha)) + ...
                        4*alpha*xn*cos(pi*xn*(1+alpha));

            denominator = pi*xn*(1 - (4*alpha*xn)^2);

            p(n) = numerator / denominator / sqrt(T);

        end
    end
end