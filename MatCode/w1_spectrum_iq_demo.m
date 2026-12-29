%% w1_spectrum_iq_demo.m
% 第 01 周唯一动手交付物 | 对应《第1周MATLAB信号处理与频谱IQ基础_学习清单.md》
% 运行: 整份 F5，或用 %% 分节后 Ctrl+Enter 逐节跑
% 依赖: MATLAB + Signal Processing Toolbox (rectwin/hann/hamming/blackman/hilbert/periodogram/pwelch/pow2db)
% 口径: 全部列向量; 横轴 MHz; 纵轴 dB; 双边谱必 fftshift 且除 N
% 验收: IRR 理论/近似/实测三项应落在 23.5~24.0 dB; 镜像峰比主峰低约 24 dB
% 说明: 主体刻意不加注释, 供自行逐行补写理解; 仅 WRONG/RIGHT 处保留标签

clear; clc; close all;
try
    rng(20261228);
catch
    rand('state', 20261228);
    randn('state', 20261228);
end

%% 0 参数与信号源
fs = 20e6;
N  = 1024;
t  = (0:N-1)'/fs; % Ts = 1/fs (采样间隔)   提前定义fs 时间根据fs 来界定时间
df = fs/N; % df 一个bin的宽度（频率格点的间距）
f  = (-N/2:N/2-1)'*df;

% （整 bin 看幅值与标定，偏 bin 看泄漏与补零）
% 102 154 整数bin 信号落在 DFT 格点上 周期整、谱峰干净、不泄漏。
k1 = 102;
k2 = 154;
% 
f_bin1 = k1*df;
f_bin2 = k2*df;
% 偏移 bin：非整周期截断 → 能量散到所有 bin → 泄漏
f_off1 = 102.4*df;
f_off2 = 154.6*df;
noise_amp = 0.02;
% 构建3个信号 x-bin x-off x-cpx 
x_bin = cos(2*pi*f_bin1*t) + 0.7*cos(2*pi*f_bin2*t) + noise_amp*randn(N,1);
x_off = cos(2*pi*f_off1*t) + 0.7*cos(2*pi*f_off2*t) + noise_amp*randn(N,1);
x_cpx = exp(1j*2*pi*f_bin1*t) + 0.7*exp(1j*2*pi*f_bin2*t) ...
        + noise_amp*(randn(N,1) + 1j*randn(N,1))/sqrt(2);

%% 1 双边功率谱: 实信号 vs 复信号
Y_bin = fftshift(fft(x_bin))/N;
Y_cpx = fftshift(fft(x_cpx))/N;
P_bin = pow2db(abs(Y_bin).^2 + realmin);
P_cpx = pow2db(abs(Y_cpx).^2 + realmin);

figure('Name','W1-1  two-sided power spectrum');
subplot(2,1,1);
plot(f/1e6, P_bin, 'LineWidth', 1);
xlabel('Frequency (MHz)'); ylabel('Power (dB)'); grid on;
title('Real signal: X(f) = X^*(-f)'); legend('real');
subplot(2,1,2);
plot(f/1e6, P_cpx, 'LineWidth', 1);
xlabel('Frequency (MHz)'); ylabel('Power (dB)'); grid on;
title('Complex baseband: +f and -f independent'); legend('complex');

%% 2 频谱泄漏与四窗
win   = {rectwin(N), hann(N), hamming(N), blackman(N)};
wname = {'Rectwin','Hann','Hamming','Blackman'};

figure('Name','W1-2  leakage of four windows');
for k = 1:4
    w = win{k};
    X = fftshift(fft(x_off .* w))/(N*mean(w));
    subplot(2,2,k);
    plot(f/1e6, pow2db(abs(X).^2 + realmin), 'LineWidth', 1);
    xlabel('Frequency (MHz)'); ylabel('Power (dB)'); grid on;
    title(wname{k}); legend(wname{k});
    xlim([0 6]); ylim([-100 0]);
end
%%
x_weak = cos(2*pi*f_off1*t) + 0.01*cos(2*pi*(f_off1+6*df)*t);
figure('Name','W1-3  weak tone next to strong tone');
for k = [1 4]
    w = win{k};
    X = fftshift(fft(x_weak .* w))/(N*mean(w));
    plot(f/1e6, pow2db(abs(X).^2 + realmin), 'DisplayName', wname{k});
    hold on;
end
xlabel('Frequency (MHz)'); ylabel('Power (dB)'); grid on;
title('weak tone 1/100 at +6 bins'); legend('show');
xlim([1.5 3.5]); ylim([-110 0]); hold off;

%% 3 加窗幅值修正 (错误版 / 修正版)
w = hann(N);
% WRONG
X_wrong = fftshift(fft(x_bin .* w))/N;  
% RIGHT
X_right = fftshift(fft(x_bin .* w))/(N*mean(w));
peak_wrong = 2*max(abs(X_wrong)); % 实测 0.4985
peak_right = 2*max(abs(X_right)); % 实测 0.9981

%% 4 补零
Nz = 8*N;
fz = (-Nz/2:Nz/2-1)'*(fs/Nz);
Yz = fftshift(fft(x_bin, Nz))/N;

figure('Name','W1-4  zero padding = frequency interpolation');
plot(f/1e6, P_bin, 'o', 'MarkerSize', 3, 'DisplayName', 'N=1024');
hold on;
plot(fz/1e6, pow2db(abs(Yz).^2 + realmin), 'DisplayName', 'Nfft=8192');
xlabel('Frequency (MHz)'); ylabel('Power (dB)'); grid on;
title('denser grid, same physical resolution 1/T'); legend('show');
xlim([1.7 2.3]); hold off;

%% 5 周期图 vs Welch
[Pper, fper] = periodogram(x_bin, [], [], fs, 'power');
L = 256;
[Pwel, fwel] = pwelch(x_bin, hamming(L), L/2, 1024, fs, 'power');

figure('Name','W1-5  periodogram vs Welch');
plot(fper/1e6, pow2db(Pper + realmin), 'DisplayName', 'periodogram');
hold on;
plot(fwel/1e6, pow2db(Pwel + realmin), 'LineWidth', 1.5, 'DisplayName', 'pwelch hamming(256), 50% overlap');
xlabel('Frequency (MHz)'); ylabel('Power (dB)'); grid on;
title('both ''power'' option: same unit'); legend('show'); hold off;

%% 6 Hilbert / 解析信号 / I/Q 复基带
fc = 300*df;
x_bp = cos(2*pi*fc*t) + 0.5*cos(2*pi*(fc+3*df)*t) + noise_amp*randn(N,1);
z    = hilbert(x_bp);
I    = real(z);
Q    = imag(z);
x_bb = z .* exp(-1j*2*pi*fc*t);

Y_bp = fftshift(fft(x_bp))/N; % 新网格: 格距缩小 8 倍
Y_an = fftshift(fft(z))/N; % ← 注意: 除的是 N, 不是 Nz!
neg  = f < 0;
P_neg_real = sum(abs(Y_bp(neg)).^2);
P_neg_an   = sum(abs(Y_an(neg)).^2);
suppression_dB = 10*log10((P_neg_real + realmin)/(P_neg_an + realmin));

figure('Name','W1-6  analytic signal and I/Q');
subplot(2,1,1);
plot(f/1e6, pow2db(abs(Y_bp).^2 + realmin), 'DisplayName', 'real bandpass');
hold on;
plot(f/1e6, pow2db(abs(Y_an).^2 + realmin), 'DisplayName', 'analytic');
xlabel('Frequency (MHz)'); ylabel('Power (dB)'); grid on;
title('negative-frequency half removed'); legend('show'); hold off;
subplot(2,1,2);
plot(t(1:80)*1e6, I(1:80), 'DisplayName', 'I');
hold on;
plot(t(1:80)*1e6, Q(1:80), 'DisplayName', 'Q');
xlabel('Time (us)'); ylabel('Amplitude'); grid on;
title('I = real(z), Q = imag(z)'); legend('show'); hold off;

%% 7 I/Q 不平衡与镜像
eps_amp = 0.10;
phi_err = 5*pi/180;
g  = 1 + eps_amp;
mu = (1 + g*exp(-1j*phi_err))/2;
nu = (1 - g*exp( 1j*phi_err))/2;

z0    = exp(1j*2*pi*f_bin1*t);
r_imb = mu*z0 + nu*conj(z0);
Y_imb = fftshift(fft(r_imb))/N;
P_imb = pow2db(abs(Y_imb).^2 + realmin);

idx_sig = N/2 + k1 + 1;
idx_img = N/2 - k1 + 1;
IRR_meas   = P_imb(idx_sig) - P_imb(idx_img);
IRR_exact  = 10*log10(abs(mu)^2/abs(nu)^2);
IRR_approx = 10*log10(4/(eps_amp^2 + phi_err^2));

figure('Name','W1-7  I/Q imbalance image');
subplot(2,1,1);
plot(f/1e6, abs(Y_imb));
xlabel('Frequency (MHz)'); ylabel('|Y|'); grid on;
title('linear axis: image invisible'); legend('impaired IQ');
subplot(2,1,2);
plot(f/1e6, P_imb, 'LineWidth', 1);
xlabel('Frequency (MHz)'); ylabel('Power (dB)'); grid on;
title(sprintf('dB axis: measured IRR = %.2f dB', IRR_meas));
legend('impaired IQ');

%% 8 数值验收
fprintf('\n===== W1 acceptance =====\n');
fprintf('df = fs/N            = %.6f MHz\n', df/1e6);
fprintf('zero-pad grid        = %.6f MHz  (physical resolution still %.6f MHz)\n', fs/Nz/1e6, df/1e6);
fprintf('CG(hann)             = %.4f\n', mean(w));
fprintf('peak WRONG / RIGHT   = %.4f / %.4f   (target 1.0000)\n', peak_wrong, peak_right);
fprintf('analytic neg-band suppression = %.1f dB\n', suppression_dB);
fprintf('mu                   = %.6f %+.6fj\n', real(mu), imag(mu));
fprintf('nu                   = %.6f %+.6fj\n', real(nu), imag(nu));
fprintf('IRR exact / approx / measured = %.2f / %.2f / %.2f dB\n', IRR_exact, IRR_approx, IRR_meas);
if exist('enbw','file') == 2
    for k = 1:4
        fprintf('ENBW(%s) = %.3f bins\n', wname{k}, enbw(win{k}));
    end
end
fprintf('=========================\n');
