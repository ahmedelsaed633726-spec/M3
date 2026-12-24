clc; clear; close all;

%% ===== Part 0: Load and clip =====
[x0, fs0] = audioread('5-179865-A-43.wav');
x0 = x0(:,1);                        % one channel
fs = 8000;
x8 = resample(x0, fs, fs0);          % resample to 8000 Hz
x  = x8(1*fs+1 : 5*fs);              % clip from 1 s to 5 s
t  = (0:length(x)-1)'/fs;

plot(t, x);
xlabel('Time (s)'); ylabel('Amplitude');
xlim([0.5 1.5]);
%% 1) التردد الاساسي
seg0 = x(6401:9600);                 % من 0.8 ثانية لـ 1.2 ثانية
Y = abs(fft(seg0));
fr = (0:length(seg0)-1)'*fs/length(seg0);
figure;
plot(fr(1:end/2), Y(1:end/2));
xlabel('Frequency (Hz)'); ylabel('|Y|');
xlim([0 2000]); grid on;
%% 2) نقص قطعة = عدد صحيح من الدورات
f0 = 132.5;
nP = max(1, round(0.05*f0));          % عدد الدورات في حوالي 0.05 ثانية
N  = round(nP*fs/f0);                 % عدد العينات
T  = N/fs;                            % طول القطعة (ثانية) = الفترة
w0 = 2*pi/T;
i0 = 6401;                            % بداية القطعة (0.8 ثانية)
seg = x(i0:i0+N);
tt  = (0:N)'/fs;
fprintf('nP = %d, T = %.4f s\n', nP, T);
figure; plot(tt, seg);
xlabel('Time (s)'); ylabel('Amplitude');
%% 3) معاملات Fourier بـ trapz
nmax = 200;
a0 = (2/T)*trapz(tt, seg);
an = zeros(nmax,1);
bn = zeros(nmax,1);
for n = 1:nmax
    an(n) = (2/T)*trapz(tt, seg.*cos(n*w0*tt));
    bn(n) = (2/T)*trapz(tt, seg.*sin(n*w0*tt));
end
An   = sqrt(an.^2 + bn.^2);
phin = atan2(-bn, an);
figure; stem(1:nmax, An);
xlabel('n'); ylabel('A_n'); grid on;
%% 4) اعادة البناء
figure;
Ns = [5 10 50 200];
for j = 1:4
    xr = (a0/2)*ones(size(tt));
    for n = 1:Ns(j)
        xr = xr + an(n)*cos(n*w0*tt) + bn(n)*sin(n*w0*tt);
    end
    subplot(2,2,j);
    plot(tt, seg, 'b', tt, xr, 'r--');
    title(['N = ' num2str(Ns(j))]);
    xlabel('Time (s)'); ylabel('Amplitude');
end
%% 5) Shifted segment (for the interpretation paragraph)
shift = round(N/5);
i1 = i0 + shift;
seg2 = x(i1:i1+N);
an2 = zeros(nmax,1);
bn2 = zeros(nmax,1);
for n = 1:nmax
    an2(n) = (2/T)*trapz(tt, seg2.*cos(n*w0*tt));
    bn2(n) = (2/T)*trapz(tt, seg2.*sin(n*w0*tt));
end
An2   = sqrt(an2.^2 + bn2.^2);
phin2 = atan2(-bn2, an2);
idx = nP*(1:3);
fprintf('   A_orig    A_shift   phi_orig  phi_shift\n');
disp([An(idx) An2(idx) phin(idx) phin2(idx)]);

%% ===== Part 2: Fourier transform =====
% 6) X(f) using trapz inside a for loop (no fft), f = 0:5:4000 Hz
f  = 0:5:4000;
Xt = zeros(1, length(f));
tic
for k = 1:length(f)
    Xt(k) = trapz(t, x .* exp(-1j*2*pi*f(k)*t));
end
time_trapz = toc;

% 7) The same spectrum using fft (multiplied by 1/fs to match the integral)
tic
Xfft = fft(x)/fs;
time_fft = toc;
Xf5 = Xfft(1:20:16001);          % same 5 Hz grid (bin spacing is 0.25 Hz)

% 8) Plot both on one figure and mark the harmonics
figure;
plot(f, abs(Xt), 'b', 'LineWidth', 1.5); hold on;
plot(f, abs(Xf5), 'r--');
fh = 500;   % spacing between the tall peaks
for k = 1:7
    xline(k*fh, ':k');
end
xlabel('Frequency (Hz)'); ylabel('|X(f)|');
legend('trapz', 'fft');
xlim([0 4000]); grid on;
title('Spectrum using trapz and fft (dotted lines = harmonics of f0)');

% 9) Difference and speed
max_diff = max(abs(Xt(:) - Xf5(:)));
fprintf('Max difference = %.3e (relative %.3e)\n', max_diff, max_diff/max(abs(Xt)));
fprintf('Time trapz = %.3f s, time fft = %.5f s\n', time_trapz, time_fft);

%% 10) Save all figures as PNG
names = {'fig_clip','fig_f0','fig_segment','fig_stem','fig_recon','fig_spectrum'};
for k = 1:6
    exportgraphics(figure(k), [names{k} '.png'], 'Resolution', 300);
end
%% ===== Part 3: Filtering =====
rng(1);                                   % عشان نفس الضوضاء تطلع كل مرة
clean = x;                                % الصوت الأصلي
noisy = clean + 0.1*randn(size(clean));   % نضيف white noise

fc = 3100;                                % قطع الـ low-pass (Hz)
Nx = length(clean);                       % عدد العينات
fq = (0:Nx-1)'*fs/Nx;                     % محور التردد بتاع fft
fsym = min(fq, fs - fq);                  % بيخلي التردد متماثل (f و -f)
H = double(fsym <= fc);                   % 1 للترددات المسموحة، 0 للباقي

y = real(ifft(fft(noisy).*H));            % نفلتر ونرجع للزمن

snr_fn = @(s) 10*log10(sum(clean.^2)/sum((s-clean).^2));
snr_before = snr_fn(noisy);
snr_after  = snr_fn(y);
fprintf('SNR before = %.2f dB, after = %.2f dB\n', snr_before, snr_after);

figure;
subplot(3,1,1); plot(t, clean); title('Clean');
subplot(3,1,2); plot(t, noisy); title('Noisy');
subplot(3,1,3); plot(t, y);     title('Filtered');
xlabel('Time (s)');

sound(noisy, fs); pause(5);               % اسمعي الأول المشوش
sound(y, fs);
%% ===== Part 4: Compression =====
X = fft(x);                               % طيف الصوت
sortedMag = sort(abs(X), 'descend');      % القيم من الأكبر للأصغر

Ks  = [10 20 50 100 200 500 1000 2000];
err = zeros(size(Ks));
for j = 1:length(Ks)
    thr = sortedMag(Ks(j));               % العتبة = القيمة رقم K
    Xk  = X .* (abs(X) >= thr);           % نحتفظ بالأكبر ونصفّر الباقي
    xk  = real(ifft(Xk));                 % نرجع للزمن
    err(j) = norm(x - xk)/norm(x);        % الخطأ النسبي
end

figure;
semilogx(Ks, err, 'o-'); grid on;
xlabel('K'); ylabel('Relative error');

Kbest = 500;                              % غيّريه بعد ما تسمعي
thr = sortedMag(Kbest);
xk  = real(ifft(X .* (abs(X) >= thr)));
sound(xk, fs);
fprintf('Compression ratio = %d / %d = %.1f\n', Nx, Kbest, Nx/Kbest);
exportgraphics(figure(7), 'fig_filter.png', 'Resolution', 300);
exportgraphics(figure(8), 'fig_error.png',  'Resolution', 300);