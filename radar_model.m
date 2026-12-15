%% ИНТЕГРИРОВАННАЯ МОДЕЛЬ: ФАЗОКОДОВАЯ 3D РЛС + СОПРОВОЖДЕНИЕ
% РЛС формирует и передает пачку фазокодовых импульсов на каждом цикле
% обновления трассы. Эхо рассчитывается по текущему 3D-положению и скорости
% цели. Дальность и радиальная скорость извлекаются из принятого waveform.
% Азимут/угол места поступают от отдельного идеализированного угломерного
% канала (антенная решетка/моноимпульс), поскольку исходная РЛС одноканальная.
%
% Алгоритмы: Alpha-Beta, KF, EKF, IMM, Singer KF, AKF.
% MATLAB R2016b+ (скрипт с локальными функциями).

clear; clc; close all;
rng(12);

%% 1. ПАРАМЕТРЫ РАДИОЛОКАТОРА И ЭКСПЕРИМЕНТА
c = 299792458;
kB = 1.380649e-23;
fc = 10e9;
lambda = c/fc;

radarPosition = [0;0;0];
maxRange = 2000;
targetSize = 0.4;                 % Справочный размер; не используется для расчета ЭПР
sigmaRCS = 0.01;                  % Заданная ЭПР цели, м^2

% Фазокодовый сигнал
Pt = 1e3;
Gt_dB = 30; Gr_dB = 30;
Ltx_dB = 2; Lrx_dB = 3;
chipTime = 100e-9;
codeType = 'barker13';
codeLengthM = 5;

% Пачка импульсов
PRF = 20e3;
numPulses = 128;
PRI = 1/PRF;
Fs = 20e6;
maxRange = 2000;

% Переключение
switchTime = 100e-9;

% Приемник
T0 = 290;
NF_dB = 4;
noiseBandwidth = Fs;
Pfa = 1e-5;

% Частота обновления трассы. На каждом таком цикле РЛС передает CPI из 128 импульсов.
dt = 0.1;
simulationTime = 12;
time = 0:dt:simulationTime;
K = numel(time);

useDoppler = true;

%% 2. ФОРМИРОВАНИЕ ФАЗОКОДОВОГО ИМПУЛЬСА
switch lower(codeType)
    case 'barker13'
        code = [1 1 1 1 1 -1 -1 1 1 -1 1 -1 1];
    case 'mseq'
        code = makeMSequence(codeLengthM);
    otherwise
        error('Неизвестный тип кода. Используйте barker13 или mseq.');
end

Nchips = numel(code);
samplesPerChip = round(chipTime*Fs);
chipTimeActual = samplesPerChip/Fs;
pulseDuration = Nchips*chipTimeActual;
txPulse = repelem(complex(code),samplesPerChip);
txPulse = sqrt(Pt)*txPulse(:);
NsPulse = numel(txPulse);
blankTime   = pulseDuration + switchTime;   % НОВОЕ
blankSamples = ceil(blankTime * Fs);        % НОВОЕ
blankRange   = c * blankTime / 2;           % НОВОЕ
NsPRI = round(PRI*Fs);
PRIactual = NsPRI/Fs;
if NsPulse >= NsPRI
    error('Длительность импульса должна быть меньше PRI.');
end
rangeResolution = c*chipTimeActual/2;
unambiguousRange = c*PRIactual/2;
processingMaxRange = min(maxRange,unambiguousRange);

Gt = 10^(Gt_dB/10); Gr = 10^(Gr_dB/10);
Ltotal = 10^(Ltx_dB/10)*10^(Lrx_dB/10);
NF = 10^(NF_dB/10);
noisePowerComplex = kB*T0*NF*noiseBandwidth;
matchedFilter = conj(flipud(txPulse));
pulseEnergy = sum(abs(txPulse).^2);
noiseVarianceMF = noisePowerComplex*pulseEnergy;

%% 3. ИСТИННАЯ ТРАЕКТОРИЯ ЦЕЛИ В 3D (СЦЕНАРИЙ ИЗ ВТОРОЙ ПРОГРАММЫ)
xTrue = zeros(9,K);
xTrue(1:3,1) = [1500;0;100];
xTrue(4:6,1) = [-95;25;5];

for k = 2:K
    tMid = time(k-1);
    a = [0;0;0];
    if tMid >= 3 && tMid < 6
        a = [0;4;0];
    elseif tMid >= 6 && tMid < 8.5
        a = [0;-2;3];
    elseif tMid >= 8.5
        a = [1.5;0;-1.5];
    end
    p = xTrue(1:3,k-1);
    v = xTrue(4:6,k-1);
    xTrue(1:3,k) = p + v*dt + 0.5*a*dt^2;
    xTrue(4:6,k) = v + a*dt;
    xTrue(7:9,k) = a;
end

% Истинные сферические параметры: [дальность; азимут; угол места; радиальная скорость]
truePolar = zeros(4,K);
for k = 1:K
    truePolar(:,k) = stateToPolarMeasurement(xTrue(1:6,k),radarPosition);
end

%% 4. РАДИОЛОКАЦИОННЫЙ ЦИКЛ: ПЕРЕДАЧА, ОТРАЖЕНИЕ, ПРИЕМ И ОБРАБОТКА
% Точность угломерного канала задается отдельно. Исходная одноканальная
% фазокодовая модель не содержит антенной решетки/моноимпульсного сумматора.
d_mono = lambda/2;    % база моноимпульсной пары (элементарных антенн) %NEW
% sigmaAz/sigmaEl оставляем как «номинальные» для инициализации R,
% но реальная СКО будет вычисляться в цикле по SNR.
sigmaAz = deg2rad(0.5);   % используется только для Rpolar-инициализации
sigmaEl = deg2rad(0.5);
sigmaRange = 3; % приближение для ошибки дальности в ячейке %NEW
sigmaRangeRate = 4;

Rpolar = diag([sigmaRange^2,sigmaAz^2,sigmaEl^2,sigmaRangeRate^2]);
zPolar = nan(4,K);
zCartesian = nan(3,K);
Rcart = nan(3,3,K);
detected = false(1,K);
rangeEstimateHistory = nan(1,K);
velocityEstimateHistory = nan(1,K);
snrHistory = nan(1,K);
dopplerSpectrumLast = [];
rangeProfileLast = [];

rangeAxis = (0:NsPRI-1)'*c/(2*Fs);
validBins = find(rangeAxis > blankRange & rangeAxis <= processingMaxRange); %новое
if isempty(validBins)
    error('Нет допустимых ячеек дальности.');
end

% Порог для некогерентного усреднения M экспоненциальных отсчетов.
% Вероятность ложной тревоги задается на весь обрабатываемый профиль.
pfaBin = Pfa/numel(validBins);
thresholdFactor = gammaMeanThreshold(numPulses,pfaBin);

% Буферы для визуализации первичной обработки
meanPowerHistory = nan(NsPRI, K);   % профили по всем циклам (для waterfall)
peakIndexHistory = nan(1, K);       % индекс пика в каждом цикле
peakPowerHistory = nan(1, K);       % мощность в пике
thresholdHistory = nan(1, K);       % порог в каждом цикле

for k = 1:K
    % Один CPI формируется вблизи момента time(k). Движение внутри CPI
    % учитывается линейным изменением дальности и скорости цели.
    rxSigma   = complex(zeros(NsPRI,numPulses));
    rxDeltaAz = complex(zeros(NsPRI,numPulses)); %NEW
    rxDeltaEl = complex(zeros(NsPRI,numPulses)); 
    rangeTrueCPI = zeros(1,numPulses);
    fdTrueCPI = zeros(1,numPulses);

    p0 = xTrue(1:3,k);
    v0 = xTrue(4:6,k);
    a0 = xTrue(7:9,k);

    for ip = 1:numPulses
        tSlow = (ip-1)*PRIactual;
        pNow = p0 + v0*tSlow + 0.5*a0*tSlow^2;
        vNow = v0 + a0*tSlow;
        rel = pNow-radarPosition;
        rangeNow = norm(rel);
        if rangeNow <= 0
            continue;
        end
        los = rel/rangeNow;
        radialVelocityNow = dot(los,vNow);
        tau = 2*rangeNow/c;
        delaySamples = round(tau*Fs);
        fd = 2*radialVelocityNow/lambda;

        % Моноstatic radar equation. ЭПР sigmaRCS задана явно: 0.01 м^2.
        Pr = Pt*Gt*Gr*lambda^2*sigmaRCS / ...
             ((4*pi)^3*rangeNow^4*Ltotal);
        echoAmplitude = sqrt(max(Pr,0)/Pt);

        firstIndex = delaySamples+1; %NEW
        lastIndex = firstIndex+NsPulse-1;
        if firstIndex >= 1 && lastIndex <= NsPRI
            tFast = (0:NsPulse-1)'/Fs;
            dopplerPhase = exp(1j*(4*pi*rangeNow/lambda + 2*pi*fd*tFast));

            % Направляющие косинусы цели относительно антенны
            uDir = rel(1)/rangeNow;
            vDir = rel(2)/rangeNow;
            wDir = rel(3)/rangeNow;

            % Фазовые набеги 4-х квадрантов (d_mono — база)
            phA = -pi*d_mono*( vDir + wDir)/lambda;  % (+y,+z)
            phB = -pi*d_mono*(-vDir + wDir)/lambda;  % (-y,+z)
            phC = -pi*d_mono*(-vDir - wDir)/lambda;  % (-y,-z)
            phD = -pi*d_mono*( vDir - wDir)/lambda;  % (+y,-z)

            % Нормированные диаграммы Σ, Δ_az, Δ_el (энергия сохраняется)
            SigmaGain   = (exp(1j*phA)+exp(1j*phB)+exp(1j*phC)+exp(1j*phD))/4;
            DeltaAzGain = (exp(1j*phB)+exp(1j*phC)-exp(1j*phA)-exp(1j*phD))/4;
            DeltaElGain = (exp(1j*phC)+exp(1j*phD)-exp(1j*phA)-exp(1j*phB))/4;

            rxSigma   (firstIndex:lastIndex,ip) = rxSigma   (firstIndex:lastIndex,ip) + ...
                echoAmplitude*SigmaGain  *txPulse.*dopplerPhase;
            rxDeltaAz (firstIndex:lastIndex,ip) = rxDeltaAz (firstIndex:lastIndex,ip) + ...
                echoAmplitude*DeltaAzGain*txPulse.*dopplerPhase;
            rxDeltaEl (firstIndex:lastIndex,ip) = rxDeltaEl (firstIndex:lastIndex,ip) + ...
                echoAmplitude*DeltaElGain*txPulse.*dopplerPhase;
        end
        rangeTrueCPI(ip) = rangeNow;
        fdTrueCPI(ip) = fd;
    end

    % Тепловой шум приёмника — независимый в каждом канале %NEW
    noiseSigma   = sqrt(noisePowerComplex/2)*(randn(NsPRI,numPulses)+ ...
                                              1j*randn(NsPRI,numPulses));
    noiseDeltaAz = sqrt(noisePowerComplex/2)*(randn(NsPRI,numPulses)+ ...
                                              1j*randn(NsPRI,numPulses));
    noiseDeltaEl = sqrt(noisePowerComplex/2)*(randn(NsPRI,numPulses)+ ...
                                              1j*randn(NsPRI,numPulses));

    if k == 1
        diagnosticEcho = rxSigma(:,1);   % «чистое» эхо (диагностика)
    end

    rxSigma   = rxSigma   + noiseSigma;
    rxDeltaAz = rxDeltaAz + noiseDeltaAz;
    rxDeltaEl = rxDeltaEl + noiseDeltaEl;

    % Бланкирование на время передачи + переключения T/R
    if blankSamples > 0
        rxSigma  (1:blankSamples,:) = 0;
        rxDeltaAz(1:blankSamples,:) = 0;
        rxDeltaEl(1:blankSamples,:) = 0;
    end

    if k == 1
        diagnosticReceived = rxSigma(:,1);
    end

    % Согласованная фильтрация — три канала (Σ, Δ_az, Δ_el) %NEW
    rangeProfilesSigma   = complex(zeros(NsPRI,numPulses));
    rangeProfilesDeltaAz = complex(zeros(NsPRI,numPulses));
    rangeProfilesDeltaEl = complex(zeros(NsPRI,numPulses));
    for ip = 1:numPulses
        cS  = conv(rxSigma  (:,ip),matchedFilter);
        cAy = conv(rxDeltaAz(:,ip),matchedFilter);
        cAe = conv(rxDeltaEl(:,ip),matchedFilter);
        rangeProfilesSigma  (:,ip) = cS (NsPulse:NsPulse+NsPRI-1);
        rangeProfilesDeltaAz(:,ip) = cAy(NsPulse:NsPulse+NsPRI-1);
        rangeProfilesDeltaEl(:,ip) = cAe(NsPulse:NsPulse+NsPRI-1);
    end

    % Некогерентное накопление для обнаружения
    meanPowerProfile = mean(abs(rangeProfilesSigma).^2,2);
    thresholdPower = thresholdFactor*noiseVarianceMF;
    [peakPower,loc] = max(meanPowerProfile(validBins));
    peakIndex = validBins(loc);
    isDetected = peakPower > thresholdPower;

    % Сохраняем «первичку» для построения единой фигуры результата
    meanPowerHistory(:,k) = meanPowerProfile;
    peakIndexHistory(k)   = peakIndex;
    peakPowerHistory(k)   = peakPower;
    thresholdHistory(k)   = thresholdPower;

    if isDetected
        delta = 0;

        if peakIndex > 1 && peakIndex < NsPRI

            y1 = log(meanPowerProfile(peakIndex-1) + eps);
            y2 = log(meanPowerProfile(peakIndex)   + eps);
            y3 = log(meanPowerProfile(peakIndex+1) + eps);
        
            denominator = y1 - 2*y2 + y3;
        
            if abs(denominator) > eps
                delta = 0.5*(y1-y3)/denominator;
                delta = max(min(delta,0.5),-0.5);
            end
        end
        
        % Дробный номер отсчета.
        fractionalPeakIndex = (peakIndex-1) + delta;
        
        % Оценка задержки и дальности.
        delayEstimate = fractionalPeakIndex/Fs;
        rangeMeasured = c*delayEstimate/2;

        % Доплеровская оценка по медленному времени в выбранной ячейке дальности
        slowTimeSignal = rangeProfilesSigma(peakIndex,:).';
        win = 0.5-0.5*cos(2*pi*(0:numPulses-1)'/(numPulses-1));
        dopplerSpectrum = fftshift(fft(slowTimeSignal.*win,numPulses));
        dopplerAxis = (-floor(numPulses/2):ceil(numPulses/2)-1)'*(PRF/numPulses);
        % Модуль спектра.
        dopplerMagnitude = abs(dopplerSpectrum);
        
        % Максимальный отсчет.
        [~,idop] = max(dopplerMagnitude);
        
        deltaDoppler = 0;
        
        % Параболическая интерполяция спектрального пика.
        if idop > 1 && idop < numPulses
        
            y1 = log(dopplerMagnitude(idop-1) + eps);
            y2 = log(dopplerMagnitude(idop)   + eps);
            y3 = log(dopplerMagnitude(idop+1) + eps);
        
            denominator = y1 - 2*y2 + y3;
        
            if abs(denominator) > eps
                deltaDoppler = 0.5*(y1-y3)/denominator;
                deltaDoppler = max(min(deltaDoppler,0.5),-0.5);
            end
        end
        
        % Интерполированная частота Доплера.
        fdMeasured = dopplerAxis(idop) + ...
                     deltaDoppler*(PRF/numPulses);
        
        % Радиальная скорость.
        rangeRateMeasured = fdMeasured*lambda/2;

        % ===== МОНОИМПУЛЬСНОЕ ИЗМЕРЕНИЕ УГЛОВ ===== %NEW
        % Когерентное накопление по медленному времени в выбранной ячейке
        % дальности (все каналы). Именно эти суммы содержат сигнал цели;
        % шум в них независимый, что и определяет реальную точность углов.
        DeltaAzSpectrum = fftshift(fft(rangeProfilesDeltaAz(peakIndex,:).'.*win, numPulses)); %NEW
        DeltaElSpectrum = fftshift(fft(rangeProfilesDeltaEl(peakIndex,:).'.*win, numPulses));

        SigmaSum   = dopplerSpectrum(idop);   % Σ-канал,  бин idop
        DeltaAzSum = DeltaAzSpectrum(idop);   % Δ_az, тот же бин
        DeltaElSum = DeltaElSpectrum(idop);   % Δ_el, тот же бин

        % Моноимпульсные отношения (Im(Δ·Σ*)/|Σ|²). Для одиночной цели
        % это тангенс разности фаз между Δ и Σ.
        m_az = imag(DeltaAzSum*conj(SigmaSum)) / (abs(SigmaSum)^2 + eps);
        m_el = imag(DeltaElSum*conj(SigmaSum)) / (abs(SigmaSum)^2 + eps);

        % Обратная моноимпульсная функция: v = tan(π·d·v/λ) => atan
        v_est = atan(m_az) * lambda / (pi*d_mono);
        w_est = atan(m_el) * lambda / (pi*d_mono);
        u_est = sqrt(max(1 - v_est^2 - w_est^2, 0));

        % Углы цели (совместимо с stateToPolarMeasurement)
        az_measured = atan2(v_est, u_est);
        el_measured = atan2(w_est, sqrt(u_est^2 + v_est^2));

        % --- Эмпирическая СКО углов по разбросу «импульс-к-импульсу» ---
        % Берём те же отношения, но отдельно по каждому импульсу CPI.
        % Они «шумят» сильнее, чем сумма, поэтому разброс даёт консервативную
        % оценку реальной угловой точности — ровно то, что нужно для R.
        P_Sigma   = abs(rangeProfilesSigma  (peakIndex,:)).^2;
        m_az_pp = imag(rangeProfilesDeltaAz(peakIndex,:).*conj(rangeProfilesSigma(peakIndex,:))) ...
                  ./ (P_Sigma + eps);
        m_el_pp = imag(rangeProfilesDeltaEl(peakIndex,:).*conj(rangeProfilesSigma(peakIndex,:))) ...
                  ./ (P_Sigma + eps);
        v_pp = atan(m_az_pp) * lambda / (pi*d_mono);
        w_pp = atan(m_el_pp) * lambda / (pi*d_mono);
        u_pp = sqrt(max(1 - v_pp.^2 - w_pp.^2, 0));
        az_pp = atan2(v_pp, u_pp);
        el_pp = atan2(w_pp, sqrt(u_pp.^2 + v_pp.^2));

        % Убираем выпадающие отсчёты (шумовые выбросы моноимпульса)
        az_pp = az_pp(isfinite(az_pp));
        el_pp = el_pp(isfinite(el_pp));

        if numel(az_pp) > 4
            % az_pp / el_pp получены из ОДНОГО импульса; итоговое
            % измерение — это сумма по numPulses, поэтому СКО уменьшается
            % в sqrt(numPulses) раз.
            sigmaAzEmp = std(az_pp, 0)/sqrt(numPulses);
            sigmaElEmp = std(el_pp, 0)/sqrt(numPulses);
            sigmaAzEmp = max(sigmaAzEmp, 0.05*sigmaAz);
            sigmaElEmp = max(sigmaElEmp, 0.05*sigmaEl);
        else
            sigmaAzEmp = sigmaAz;
            sigmaElEmp = sigmaEl;
        end

        % Вектор сферических измерений — та же структура, что и раньше
        z = [rangeMeasured;
             wrapAngle(az_measured);
             max(min(el_measured,pi/2),-pi/2);
             rangeRateMeasured];

        % Динамический R: точность углов теперь берётся из данных, а не
        % задаётся вручную. Дальность/скорость — как и раньше.
        Rpolar(2,2) = sigmaAzEmp^2;
        Rpolar(3,3) = sigmaElEmp^2;

        % Диагностика: что «увидел» моноимпульс в этом цикле
        sigmaAzHistory(k) = sigmaAzEmp;
        sigmaElHistory(k) = sigmaElEmp;

        zPolar(:,k) = z;
        detected(k) = true;
        zCartesian(:,k) = polarToCartesian(z(1:3),radarPosition);
        J = polarToCartesianJacobian(z(1:3));
        Rcart(:,:,k) = J*Rpolar(1:3,1:3)*J';
        rangeEstimateHistory(k) = rangeMeasured;
        velocityEstimateHistory(k) = rangeRateMeasured;
        dopplerSpectrumLast = dopplerSpectrum;
    end

    snrHistory(k) = mean(abs(rxSigma(:)-noiseSigma(:)).^2)/noisePowerComplex;
    rangeProfileLast = meanPowerProfile;
    if k == 1
        diagnosticMF = rangeProfilesSigma(:,1);
        diagnosticProfile = meanPowerProfile;
        diagnosticThreshold = thresholdPower;
    end
end

fprintf('\n======= ИНТЕГРИРОВАННАЯ ФАЗОКОДОВАЯ 3D РЛС =======\n');
fprintf('Код: %s, чипов: %d, длительность импульса: %.2f мкс\n', ...
        codeType,Nchips,pulseDuration*1e6);
fprintf('Разрешение по дальности: %.2f м; однозначная дальность: %.1f м\n', ...
        rangeResolution,unambiguousRange);
fprintf('ЭПР цели: %.4f м^2; размер цели (справочно): %.2f м\n',sigmaRCS,targetSize);
fprintf('Обнаружений: %d из %d циклов\n',nnz(detected),K);
fprintf('Среднее SNR на входе приемника: %.2f дБ\n', ...
        10*log10(mean(snrHistory)+eps));
fprintf('==================================================\n');

%% ОЦЕНКА ФАКТИЧЕСКИХ ОШИБОК ИЗМЕРЕНИЙ

valid = detected & all(isfinite(zPolar),1);

measurementError = zPolar(:,valid) - truePolar(:,valid);

measurementError(2,:) = wrapAngle(measurementError(2,:));
measurementError(3,:) = wrapAngle(measurementError(3,:));

fprintf('\n===== ОШИБКИ ИЗМЕРИТЕЛЬНЫХ КАНАЛОВ =====\n');

fprintf('СКО дальности: %.4f м\n', ...
    std(measurementError(1,:)));

fprintf('СКО азимута: %.4f град\n', ...
    rad2deg(std(measurementError(2,:))));

fprintf('СКО угла места: %.4f град\n', ...
    rad2deg(std(measurementError(3,:))));

fprintf('СКО радиальной скорости: %.4f м/с\n', ...
    std(measurementError(4,:)));

fprintf('Смещение дальности: %.4f м\n', ...
    mean(measurementError(1,:)));

fprintf('Смещение радиальной скорости: %.4f м/с\n', ...
    mean(measurementError(4,:)));

%% 5–8. СОПРОВОЖДЕНИЕ ШЕСТЬЮ ФИЛЬТРАМИ
[xAB,xKF,xEKF,xIMM,xSinger,xAKF,muHistory,qHistory,nisHistory,firstDetection] = ...
    runFilters(time,zPolar,zCartesian,Rcart,detected,Rpolar,radarPosition,useDoppler);

%% 9. МЕТРИКИ КАЧЕСТВА
% Сравнение только по временным отсчетам, на которых уже выполнена
% начальная инициализация. Метрики отдельно показывают положение и скорость.
idx = firstDetection:K;
truthPos = xTrue(1:3,idx);
truthVel = xTrue(4:6,idx);

estNames = {'Alpha-Beta','KF','EKF','IMM','Singer KF','AKF'};
estimates = {xAB(:,idx),xKF(:,idx),xEKF(:,idx),xIMM(1:6,idx),xSinger(1:6,idx),xAKF(:,idx)};
rmsePos = zeros(1,6);
rmseVel = zeros(1,6);
rmseAz  = zeros(1,6);   % НОВОЕ
rmseEl  = zeros(1,6);   % НОВОЕ

for n = 1:6
    e = estimates{n};
    valid = all(isfinite(e(1:6,:)),1);
    posErr = e(1:3,valid)-truthPos(:,valid);
    velErr = e(4:6,valid)-truthVel(:,valid);
    rmsePos(n) = sqrt(mean(sum(posErr.^2,1)));
    rmseVel(n) = sqrt(mean(sum(velErr.^2,1)));

    % --- RMSE по азимуту и углу места (в градусах) ---
    az_est  = atan2(e(2,valid), e(1,valid));
    el_est  = atan2(e(3,valid), hypot(e(1,valid), e(2,valid)));
    az_true = truePolar(2, idx(valid));
    el_true = truePolar(3, idx(valid));

    daz = rad2deg(wrapAngle(az_est - az_true));
    del = rad2deg(wrapAngle(el_est - el_true));

    rmseAz(n) = sqrt(mean(daz.^2));
    rmseEl(n) = sqrt(mean(del.^2));
end

%NEW
errAz = nan(6, numel(idx)); 
errEl = nan(6, numel(idx));
trueAz = truePolar(2, idx);
trueEl = truePolar(3, idx);

for n = 1:6
    p = estimates{n}(1:3, :);                     % 3 × numel(idx)
    az_est = atan2(p(2,:), p(1,:));               % азимут оценки, рад
    el_est = atan2(p(3,:), hypot(p(1,:), p(2,:))); % угол места оценки, рад
    errAz(n,:) = rad2deg(wrapAngle(az_est - trueAz));
    errEl(n,:) = rad2deg(wrapAngle(el_est - trueEl));
end

fprintf('\n=========== 3D TRACKING: RESULTS ===========\n');
fprintf('Target size (assumed): %.2f m; assumed RCS: %.3f m^2\n',targetSize,sigmaRCS);
fprintf('Initial speed: %.2f m/s\n',norm(xTrue(4:6,1)));
fprintf('Measurement update rate: %.1f Hz\n',1/dt);
fprintf('Range limit: %.0f m; detections: %d / %d\n', ...
    maxRange,nnz(detected),K);
fprintf('\n%-14s %-16s %-16s %-16s %-16s\n', ...
    'Algorithm', 'Pos RMSE, m', 'Vel RMSE, m/s', 'Az RMSE, deg', 'El RMSE, deg');
for n = 1:6
    fprintf('%-14s %-16.3f %-16.3f %-16.3f %-16.3f\n', ...
        estNames{n}, rmsePos(n), rmseVel(n), rmseAz(n), rmseEl(n));
end
fprintf('============================================\n');

%% ДОПОЛНИТЕЛЬНЫЙ АНАЛИЗ ОШИБОК ПО УЧАСТКАМ

segments = {
    'Равномерное движение', time >= 0 & time < 3;
    'Первый маневр',        time >= 3 & time < 6;
    'Второй маневр',        time >= 6 & time < 8.5;
    'Третий маневр',        time >= 8.5
};

filters = {
    'Alpha-Beta', xAB;
    'KF',         xKF;
    'EKF',        xEKF;
    'IMM',        xIMM(1:6,:);
    'Singer KF', xSinger(1:6,:);
    'AKF', xAKF
};

fprintf('\n===== RMSE ПО УЧАСТКАМ ТРАЕКТОРИИ =====\n');

for s = 1:size(segments,1)

    mask = segments{s,2} & (1:K >= firstDetection);

    fprintf('\n%s\n',segments{s,1});

    for f = 1:size(filters,1)

        estimate = filters{f,2};

        posError = estimate(1:3,mask) - xTrue(1:3,mask);
        velError = estimate(4:6,mask) - xTrue(4:6,mask);

        rmsePosition = sqrt(mean(sum(posError.^2,1)));
        rmseVelocity = sqrt(mean(sum(velError.^2,1)));

        fprintf('%s: RMSE положения = %.2f м, ',filters{f,1}, ...
                rmsePosition);
        fprintf('RMSE скорости = %.2f м/с\n',rmseVelocity);
    end
end

%% 10. ГРАФИКИ
% Диагностика существующей модели; параметры и обработка не изменены.
txTimeUs = (0:NsPulse-1)'/Fs*1e6;
rxTimeUs = (0:NsPRI-1)'/Fs*1e6;
figure('Name','Диагностика зондирующего сигнала','Color','w');
subplot(2,1,1); stairs(txTimeUs,real(txPulse)); grid on;
xlabel('Время, мкс'); ylabel('Re(s), sqrt(W)'); title('Комплексная огибающая');
subplot(2,1,2); stairs(txTimeUs,angle(txPulse)*180/pi); grid on;
xlabel('Время, мкс'); ylabel('Фаза, град');
figure('Name','Диагностика принятого сигнала','Color','w');
subplot(2,1,1); plot(rxTimeUs,real(diagnosticEcho)); grid on;
xlabel('Время, мкс'); ylabel('Re(s), sqrt(W)'); title('Эхо без шума, первый импульс');
subplot(2,1,2); plot(rxTimeUs,real(diagnosticReceived)); grid on;
xlabel('Время, мкс'); ylabel('Re(s), sqrt(W)'); title('Эхо с шумом, первый импульс');
figure('Name','Диагностика существующей первичной обработки','Color','w');
subplot(2,1,1); plot(rangeAxis,abs(diagnosticMF)); grid on;
xlabel('Дальность, м'); ylabel('Модуль отклика'); title('Согласованный фильтр');
subplot(2,1,2); plot(rangeAxis,diagnosticProfile); hold on;
plot(rangeAxis,diagnosticThreshold*ones(size(rangeAxis)),'--'); grid on;
xlabel('Дальность, м'); ylabel('Квадрат модуля отклика');
legend('Профиль','Порог'); title('Первый цикл, исходная идеализированная модель');
if ~isempty(dopplerSpectrumLast)
    figure('Name','Существующий доплеровский спектр','Color','w');
    plot(dopplerAxis,abs(dopplerSpectrumLast)); grid on;
    xlabel('Частота, Гц'); ylabel('Модуль спектра'); title('Последнее обнаружение');
end

figure('Name','3D target trajectory','Color','w');
plot3(xTrue(1,:),xTrue(2,:),xTrue(3,:),'k-','LineWidth',2); hold on;
measIdx = find(detected);
plot3(zCartesian(1,measIdx),zCartesian(2,measIdx),zCartesian(3,measIdx), ...
      '.','Color',[0.5 0.5 0.5],'MarkerSize',9);
plot3(xAB(1,:),xAB(2,:),xAB(3,:),'LineWidth',1.1);
plot3(xKF(1,:),xKF(2,:),xKF(3,:),'LineWidth',1.1);
plot3(xEKF(1,:),xEKF(2,:),xEKF(3,:),'LineWidth',1.1);
plot3(xIMM(1,:),xIMM(2,:),xIMM(3,:),'LineWidth',1.5);
plot3(xSinger(1,:),xSinger(2,:),xSinger(3,:),'LineWidth',1.2);
plot3(xAKF(1,:),xAKF(2,:),xAKF(3,:),'LineWidth',1.2);
plot3(radarPosition(1),radarPosition(2),radarPosition(3),'rp', ...
      'MarkerFaceColor','r','MarkerSize',12);
grid on; axis equal; xlabel('X, м'); ylabel('Y, м'); zlabel('Z, м');
title('Истинная траектория, измерения и оценки сопровождения');
legend('Истинная траектория','Измерения XYZ','Alpha-Beta','KF','EKF','IMM','Singer KF','AKF','РЛС', ...
       'Location','best');

figure('Name','Position tracking errors','Color','w');
algColors = lines(6);
for n = 1:6
    e = estimates{n}(1:3,:)-truthPos;
    err = sqrt(sum(e.^2,1));
    plot(time(idx),err,'LineWidth',1.2,'Color',algColors(n,:)); hold on;
end
grid on; xlabel('Время, с'); ylabel('Ошибка положения, м');
title('Ошибка оценки трехмерного положения');
legend(estNames,'Location','best');

figure('Name','Velocity tracking errors','Color','w');
for n = 1:6
    e = estimates{n}(4:6,:)-truthVel;
    err = sqrt(sum(e.^2,1));
    plot(time(idx),err,'LineWidth',1.2,'Color',algColors(n,:)); hold on;
end
grid on; xlabel('Время, с'); ylabel('Ошибка скорости, м/с');
title('Ошибка оценки трехмерной скорости');
legend(estNames,'Location','best');

figure('Name','IMM model probabilities','Color','w');
plot(time(idx),muHistory(1,idx),'LineWidth',1.5); hold on;
plot(time(idx),muHistory(2,idx),'LineWidth',1.5);
grid on; ylim([0 1]); xlabel('Время, с'); ylabel('Вероятность модели');
title('Вероятности моделей IMM');
legend('CV','CA','Location','best');

figure('Name','Range and range-rate','Color','w');
subplot(2,1,1);
plot(time,truePolar(1,:),'k','LineWidth',1.8); hold on;
plot(time,zPolar(1,:),'k.','MarkerSize',7);
grid on; ylabel('Дальность, м'); title('Измерения дальности');
subplot(2,1,2);
plot(time,truePolar(4,:),'k','LineWidth',1.8); hold on;
plot(time,zPolar(4,:),'k.','MarkerSize',7);
grid on; xlabel('Время, с'); ylabel('Радиальная скорость, м/с');
title('Измерения радиальной скорости');

%% РЕЗУЛЬТАТ ПЕРВИЧНОЙ ОБРАБОТКИ
% Сводная визуализация обнаружения и оценки по всему эксперименту:
% профиль + порог + метка пика, зум на главный лепесток, доплеровский
% спектр, waterfall профилей, запас над порогом, ошибка дальности.
kLast = find(detected, 1, 'last');
if isempty(kLast), kLast = K; end

figure('Name','РЕЗУЛЬТАТ ПЕРВИЧНОЙ ОБРАБОТКИ','Color','w', ...
       'Position',[50 50 1500 850]);

% (1) Профиль последнего обнаружения + порог + метка пика
subplot(2,3,1);
plot(rangeAxis, meanPowerHistory(:,kLast), 'b', 'LineWidth', 1.2); hold on;
plot(rangeAxis, thresholdHistory(kLast)*ones(size(rangeAxis)), ...
     'r--', 'LineWidth', 1.5);
if ~isnan(peakIndexHistory(kLast))
    plot(rangeAxis(peakIndexHistory(kLast)), ...
         meanPowerHistory(peakIndexHistory(kLast), kLast), ...
         'rx', 'MarkerSize', 14, 'LineWidth', 2);
end
xlim([0, processingMaxRange]); grid on;
xlabel('Дальность, м'); ylabel('Мощность отклика, Вт');
title(sprintf('(1) Профиль (цикл %d) + порог + пик', kLast));
legend('Профиль','Порог','Пик','Location','best');

% (2) Зум на главный лепесток ±20 бинов
subplot(2,3,2);
pi0 = peakIndexHistory(kLast);
if ~isnan(pi0)
    lo = max(1, pi0-20); hi = min(NsPRI, pi0+20);
    plot(rangeAxis(lo:hi), meanPowerHistory(lo:hi,kLast), ...
         'b-o', 'LineWidth', 1.2, 'MarkerSize', 4); hold on;
    plot(rangeAxis(lo:hi), thresholdHistory(kLast)*ones(hi-lo+1,1), ...
         'r--', 'LineWidth', 1.5);
    plot(rangeAxis(pi0), meanPowerHistory(pi0,kLast), ...
         'rx', 'MarkerSize', 14, 'LineWidth', 2);
    grid on; xlabel('Дальность, м'); ylabel('Мощность отклика, Вт');
    title('(2) Зум на главный лепесток ±20 бинов');
end

% (3) Доплеровский спектр с меткой пика
subplot(2,3,3);
if ~isempty(dopplerSpectrumLast)
    dMag = abs(dopplerSpectrumLast);
    [~, idopFig] = max(dMag);
    plot(dopplerAxis, dMag, 'b', 'LineWidth', 1.2); hold on;
    plot(dopplerAxis(idopFig), dMag(idopFig), ...
         'rx', 'MarkerSize', 14, 'LineWidth', 2);
    grid on; xlabel('Частота, Гц'); ylabel('|X(f)|');
    title('(3) Доплеровский спектр + пик');
    legend('Спектр','Пик','Location','best');
end

% (4) Waterfall профилей по всем циклам (range-time, SNR в дБ)
subplot(2,3,4);
Pdb = 10*log10(max(meanPowerHistory.'/noiseVarianceMF, 1e-6));
imagesc(rangeAxis, time, Pdb);
axis xy; colormap(jet); colorbar;
caxis([-10 25]);   % при желании подстроить под диапазон SNR
xlim([blankRange, processingMaxRange]);
xlabel('Дальность, м'); ylabel('Время, с');
title('(4) Waterfall профилей (SNR, дБ)');

% (5) Запас над порогом (пик/порог) по времени
subplot(2,3,5);
marginDb = 10*log10(max(peakPowerHistory, eps)./max(thresholdHistory, eps));
plot(time, marginDb, 'b-', 'LineWidth', 1.5); hold on;
plot(time([1 end]), [0 0], 'r--', 'LineWidth', 1.5);
grid on; xlabel('Время, с'); ylabel('Пик/порог, дБ');
title('(5) Запас над порогом обнаружения');
legend('Пик/порог','Порог','Location','best');

% (6) Ошибка дальности с индикацией пропусков
subplot(2,3,6);
rerr = zPolar(1,:) - truePolar(1,:);
plot(time, rerr, 'b.', 'MarkerSize', 10); hold on;
missIdx = ~detected;
plot(time(missIdx), zeros(1,nnz(missIdx)), ...
     'rx', 'MarkerSize', 10, 'LineWidth', 1.5);
plot(time([1 end]), [0 0], 'k--');
grid on; xlabel('Время, с'); ylabel('Ошибка дальности, м');
title('(6) Ошибка дальности (× = пропуск)');
legend('Ошибка','Пропуск','Location','best');

sgtitle('Результат первичной обработки: обнаружение и оценка', ...
        'FontSize', 14, 'FontWeight', 'bold');

%% ДИАГНОСТИКА ИЗМЕРЕНИЙ РЛС

figure('Name','Ошибки измерений РЛС','Color','w');

subplot(2,1,1);

plot(time,zPolar(1,:)-truePolar(1,:), ...
    'b','LineWidth',1.5);

hold on; plot(xlim,[0 0],'k--');

grid on;
xlabel('Время, с');
ylabel('Ошибка дальности, м');
title('Ошибка измерения дальности');

subplot(2,1,2);

plot(time,zPolar(4,:)-truePolar(4,:), ...
    'r','LineWidth',1.5);

hold on; plot(xlim,[0 0],'k--');

grid on;
xlabel('Время, с');
ylabel('Ошибка скорости, м/с');
title('Ошибка измерения радиальной скорости');


figure('Name','AKF diagnostics','Color','w');
subplot(2,1,1); semilogy(time,qHistory); grid on; ylabel('q CV');
subplot(2,1,2); plot(time,nisHistory); grid on; ylabel('NIS / dof'); xlabel('Время, с');
%% ДОПОЛНИТЕЛЬНОЕ ОФОРМЛЕНИЕ ГРАФИКОВ

figList = findall(groot, 'Type', 'figure');

for i = 1:numel(figList)

    fig = figList(i);

    set(fig, ...
        'Color', 'w', ...
        'Position', [100 100 1000 650]);

    axList = findall(fig, 'Type', 'axes');

    for j = 1:numel(axList)

        ax = axList(j);

        set(ax, ...
            'FontName', 'Arial', ...
            'FontSize', 12, ...
            'LineWidth', 1, ...
            'Box', 'on');

        grid(ax, 'on');

        ax.Title.FontSize = 14;
        ax.Title.FontWeight = 'bold';

        ax.XLabel.FontSize = 12;
        ax.YLabel.FontSize = 12;

    end

end
%% СВОДНЫЕ ГРАФИКИ ЭТАПОВ ОБРАБОТКИ СИГНАЛА

figure('Name','ЭТАПЫ ОБРАБОТКИ СИГНАЛА', ...
       'Color','w', ...
       'Position',[50 50 1400 850]);

% Временные оси
tTx = (0:numel(txPulse)-1)/Fs*1e6;
tRx = (0:numel(diagnosticEcho)-1)/Fs*1e6;

% 1. Исходный зондирующий сигнал
subplot(3,2,1);
stairs(tTx,real(txPulse),'b','LineWidth',1.5);
grid on;
xlabel('Время, мкс');
ylabel('Амплитуда');
title('1. Сформированный зондирующий сигнал');

% 2. Фазовая структура сигнала
subplot(3,2,2);
stairs(tTx,angle(txPulse)*180/pi, ...
       'b','LineWidth',1.5);
grid on;
xlabel('Время, мкс');
ylabel('Фаза, град');
title('2. Фазовая структура сигнала');

% 3. Отраженный сигнал без шума
subplot(3,2,3);
plot(tRx,real(diagnosticEcho), ...
     'b','LineWidth',1.2);
grid on;
xlabel('Время, мкс');
ylabel('Амплитуда');
title('3. Отраженный сигнал без шума');

% 4. Принятый сигнал с шумом
subplot(3,2,4);
plot(tRx,real(diagnosticReceived), ...
     'b','LineWidth',1);
grid on;
xlabel('Время, мкс');
ylabel('Амплитуда');
title('4. Принятый сигнал с шумом');

% 5. Результат согласованной фильтрации
subplot(3,2,5);
plot(rangeAxis,abs(diagnosticMF), ...
     'b','LineWidth',1.2);
grid on;
xlabel('Дальность, м');
ylabel('Модуль отклика');
title('5. Согласованная фильтрация');

% 6. Итоговый профиль и порог
subplot(3,2,6);
plot(rangeAxis,diagnosticProfile, ...
     'b','LineWidth',1.2);
hold on;
plot(rangeAxis, ...
     diagnosticThreshold*ones(size(rangeAxis)), ...
     'r--','LineWidth',1.5);
grid on;
xlabel('Дальность, м');
ylabel('Мощность отклика');
title('6. Итоговый профиль');
legend('Профиль','Порог','Location','best');
hold off;

% Общее оформление
sgtitle('Последовательные этапы обработки сигнала', ...
        'FontSize',16,'FontWeight','bold');

set(findall(gcf,'Type','axes'), ...
    'FontSize',11,'Box','on');

%% ГРАФИК ОШИБКИ АЗИМУТА

figure('Name','Azimuth errors','Color','w');
hold on;

for n = 1:6
    plot(time(idx),abs(errAz(n,:)), ...
        'LineWidth',1.2,'Color',algColors(n,:));
end

grid on;
xlabel('Время, с');
ylabel('Ошибка азимута, град');
title('Ошибка оценки азимута');
legend(estNames,'Location','best');
hold off;

%% ГРАФИК ОШИБКИ УГЛА МЕСТА

figure('Name','Elevation errors','Color','w');
hold on;

for n = 1:6
    plot(time(idx),abs(errEl(n,:)), ...
        'LineWidth',1.2,'Color',algColors(n,:));
end

grid on;
xlabel('Время, с');
ylabel('Ошибка угла места, град');
title('Ошибка оценки угла места');
legend(estNames,'Location','best');
hold off;
%% 11. ЭКСПЕРИМЕНТ С ЧЕТЫРЬМЯ ЦЕЛЯМИ
% Уровень отметок: НЕ суммарный waveform. Независимые сферические измерения,
% пропуски и ложные отметки. Общий GNN для всех шести фильтров.
runMulti = true;
if runMulti
    rng(42);
    multiResults = multiExperiment(time,Rpolar,radarPosition,useDoppler,maxRange);
end

%% ЛОКАЛЬНЫЕ ФУНКЦИИ

function z = stateToPolarMeasurement(x,radarPos)
    p = x(1:3)-radarPos;
    v = x(4:6);
    r = norm(p);
    if r < eps
        z = [0;0;0;0]; return;
    end
    az = atan2(p(2),p(1));
    el = atan2(p(3),hypot(p(1),p(2)));
    vr = dot(p,v)/r;
    z = [r;az;el;vr];
end

function p = polarToCartesian(sph,radarPos)
    r = sph(1); az = sph(2); el = sph(3);
    p = radarPos + [r*cos(el)*cos(az); ...
                    r*cos(el)*sin(az); ...
                    r*sin(el)];
end

function J = polarToCartesianJacobian(sph)
    r = sph(1); az = sph(2); el = sph(3);
    J = [cos(el)*cos(az), -r*cos(el)*sin(az), -r*sin(el)*cos(az); ...
         cos(el)*sin(az),  r*cos(el)*cos(az), -r*sin(el)*sin(az); ...
         sin(el),          0,                  r*cos(el)];
end

function H = numericalMeasurementJacobian(x,radarPos)
    % Центральная конечная разность для нелинейной функции измерений.
    n = numel(x);
    h0 = stateToPolarMeasurement(x,radarPos);
    H = zeros(4,n);
    for i = 1:n
        step = 1e-5*max(abs(x(i)),1);
        xp = x; xm = x;
        xp(i) = xp(i)+step;
        xm(i) = xm(i)-step;
        hp = stateToPolarMeasurement(xp,radarPos);
        hm = stateToPolarMeasurement(xm,radarPos);
        dh = hp-hm;
        dh(2) = wrapAngle(dh(2));
        dh(3) = wrapAngle(dh(3));
        H(:,i) = dh/(2*step);
    end
end

function a = wrapAngle(a)
    a = mod(a+pi,2*pi)-pi;
end

function logLike = logGaussianLikelihood(v,S)

    % Симметризация ковариационной матрицы.
    S = (S+S')/2;

    % Разложение Холецкого.
    [L,p] = chol(S,'lower');

    if p ~= 0
        S = S + 1e-8*eye(size(S));

        [L,p] = chol(S,'lower');

        if p ~= 0
            logLike = -1e100;
            return;
        end
    end

    % Вычисление квадратичной формы.
    y = L\v;

    % Логарифм определителя.
    logDetS = 2*sum(log(diag(L)));

    % Логарифм плотности нормального распределения.
    n = numel(v);

    logLike = -0.5*(n*log(2*pi) + logDetS + y'*y);

end


function factor = gammaMeanThreshold(M,pfa)
% Порог x для среднего M независимых экспоненциальных отсчетов:
% P(mean(noise)>x*meanNoise)=pfa. Решается бисекцией через gammainc.
    lo = 0;
    hi = 50;
    target = 1-pfa;
    for n = 1:80
        mid = (lo+hi)/2;
        cdf = gammainc(M*mid,M,'lower');
        if cdf < target
            lo = mid;
        else
            hi = mid;
        end
    end
    factor = (lo+hi)/2;
end

function [xAB,xKF,xEKF,xIMM,xSinger,xAKF,muHistory,qHistory,nisHistory,firstDetection] = ...
    runFilters(time,zPolar,zCartesian,Rcart,detected,Rpolar,radarPosition,useDoppler)
K=numel(time); dt=time(2)-time(1); sigmaRangeRate=sqrt(Rpolar(4,4));
%% 4. ОБЩАЯ ИНИЦИАЛИЗАЦИЯ ФИЛЬТРОВ

% Для оценки начальной скорости используем первые 5 обнаружений.
initCount = 10;
detIdx = find(detected);

if numel(detIdx) < initCount
    error('Недостаточно обнаружений для начальной оценки скорости.');
end

initIdx = detIdx(1:initCount);

% Начало отсчета времени — последнее из пяти начальных измерений.
% Все фильтры начнут работу в один и тот же момент.
firstDetection = initIdx(end);

tau = time(initIdx) - time(firstDetection);

% Линейная аппроксимация координат по нескольким измерениям:
% p(t) = p0 + v0*t.
Ainit = [ones(initCount,1), tau(:)];

% Координаты измерений в декартовой системе.
Pmeas = zCartesian(:,initIdx)';

% Метод наименьших квадратов.
coeff = Ainit \ Pmeas;

% Начальные координаты и скорость.
p0 = coeff(1,:)';
v0 = coeff(2,:)';

x0_6 = [p0; v0];

% Ковариация начального положения:
% преобразуем сферическую ковариацию в декартову.
z0 = zPolar(:,firstDetection);
J0 = polarToCartesianJacobian(z0(1:3));
Ppos0 = J0 * Rpolar(1:3,1:3) * J0';

% Приближенная ковариация начальной скорости.
residualInit = Pmeas - Ainit*coeff;
dof = max(initCount-2,1);
sigmaVelInit = sqrt(sum(residualInit(:).^2) / ...
                    (dof * sum(tau.^2) + eps));

sigmaVelInit = max(sigmaVelInit, 5);

P0_6 = blkdiag(Ppos0, sigmaVelInit^2*eye(3));

% Шум модели постоянной скорости.
qCV = 100;

%% 5. АЛЬФА-БЕТА-ФИЛЬТР (XYZ)
alpha = 0.75;
beta = 0.08;
gammaRadial = 0.65;             % Коэффициент коррекции скорости по Доплеру
xAB = nan(6,K);
xAB(:,firstDetection) = x0_6;
xABcov = nan(3,K);

for k = firstDetection+1:K
    xPred = [eye(3), dt*eye(3); zeros(3), eye(3)]*xAB(:,k-1);
    if detected(k)
        innovation = zCartesian(:,k)-xPred(1:3);
        xPred(1:3) = xPred(1:3)+alpha*innovation;
        xPred(4:6) = xPred(4:6)+(beta/dt)*innovation;
        if useDoppler
            los = (zCartesian(:,k)-radarPosition)/norm(zCartesian(:,k)-radarPosition);
            radialResidual = zPolar(4,k)-dot(los,xPred(4:6));
            xPred(4:6) = xPred(4:6)+gammaRadial*radialResidual*los;
        end
    end
    xAB(:,k) = xPred;
end

%% 6. ЛИНЕЙНЫЙ ФИЛЬТР КАЛМАНА (KF), XYZ + CV
F6 = [eye(3), dt*eye(3); zeros(3), eye(3)];
H6 = [eye(3), zeros(3)];
Q6 = qCV*[dt^3/3*eye(3), dt^2/2*eye(3); ...
          dt^2/2*eye(3), dt*eye(3)];

xKF = nan(6,K);
Pkf = nan(6,6,K);
xKF(:,firstDetection) = x0_6;
Pkf(:,:,firstDetection) = P0_6;

for k = firstDetection+1:K
    xp = F6*xKF(:,k-1);
    Pp = F6*Pkf(:,:,k-1)*F6'+Q6;

    if detected(k)
        Rk = Rcart(:,:,k);
        S = H6*Pp*H6'+Rk;
        Kgain = (Pp*H6')/S;
        innov = zCartesian(:,k)-H6*xp;
        xUpdated = xp+Kgain*innov;
        PUpdated = (eye(6)-Kgain*H6)*Pp*(eye(6)-Kgain*H6)' ...
                   +Kgain*Rk*Kgain'; % Joseph form

        % Дополнительное скалярное измерение радиальной скорости по Доплеру.
        if useDoppler

            los = (zCartesian(:,k)-radarPosition) / ...
                   norm(zCartesian(:,k)-radarPosition);
        
            Hvr = [zeros(1,3), los'];
        
            Svr = Hvr*PUpdated*Hvr'+sigmaRangeRate^2;
        
            Kvr = (PUpdated*Hvr')/Svr;
        
            residualVr = zPolar(4,k)-Hvr*xUpdated;
        
            xKF(:,k) = xUpdated+Kvr*residualVr;
        
            Pkf(:,:,k) = ...
                (eye(6)-Kvr*Hvr)*PUpdated* ...
                (eye(6)-Kvr*Hvr)' + ...
                Kvr*sigmaRangeRate^2*Kvr';
        
        else
        
            xKF(:,k) = xUpdated;
            Pkf(:,:,k) = PUpdated;
        
        end
    else
        xKF(:,k) = xp;
        Pkf(:,:,k) = Pp;
    end
end

%% 7. РАСШИРЕННЫЙ ФИЛЬТР КАЛМАНА (EKF), СФЕРИЧЕСКИЕ ИЗМЕРЕНИЯ
% Нелинейная функция измерений:
% [range; azimuth; elevation; radial velocity].
% EKF использует все четыре измерительных канала.
xEKF = nan(6,K);
Pekf = nan(6,6,K);
xEKF(:,firstDetection) = x0_6;
Pekf(:,:,firstDetection) = P0_6;

for k = firstDetection+1:K
    xp = F6*xEKF(:,k-1);
    Pp = F6*Pekf(:,:,k-1)*F6'+Q6;

    if detected(k)
        h = stateToPolarMeasurement(xp,radarPosition);
        H = numericalMeasurementJacobian(xp,radarPosition);
        
        innov = zPolar(:,k)-h;
        
        innov(2) = wrapAngle(innov(2));
        innov(3) = wrapAngle(innov(3));
        
        if useDoppler
        
            Rk = Rpolar;
        
        else
        
            H = H(1:3,:);
            innov = innov(1:3);
            Rk = Rpolar(1:3,1:3);
        
        end
        
        S = H*Pp*H'+Rk;
        
        Kgain = (Pp*H')/S;
        
        xEKF(:,k) = xp+Kgain*innov;
        
        Pekf(:,:,k) = ...
            (eye(6)-Kgain*H)*Pp*(eye(6)-Kgain*H)' ...
            + Kgain*Rk*Kgain';
    else
        xEKF(:,k) = xp;
        Pekf(:,:,k) = Pp;
    end
end

%% 8. IMM: ДВЕ МОДЕЛИ ДВИЖЕНИЯ (CV И CA)
% Для одинаковой размерности используется расширенный вектор:
% [x y z vx vy vz ax ay az]'.
% Модель CV быстро подавляет оценку ускорения (rho близко к нулю).
% Модель CA сохраняет ускорение (rho=1) и допускает его случайное изменение.
nx = 9;
H9 = [eye(3), zeros(3,6)];
pTransition = [0.97 0.03; 0.05 0.95];  % вероятности переходов CV/CA
mu = [0.85; 0.15];                     % начальные вероятности моделей
qJerkCV = 0.3;
qJerkCA = 12;
rhoCV = 0.05;
rhoCA = 1.0;

xInit9 = [x0_6; zeros(3,1)];
PInit9 = blkdiag(P0_6,100*eye(3));
xMode = repmat(xInit9,1,2);
PMode = repmat(PInit9,1,1,2);

xIMM = nan(nx,K);
muHistory = nan(2,K);
xIMM(:,firstDetection) = xInit9;
muHistory(:,firstDetection) = mu;

for k = firstDetection+1:K
    % Вероятности моделей до получения текущего измерения
    cMode = pTransition'*mu;
    mixingWeights = zeros(2,2);
    for j = 1:2
        for i = 1:2
            mixingWeights(i,j) = pTransition(i,j)*mu(i)/max(cMode(j),eps);
        end
    end

    xMixed = zeros(nx,2);
    PMixed = zeros(nx,nx,2);
    for j = 1:2
        for i = 1:2
            xMixed(:,j) = xMixed(:,j)+mixingWeights(i,j)*xMode(:,i);
        end
        for i = 1:2
            dx = xMode(:,i)-xMixed(:,j);
            PMixed(:,:,j) = PMixed(:,:,j)+mixingWeights(i,j)* ...
                (PMode(:,:,i)+dx*dx');
        end
    end

    logLikelihood = zeros(2,1);
    for j = 1:2
        if j == 1
            rho = rhoCV; qJerk = qJerkCV;
        else
            rho = rhoCA; qJerk = qJerkCA;
        end

        F9 = [eye(3), dt*eye(3), 0.5*dt^2*eye(3); ...
              zeros(3), eye(3), dt*eye(3); ...
              zeros(3), zeros(3), rho*eye(3)];
        G9 = [dt^3/6*eye(3); dt^2/2*eye(3); dt*eye(3)];
        Q9 = qJerk*(G9*G9') + 1e-8*eye(9);

        xp = F9*xMixed(:,j);
        Pp = F9*PMixed(:,:,j)*F9'+Q9;

        if detected(k)
            Rk = Rcart(:,:,k);
            S = H9*Pp*H9'+Rk;
            innov = zCartesian(:,k)-H9*xp;
            Kgain = (Pp*H9')/S;
            xUpdated = xp+Kgain*innov;
            PUpdated = (eye(9)-Kgain*H9)*Pp*(eye(9)-Kgain*H9)' ...
                       +Kgain*Rk*Kgain';
            logLikePosition = logGaussianLikelihood(innov,S);

            % То же Доплеровское измерение радиальной скорости, что и у KF.
            if useDoppler

                los = (zCartesian(:,k)-radarPosition) / ...
                       norm(zCartesian(:,k)-radarPosition);
            
                Hvr = [zeros(1,3), los', zeros(1,3)];
            
                Svr = Hvr*PUpdated*Hvr'+sigmaRangeRate^2;
            
                Kvr = (PUpdated*Hvr')/Svr;
            
                residualVr = zPolar(4,k)-Hvr*xUpdated;
            
                xMode(:,j) = xUpdated+Kvr*residualVr;
            
                PMode(:,:,j) = ...
                    (eye(9)-Kvr*Hvr)*PUpdated* ...
                    (eye(9)-Kvr*Hvr)' + ...
                    Kvr*sigmaRangeRate^2*Kvr';
            
                logLikeVelocity = ...
                    logGaussianLikelihood(residualVr,Svr);
            
                logLikelihood(j) = ...
                    logLikePosition + logLikeVelocity;
            
            else
            
                xMode(:,j) = xUpdated;
                PMode(:,:,j) = PUpdated;
            
                logLikelihood(j) = logLikePosition;
            
            end
        else
            xMode(:,j) = xp;
            PMode(:,:,j) = Pp;
        end
    end

    if detected(k)

        % Логарифмы априорных вероятностей моделей.
        logWeights = log(max(cMode,realmin)) + logLikelihood;
    
        % Устойчивое вычисление экспонент.
        maxLogWeight = max(logWeights);
    
        weights = exp(logWeights - maxLogWeight);
    
        % Нормировка вероятностей.
        mu = weights / sum(weights);

    else

        mu = cMode / sum(cMode);
    end

    xCombined = xMode*mu;
    PCombined = zeros(nx);
    for j = 1:2
        dx = xMode(:,j)-xCombined;
        PCombined = PCombined+mu(j)*(PMode(:,:,j)+dx*dx');
    end

    xIMM(:,k) = xCombined;
    muHistory(:,k) = mu;
end


%% Singer KF и адаптивный KF
% Singer: da/dt = -lambdaSinger*a + w, Var(a)=sigmaA^2.
% Точная дискретизация непрерывной модели методом Ван Лоана.
lambdaSinger = 1/2; sigmaA = 5;
A = [0 1 0;0 0 1;0 0 -lambdaSinger];
W = diag([0 0 2*lambdaSinger*sigmaA^2]);
E = expm([A W;zeros(3) -A']*dt);
Fs1 = E(1:3,1:3); Qs1 = E(1:3,4:6)*Fs1';
FS = kron(Fs1,eye(3)); QS = kron((Qs1+Qs1')/2,eye(3));
xSinger = nan(9,K); xSinger(:,firstDetection) = xInit9;
PS = blkdiag(P0_6,sigmaA^2*eye(3));
xAKF = nan(6,K); xAKF(:,firstDetection) = x0_6; PA = P0_6;
qMin = 1; qMax = 500; q = 10; nisAvg = 1;
qHistory = nan(1,K); nisHistory = nan(1,K); qHistory(firstDetection)=q;
Qunit = Q6/qCV;
for k = firstDetection+1:K
    xs = FS*xSinger(:,k-1); PS = FS*PS*FS'+QS;
    xa = F6*xAKF(:,k-1); PA = F6*PA*F6'+q*Qunit;
    if detected(k)
        [xs,PS] = cartUpdate(xs,PS,zCartesian(:,k),Rcart(:,:,k), ...
            zPolar(4,k),sigmaRangeRate,radarPosition,useDoppler);
        [xa,PA,nis,dof] = cartUpdate(xa,PA,zCartesian(:,k),Rcart(:,:,k), ...
            zPolar(4,k),sigmaRangeRate,radarPosition,useDoppler);
        % Адаптация Q на следующий шаг по сглаженной нормированной NIS.
        nisHistory(k)=nis/dof;
        nisAvg=0.85*nisAvg+0.15*min(nis/dof,20);
        q=min(qMax,max(qMin,q*exp(0.35*(nisAvg-1))));
    end
    xSinger(:,k)=xs; xAKF(:,k)=xa; qHistory(k)=q;
end

end

function [x,P,nis,dof] = cartUpdate(x,P,z,R,vr,sigmaVr,radarPosition,useDoppler)
n=numel(x); H=[eye(3),zeros(3,n-3)];
v=z-H*x; S=H*P*H'+R; G=P*H'/S;
nis=v'*(S\v); dof=3;
x=x+G*v; B=eye(n)-G*H; P=B*P*B'+G*R*G';
if useDoppler
    los=z-radarPosition; los=los/max(norm(los),eps);
    H=[zeros(1,3),los',zeros(1,n-6)];
    v=vr-H*x; S=H*P*H'+sigmaVr^2; G=P*H'/S;
    nis=nis+v^2/S; dof=4;
    x=x+G*v; B=eye(n)-G*H; P=B*P*B'+G*sigmaVr^2*G';
end
P=(P+P')/2;
end

function out=multiExperiment(time,R,radarPosition,useDoppler,maxRange)
K=numel(time); dt=time(2)-time(1); N=4;
truth=zeros(9,K,N);
truth(1:3,1,:) = reshape([1500 1250 900 650; -250 350 -450 500; 100 180 260 120],3,1,N);
truth(4:6,1,:) = reshape([-75 -45 35 65; 35 -45 50 -35; 4 -3 2 5],3,1,N);
for k=2:K
    t=time(k-1);
    for j=1:N
        a=zeros(3,1);
        if t>=2+j*0.4 && t<6+j*0.3
            a=[(-1)^j*2;(-1)^(j+1)*4; j-2];
        elseif t>=8
            a=[1;-(-1)^j*3; -1];
        end
        truth(1:3,k,j)=truth(1:3,k-1,j)+dt*truth(4:6,k-1,j)+0.5*dt^2*a;
        truth(4:6,k,j)=truth(4:6,k-1,j)+dt*a; truth(7:9,k,j)=a;
    end
end
Z=cell(1,K); ids=cell(1,K); Pd=0.92; clutterProb=0.25;
for k=1:K
    z=[]; id=[];
    for j=1:N
        h=stateToPolarMeasurement(truth(:,k,j),radarPosition);
        if h(1)<=maxRange && (k==1 || rand<Pd)
            m=h+chol(R,'lower')*randn(4,1); m(1)=max(1,m(1));
            m(2)=wrapAngle(m(2)); m(3)=max(-pi/2,min(pi/2,m(3)));
            z=[z,m]; id=[id,j]; %#ok<AGROW>
        end
    end
    if k>1 && rand<clutterProb
        z=[z,[100+rand*(maxRange-100); -pi+2*pi*rand; -0.3+0.6*rand; -100+200*rand]];
        id=[id,0];
    end
    order=randperm(size(z,2)); Z{k}=z(:,order); ids{k}=id(order);
end
% Известно число целей; первый обзор без пропусков и ложных отметок.
% Идентификаторы истины используются ТОЛЬКО для оценки, не для назначения.
[~,order]=sort(Z{1}(1,:)); mapping=ids{1}(order);
zz=nan(4,K,N); cc=nan(3,K,N); rr=nan(3,3,K,N); det=false(K,N);
F=[eye(3),dt*eye(3);zeros(3),eye(3)];
Q=100*[dt^3/3*eye(3),dt^2/2*eye(3);dt^2/2*eye(3),dt*eye(3)];
ref=zeros(6,N); P=zeros(6,6,N); assignedId=zeros(K,N);
for k=1:K
    z=Z{k}; M=size(z,2); xyz=zeros(3,M); covs=zeros(3,3,M);
    for m=1:M
        xyz(:,m)=polarToCartesian(z(1:3,m),radarPosition);
        J=polarToCartesianJacobian(z(1:3,m)); covs(:,:,m)=J*R(1:3,1:3)*J';
    end
    if k==1
        assignment=order;
        for j=1:N
            m=assignment(j); los=xyz(:,m)-radarPosition; los=los/norm(los);
            v=zeros(3,1); if useDoppler, v=z(4,m)*los; end
            ref(:,j)=[xyz(:,m);v]; P(:,:,j)=blkdiag(covs(:,:,m),100^2*eye(3));
        end
    else
        C=inf(N,M); H=[eye(3),zeros(3)]; gate=16.27;
        if useDoppler, gate=18.47; end % chi-square 99.9%, 3/4 DOF
        for j=1:N
            ref(:,j)=F*ref(:,j); P(:,:,j)=F*P(:,:,j)*F'+Q;
            for m=1:M
                h=H; obs=xyz(:,m); r=covs(:,:,m);
                if useDoppler
                    los=xyz(:,m)-radarPosition; los=los/norm(los);
                    h=[h;zeros(1,3),los']; obs=[obs;z(4,m)]; r=blkdiag(r,R(4,4));
                end
                v=obs-h*ref(:,j); S=h*P(:,:,j)*h'+r; d=v'*(S\v);
                if d<=gate, C(j,m)=d; end
            end
        end
        assignment=globalAssign(C,gate);
    end
    for j=1:N
        m=assignment(j); if m==0, continue; end
        zz(:,k,j)=z(:,m); cc(:,k,j)=xyz(:,m); rr(:,:,k,j)=covs(:,:,m); det(k,j)=true;
        assignedId(k,j)=ids{k}(m);
        if k>1
            [ref(:,j),P(:,:,j)]=cartUpdate(ref(:,j),P(:,:,j),xyz(:,m),covs(:,:,m),z(4,m),sqrt(R(4,4)),radarPosition,useDoppler);
        end
    end
end
names={'Alpha-Beta','KF','EKF','IMM','Singer KF','AKF'};
X=nan(6,K,N,6); starts=zeros(1,N);
for j=1:N
    if nnz(det(:,j))<10, warning('Трасса %d: недостаточно отметок',j); continue; end
    [a,b,c,d,e,f,~,~,~,starts(j)]=runFilters(time,zz(:,:,j),cc(:,:,j),rr(:,:,:,j),det(:,j)',R,radarPosition,useDoppler);
    tmp={a,b,c,d(1:6,:),e(1:6,:),f};
    for n=1:6, X(:,:,j,n)=tmp{n}; end
end
pos=nan(N,6); vel=pos; pooledP=nan(1,6); pooledV=pooledP;
for n=1:6
    ep=[]; ev=[];
    for j=1:N
        if starts(j)==0, continue; end
        idx=starts(j):K; target=truth(1:6,idx,mapping(j)); err=X(:,idx,j,n)-target;
        p=sum(err(1:3,:).^2,1); v=sum(err(4:6,:).^2,1);
        pos(j,n)=sqrt(mean(p)); vel(j,n)=sqrt(mean(v)); ep=[ep,p]; ev=[ev,v];
    end
    pooledP(n)=sqrt(mean(ep)); pooledV(n)=sqrt(mean(ev));
end
% Покадровые RMSE азимута и угла места (4 × 6, как pos/vel).
% Оценка положения переводится в углы той же формулой, что и
% stateToPolarMeasurement; сравнение с истиной — в ГРАДУСАХ.
az=nan(N,6); el=az; pooledAz=nan(1,6); pooledEl=pooledAz;
for n=1:6
    eaz2=[]; eel2=[];
    for j=1:N
        if starts(j)==0, continue; end
        idx=starts(j):K;
        tpos=truth(1:3,idx,mapping(j));      % 3 × numel(idx)
        epos=X(1:3,idx,j,n);                 % 3 × numel(idx)
        taz=atan2(tpos(2,:),tpos(1,:));
        tel=atan2(tpos(3,:),hypot(tpos(1,:),tpos(2,:)));
        eaz=atan2(epos(2,:),epos(1,:));
        eel=atan2(epos(3,:),hypot(epos(1,:),epos(2,:)));
        daz=rad2deg(wrapAngle(eaz-taz));     % ошибка по азимуту, град
        delel=rad2deg(wrapAngle(eel-tel));   % ошибка по углу места, град
        ok=isfinite(daz) & isfinite(delel);
        daz=daz(ok); delel=delel(ok);
        az(j,n)=sqrt(mean(daz.^2));
        el(j,n)=sqrt(mean(delel.^2));
        eaz2=[eaz2,daz.^2]; eel2=[eel2,delel.^2];
    end
    pooledAz(n)=sqrt(mean(eaz2));
    pooledEl(n)=sqrt(mean(eel2));
end

fprintf('\n===== ЧЕТЫРЕ ЦЕЛИ: GNN, уровень отметок =====\n');
for j=1:N
    correct=nnz(det(:,j) & assignedId(:,j)==mapping(j)); wrong=nnz(det(:,j))-correct;
    fprintf('Трасса %d (цель %d): верно %d, неверно %d, пропуски %d\n',j,mapping(j),correct,wrong,K-nnz(det(:,j)));
end
for n=1:6
    fprintf('%-14s RMSE XYZ %.3f м; V %.3f м/с; Az %.3f°; El %.3f°\n', ...
            names{n},pooledP(n),pooledV(n),pooledAz(n),pooledEl(n));
end
figure('Name','Multi-target trajectories','Color','w'); colors=lines(N);
for n=1:6
    subplot(2,3,n); hold on;
    for j=1:N
        t=truth(:,:,mapping(j)); x=X(:,:,j,n);
        plot3(t(1,:),t(2,:),t(3,:),'--','Color',colors(j,:));
        plot3(x(1,:),x(2,:),x(3,:),'-','Color',colors(j,:));
    end
    grid on; axis equal; view(3); title(names{n}); xlabel('X'); ylabel('Y'); zlabel('Z');
end
figure('Name','Multi-target RMSE','Color','w');
subplot(2,2,1); bar(pos'); grid on; set(gca,'XTick',1:6,'XTickLabel',names);
ylabel('RMSE XYZ, м');
legend(arrayfun(@(j)sprintf('Цель %d',j),mapping,'UniformOutput',false), ...
       'Location','best');
title('Положение');

subplot(2,2,2); bar(vel'); grid on; set(gca,'XTick',1:6,'XTickLabel',names);
ylabel('RMSE V, м/с');
title('Скорость');

subplot(2,2,3); bar(az'); grid on; set(gca,'XTick',1:6,'XTickLabel',names);
ylabel('RMSE az, град');
title('Азимут');

subplot(2,2,4); bar(el'); grid on; set(gca,'XTick',1:6,'XTickLabel',names);
ylabel('RMSE el, град');
title('Угол места');
out=struct('truth',truth,'estimates',X,'mapping',mapping, ...
           'assignedId',assignedId,'detected',det, ...
           'rmsePosition',pos,'rmseVelocity',vel, ...
           'rmseAzimuth',az,'rmseElevation',el, ...
           'pooledPosition',pooledP,'pooledVelocity',pooledV, ...
           'pooledAzimuth',pooledAz,'pooledElevation',pooledEl, ...
           'measurements',{Z});
end

function best=globalAssign(C,missCost)
% Точное переборное глобальное назначение для малого числа целей.
[N,M]=size(C); best=zeros(1,N); bestCost=inf;
[best,~]=assignSearch(C,missCost,1,false(1,M),zeros(1,N),0,best,bestCost);
end
function [best,bestCost]=assignSearch(C,missCost,j,used,a,cost,best,bestCost)
if cost>=bestCost, return; end
if j>size(C,1), best=a; bestCost=cost; return; end
a(j)=0;
[best,bestCost]=assignSearch(C,missCost,j+1,used,a,cost+missCost,best,bestCost);
for m=1:size(C,2)
    if ~used(m) && isfinite(C(j,m))
        u=used; u(m)=true; a(j)=m;
        [best,bestCost]=assignSearch(C,missCost,j+1,u,a,cost+C(j,m),best,bestCost);
    end
end
end

function code=makeMSequence(order)
% Примитивный полином x^5+x^2+1; остальные порядки не заданы.
if order~=5, error('Для mseq поддерживается порядок 5.'); end
reg=ones(1,5); code=zeros(1,31);
for k=1:31
    code(k)=2*reg(1)-1; reg=[reg(2:5),mod(reg(1)+reg(3),2)];
end
end
