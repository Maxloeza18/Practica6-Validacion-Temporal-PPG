%% ========================================================================
%  PRÁCTICA 6: Caracterización Metrológica de Latencia Digital y 
%  Concordancia Temporal en Fotopletismografía (MAX30102 vs. Biopac SS4LA)
%  Versión con rectificación automática de polaridad (ECG + ambos PPG)
%  ========================================================================
clear; clc; close all;

%% 1. Configuración de Archivos y Parámetros Globales
fs = 1000;                           % Frecuencia objetivo uniforme (1000 Hz)
auto_polaridad = true;               % Rectifica automáticamente ECG, Biopac y MAX30102

% Detecta automáticamente la carpeta donde está guardado este archivo .m
ruta_carpeta = fileparts(mfilename('fullpath'));
if isempty(ruta_carpeta)
    ruta_carpeta = pwd;
end

% Configurar grabación limpia del Command Window en archivo de texto
format compact;
archivo_log = fullfile(ruta_carpeta, 'Reporte_Procesamiento_P6.txt');
if isfile(archivo_log)
    delete(archivo_log); % Borra el anterior para evitar que se dupliquen ejecuciones
end
diary(archivo_log);

% Emparejamiento exacto: {Etiqueta, Archivo_Biopac_TXT, Archivo_MAX30102_CSV}
% Deja activo el juego de archivos que corresponde a tu carpeta:
pares = {
    'REG1', 'P6_AAAM_SUJ6Y_REG1.txt', 'P6_AAAM_SUJ6Y_REG1.csv';
    'REG2', 'P6_AAAM_SUJ6Y_REG2.txt', 'P6_AAAM_SUJ6Y_REG2.csv'
};
% pares = {
%   'REG1', 'P6_AAAM_SUJ6Y_REG1.txt', 'P6_AAAM_SUJ6Y_REG1.csv';
%   'REG2', 'P6_AAAM_SUJ6Y_REG2.txt', 'P6_AAAM_SUJ6Y_REG2.csv'
% };

% Parámetros para PSD de Welch (Ventanas Hanning de 4 s, 50% traslape)
duracion_ventana_s = 4;
N_ventana          = duracion_ventana_s * fs;   % 4000 muestras
N_traslape         = N_ventana / 2;             % 2000 muestras (50%)
N_fft              = N_ventana;                 % 4000 puntos FFT
ventana_hann       = hanning(N_ventana);

% Diseño estable en Secciones de Segundo Orden (SOS) para evitar RCOND ~ 1e-16:
% 1) Filtro pasa-banda Butterworth 4.º orden (0.5 - 15 Hz) para PPG
[z_ppg, p_ppg, k_ppg] = butter(4, [0.5 15] / (fs/2), 'bandpass');
[sos_ppg, g_ppg]      = zp2sos(z_ppg, p_ppg, k_ppg);

% 2) Filtro pasa-banda Butterworth 4.º orden (0.5 - 35 Hz) para picos R en ECG
[z_ecg, p_ecg, k_ecg] = butter(4, [0.5 35] / (fs/2), 'bandpass');
[sos_ecg, g_ecg]      = zp2sos(z_ecg, p_ecg, k_ecg);

% Estructura para almacenar métricas comparativas entre REG1 y REG2
resumen = struct();

%% 2. Bucle Principal de Procesamiento Independiente (REG1 y REG2)
for r = 1:size(pares, 1)
    tag         = pares{r, 1};
    archivo_txt = fullfile(ruta_carpeta, pares{r, 2});
    archivo_csv = fullfile(ruta_carpeta, pares{r, 3});

    fprintf('\n====================================================================\n');
    fprintf(' PROCESANDO %s | Biopac: %s | MAX30102: %s\n', tag, pares{r, 2}, pares{r, 3});
    fprintf('====================================================================\n');

    if ~isfile(archivo_txt) || ~isfile(archivo_csv)
        diary off;
        error('No se encontró "%s" o "%s" en "%s".', pares{r, 2}, pares{r, 3}, ruta_carpeta);
    end

    %% --- A. Lectura de Datos Crudos ---
    datos_bio = rmmissing(readmatrix(archivo_txt));
    if size(datos_bio, 2) < 4
        datos_bio = rmmissing(readmatrix(archivo_txt, 'NumHeaderLines', 13));
    end
    datos_max = readtable(archivo_csv);

    % Detectar automáticamente si la columna 1 de Biopac está en minutos o en segundos
    if median(diff(datos_bio(:, 1))) < 1e-4
        t_bio = datos_bio(:, 1) * 60;   % Minutos -> Segundos
    else
        t_bio = datos_bio(:, 1);        % Ya en segundos (paso 0.001 s)
    end
    ecg_bio  = datos_bio(:, 2);         % CH1: ECG [mV]
    ppg_bio  = datos_bio(:, 3);         % CH2: PPG SS4LA [mV]
    trig_bio = datos_bio(:, 4);         % CH3: Trigger [mV]

    %% --- B. Detección Automática de Trigger en Alto y Recorte ---
    umbral_bio  = (max(trig_bio) + min(trig_bio)) / 2;
    alto_bio    = trig_bio > umbral_bio;
    cambios_bio = diff([0; alto_bio; 0]);
    subidas_bio = find(cambios_bio == 1);
    bajadas_bio = find(cambios_bio == -1) - 1;

    [~, idx_pulso_bio] = max(bajadas_bio - subidas_bio);
    ini_bio = subidas_bio(idx_pulso_bio);
    fin_bio = bajadas_bio(idx_pulso_bio);

    t_bio_rec   = t_bio(ini_bio:fin_bio) - t_bio(ini_bio);
    ecg_bio_rec = ecg_bio(ini_bio:fin_bio);
    ppg_bio_rec = ppg_bio(ini_bio:fin_bio);

    trig_max = datos_max.Trigger;
    if max(trig_max) == min(trig_max)
        ini_max = 1;
        fin_max = height(datos_max);
    else
        umbral_max  = (max(trig_max) + min(trig_max)) / 2;
        alto_max    = trig_max > umbral_max;
        cambios_max = diff([0; alto_max; 0]);
        subidas_max = find(cambios_max == 1);
        bajadas_max = find(cambios_max == -1) - 1;

        [~, idx_pulso_max] = max(bajadas_max - subidas_max);
        ini_max = subidas_max(idx_pulso_max);
        fin_max = bajadas_max(idx_pulso_max);
    end

    t_max_rec  = (datos_max.Tiempo_us(ini_max:fin_max) - datos_max.Tiempo_us(ini_max)) / 1e6;
    ppg_ir_rec = double(datos_max.PPG_IR_MAX30102(ini_max:fin_max));

    [t_max_rec, idx_unicos] = unique(t_max_rec, 'stable');
    ppg_ir_rec = ppg_ir_rec(idx_unicos);

    pct_rango = 100 * mean(ppg_ir_rec) / 262144;
    fprintf('Nivel DC crudo MAX30102 : %.0f cuentas (%.1f%% de 2^18; ideal 40%%-75%%)\n', ...
            mean(ppg_ir_rec), pct_rango);

    %% --- C. Alineación y Remuestreo Cúbico (Spline) a 1000 Hz ---
    duracion_comun = min(t_bio_rec(end), t_max_rec(end));
    t_sync         = (0 : 1/fs : duracion_comun)';

    ecg_sync     = interp1(t_bio_rec, ecg_bio_rec, t_sync, 'linear');
    ppg_bio_sync = interp1(t_bio_rec, ppg_bio_rec, t_sync, 'linear');
    ppg_max_sync = interp1(t_max_rec, ppg_ir_rec,  t_sync, 'spline');

    fprintf('Ventana sincronizada    : %.2f s (%d muestras a %d Hz)\n', ...
            duracion_comun, length(t_sync), fs);

    %% --- D. Control de Calidad de Señal (SNR por PSD de Welch) ---
    ecg_sin_dc     = detrend(ecg_sync);
    ppg_bio_sin_dc = detrend(ppg_bio_sync);
    ppg_max_sin_dc = detrend(ppg_max_sync);

    [Pxx_ecg, f]     = pwelch(ecg_sin_dc,     ventana_hann, N_traslape, N_fft, fs);
    [Pxx_ppg_bio, ~] = pwelch(ppg_bio_sin_dc, ventana_hann, N_traslape, N_fft, fs);
    [Pxx_ppg_max, ~] = pwelch(ppg_max_sin_dc, ventana_hann, N_traslape, N_fft, fs);

    P_sig_ecg  = bandpower(Pxx_ecg, f, [0.5 35],  'psd');
    P_noi_ecg  = bandpower(Pxx_ecg, f, [40 100],  'psd');
    P_60hz_ecg = bandpower(Pxx_ecg, f, [59 61],   'psd');
    SNR_ecg_dB = 10 * log10(P_sig_ecg / P_noi_ecg);

    P_sig_bio      = bandpower(Pxx_ppg_bio, f, [0.5 12], 'psd');
    P_noi_bio      = bandpower(Pxx_ppg_bio, f, [15 35],  'psd');
    SNR_ppg_bio_dB = 10 * log10(P_sig_bio / P_noi_bio);

    P_sig_max      = bandpower(Pxx_ppg_max, f, [0.5 12], 'psd');
    P_noi_max      = bandpower(Pxx_ppg_max, f, [15 35],  'psd');
    SNR_ppg_max_dB = 10 * log10(P_sig_max / P_noi_max);

    fprintf('--- Resultados de Calidad de Señal (SNR) ---\n');
    fprintf('SNR ECG (Biopac SS2L)   : %.2f dB (Potencia 60 Hz = %.2f%% de señal ECG)\n', ...
            SNR_ecg_dB, 100 * P_60hz_ecg / P_sig_ecg);
    fprintf('SNR PPG (Biopac SS4LA)  : %.2f dB\n', SNR_ppg_bio_dB);
    fprintf('SNR PPG (MAX30102 IR)   : %.2f dB\n', SNR_ppg_max_dB);

    if (SNR_ppg_bio_dB < 12) || (SNR_ppg_max_dB < 12)
        warning('REGISTRO RECHAZADO (%s): Al menos un canal PPG tiene SNR < 12 dB.', tag);
    else
        fprintf('ESTADO (%s): Registro ACEPTADO (SNR >= 12 dB en ambos canales ópticos).\n', tag);
    end

    %% --- E. Filtrado de Fase Cero, Rectificación de Polaridad (ECG y PPG) y Derivada ---
    ecg_filt     = filtfilt(sos_ecg, g_ecg, ecg_sin_dc);
    ppg_bio_filt = filtfilt(sos_ppg, g_ppg, ppg_bio_sin_dc);
    ppg_max_filt = filtfilt(sos_ppg, g_ppg, ppg_max_sin_dc);

    if auto_polaridad
        idx_est = (t_sync >= 2) & (t_sync <= duracion_comun - 2);

        % 1) Rectificar ECG: los complejos QRS tienen asimetría positiva cuando R apunta arriba
        if skewness(ecg_filt(idx_est)) < 0
            ecg_filt = -ecg_filt;
            fprintf('Polaridad ECG           : Invertida automáticamente (picos R hacia arriba).\n');
        else
            fprintf('Polaridad ECG           : Directa (picos R hacia arriba).\n');
        end

        % 2) Rectificar PPG Biopac independientemente: la subida sistólica es más rápida que la caída
        if skewness(gradient(ppg_bio_filt(idx_est), 1/fs)) < 0
            ppg_bio_filt = -ppg_bio_filt;
            fprintf('Polaridad PPG Biopac    : Invertida automáticamente (corrección por sensor en uña).\n');
        else
            fprintf('Polaridad PPG Biopac    : Directa (picos sistólicos hacia arriba).\n');
        end

        % 3) Rectificar PPG MAX30102 independientemente
        if skewness(gradient(ppg_max_filt(idx_est), 1/fs)) < 0
            ppg_max_filt = -ppg_max_filt;
            fprintf('Polaridad PPG MAX30102  : Invertida automáticamente (picos sistólicos hacia arriba).\n');
        else
            fprintf('Polaridad PPG MAX30102  : Directa (picos sistólicos hacia arriba).\n');
        end
    end

    % Primera derivada temporal normalizada (dPPG/dt) usando escala robusta (percentil 99.5)
    dPPG_bio_raw = gradient(ppg_bio_filt, 1/fs);
    dPPG_max_raw = gradient(ppg_max_filt, 1/fs);

    escala_d_bio = prctile(abs(dPPG_bio_raw(t_sync >= 1 & t_sync <= duracion_comun - 1)), 99.5);
    escala_d_max = prctile(abs(dPPG_max_raw(t_sync >= 1 & t_sync <= duracion_comun - 1)), 99.5);

    dPPG_Biopac = dPPG_bio_raw / escala_d_bio;
    dPPG_MAX    = dPPG_max_raw / escala_d_max;

    %% --- F. Latencia (tau_media) y Jitter (sigma_tau) en 12 Ventanas de 10 s ---
    N_win_10s    = 10 * fs;
    num_ventanas = min(12, floor(length(t_sync) / N_win_10s));
    tau_k        = nan(num_ventanas, 1);
    corr_max_k   = nan(num_ventanas, 1);

    for k = 1:num_ventanas
        idx_ini = (k - 1) * N_win_10s + 1;
        idx_fin = k * N_win_10s;

        seg_max = dPPG_MAX(idx_ini:idx_fin);
        seg_bio = dPPG_Biopac(idx_ini:idx_fin);

        [R_xy, lags] = xcorr(seg_max, seg_bio, 'normalized');

        % Buscar desfase positivo (tau_k > 0) acotado al rango instrumental/fisiológico (<= 100 ms)
        mascara_pos = (lags > 0) & (lags <= round(0.10 * fs));
        R_pos       = R_xy(mascara_pos);
        lags_pos    = lags(mascara_pos);

        [corr_max_k(k), idx_pico] = max(R_pos);
        tau_k(k)                  = lags_pos(idx_pico) / fs;   % Retardo en segundos
    end

    tau_latencia = mean(tau_k, 'omitnan');         % Retardo determinista medio (s)
    sigma_tau    = std(tau_k, 'omitnan');          % Jitter temporal (s)

    fprintf('--- Latencia Digital y Jitter (%d ventanas de 10 s) ---\n', num_ventanas);
    fprintf('Correlación cruzada med.: %.3f (1.0 = forma de onda idéntica)\n', mean(corr_max_k, 'omitnan'));
    fprintf('Latencia media (tau)    : %.2f ms\n', tau_latencia * 1000);
    fprintf('Jitter (sigma_tau)      : %.2f ms\n', sigma_tau * 1000);

    %% --- G. Cálculo de PAT Latido a Latido y Análisis de Concordancia ---
    % Detección de picos R en ECG ya rectificado (t_R[n])
    prom_ecg = 0.35 * (prctile(ecg_filt, 99) - prctile(ecg_filt, 5));
    [~, locs_R] = findpeaks(ecg_filt, ...
        'MinPeakDistance', round(0.45 * fs), ...
        'MinPeakProminence', prom_ecg);

    PAT_Biopac    = [];
    PAT_MAX_crudo = [];
    t_R_validos   = [];
    t_pie_bio_vec = [];
    t_pie_max_vec = [];

    % Búsqueda del pie de onda (máximo de dPPG/dt) entre 80 ms y 500 ms tras cada R
    win_min = round(0.08 * fs);
    win_max = round(0.50 * fs);

    for n = 1:length(locs_R)
        idx_R = locs_R(n);
        if (idx_R + win_max) <= length(t_sync)
            rango = (idx_R + win_min) : (idx_R + win_max);

            [~, pos_bio] = max(dPPG_Biopac(rango));
            [~, pos_max] = max(dPPG_MAX(rango));

            t_R_n       = t_sync(idx_R);
            t_pie_bio_n = t_sync(rango(pos_bio));
            t_pie_max_n = t_sync(rango(pos_max));

            t_R_validos(end+1, 1)   = t_R_n;
            t_pie_bio_vec(end+1, 1) = t_pie_bio_n;
            t_pie_max_vec(end+1, 1) = t_pie_max_n;

            PAT_Biopac(end+1, 1)    = t_pie_bio_n - t_R_n;
            PAT_MAX_crudo(end+1, 1) = t_pie_max_n - t_R_n;
        end
    end

    % Compensación metrológica: PAT_MAX,comp[n] = PAT_MAX,crudo[n] - tau_latencia
    PAT_MAX_comp  = PAT_MAX_crudo - tau_latencia;

    % Errores temporales latido a latido pre y post compensación
    dPAT_crudo = PAT_MAX_crudo - PAT_Biopac;
    dPAT_comp  = PAT_MAX_comp  - PAT_Biopac;

    fprintf('--- Concordancia de PAT (%d latidos válidos) ---\n', length(PAT_Biopac));
    fprintf('PAT Biopac (Ref)        : %.2f +/- %.2f ms\n', mean(PAT_Biopac)*1000,    std(PAT_Biopac)*1000);
    fprintf('PAT MAX30102 Crudo      : %.2f +/- %.2f ms\n', mean(PAT_MAX_crudo)*1000, std(PAT_MAX_crudo)*1000);
    fprintf('PAT MAX30102 Compensado : %.2f +/- %.2f ms\n', mean(PAT_MAX_comp)*1000,  std(PAT_MAX_comp)*1000);
    fprintf('Error dPAT Crudo        : %.2f +/- %.2f ms\n', mean(dPAT_crudo)*1000,    std(dPAT_crudo)*1000);
    fprintf('Error dPAT Compensado   : %.2f +/- %.2f ms\n', mean(dPAT_comp)*1000,     std(dPAT_comp)*1000);

    %% --- H. Guardar Resultados para Comparación Final ---
    resumen(r).Registro          = string(tag);
    resumen(r).SNR_ECG_dB        = round(SNR_ecg_dB, 2);
    resumen(r).SNR_PPG_Bio_dB    = round(SNR_ppg_bio_dB, 2);
    resumen(r).SNR_PPG_MAX_dB    = round(SNR_ppg_max_dB, 2);
    resumen(r).Corr_Cruzada      = round(mean(corr_max_k, 'omitnan'), 3);
    resumen(r).Tau_Latencia_ms   = round(tau_latencia * 1000, 2);
    resumen(r).Jitter_Sigma_ms   = round(sigma_tau * 1000, 2);
    resumen(r).PAT_Bio_Media_ms  = round(mean(PAT_Biopac) * 1000, 2);
    resumen(r).PAT_Bio_DE_ms     = round(std(PAT_Biopac) * 1000, 2);
    resumen(r).PAT_MAX_Crudo_ms  = round(mean(PAT_MAX_crudo) * 1000, 2);
    resumen(r).PAT_MAX_Comp_ms   = round(mean(PAT_MAX_comp) * 1000, 2);
    resumen(r).Error_Crudo_ms    = round(mean(dPAT_crudo) * 1000, 2);
    resumen(r).Error_Comp_ms     = round(mean(dPAT_comp) * 1000, 2);
    resumen(r).Error_Comp_DE_ms  = round(std(dPAT_comp) * 1000, 2);

    %% --- I. Gráficas de Verificación por Registro ---
    % Figura 1: Densidad Espectral de Potencia (PSD Welch)
    figure('Name', sprintf('PSD Welch - %s', tag), 'Color', 'w');
    subplot(3,1,1);
    plot(f, 10*log10(Pxx_ecg), 'k'); xlim([0 100]); grid on;
    title(sprintf('%s - PSD ECG Biopac (SNR = %.2f dB)', tag, SNR_ecg_dB));
    ylabel('PSD (dB/Hz)');

    subplot(3,1,2);
    plot(f, 10*log10(Pxx_ppg_bio), 'b'); xlim([0 40]); grid on;
    title(sprintf('%s - PSD PPG Biopac SS4LA (SNR = %.2f dB)', tag, SNR_ppg_bio_dB));
    ylabel('PSD (dB/Hz)');

    subplot(3,1,3);
    plot(f, 10*log10(Pxx_ppg_max), 'r'); xlim([0 40]); grid on;
    title(sprintf('%s - PSD PPG MAX30102 IR (SNR = %.2f dB)', tag, SNR_ppg_max_dB));
    ylabel('PSD (dB/Hz)'); xlabel('Frecuencia (Hz)');

    % Figura 2: Alineación Temporal, Derivadas y Detección de Puntos Fiduciales (zoom 10-20 s)
    idx_zoom = (t_sync >= 10) & (t_sync <= 20);
    ppg_bio_plot = ppg_bio_filt / max(abs(ppg_bio_filt(idx_zoom)));
    ppg_max_plot = ppg_max_filt / max(abs(ppg_max_filt(idx_zoom)));

    figure('Name', sprintf('Señales y Puntos Fiduciales - %s', tag), 'Color', 'w');
    subplot(3,1,1);
    plot(t_sync, ecg_filt, 'k'); hold on;
    plot(t_R_validos, ecg_filt(locs_R(1:length(t_R_validos))), 'ro', 'MarkerSize', 5);
    xlim([10 20]); grid on; ylabel('ECG (mV)');
    title(sprintf('%s - ECG y Picos R (Zoom 10-20 s)', tag));

    subplot(3,1,2);
    plot(t_sync, ppg_bio_plot, 'b', 'LineWidth', 1.1); hold on;
    plot(t_sync, ppg_max_plot, 'r--', 'LineWidth', 1.1);
    xlim([10 20]); grid on; ylabel('PPG Norm.');
    legend('Biopac SS4LA (Ref)', 'MAX30102 IR (Filtrado)');
    title('Ondas PPG Filtradas (0.5 - 15 Hz, SOS Fase Cero)');

    subplot(3,1,3);
    plot(t_sync, dPPG_Biopac, 'b'); hold on;
    plot(t_sync, dPPG_MAX, 'r--');
    plot(t_pie_bio_vec, interp1(t_sync, dPPG_Biopac, t_pie_bio_vec), 'bo', 'MarkerSize', 5);
    plot(t_pie_max_vec, interp1(t_sync, dPPG_MAX,    t_pie_max_vec), 'rx', 'MarkerSize', 6);
    xlim([10 20]); grid on; ylabel('dPPG/dt Norm.'); xlabel('Tiempo (s)');
    title(sprintf('Primera Derivada y Pie de Onda (\\tau = %.2f ms, \\sigma_\\tau = %.2f ms)', ...
          tau_latencia*1000, sigma_tau*1000));

    % Figura 3: Evolución Latido a Latido del PAT (Crudo vs. Compensado)
    figure('Name', sprintf('Concordancia PAT - %s', tag), 'Color', 'w');
    plot(t_R_validos, PAT_Biopac * 1000,    'b-o', 'MarkerSize', 4); hold on;
    plot(t_R_validos, PAT_MAX_crudo * 1000, 'r--s', 'MarkerSize', 4);
    plot(t_R_validos, PAT_MAX_comp * 1000,  'g-^', 'MarkerSize', 4, 'LineWidth', 1.2);
    grid on; xlabel('Tiempo (s)'); ylabel('PAT (ms)');
    legend('PAT Biopac (Referencia)', 'PAT MAX30102 Crudo', 'PAT MAX30102 Compensado');
    title(sprintf('%s - Comparativa PAT Latido a Latido (Error residual: %.2f +/- %.2f ms)', ...
          tag, mean(dPAT_comp)*1000, std(dPAT_comp)*1000));
end

%% 3. Tabla Comparativa Final: REG1 vs. REG2
fprintf('\n====================================================================\n');
fprintf(' TABLA RESUMEN COMPARATIVA: REG1 vs. REG2\n');
fprintf('====================================================================\n');
tabla_final = struct2table(resumen);

% Imprimir en formato vertical (Métricas en filas, REG1/REG2 en columnas) para evitar cortes
tabla_vertical = rows2vars(tabla_final, 'VariableNamesSource', 'Registro');
tabla_vertical.Properties.VariableNames{1} = 'Metrica';
disp(tabla_vertical);

% Detener la grabación del Command Window
diary off;

% Exportar la tabla completa de 14 columnas sin pérdida de estructura
writetable(tabla_final, fullfile(ruta_carpeta, 'Tabla_Resumen_P6.txt'), 'Delimiter', '\t');
writetable(tabla_final, fullfile(ruta_carpeta, 'Tabla_Resumen_P6.xlsx'));

fprintf('\nArchivos exportados correctamente en: %s\n', ruta_carpeta);
