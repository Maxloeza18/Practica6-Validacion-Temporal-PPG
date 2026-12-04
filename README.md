# Práctica 6: Evaluación de Latencia Digital y Concordancia Temporal en Señales PPG (MAX30102 vs. Biopac SS4LA)

**Experiencia Educativa:** Instrumentación Biomédica (NRC: 16527)  
**Programa Educativo:** Ingeniería en Instrumentación Electrónica — Universidad Veracruzana  
**Autor:** José Maximiliano Hernández Loeza  

## Descripción del Proyecto
Caracterización metrológica de la latencia determinista ($\overline{\tau}_{\text{latencia}}$), dispersión temporal o *jitter* ($\sigma_{\tau}$) y concordancia latido a latido del Tiempo de Llegada del Pulso (PAT) entre un sistema digital basado en **ESP32 + MAX30102** ($f_s = 400\text{ Hz}$, 18 bits, lectura por interrupción externa `INT`) y un sistema analógico de referencia **Biopac MP36 + SS4LA** ($f_s = 1000\text{ Hz}$) en $N = 6$ voluntarios sanos bajo dos configuraciones anatómicas (`REG1` basal y `REG2` intercambio de dedos).

## Contenido del Repositorio
* `Bitacora_Sujetos.csv`: Registro antropométrico de los 6 voluntarios (3 mujeres, 3 hombres) y corriente de excitación infrarroja ($\lambda_{\text{IR}} = 880\text{ nm}$, $8.1\text{ mA}$).
* `datos_crudos/`: 36 archivos sin filtrar correspondientes a los 6 sujetos en `REG1` y `REG2`:
  * `.csv`: Muestras crudas del MAX30102 a $400\text{ Hz}$ (`Tiempo_us`, `Trigger`, `PPG_IR_MAX30102`, `PPG_RED_MAX30102`).
  * `.acq` y `.txt`: Registros nativos y exportados de Biopac MP36 a $1000\text{ Hz}$ (CH1 ECG Derivación I, CH2 PPG SS4LA, CH3 Trigger).
* `scripts/`:
  * `Firmware_MAX30102_P1_v2.ino`: Firmware para ESP32 con bus $\text{I}^2\text{C}$ a $400\text{ kHz}$, `SAMPLE_AVG = 1`, interrupción externa por flanco de bajada en GPIO 27 (`DATARDY`) y pulso de sincronización en GPIO 25.
  * `guardar.m`: Adquisición serial en MATLAB ($250\,000\text{ baudios}$) con verificación de integridad temporal $\Delta t \in [1500, 3500]\text{ }\mu\text{s}$.
  * `PROCESADORDATOS.m`: Remuestreo cúbico (`spline`) a $1000\text{ Hz}$, estimación de SNR por PSD de Welch, filtrado Butterworth SOS de fase cero (`filtfilt`), correlación cruzada normalizada de $d\text{PPG}/dt$ en ventanas de $10\text{ s}$ y concordancia de PAT.
  * `figuras/`: Conjunto completo de 36 gráficas diagnósticas en formato `.png` ($6\text{ sujetos} \times 2\text{ registros} \times 3\text{ figuras}$: PSD de Welch, detección de puntos fiduciales y concordancia latido a latido de PAT).
* `resultados_consola/`: Salidas tabulares generadas por MATLAB para cada participante (`P1` a `P6`).
* `reporte/Reporte_Practica6_IEEE.pdf`: Artículo técnico completo en formato IEEE a doble columna.
