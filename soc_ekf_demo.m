%% Estimation du SoC d'une cellule Li-ion : comptage de Coulomb vs EKF
% Robustesse aux erreurs de modele et analyse d'observabilite (NMC / LFP)
% Auteure : Farida Djelika Salambere - ESPRIT, decembre 2026
% MATLAB R2022b, aucune toolbox requise
%
% Modele de Thevenin 1RC, convention : I > 0 en decharge.
% Etat : x = [SoC ; V1]
%   SoC[k+1] = SoC[k] - dt*I[k]/(3600*Q)
%   V1[k+1]  = a*V1[k] + R1*(1-a)*I[k],   a = exp(-dt/(R1*C1))
% Sortie :
%   Vbat = OCV(SoC) - V1 - R0*I

clear; clc; close all;
rng(0);   % graine aleatoire -> resultats reproductibles

%% 0. Choix de la cellule
cellule = 'NMC';   % 'NMC' ou 'LFP'

%% 1. Parametres de la cellule (ordres de grandeur d'une cellule 18650)
Q  = 2.5;      % capacite [Ah]
R0 = 0.05;     % resistance serie [ohm]
R1 = 0.02;     % resistance de polarisation [ohm]
C1 = 2000;     % capacite de polarisation [F] -> tau = 40 s
dt = 1;        % pas d'echantillonnage [s]
a  = exp(-dt/(R1*C1));

% Courbe OCV(SoC) (table + interpolation lisse pchip)
soc_pts = [0 .05 .1 .2 .3 .4 .5 .6 .7 .8 .9 .95 1];
if strcmp(cellule, 'NMC')
    ocv_pts = [3.00 3.35 3.45 3.55 3.62 3.66 3.70 3.77 3.86 3.95 4.05 4.11 4.18];
else
    ocv_pts = [2.50 3.10 3.20 3.25 3.27 3.28 3.29 3.30 3.31 3.32 3.34 3.38 3.60];
end
sat  = @(s) min(max(s, 0), 1);
ocv  = @(s) pchip(soc_pts, ocv_pts, sat(s));

% Derivee numerique : centree au milieu de la plage, decentree aux bornes 0 et 1
h    = 1e-4;
docv = @(s) (ocv(min(sat(s)+h,1)) - ocv(max(sat(s)-h,0))) ./ (min(sat(s)+h,1) - max(sat(s)-h,0));

%% 2. Profil de courant : paliers de charge, repos et decharge
N = 8000;
niveaux = [0 0.5 1 2 3 -1];          % courants possibles [A]
proba   = [.25 .2 .2 .15 .1 .1];     % probabilite de chaque niveau
cumP    = cumsum(proba);
I_true  = [];
while numel(I_true) < N
    duree   = randi([30 300]);
    courant = niveaux(find(rand <= cumP, 1));
    I_true  = [I_true, courant*ones(1, duree)]; %#ok<AGROW>
end
I_true = I_true(1:N);
t = (0:N-1)*dt;

%% 3. Simulation de la "vraie" cellule
soc_true = zeros(1,N);  v1_true = zeros(1,N);  V_true = zeros(1,N);
soc_true(1) = 0.90;
for k = 1:N
    V_true(k) = ocv(soc_true(k)) - v1_true(k) - R0*I_true(k);
    if k < N
        soc_true(k+1) = min(max(soc_true(k) - dt*I_true(k)/(3600*Q), 0), 1);
        v1_true(k+1)  = a*v1_true(k) + R1*(1-a)*I_true(k);
    end
end

% Mesures bruitees (capteur de courant avec biais)
sigma_V = 5e-3;  sigma_I = 10e-3;  biais_I = 20e-3;
V_meas = V_true + sigma_V*randn(1,N);
I_meas = I_true + biais_I + sigma_I*randn(1,N);

%% 4. Estimation initiale (volontairement fausse)
soc0_est = 0.50;

%% 5. Parametres utilises par les estimateurs (peuvent differer de la vraie cellule)
fQ  = 1.0;   % facteur d'erreur sur la capacite
fR0 = 1.0;   % facteur d'erreur sur R0
fR1 = 1.0;   % facteur d'erreur sur R1
Q_ekf  = fQ*Q;   R0_ekf = fR0*R0;   R1_ekf = fR1*R1;
a_ekf  = exp(-dt/(R1_ekf*C1));

% Comptage de Coulomb (meme capacite que l'EKF : comparaison equitable)
soc_cc = soc0_est - [0, cumsum(I_meas(1:end-1))]*dt/(3600*Q_ekf);

%% 6. Filtre de Kalman etendu
F  = [1 0; 0 a_ekf];
B  = [-dt/(3600*Q_ekf); R1_ekf*(1-a_ekf)];
Qk = diag([1e-8, 1e-6]);      % covariance du bruit de processus
Rk = (2*sigma_V)^2;           % covariance du bruit de mesure (un peu gonflee)

x = [soc0_est; 0];
P = diag([0.2^2, 1e-4]);
soc_ekf = zeros(1,N);  sig_ekf = zeros(1,N);

for k = 1:N
    % --- Correction avec la mesure de tension ---
    H      = [docv(x(1)), -1];
    y_pred = ocv(x(1)) - x(2) - R0_ekf*I_meas(k);
    S      = H*P*H' + Rk;
    K      = P*H'/S;
    x      = x + K*(V_meas(k) - y_pred);
    x(1)   = sat(x(1));                 % le SoC reste dans [0, 1]
    P      = (eye(2) - K*H)*P;
    soc_ekf(k) = x(1);
    sig_ekf(k) = sqrt(P(1,1));
    % --- Prediction ---
    x = F*x + B*I_meas(k);
    P = F*P*F' + Qk;
end

%% 7. Indicateurs
err_cc  = soc_cc  - soc_true;
err_ekf = soc_ekf - soc_true;
conv = find(abs(err_ekf) < 0.02, 1);
fprintf('Cellule %s | fQ = %.1f, fR0 = %.1f, fR1 = %.1f\n', cellule, fQ, fR0, fR1);
fprintf('Temps de convergence EKF (|erreur| < 2 %%) : %.0f s\n', t(conv));
fprintf('RMSE apres convergence  - EKF     : %.2f %%\n', 100*sqrt(mean(err_ekf(conv:end).^2)));
fprintf('Erreur max apres conv.  - EKF     : %.2f %%\n', 100*max(abs(err_ekf(conv:end))));
fprintf('RMSE apres convergence  - Coulomb : %.2f %%\n', 100*sqrt(mean(err_cc(conv:end).^2)));

%% 8. Figures : estimation du SoC
tm = t/60;
figure('Position', [100 100 900 800]);

subplot(3,1,1);
plot(tm, I_true, 'Color', [.5 .5 .5]); grid on;
ylabel('Courant [A]'); title('Profil de courant (I > 0 : décharge)');

subplot(3,1,2); hold on; grid on;
fill([tm, fliplr(tm)], 100*[soc_ekf-2*sig_ekf, fliplr(soc_ekf+2*sig_ekf)], ...
     [0.6 0.75 0.95], 'EdgeColor', 'none', 'FaceAlpha', 0.4);
plot(tm, 100*soc_true, 'k', 'LineWidth', 2);
plot(tm, 100*soc_cc, 'r--');
plot(tm, 100*soc_ekf, 'b');
ylabel('SoC [%]');
legend('EKF \pm2\sigma', 'SoC réel', 'Comptage de Coulomb', 'EKF', 'Location', 'southwest');
title(sprintf('Estimation du SoC (%s) — SoC initial estimé à %.0f %% (réel : %.0f %%)', ...
      cellule, 100*soc0_est, 100*soc_true(1)));

subplot(3,1,3); hold on; grid on;
plot(tm, 100*err_cc, 'r--');
plot(tm, 100*err_ekf, 'b');
yline(0, 'k');
ylabel('Erreur [%]'); xlabel('Temps [min]');
legend('Coulomb', 'EKF', 'Location', 'east');

exportgraphics(gcf, 'soc_ekf_resultats.png', 'Resolution', 150);

%% 9. Analyse d'observabilite
% Pente de l'OCV sur toute la plage de SoC
s_grid = linspace(0.01, 0.99, 200);
h_grid = docv(s_grid);

% Indice d'observabilite le long de la vraie trajectoire :
% plus petite valeur singuliere de O = [H ; H*F]
h_traj = docv(soc_true);
smin   = zeros(1,N);
for k = 1:N
    O = [h_traj(k), -1 ; h_traj(k), -a];
    smin(k) = min(svd(O));
end
fprintf('\nPente OCV min / max sur [1 %%, 99 %%] : %.3f / %.3f V\n', min(h_grid), max(h_grid));
fprintf('Indice d''observabilite min / max sur la trajectoire : %.2e / %.2e\n', min(smin), max(smin));

figure('Position', [150 150 900 800]);

subplot(3,1,1);
plot(100*s_grid, ocv(s_grid), 'LineWidth', 1.5); grid on;
xlabel('SoC [%]'); ylabel('OCV [V]');
title(sprintf('Courbe OCV(SoC) — cellule %s', cellule));

subplot(3,1,2);
plot(100*s_grid, h_grid, 'LineWidth', 1.5); grid on;
xlabel('SoC [%]'); ylabel('dOCV/dSoC [V]');
title('Pente de l''OCV = information apportée par la tension');

subplot(3,1,3);
yyaxis left;
plot(tm, smin, 'LineWidth', 1.2); ylabel('Indice d''observabilité');
yyaxis right;
plot(tm, 100*abs(err_ekf)); ylabel('|Erreur EKF| [%]');
grid on; xlabel('Temps [min]');
title('Observabilité le long de la trajectoire vs erreur de l''EKF');

exportgraphics(gcf, 'observabilite.png', 'Resolution', 150);
