%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%> @file Autocollimation.m
%> @brief 3D-моделирование дифракции ПАВ в изотропном приближении и в 
%>        режиме автоколлимации (с учетом анизотропии подложки).
%>
%> Скрипт рассчитывает эволюцию поперечного профиля амплитуды пучка ПАВ 
%> на расстояниях от 1*lambda до 150*lambda (параболическая аппроксимация 
%> кривой медленности) для двух случаев:
%>   1. Изотропная модель (gamma = 0).
%>   2. Анизотропная подложка YZ-LiNbO3 в режиме автоколлимации 
%>      (gamma = -1.083, минимальная дифракционная расходимость).
%>
%> @references
%> Szabo, T. L., & Slobodnik, A. J. (1973). The effect of diffraction on 
%> the design of acoustic surface wave devices. IEEE Transactions on 
%> Sonics and Ultrasonics, 20(3), 240–251.
%>
%> @note Требует наличия функций fcs.m и fcs2.m (пакет EWA, S. J. Orfanidis).
%>
%> @authors Pavel Marinushkin
%> @copyright Copyright (c) 2024 WTF Instruments, BSD License (open source)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear; clc; close all;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 1. ПАРАМЕТРЫ ПОДЛОЖКИ И ПРЕОБРАЗОВАТЕЛЯ   %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

f0  = 191e6;                   % Центральная частота [Гц]
vf  = 3488;                    % Скорость ПАВ на свободной поверхности [м/с]
vm  = 3410;                    % Скорость ПАВ на металлизированной поверхности [м/с]
vef = 2 * vf * vm / (vf + vm); % Эффективная скорость ПАВ [м/с]

lambda = vef / f0;             % Длина волны ПАВ [м]
Ws     = 40 * lambda;          % Апертура излучающего ВШП [м]

% Сетка относительных расстояний z / lambda и поперечных координат
dist   = [1, 10:10:150];
N_pts  = 10000;
x      = linspace(-2 * Ws, 2 * Ws, N_pts);

L_norm = Ws / lambda;          % Нормированная апертура
X_norm = x / lambda;           % Нормированная поперечная координата

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 2. РАСЧЕТ И 3D-ВИЗУАЛИЗАЦИЯ ДИФРАКЦИИ     %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% --- Случай 1: Изотропное приближение (gamma = 0) ---
gamma_iso   = 0;
profile_iso = calc_saw_profiles(X_norm, L_norm, dist, gamma_iso);

figure('Name', 'Дифракция ПАВ: изотропный случай', 'NumberTitle', 'off');
plot_diffraction_waterfall(profile_iso, dist, N_pts, ...
    'Дифракция пучка ПАВ (изотропное приближение, \gamma = 0)');

% --- Случай 2: Автоколлимация на срезе YZ-LiNbO3 (gamma = -1.083) ---
gamma_auto   = -1.083;
profile_auto = calc_saw_profiles(X_norm, L_norm, dist, gamma_auto);

figure('Name', 'Дифракция ПАВ: автоколлимация (YZ-LiNbO3)', 'NumberTitle', 'off');
plot_diffraction_waterfall(profile_auto, dist, N_pts, ...
    'Дифракция пучка ПАВ в режиме автоколлимации (\gamma = -1.083)');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% ЛОКАЛЬНЫЕ ВСПОМОГАТЕЛЬНЫЕ ФУНКЦИИ         %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function profile = calc_saw_profiles(X_norm, L_norm, dist, gamma)
    N_pts   = length(X_norm);
    N_dist  = length(dist);
    profile = zeros(N_pts, N_dist);
    
    % Эффективный масштабный коэффициент анизотропии |1 + gamma|
    aniso_factor = abs(1 + gamma);
    
    for idx = 1:N_dist
        Z_norm  = dist(idx);
        denom   = sqrt(Z_norm * aniso_factor / 2);
        
        N_plus  = (X_norm + L_norm / 2) / denom;
        N_minus = (X_norm - L_norm / 2) / denom;
        
        if exist('fcs', 'file') && exist('fcs2', 'file')
            F_diff = fcs(N_plus) - fcs(N_minus);
        else
            F_diff = (fresnelc(N_plus) - 1i * fresnels(N_plus)) - ...
                     (fresnelc(N_minus) - 1i * fresnels(N_minus));
        end
        
        amp = (1 / sqrt(2)) * F_diff;
        profile(:, idx) = abs(amp);
    end
end

function plot_diffraction_waterfall(profile, dist, N_pts, plot_title)
    p = waterfall(profile');
    p.EdgeColor = '#0072BD';
    view(45, 25);
    grid on;
    
    xlabel('Aperture');
    ylabel('Distance z');
    zlabel('Relative amplitude');
    title(plot_title);
    
    xticks([1, round(0.25*N_pts), round(0.5*N_pts), round(0.75*N_pts), N_pts]);
    xticklabels({'-2W_s', '-W_s', '0', 'W_s', '2W_s'});
    
    yticks(1:length(dist));
    yticklabels(arrayfun(@(d) sprintf('%d\\lambda', d), dist, 'UniformOutput', false));
    
    zlim('tight');
end
