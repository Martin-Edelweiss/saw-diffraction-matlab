%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%> @file SAW_Beam_2D.m
%> @brief 2D-визуализация дифракции пучка ПАВ в плоскости подложки (вид сверху).
%>
%> Скрипт строит двумерное распределение амплитуды |A(z, x)| и мгновенного 
%> волнового поля ПАВ на поверхности подложки YZ-LiNbO3 для двух случаев:
%>   1. Изотропное приближение (gamma = 0) — видна расходимость пучка.
%>   2. Режим автоколлимации (gamma = -1.083) — каналирование пучка вдоль 
%>      оси распространения.
%>
%> @references
%> Szabo, T. L., & Slobodnik, A. J. (1973). The effect of diffraction on 
%> the design of acoustic surface wave devices. IEEE Transactions on 
%> Sonics and Ultrasonics, 20(3), 240–251.
%>
%> @note Использует функции fcs.m и fcs2.m (пакет EWA, S. J. Orfanidis).
%>
%> @authors Pavel Marinushkin
%> @copyright Copyright (c) 2014 WTF Instruments, BSD License (open source)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear; clc; close all;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 1. ПАРАМЕТРЫ ПОДЛОЖКИ И СЕТКИ КООРДИНАТ  %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

f0  = 191e6;                   % Центральная частота [Гц]
vf  = 3488;                    % Скорость ПАВ на свободной поверхности [м/с]
vm  = 3410;                    % Скорость ПАВ на металлизированной поверхности [м/с]
vef = 2 * vf * vm / (vf + vm); % Эффективная скорость ПАВ [м/с]

lambda = vef / f0;             % Длина волны ПАВ [м]
Ws     = 40 * lambda;          % Апертура излучающего ВШП [м]
L_norm = Ws / lambda;          % Нормированная апертура (в длинах волн)

% Сетка координат в плоскости подложки (в единицах длины волны lambda)
Z_vec = linspace(0.5, 150, 500);   % Продольная координата z / lambda
X_vec = linspace(-1.5*L_norm, 1.5*L_norm, 400); % Поперечная координата x / lambda
[Z_grid, X_grid] = meshgrid(Z_vec, X_vec);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 2. РАСЧЕТ 2D-ПОЛЯ АМПЛИТУД ПАВ           %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

A_iso  = calc_saw_field_2d(X_grid, Z_grid, L_norm, 0);       % Изотропный случай
A_auto = calc_saw_field_2d(X_grid, Z_grid, L_norm, -1.083);  % Автоколлимация (YZ-LiNbO3)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 3. ВИЗУАЛИЗАЦИЯ В ПЛОСКОСТИ ПОДЛОЖКИ     %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure('Name', 'Дифракция ПАВ в плоскости подложки (вид сверху)', 'NumberTitle', 'off');

% --- График 1: Изотропное приближение ---
subplot(2, 1, 1);
imagesc(Z_vec, X_vec / L_norm, abs(A_iso));
axis xy; colormap(jet); colorbar;
caxis([0, 1.4]);
hold on;
% Границы апертуры ВШП [-0.5, +0.5]
yline( 0.5, '--w', 'LineWidth', 1.5);
yline(-0.5, '--w', 'LineWidth', 1.5);
hold off;
xlabel('Расстояние распространения \itz / \lambda');
ylabel('Поперечная координата \itx / W_s');
title('Распред-е амплитуды ПАВ (изотроп. прибл-е, \gamma = 0)');

% --- График 2: Режим автоколлимации ---
subplot(2, 1, 2);
imagesc(Z_vec, X_vec / L_norm, abs(A_auto));
axis xy; colormap(jet); colorbar;
caxis([0, 1.4]);
hold on;
yline( 0.5, '--w', 'LineWidth', 1.5);
yline(-0.5, '--w', 'LineWidth', 1.5);
hold off;
xlabel('Расстояние распространения \itz / \lambda');
ylabel('Поперечная координата \itx / W_s');
title('Распред-е ампл. ПАВ в режиме автоколлимации (\gamma = -1.083)');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 4. ДЕТАЛИЗАЦИЯ ВОЛНОВЫХ ФРОНТОВ (БЛИЖНЯЯ ЗОНА) %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure('Name', 'Волновые фронты ПАВ в ближней зоне', 'NumberTitle', 'off');
Z_zoom = linspace(0.5, 25, 600);
X_zoom = linspace(-0.8*L_norm, 0.8*L_norm, 400);
[Zz, Xz] = meshgrid(Z_zoom, X_zoom);

A_zoom = calc_saw_field_2d(Xz, Zz, L_norm, 0);
% Мгновенное поле волны с учетом пространственной фазы exp(-i * 2*pi * z/lambda)
Wave_instant = real(A_zoom .* exp(-1i * 2 * pi * Zz));

imagesc(Z_zoom, X_zoom / L_norm, Wave_instant);
axis xy; colormap(parula); colorbar;
hold on;
yline( 0.5, '--k', 'LineWidth', 1.2);
yline(-0.5, '--k', 'LineWidth', 1.2);
hold off;
xlabel('Расстояние распространения \itz / \lambda');
ylabel('Поперечная координата \itx / W_s');
title('Мгновенное распределение волновых фронтов ПАВ (0.5\lambda .. 25\lambda)');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% ЛОКАЛЬНАЯ ФУНКЦИЯ РАСЧЕТА 2D-ПОЛЯ         %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function A_field = calc_saw_field_2d(X_grid, Z_grid, L_norm, gamma)
    aniso_factor = abs(1 + gamma);
    denom        = sqrt(Z_grid * aniso_factor / 2);
    
    N_plus  = (X_grid + L_norm / 2) ./ denom;
    N_minus = (X_grid - L_norm / 2) ./ denom;
    
    if exist('fcs', 'file') && exist('fcs2', 'file')
        F_diff = fcs(N_plus) - fcs(N_minus);
    else
        F_diff = (fresnelc(N_plus) - 1i * fresnels(N_plus)) - ...
                 (fresnelc(N_minus) - 1i * fresnels(N_minus));
    end
    
    A_field = (1 / sqrt(2)) * F_diff;
end
