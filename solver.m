clear; clc; close all;

R = 8.31446261815324

%% Условия

nu = 0.1 %% моль
Cv = 2.5*R
Cp = Cv+R
Ca = 2 %% Дж/К
K = 0.05 %% Вт/К

T0 = 300
Ta = 300 %% К
p0 = 1e5 % Па
V0 = nu*R*Ta/p0


%% Решатели

function [t, T] = euler_expl(rhs, T0, t0, t1, dt)
  t = t0:dt:t1;
  T = zeros(size(t));
  T(1) = T0;

  for n = 1:length(t)-1
    T(n+1) = T(n) + dt * rhs(t(n), T(n));
  end
end

function [t, T] = euler_impl(rhs, T0, t0, t1, dt)
  t = t0:dt:t1;
  T = zeros(size(t));
  T(1) = T0;

  for n = 1:length(t)-1
    T(n+1) = rhs(t(n+1), T(n), dt);
  end
end

function [t, T] = rk4(rhs, T0, t0, t1, dt)
  t = t0:dt:t1;
  if t(end) < t1
    t = [t, t1];
  endif

  T = zeros(size(t));
  T(1) = T0;

  for n = 1:length(t)-1
    h = t(n+1) - t(n);

    k1 = rhs(t(n), T(n));
    k2 = rhs(t(n) + h/2, T(n) + h*k1/2);
    k3 = rhs(t(n) + h/2, T(n) + h*k2/2);
    k4 = rhs(t(n+1), T(n) + h*k3);

    T(n+1) = T(n) + h*(k1 + 2*k2 + 2*k3 + k4)/6;
  endfor
end

function [t, T] = run_euler_expl(T0, Ta, K, Ca, C, nu, dt)
  [t1, T1] = euler_expl(@(t, T) (2 - K*(T - Ta))/(Ca + nu*C), T0,       0,  60, dt);
  [t2, T2] = euler_expl(@(t, T) (0 - K*(T - Ta))/(Ca + nu*C), T1(end), 60, 300, dt)
  t = [t1, t2(2:end)]; T = [T1, T2(2:end)];
end

function [t, T] = run_euler_impl(T0, Ta, K, Ca, C, nu, dt)
  [t1, T1] = euler_impl(@(t, T, dt) (T + dt*(2+K*Ta)/(Ca+nu*C))/(1 + dt*K/(Ca+nu*C)), T0,       0,  60, dt);
  [t2, T2] = euler_impl(@(t, T, dt) (T + dt*(0+K*Ta)/(Ca+nu*C))/(1 + dt*K/(Ca+nu*C)), T1(end), 60, 300, dt)
  t = [t1, t2(2:end)]; T = [T1, T2(2:end)];
end

function [t, T] = run_rk4(T0, Ta, K, Ca, C, nu, dt)
  C_eff = Ca + nu*C;

  [t1, T1] = rk4(@(t, T)(2 - K*(T-Ta))/C_eff, T0, 0, 60, dt);
  [t2, T2] = rk4(@(t, T)(0 - K*(T-Ta))/C_eff, T1(end), 60, 300, dt);

  t = [t1, t2(2:end)];
  T = [T1, T2(2:end)];
end

function [t, T] = run_analitic(T0, Ta, K, Ca, Cp, nu, dt)
  t1 = 0:dt:60;
  t2 = 60:dt:300;

  C = Ca + nu * Cp;
  alpha = -K / C;

  T_eq1 = Ta + 2 / K;
  T60 = T_eq1 + (T0 - T_eq1) * exp(alpha * 60);

  T1 = T_eq1 + (T0 - T_eq1) * exp(alpha * t1);

  T2 = Ta + (T60 - Ta) * exp(alpha * (t2 - 60));

  t = [t1, t2(2:end)];
  T = [T1, T2(2:end)];
end

%% квадратуры для баланса энергии
function balance = energy_balance(t, T, Ta, K, Ca, Cv, nu, R, isobaric)
  Q_in = zeros(size(t));
  Q_loss = zeros(size(t));
  W = zeros(size(t));

  for n = 1:length(t)-1
    h = t(n+1) - t(n);

    heating_time = max(0, min(t(n+1), 60) - t(n));
    Q_in(n+1) = Q_in(n) + 2*heating_time;

    T_avg = (T(n) + T(n+1))/2;
    Q_loss(n+1) = Q_loss(n) + K*(T_avg - Ta)*h;

    W(n+1) = W(n);
    if isobaric
      W(n+1) = W(n) + nu*R*(T(n+1) - T(n));
    endif
  endfor

  dU = (Ca + nu*Cv)*(T-T(1));
  balance_error = Q_in - Q_loss - W - dU;

  balance = [t(:), Q_in(:), Q_loss(:), W(:), dU(:), balance_error(:)];
endfunction
%% Решения

dt = 6
[tV, TV_expl] = run_euler_expl(T0, Ta, K, Ca, Cv, nu, dt);
[ ~, TV_impl] = run_euler_impl(T0, Ta, K, Ca, Cv, nu, dt);

[tp, Tp_expl] = run_euler_expl(T0, Ta, K, Ca, Cp, nu, dt);
[ ~, Tp_impl] = run_euler_impl(T0, Ta, K, Ca, Cp, nu, dt);

[~, TV_rk4] = run_rk4(T0, Ta, K, Ca, Cv, nu, dt);
[~, Tp_rk4] = run_rk4(T0, Ta, K, Ca, Cp, nu, dt);

[~, TV_analitic] = run_analitic(T0, Ta, K, Ca, Cv, nu, dt);
[~, Tp_analitic] = run_analitic(T0, Ta, K, Ca, Cp, nu, dt);

balance_v = energy_balance(tV, TV_rk4, Ta, K, Ca, Cv, nu, R, false); %% поршень закреплен
balance_p = energy_balance(tp, Tp_rk4, Ta, K, Ca, Cv, nu, R, true); %% поршень свободный

w = 12;
h = 7.5;
font = "Adwaita Sans";

fig = figure("visible", "on", "units", "centimeters", "position", [0, 0, w, h]);
hold on;
grid on;
plot(tV, TV_expl, 'r');
plot(tV, TV_impl, 'b');
plot(tV, TV_rk4, 'k');
plot(tV, TV_analitic, 'g');
plot(tp, Tp_expl, 'r--');
plot(tp, Tp_impl, 'b--');
plot(tp, Tp_rk4, 'k--');
plot(tp, Tp_analitic, 'g--');

legend({"Изохора Явный Эйлер", "Изохора Неявный Эйлер", "Изохора RK4", "Изохора Аналитическая", "Изобара Явный Эйлер", "Изобара Неявный Эйлер", "Изобара RK4", "Изобара Аналитическая"}, "FontName", font, "FontSize", 8, "location", "northeast");
set(fig, "PaperUnits", "centimeters", "PaperSize", [w, h], "PaperPosition", [0, 0, w, h]);
print(fig, "figs/isohoric.pdf", "-dpdf");

fig_energy = figure("visible", "on");

subplot(2, 1, 1);
plot(balance_v(:, 1), balance_v(:, 3), 'r', balance_p(:, 1), balance_p(:, 3), 'b--');
grid on;
xlabel("Время, с");
ylabel("Теплопотери, Дж");
legend("Изохора", "Изобара", "location", "northwest");

subplot(2, 1, 2);
plot(balance_v(:, 1), balance_v(:, 4), 'r', balance_p(:, 1), balance_p(:, 4), 'b--');
grid on;
xlabel("Время, с");
ylabel("Работа газа, Дж");
legend("Изохора", "Изобара", "location", "northeast");
set(fig_energy, "PaperUnits", "centimeters", "PaperSize", [12, 12], "PaperPosition", [0, 0, 12, 12]);
print(fig_energy, "figs/energy_balance.pdf", "-dpdf");

printf("\n");
printf("Ошибка явного эйлера: %f %f\n", sumsq(TV_expl - TV_analitic), sumsq(Tp_expl - Tp_analitic));
printf("Ошибка неявного эйлера: %f %f\n", sumsq(TV_impl - TV_analitic), sumsq(Tp_impl - Tp_analitic));
printf("Ошибка rk4: %f %f\n", sumsq(TV_rk4 - TV_analitic), sumsq(Tp_rk4 - Tp_analitic));
