R = 8.31446261815324

nu = 0.1 %% моль
C_v = 5*R/2
C_a = 2 %% Дж/К
K = 0.05 %% Вт/К

T_a = T_0 = 300 %% К
p_0 = 10^5 % Па
V_0 = nu * R * T_a / p_0

function P = P(t)
  P = zeros(size(t));

  c1 = t < 60;
  c2 = t >= 60;

  P(c1) = 2;
  P(c2) = 0;
end


%% Временная шкала
t0 = 0; % с
dt = 1;
tend = 300;% с

t = t0:dt:tend;
N = length(t);


%% Уравнения

T_prime = @(t, T) (P(t) - K*(T - T_a))/(C_a + nu*C_v)

T_expl = zeros(1, N);
T_expl(1) = T_0;

T_impl = zeros(1, N);
T_impl(1) = T_0;


for n = 1:N-1
  T_expl(n+1) = T_expl(n) + dt * T_prime(t(n), T_expl(n));
  T_impl(n+1) = (T_impl(n) + dt*(P(t(n+1)) + K*T_a)/(C_a + nu*C_v)) / (1 + (dt * K) / (C_a + nu*C_v));
end

w = 12;
h = 7.5;
font = "Adwaita Sans";

fig = figure("visible", "off", "units", "centimeters", "position", [0, 0, w, h]);
hold on;
grid on;
plot(t, T_expl, 'r');
plot(t, T_impl, 'b');
legend({"Явный Эйлер", "Неявный Эйлер"}, "FontName", font, "FontSize", 8, "location", "northeast");
set(fig, "PaperUnits", "centimeters", "PaperSize", [w, h], "PaperPosition", [0, 0, w, h]);
print(fig, "figs/isohoric.pdf", "-dpdf");
