import numpy as np
import math
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

# ========================== ГЛОБАЛЬНЫЕ КОНСТАНТЫ ==========================
a = 6378137.0          # большая полуось Земли (м)
b = 6356752.314        # малая полуось Земли (м)
alpha = 1 / 298.3
PI = math.pi
e = math.sqrt((a**2 - b**2) / a**2)   # эксцентриситет земного эллипсоида
c = 299792458          # скорость света (м/с)
W3 = 7.292115e-5       # угловая скорость вращения Земли (рад/с)
mu = 3.986004418e14    # гравитационный параметр Земли (м^3/с^2)
c20 = -1082.63e-6      # коэффициент второй зональной гармоники (безразмерный)
R3 = 6378137.0         # средний радиус Земли (м)
Tsr = 40544.0          # номинальный драконический период (сек)

# Звездное время в гринвичскую полночь для 5 марта 2026 (исправленное значение)
S0 = 4.15505           # рад

# ========================== ГЕОДЕЗИЧЕСКИЕ ФУНКЦИИ ==========================
def BLH_to_ECEF(h, B, L):
    """Перевод геодезических координат (B, L в градусах, h в метрах) в геоцентрические (X, Y, Z в метрах)"""
    global a, e
    B_rad = math.radians(B)
    L_rad = math.radians(L)
    N = a / math.sqrt(1 - e**2 * math.sin(B_rad)**2)
    x = (N + h) * math.cos(B_rad) * math.cos(L_rad)
    y = (N + h) * math.cos(B_rad) * math.sin(L_rad)
    z = (N * (1 - e**2) + h) * math.sin(B_rad)
    return x, y, z

def ECEF_to_BLH(x, y, z):
    """Перевод геоцентрических координат (X, Y, Z в метрах) в геодезические (B, L в градусах, h в метрах)"""
    global a, b, e, PI
    D = math.sqrt(x**2 + y**2)
    if D == 0:
        L = 0
        B = PI / 2 if z > 0 else -PI / 2
        h = z * math.sin(B) - a * math.sqrt(1 - e**2 * math.sin(B)**2)
    else:
        L = math.atan2(y, x)
        if L < 0:
            L += 2 * PI

        # Итеративный поиск геодезической широты
        r = math.sqrt(x**2 + y**2 + z**2)
        c = math.asin(z / r)
        p = e**2 * a / (2 * r)
        s1 = 0
        d = 1
        while d > 1e-10:
            s2 = math.asin((p * math.sin(2 * (c + s1))) / math.sqrt(1 - e**2 * math.sin(c + s1)**2))
            d = abs(s2 - s1)
            s1 = s2
            B = c + s1

        h = D * math.cos(B) + z * math.sin(B) - a * math.sqrt(1 - e**2 * math.sin(B)**2)

    return math.degrees(B), math.degrees(L), h

# ========================== РАСЧЕТ ЗВЕЗДНОГО ВРЕМЕНИ ==========================
def calculate_sidereal_time(t_lambda):
    """
    Расчет звездного времени на момент прохождения узла
    t_lambda: время прохождения узла в секундах от полуночи МСК
    Возвращает: S в радианах и в формате ЧЧ:ММ:СС
    """
    t_utc = t_lambda - 10800  # перевод МСК -> UTC
    S = (S0 + W3 * t_utc) % (2 * math.pi)

    # Для отладки - в часовой формат
    seconds = S / W3
    hours = int(seconds // 3600)
    minutes = int((seconds % 3600) // 60)
    secs = seconds % 60
    S_hms = f"{hours:02d}:{minutes:02d}:{secs:06.3f}"
    return S, S_hms

# ========================== АЛГОРИТМ ПО ДАННЫМ АЛЬМАНАХА ==========================
def ephemeries_to_coords(T_dr, i_deg, delta_T, w_deg, t_lambda, lambda_deg, ti):
    """
    Расчет положения спутника по данным альманаха (Приложение 3.2 ИКД)
    T_dr: драконический период (сек)
    i_deg: наклонение орбиты (градусы)
    delta_T: скорость изменения периода (ΔT)
    w_deg: аргумент перигея (градусы)
    t_lambda: время прохождения восходящего узла (сек от полуночи МСК)
    lambda_deg: географическая долгота восходящего узла (градусы)
    ti: целевой момент времени (сек от полуночи МСК)
    Возвращает: [x, y, z] в метрах
    """
    global W3, mu, R3, c20, PI, S0

    # Перевод в радианы
    i = math.radians(i_deg)
    w = math.radians(w_deg)
    lambda_g = math.radians(lambda_deg)

    # ----- 1. Итерационный расчет большой полуоси a -----
    a0 = ((T_dr / (2 * PI))**2 * mu)**(1/3)
    a_new = 0
    while True:
        if a_new != 0:
            a0 = a_new
        p = a0 * (1 - e**2)
        v1 = 1.5 * c20 * (R3 / p)**2
        v2 = 2 - 2.5 * math.sin(i)**2
        v3 = (1 - e**2)**1.5 / (1 + e * math.cos(w))**2
        T_osk = T_dr / (1 + v1 * (v2 * v3 + (1 + e * math.cos(w))**3 / (1 - e**2)))
        a_new = ((T_osk * math.sqrt(mu)) / (2 * math.pi))**(2/3)
        if abs(a_new - a0) < 1e-3:  # точность в метрах
            break
    a = a_new

    # ----- 2. Параметры для текущего витка -----
    n = 2 * PI / T_dr
    omega_dot = 1.5 * c20 * n * (R3 / a)**2 * math.cos(i) * (1 - e**2)**-2

    # ----- 3. Время от эталонного момента (без учета разницы дней) -----
    t_star = ti - t_lambda

    # ----- 4. Количество полных витков -----
    Wk = t_star / T_dr
    W = int(Wk)

    # ----- 5. Время прохождения узла на текущем витке -----
    t_lambda_k_bar = t_lambda + T_dr * W + delta_T * W**2
    t_lambda_k = t_lambda_k_bar % 86400

    # ----- 6. Географическая долгота узла на текущем витке -----
    lambda_k = lambda_g + (omega_dot - W3) * (T_dr * W + delta_T * W**2)

    # ----- 7. Звездное время на момент t_lambda_k -----
    t_utc = t_lambda_k - 10800
    S = (S0 + W3 * t_utc) % (2 * PI)

    # ----- 8. Абсолютная долгота восходящего узла -----
    Omega = (lambda_k + S) % (2 * PI)

    # ----- 9. Расчет положения на орбите -----
    M = n * (ti - t_lambda_k)  # средняя аномалия
    # Решение уравнения Кеплера для эллиптической орбиты
    E = M
    for _ in range(5):
        E = M + e * math.sin(E)
    # Истинная аномалия
    nu = 2 * math.atan(math.sqrt((1 + e) / (1 - e)) * math.tan(E / 2))
    u = nu + w  # аргумент широты
    r = a * (1 - e * math.cos(E))  # радиус-вектор

    # Координаты в орбитальной плоскости
    x_orb = r * math.cos(u)
    y_orb = r * math.sin(u)

    # Поворот в инерциальную геоцентрическую систему
    x = x_orb * math.cos(Omega) - y_orb * math.cos(i) * math.sin(Omega)
    y = x_orb * math.sin(Omega) + y_orb * math.cos(i) * math.cos(Omega)
    z = y_orb * math.sin(i)

    return np.array([x, y, z])

# ========================== ЧИСЛЕННОЕ ИНТЕГРИРОВАНИЕ (ЭФЕМЕРИДЫ) ==========================
def satellite_position(satellite, T_system):
    """
    Расчет положения спутника методом численного интегрирования (Рунге-Кутта 4)
    satellite: словарь с ключами x, y, z, Vx, Vy, Vz, ax, ay, az, tb
    T_system: системное время (сек)
    Возвращает: [x, y, z] в метрах и заполняет глобальный массив trajectory
    """
    global mu, R3, c20

    t_target = T_system + 6 * 60  # например, +6 минут
    dt = t_target - satellite["tb"][0]

    # Шаг интегрирования (60 сек, стандарт для ГЛОНАСС)
    h_step = 60.0
    if dt < 0:
        h_step = -h_step

    # Начальный вектор состояния [x, y, z, vx, vy, vz]
    s = np.array([
        satellite["x"][0], satellite["y"][0], satellite["z"][0],
        satellite["Vx"][0], satellite["Vy"][0], satellite["Vz"][0]
    ], dtype=float)

    # Производная вектора состояния
    def f(state):
        x, y, z, vx, vy, vz = state
        r = math.sqrt(x**2 + y**2 + z**2)
        coeff = -1.5 * c20 * mu * (R3**2) / (r**5)
        ax_grav = -mu * x / (r**3) + coeff * x * (1 - 5 * (z**2) / (r**2))
        ay_grav = -mu * y / (r**3) + coeff * y * (1 - 5 * (z**2) / (r**2))
        az_grav = -mu * z / (r**3) + coeff * z * (3 - 5 * (z**2) / (r**2))
        # Добавляем внешние ускорения (Луна/Солнце)
        ax = ax_grav + satellite["ax"][0]
        ay = ay_grav + satellite["ay"][0]
        az = az_grav + satellite["az"][0]
        return np.array([vx, vy, vz, ax, ay, az])

    # Шаг Рунге-Кутты 4-го порядка
    def runge_kutta_step(arg, step):
        k1 = step * f(arg)
        k2 = step * f(arg + 0.5 * k1)
        k3 = step * f(arg + 0.5 * k2)
        k4 = step * f(arg + k3)
        return arg + (k1 + 2*k2 + 2*k3 + k4) / 6

    # Интегрирование
    current_t = 0
    total_dt = abs(dt)

    # Глобальный массив для траектории
    global trajectory
    trajectory = {"x": [], "y": [], "z": []}

    while current_t < total_dt:
        current_h = min(abs(h_step), total_dt - current_t)
        if dt < 0:
            current_h = -current_h
        s = runge_kutta_step(s, current_h)
        current_t += abs(current_h)
        trajectory["x"].append(s[0])
        trajectory["y"].append(s[1])
        trajectory["z"].append(s[2])

    return s[0:3]

# ========================== НАВИГАЦИОННАЯ ЗАДАЧА (ОПРЕДЕЛЕНИЕ КООРДИНАТ) ==========================
def location(NAP, satellites, dT):
    """
    Решение навигационной задачи по псевдодальностям (метод наименьших квадратов)
    NAP: истинные координаты приемника [x, y, z]
    satellites: массив координат спутников (N x 3)
    dT: ошибка часов приемника (сек)
    Возвращает: оцененные [x, y, z, cdT] и обновленные координаты с учетом вращения Земли
    """
    global c, W3

    # ----- "Измеренные" псевдодальности (истинные + ошибка часов) -----
    D_obs = np.zeros(len(satellites))
    for i in range(len(satellites)):
        D_obs[i] = math.sqrt((NAP[0] - satellites[i, 0])**2 +
                              (NAP[1] - satellites[i, 1])**2 +
                              (NAP[2] - satellites[i, 2])**2)
    D_obs = D_obs + c * dT

    # ----- Итерационное решение (МНК) -----
    NAP_guess = np.array([0.0, 0.0, 0.0, 0.0])  # x, y, z, c*dt
    H = np.zeros((len(satellites), 4))
    R = np.eye(len(satellites))  # единичная матрица шумов
    D_calc = np.zeros(len(satellites))

    count = 0
    delta = np.ones(4)

    while np.linalg.norm(delta) > 1e-4 and count < 100:
        count += 1
        for i in range(len(satellites)):
            dist = math.sqrt((NAP_guess[0] - satellites[i, 0])**2 +
                             (NAP_guess[1] - satellites[i, 1])**2 +
                             (NAP_guess[2] - satellites[i, 2])**2)
            D_calc[i] = dist + NAP_guess[3]
            H[i, 0] = -(satellites[i, 0] - NAP_guess[0]) / dist
            H[i, 1] = -(satellites[i, 1] - NAP_guess[1]) / dist
            H[i, 2] = -(satellites[i, 2] - NAP_guess[2]) / dist
            H[i, 3] = 1.0

        # Псевдообращение для взвешенных МНК
        delta = np.linalg.pinv(H.T @ np.linalg.pinv(R) @ H) @ H.T @ np.linalg.pinv(R) @ (D_obs - D_calc)
        NAP_guess = NAP_guess + delta

    # ----- Учет вращения Земли за время распространения сигнала -----
    t = np.mean(D_obs) / c
    A = W3 * t
    x_rot = NAP_guess[0] * math.cos(A) + NAP_guess[1] * math.sin(A)
    y_rot = NAP_guess[1] * math.cos(A) - NAP_guess[0] * math.sin(A)
    NAP_guess[0] = x_rot
    NAP_guess[1] = y_rot
    NAP_guess[3] = NAP_guess[3] / c  # переводим обратно в секунды

    return NAP_guess

# ========================== ПРИМЕР ИСПОЛЬЗОВАНИЯ ==========================
if __name__ == "__main__":
    # Данные спутника NS=01 из таблицы (альманах)
    satellite1_almanac = {
        'TQ': 23522.375,          # t_lambda (сек от 00 МСК)
        'To6': 40543.758,         # T_dr (сек)
        'ΔT': -3.6621094e-4,      # delta_T (сек/виток^2)
        'e': 0.00049,             # эксцентриситет
        'i': 64.92621,            # наклонение (градусы)
        'LΩ': -141.39987,         # долгота узла (градусы)
        'ω': -30.964966           # аргумент перигея (градусы)
    }

    # Целевой момент времени (например, через 30 минут после прохождения узла)
    ti = satellite1_almanac['TQ'] + 1800

    # Расчет координат по альманаху
    coords_almanac = ephemeries_to_coords(
        T_dr=satellite1_almanac['To6'],
        i_deg=satellite1_almanac['i'],
        delta_T=satellite1_almanac['ΔT'],
        w_deg=satellite1_almanac['ω'],
        t_lambda=satellite1_almanac['TQ'],
        lambda_deg=satellite1_almanac['LΩ'],
        ti=ti
    )

    print("Координаты по альманаху (метры):")
    print(f"X = {coords_almanac[0]:.2f}")
    print(f"Y = {coords_almanac[1]:.2f}")
    print(f"Z = {coords_almanac[2]:.2f}")

    # Проверка звездного времени
    S, S_hms = calculate_sidereal_time(satellite1_almanac['TQ'])
    print(f"Звездное время на момент узла: {S_hms}")

    # Данные для численного интегрирования (эфемериды)
    satellite1_eph = {
        "x": [2.5372872558593750e7],
        "y": [-8.776201171875e7],
        "z": [2.476775390625e6],
        "Vx": [0.3416566848754883e3],
        "Vy": [-0.2145090103149414e3],
        "Vz": [-3.5758600234985350e3],
        "ax": [0],
        "ay": [0],
        "az": [0],
        "tb": [58500],
        "Gn": [7.2759576141834260e-12],
        "tc": [-3.8743019104003910e-7]
    }

    # Расчет методом интегрирования
    T_system = satellite1_eph["tb"][0] +12 * 3600  # например, через час
    coords_integral = satellite_position(satellite1_eph, T_system)
    print("\nКоординаты методом интегрирования (метры):")
    print(f"X = {coords_integral[0]:.2f}")
    print(f"Y = {coords_integral[1]:.2f}")
    print(f"Z = {coords_integral[2]:.2f}")

    # ===== 3D-Визуализация траектории =====
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')

    # Рисуем Землю
    u, v = np.mgrid[0:2*np.pi:30j, 0:np.pi:15j]
    x_sphere = R3 * np.cos(u) * np.sin(v)
    y_sphere = R3 * np.sin(u) * np.sin(v)
    z_sphere = R3 * np.cos(v)
    ax.plot_surface(x_sphere, y_sphere, z_sphere, color='blue', alpha=0.2, edgecolor='k', linewidth=0.1)

    # Траектория
    ax.plot(trajectory["x"], trajectory["y"], trajectory["z"], color='red', label="Траектория", linewidth=2)
    ax.scatter(trajectory["x"][0], trajectory["y"][0], trajectory["z"][0], color='black', s=100, label="Старт")
    ax.scatter(trajectory["x"][-1], trajectory["y"][-1], trajectory["z"][-1], color='green', s=100, label="Финиш")

    # Масштабирование
    all_x = list(trajectory["x"]) + [0]
    all_y = list(trajectory["y"]) + [0]
    all_z = list(trajectory["z"]) + [0]
    limit = max(max(map(abs, all_x)), max(map(abs, all_y)), max(map(abs, all_z)))
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_zlim(-limit, limit)

    ax.set_xlabel("X (м)")
    ax.set_ylabel("Y (м)")
    ax.set_zlabel("Z (м)")
    ax.set_title("Орбита спутника ГЛОНАСС")
    ax.legend()
    ax.set_box_aspect([1, 1, 1])
    plt.show()

    # ===== Пример навигационной задачи =====
    # Истинные координаты приемника (в метрах)
    NAP_true = np.array([1000.0, 1000.0, 1000.0])
    dT_true = 0.0001  # ошибка часов (сек)

    # Массив спутников (в реальности берется из расчета)
    satellites_array = np.array([
        coords_almanac,
        [23958496, -619541, 8734393],
        [25372873, -877620, 2476775],
        [10134325, 3990531, 23044091],
        [-3960939, 18279999, 17395938]
    ], dtype=float)

    NAP_est = location(NAP_true, satellites_array, dT_true)
    print("\nОцененные координаты приемника (метры):")
    print(f"X = {NAP_est[0]:.2f}, Y = {NAP_est[1]:.2f}, Z = {NAP_est[2]:.2f}")
    print(f"Ошибка часов: {NAP_est[3]:.3e} сек")