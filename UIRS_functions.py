import math
import numpy as np
import matplotlib.pyplot as plt


# === Константы ===
# Глобальные переменные
a = 6378137.0 # большая полуось
b = 6356752.314 # малая полуось
alpha = 1/298.3
PI = math.pi
e = math.sqrt((a**2 - b**2) / a**2)  # эксцентриситет
c = 299792458  # скорость света в вакууме
W3 = 7.292115e-5 # угловая скорость вращения Земли в радианах в секунду
mu = 3.986004418e14 # гравитационный параметр Земли в м^3/с^2
c20 = -1082.63e-6 # коэффициент сферической гармоники 20-го порядка
R3 = 6378137.0 # средний радиус Земли в метрах

NAP = np.array([2845000, 2209000, 5249000])  # известные координаты приемника
# [2 845 000, 2 209 000, 5 249 000]
dT = 0.0001  # неточность часов приемника

# S0 для 5 марта 2026 
S0 = 3.49835  # рад
T_system = 58500  # значение напрямую

# Перевод геодезических координат в геоцентрические
def BLH_to_ECEF(h, B, L):  # B и L в градусах, h в метрах

    global a, b, e
    B = math.radians(B)
    L = math.radians(L)
    N = a * (1 - e ** 2 * math.sin(B)**2) ** -0.5
    x = (N+h   ) * math.cos(B) * math.cos(L)
    y = (N+h   ) * math.cos(B) * math.sin(L)
    z = (N*(1-e**2)+h) * math.sin(B)

    return x,y,z


def ECEF_to_BLH(x, y, z):
    global a, b, e
    e2 = e**2
    p = math.hypot(x, y)
    L = math.atan2(y, x)

    if p < 1e-9 and abs(z) < 1e-9:
        return 0.0, 0.0, -a

    if p < 1e-9:
        B = PI/2 if z >= 0 else -PI/2
        h = abs(z) - b
        return math.degrees(B), math.degrees(L), h

    # Начальное приближение широты
    B = math.atan2(z, p * (1 - e2))

    for _ in range(20):
        sinB = math.sin(B)
        N = a / math.sqrt(1 - e2 * sinB * sinB)
        h = p / math.cos(B) - N
        denom = 1 - e2 * N / (N + h)
        if abs(denom) < 1e-12:
            break
        B_new = math.atan2(z, p * denom)
        if abs(B_new - B) < 1e-12:
            B = B_new
            break
        B = B_new

    sinB = math.sin(B)
    N = a / math.sqrt(1 - e2 * sinB * sinB)
    h = p / math.cos(B) - N

    return math.degrees(B), math.degrees(L), h

# def location(NAP, satellites):
#     global dT, c , W3
#     
#     # Рассчет "истинных" (наблюдаемых) псевдодальностей
#     D_obs = np.zeros(len(satellites))
#     for i in range(len(satellites)):
#         D_obs[i] = math.sqrt((NAP[0]-satellites[i,0])**2 + (NAP[1]-satellites[i,1])**2 + (NAP[2]-satellites[i,2])**2)
#     D_obs = D_obs + c * dT
def location(NAP, satellites, iono_delays=None, tropo_delay=0.0):
    global dT, c, W3

    n = len(satellites)
    D_obs = np.zeros(n)
    for i in range(n):
        geom = math.sqrt((NAP[0]-satellites[i,0])**2 +
                         (NAP[1]-satellites[i,1])**2 +
                         (NAP[2]-satellites[i,2])**2)
        iono = iono_delays[i] if iono_delays is not None else 0.0
        D_obs[i] = geom + c * dT + c * iono + c * tropo_delay
    # Начальное приближение координат приемника (x, y, z, c*dt)
    NAP_guess = np.array([0.0, 0.0, 0.0, 0.0]) 

    H = np.empty((n, 4))  # матрица Якоби
    R = np.eye(n)  # матрица шумов наблюдений
    
    D_calc = np.zeros(n)  # Расчетные дальности от текущего NAP_guess
    
    count = 0
    delta = np.ones(4) # Вектор поправки (для входа в цикл)
    
    while np.linalg.norm(delta) > 1e-4 and count < 100:
        count += 1
        


        for i in range(n):
            # Геометрическая дальность от текущего приближения
            dist = math.sqrt((NAP_guess[0]-satellites[i,0])**2 + 
                             (NAP_guess[1]-satellites[i,1])**2 + 
                             (NAP_guess[2]-satellites[i,2])**2)
            
            # Расчетная псевдодальность (расстояние + текущая оценка сдвига часов)
            D_calc[i] = dist + NAP_guess[3]
            
            # Обновление матрицы Якоби для текущего NAP_guess
            H[i,0] = -(satellites[i,0] - NAP_guess[0]) / dist
            H[i,1] = -(satellites[i,1] - NAP_guess[1]) / dist
            H[i,2] = -(satellites[i,2] - NAP_guess[2]) / dist
            H[i,3] = 1.0 # Производная по сдвигу времени всегда 1
        
        delta = np.linalg.pinv(H.T @ np.linalg.pinv(R) @ H) @ H.T @ np.linalg.pinv(R) @ (D_obs - D_calc)

        # Обновляем координаты
        NAP_guess = NAP_guess + delta
    
    NAP_guess[3] = NAP_guess[3] / c

    # учет вращения Земли
    t = np.mean(D_obs) / c
    A = W3 * t
    x0 = NAP_guess[0]
    y0 = NAP_guess[1]
    NAP_guess[0] = x0 * math.cos(A) + y0 * math.sin(A)  # координата X
    NAP_guess[1] = y0 * math.cos(A) - x0 * math.sin(A)  # координата Y
    # координата Z не изменяется


    return NAP_guess


def satellite_position(satellite):
    global T_system, mu, R3, c20, W3
    
    # время спутника на момент предшествия

    # t_pr = (T_system + T_system * 10**-4) - 70*10**-3  # псевдозадержка (пример)
    # Берем время расчета относительно собственного опорного момента спутника
    t_pr = satellite["tb"][0] + 60*60

    # МДВ на момент предшествия
    t_MDV = t_pr + satellite["tc"][0] - satellite["Gn"][0] * (t_pr - satellite["tb"][0])

    # Находим интервал интегрирования dt = t_target - t_epoch
    t_target = t_MDV
    dt = t_target - satellite["tb"][0]
    
    # Шаг интегрирования h (60 сек - стандарт для ГЛОНАСС)
    h_step = 60.0 
    if dt < 0: h_step = -h_step # если идем назад во времени
    
    # Начальный вектор состояния: [x, y, z, vx, vy, vz]
    # Внимание: в эфемеридах ГЛОНАСС координаты обычно в КМ, переводим в МЕТРЫ
    s = np.array([
        satellite["x"][0], satellite["y"][0], satellite["z"][0],
        satellite["Vx"][0], satellite["Vy"][0], satellite["Vz"][0]
    ], dtype=float)

    def f(state):
        x, y, z, vx, vy, vz = state
        r = math.sqrt(x**2 + y**2 + z**2)
        
        # Ускорение от центральной силы и второй зональной гармоники J2
        # J2 = -c20 * sqrt(5) в некоторых спецификациях, но обычно используют именно c20
        coeff = -1.5 * c20 * mu * (R3**2) / (r**5)
        
        ax_grav = -mu * x / (r**3) + coeff * x * (1 - 5 * (z**2) / (r**2))
        ay_grav = -mu * y / (r**3) + coeff * y * (1 - 5 * (z**2) / (r**2))
        az_grav = -mu * z / (r**3) + coeff * z * (3 - 5 * (z**2) / (r**2))
        
        # Добавляем ускорения от внешних сил (Луна/Солнце) из словаря
        # Если нужна ECEF‑интеграция, раскомментировать строки ниже.
        # ax = ax_grav + satellite["ax"][0] + (W3**2) * x + 2.0 * W3 * vy
        # ay = ay_grav + satellite["ay"][0] + (W3**2) * y - 2.0 * W3 * vx
        # az = az_grav + satellite["az"][0]
        
        ax = ax_grav + satellite["ax"][0] 
        ay = ay_grav + satellite["ay"][0] 
        az = az_grav + satellite["az"][0]
        

        # Возвращаем производную вектора состояния [vx, vy, vz, ax, ay, az]
        return np.array([vx, vy, vz, ax, ay, az])

    def RungeKutta(arg, step):
        k1 = step * f(arg)
        k2 = step * f(arg + 0.5 * k1)
        k3 = step * f(arg + 0.5 * k2)
        k4 = step * f(arg + k3)
        return arg + (k1 + 2*k2 + 2*k3 + k4) / 6

    # Цикл интегрирования от tb до t_target
    current_t = 0
    total_dt = abs(dt)

    # массив, хранящий траекторию
    global trajectory
    trajectory = {
        "x": [],  # координаты
        "y": [],
        "z": [],
    }
    trajectory["x"].append(s[0])
    trajectory["y"].append(s[1])
    trajectory["z"].append(s[2])

    while current_t < total_dt:
        # Последний шаг берём равным остатку, знак задаём направлением dt.
        current_h = min(abs(h_step), total_dt - current_t)
        current_h = math.copysign(current_h, dt if dt != 0 else 1.0)
        
        s = RungeKutta(s, current_h)
        current_t += abs(current_h)
    
        trajectory["x"].append(s[0])
        trajectory["y"].append(s[1])
        trajectory["z"].append(s[2])

    return s[0:3] # Возвращаем только координаты [x, y, z] и траекторию

def ephemeries_to_coords(i, delta_T, w, T_w, t_lambda, ti, L, tc, orbital_e=0.0):  # orbital_e — эксцентриситет орбиты
    global W3                                # w - аргумент перигея
                                            #T_w время прохождения восходящего узла
                                            # t_lambda - московское декретное время на момент прохождения восходящего узла
    """L -  географическая долгота восходящего узла"""
# ti - момент на который считаются координаты
# поправка к бортовой шкале времени 
    i = math.radians(i)      # наклонение в радианы
    w = math.radians(w)      # аргумент перигея в радианы
    L = math.radians(L)      # долгота в радианы
    e_orb = orbital_e

    S0 = 4.15505 #  звездное время в 00 часов 00 минут по Гринвичу на дату  
    Tsr= 40544
    T_dr = Tsr + delta_T                                      
    a0 = ( (T_dr/(2*PI) )**2*mu)**(1/3)
    a_new = 1

    while abs(a_new - a0) > 10**-3:
        if a_new != 0:
            a0 = a_new  
            
        p = a0 * (1 - e_orb**2)

        
        
        v1 = 1.5 * c20 * (R3 / p)**2
        v2 = 2 - 2.5 * math.sin(i)**2
        
        v3 = (1 - e_orb**2)**1.5 / (1 + e_orb * math.cos(w))**2

        T_osk = T_dr / (1 + v1 * (v2 * v3 + (1 + e_orb * math.cos(w))**3 / (1 - e_orb**2)))

        a_new = ( (T_osk * math.sqrt(mu)) / (2 * math.pi) )**(2/3)

    # Результат итераций
    a = abs(a_new)   
    
    # момент прохождения восходящего узла орбиты
    t = T_w % 86400
    
    n = 2* PI / T_dr
    omega_dot = 1.5 * c20 * n * (R3/a)**2 * math.cos(i) * (1 - e_orb**2)**-2
    t_ = ti - t_lambda #разница между опорным и текущим моментом времени 
    W  = int(t_ / T_dr) # количество полных витков (упростил задачу приняв  за 0)
    S = calculate_sidereal_time(t_lambda)  # звездное время
    lambda_k = L + (omega_dot - W3) * (T_dr * W + delta_T * W**2)
    omega = lambda_k + S  # абсолютная долгота в радианах

    M = n * (ti - t_lambda) # средняя аномалия

    E  = M
    E1 = 1
    while abs(E -E1 ) > 10**-8:

        E1 = E
        E = M + e_orb * math.sin(E)
    V4 = math.sqrt(   (1+e_orb) /(1-e_orb)    )* math.tan(E/2)
    V = 2 * math.atan(V4 )

    U = V + w
    r = a * (1 - e_orb * math.cos(E))

    Vr = math.sqrt(mu/a) * (    (e_orb * math.sin(V) ) /(1 - e_orb**2)    )
    Vu = math.sqrt(mu/a) * (    (1+e_orb * math.cos(V) ) /(1 - e_orb**2)    )

    X = r * ( math.cos(U) * math.cos(omega) - math.sin(U) * math.sin(omega) * math.cos(i))
    Y = r * ( math.cos(U) * math.sin(omega) - math.sin(U) * math.cos(omega) * math.cos(i))
    Z = r * math.sin(U) * math.sin(i)

    r_mag = math.sqrt(X**2 + Y**2 + Z**2) # модуль радиус-вектора спутника

    Vx = Vr * (math.cos(U) * math.cos(omega) - math.sin(U) * math.sin(omega) * math.cos(i)) - Vu * (math.sin(U) * math.cos(omega) - math.sin(U) * math.sin(omega) * math.cos(i))
    Vy = Vr * (math.cos(U) * math.sin(omega) - math.sin(U) * math.cos(omega) * math.cos(i)) - Vu * (math.sin(U) * math.sin(omega) - math.sin(U) * math.cos(omega) * math.cos(i))
    Vz = Vr * math.sin(U) * math.sin(i) - Vu * math.cos(U) * math.sin(i)

    # Скорости остаются в инерциальной СК

    
    factor = 1.5 * c20 * mu * (R3**2) / (r_mag**5) # Формула для ускорения от c20
    
    ax_j2 = factor * (X * (5 * (Z**2) / (r_mag**2) - 1))
    ay_j2 = factor * (Y * (5 * (Z**2) / (r_mag**2) - 1))
    az_j2 = factor * (Z * (5 * (Z**2) / (r_mag**2) - 3))
    
    ax_central = -mu * X / r_mag**3 # # Ускорение от центральной силы (основной член)
    ay_central = -mu * Y / r_mag**3
    az_central = -mu * Z / r_mag**3
    
    # Суммарные ускорения
    # ax = ax_central + ax_j2
    # ay = ay_central + ay_j2
    # az = az_central + az_j2

    ax = 0
    ay = 0
    az = 0

    satellite = {
    "x": [X], "y": [Y], "z": [Z],
    "Vx": [Vx], "Vy": [Vy], "Vz": [Vz],
    "ax": [ax], "ay": [ay], "az": [az],
    "tb": [t_lambda],
    "Gn": [7.2759576141834260e-12],
    "tc": [tc]
}

    return satellite



# функция для рассчета звездного времени на момент прохождения узла

def calculate_sidereal_time(t_lambda):
    """
    Расчет звездного времени на момент прохождения узла
    t_lambda: время прохождения узла в секундах от полуночи МСК

    S: звездное время в радианах
    """
    # Переводим МСК в UTC
    t_utc = t_lambda - 10800  # 10800 секунд = 3 часа
    
    # Расчет звездного времени
    S = S0 + W3 * t_utc
    
    # Приводим к диапазону 0-2π
    S = S % (2 * math.pi) # После 24 часов звездного времени (что соответствует 2π радиан) счет начинается заново.

    seconds = S/ W3

    return S


def ephemeries_to_coords_TEST(satellite): # функция для проверки корректности расчета координат спутников
    
    R = math.sqrt( (1.0*satellite["x"][0] )**2 + (1.0*satellite["y"][0] )**2 + (1.0*satellite["z"][0] )**2 )

    V = math.sqrt(satellite["Vx"][0]**2 + satellite["Vy"][0]**2 + satellite["Vz"][0]**2 )
    return R, V



satellite1 = {                    
    "x": [2.5372872558593750*10**7],  # координаты
    "y": [-8.776201171875*10**6],
    "z": [ 2.476775390625*10**6],
    "Vx": [ 0.3416566848754883*10**3],  # скорости
    "Vy": [-0.2145090103149414*10**3],
    "Vz": [-3.5758600234985350*10**3],
    "ax": [0],  # ускорения
    "ay": [0],
    "az": [0],
    "tb": [ 58500], # опорный момент времени
    "Gn": [ 7.2759576141834260*10**-12], # уход частоты спутника
    "tc": [ -3.8743019104003910*10**-7] # сдвиг часов спутника относительно времени глонасс
}
satellite2  = ephemeries_to_coords(65.33717, -3.6621094e-4, -125.46387, 28408.625, 28408.625, 18000, -159.24048, -1.1444092e-5)
satellite3 =ephemeries_to_coords(65.1868, -3.0517578*10**-4, -120.43762, 33822.906, 33822.906, 18000, 177.42319, -1.373291*10**-4)

def attach_zoom(ax, base_scale=1.1):
    """Добавляет масштабирование колесом мыши для 3D-графика."""
    fig = ax.figure

    def on_scroll(event):
        if event.inaxes != ax:
            return
        if event.button == "up":
            scale_factor = 1 / base_scale
        elif event.button == "down":
            scale_factor = base_scale
        else:
            return

        xlim = ax.get_xlim3d()
        ylim = ax.get_ylim3d()
        zlim = ax.get_zlim3d()

        xmid = (xlim[0] + xlim[1]) / 2
        ymid = (ylim[0] + ylim[1]) / 2
        zmid = (zlim[0] + zlim[1]) / 2

        x_range = (xlim[1] - xlim[0]) * scale_factor / 2
        y_range = (ylim[1] - ylim[0]) * scale_factor / 2
        z_range = (zlim[1] - zlim[0]) * scale_factor / 2

        ax.set_xlim3d(xmid - x_range, xmid + x_range)
        ax.set_ylim3d(ymid - y_range, ymid + y_range)
        ax.set_zlim3d(zmid - z_range, zmid + z_range)
        fig.canvas.draw_idle()

    fig.canvas.mpl_connect("scroll_event", on_scroll)
    return on_scroll


def init_plot():
    # Создаем окно и 3D оси
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')

    # Рисуем Землю (твой блок без изменений)
    u, v = np.mgrid[0:2*np.pi:30j, 0:np.pi:15j]
    x_sphere = R3 * np.cos(u) * np.sin(v)
    y_sphere = R3 * np.sin(u) * np.sin(v)
    z_sphere = R3 * np.cos(v)
    ax.plot_surface(x_sphere, y_sphere, z_sphere, color='blue', alpha=0.2, edgecolor='k', linewidth=0.1)

    # Базовые настройки осей
    limit = 28000000  # Примерный лимит для орбит ГЛОНАСС (~25.5к км)
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_zlim(-limit, limit)
    
    ax.set_xlabel("X (метры)")
    ax.set_ylabel("Y (метры)")
    ax.set_zlabel("Z (метры)")
    ax.set_box_aspect([1,1,1])
    attach_zoom(ax)
    return ax


def draw_satellite_trajectory(ax,satellite ,clr):
    satellite_position(satellite)
    ax.plot(trajectory["x"], trajectory["y"], trajectory["z"], color=clr, label="Траектория спутника", linewidth=2)

    # Отмечаем начало и конец
    ax.scatter(trajectory["x"][0], trajectory["y"][0], trajectory["z"][0], color='black', s=100, label="Старт")
    ax.scatter(trajectory["x"][-1], trajectory["y"][-1], trajectory["z"][-1], color='green', s=100, label="Финиш")

    # Настройка видимости
    all_x = list(trajectory["x"]) + [0]
    all_y = list(trajectory["y"]) + [0]
    all_z = list(trajectory["z"]) + [0]

    # max_val = max(max(all_x), max(all_y), max(all_z))
    # min_val = min(min(all_x), min(all_y), min(all_z))

    limit = 30000000  # 30 тысяч км (в метрах)
    ax.set_xlim(-limit, limit)

    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_zlim(-limit, limit)

    # Подписи
    ax.set_xlabel("X (метры)", labelpad=15)
    ax.set_ylabel("Y (метры)", labelpad=15)
    ax.set_zlabel("Z (метры)", labelpad=15)
    ax.set_title("Орбита спутника ГЛОНАСС")
    ax.legend()
    ax.set_box_aspect([1,1,1])  # это ключевая строка!
    # plt.show()
    

def ionosphere_delay(satellite, status,t,NAP):
    
    match status:
        case 'norm':
            # Средняя солнечная активность (типичные значения)
            a0, a1, a2, a3 = 0.1397*10**-7, -0.7451*10**-8, -0.5960*10**-7, 0.1192*10**-6
            b0, b1, b2, b3 = 0.1270*10**6, -0.1966*10**6, 0.6554*10**5, 0.2621*10**6
                
        case 'high':
            # Высокая солнечная активность (ионосферная буря)
            # Амплитуда (a) значительно выше, задержка может достигать 100нс
            a0, a1, a2, a3 = 0.3818*10**-7, -0.2235*10**-7, -0.1192*10**-6, 0.1192*10**-6
            b0, b1, b2, b3 = 0.1516*10**6, -0.1311*10**5, -0.4588*10**6, -0.2621*10**6
                
        case 'low':
            # Низкая солнечная активность (минимум или зима)
            # Задержка минимальна, ионосфера разрежена
            a0, a1, a2, a3 = 0.4657*10**-8, 0.1490*10**-8, -0.2980*10**-7, -0.2980*10**-7
            b0, b1, b2, b3 = 0.7373*10**5, 0.4915*10**5, 0.1311*10**6, 0.1311*10**6

        case 'zero':
            # Идеализированный случай отсутствия задержки 
            # (в реальности ночной минимум всегда 5.0 * 10^-9)
            a0, a1, a2, a3 = 0.0, 0.0, 0.0, 0.0
            b0, b1, b2, b3 = 72000.0, 0.0, 0.0, 0.0 # Минимум периода по спецификации

        case _:
            print("Неизвестное состояние ионосферы, используются значения по умолчанию")
            # Значения по умолчанию (ночные/фоновые)
            a0, a1, a2, a3 = 0.1118*10**-7, -0.7451*10**-8, -0.5961*10**-7, 0.1192*10**-6
            b0, b1, b2, b3 = 0.9011*10**5, -0.1638*10**5, -0.1966*10**6, -0.6554*10**5 

            # геодезические координаты потребителя
    x = NAP[0] 
    y = NAP[1]   
    z = NAP[2]    
    NAP = ECEF_to_BLH(x,y,z) # return math.degrees(B), math.degrees(L), h

    # Е — угол возвышения между плоскостью потребителя и направлением на НКА.
    # F — фактор наклонения орбиты.

    # 1. Вектор дальности в ECEF
    dx = satellite["x"][0]- x 
    dy = satellite["y"][0]- y 
    dz = satellite["z"][0]- z 
    dist_ecef = np.array([dx, dy, dz])

    # 2. Перевод в радианы
    lat = np.radians(NAP[0])
    lon = np.radians(NAP[1])

    # 3. Матрица перехода ECEF -> ENU
    # Строится на основе текущих координат пользователя
    T = np.array([
        [-np.sin(lon),               np.cos(lon),              0],
        [-np.sin(lat)*np.cos(lon), -np.sin(lat)*np.sin(lon), np.cos(lat)],
        [ np.cos(lat)*np.cos(lon),  np.cos(lat)*np.sin(lon), np.sin(lat)]
    ])

    # 4. Вектор в системе ENU [East, North, Up]
    enu = T.dot(dist_ecef)
    
    east, north, up = enu[0], enu[1], enu[2]
    rho = np.sqrt(east**2 + north**2 + up**2) # полная дальность

    # 5. Угол возвышения в радианах
    E_rad = np.arcsin(up / rho)
    
    # 6. Перевод в градусы
    E_deg = np.degrees(E_rad)
    
    # 7. Перевод в ПОЛУОКРУЖНОСТИ (для формулы Клобучара)
    # По документации: 1 полуокружность = 180 градусов
    E_sc = E_deg / 180.0

    F = 1.0 + 16.0 * (0.53 - E_sc)**3 # F — фактор наклонения орбиты.
    
    # — геоцентрический угол между точкой расположения потребителя и проекцией на земную поверхность точки ионосферы
    ksi = 0.0137/(E_sc + 0.11) - 0.022 

    # Геодезическая широта проекции на земную поверхность точки пересечения ионосферы
    A = math.atan2(east, north)
    lat_ionosphere = lat +  ksi * math.cos(A) 
    if abs(lat_ionosphere) <= 0.416:
        pass
    if lat_ionosphere > 0.416:
        lat_ionosphere = 0.416
    if lat_ionosphere < -0.416:
        lat_ionosphere = -0.416

    lat_ionosphere = lat + (ksi * math.sin(A) )/math.cos(lat_ionosphere)
    # Геомагнитная широта проекции на земную поверхность точки пересечения ионосферы
    lat_magnetic = lat_ionosphere + 0.064*math.cos(lat_ionosphere - 1.617)
#     b0, b1, b2, b3
    PER = b0 * lat_magnetic**0 + b1 * lat_magnetic**1 + b2 * lat_magnetic**2 + b3 * lat_magnetic**3
    if PER >= 72000:
        PER = 72000

    AMP = a0 * lat_magnetic**0 + a1 * lat_magnetic**1 + a2 * lat_magnetic**2 + a3 * lat_magnetic**3
    if AMP < 0:
        AMP = 0
    if PER == 0:
        return 5 * 10**-9

    x = 2 * PI * (t - 50400) / PER
    if abs(x) < 1.57:
        T_ionosphere = 5 * 10**-9 + AMP * (1 - x**2 / 2 + x**4 / 24)
    else:
        T_ionosphere = 5 * 10**-9
    return T_ionosphere



# print(f"\n {ionosphere_delay(satellite1, 'norm',T_system,NAP)*c}")

def troposphere_delay(NAP):
    x, y, z = NAP[0], NAP[1], NAP[2]
    BLH = ECEF_to_BLH(x, y, z)   # (градусы, градусы, метры)

    h_m  = BLH[2]
    h_km = h_m / 1000.0
    phi  = math.radians(BLH[0])   # широта потребителя в радианах

    # Стандартная атмосфера
    P  = 1013.25 * (1 - 0.0000226 * h_m) ** 5.225
    T  = 291.16  - 0.00650 * h_m
    H  = 50.0    * math.exp(-0.0006396 * h_m)

    # ZHD
    ZHD = (0.0022767 * P) / (1 - 0.00266 * math.cos(2*phi) - 0.00028 * h_km)

    # ZWD
    Rd  = 287.054
    g_m = 9.784 * (1 - 0.00266 * math.cos(2*phi) - 0.00028 * h_km)
    Tm  = 70.2  + 0.72 * T
    e0  = (H / 100.0) * 6.112 * math.exp(17.67 * (T - 273.15) / (T - 29.65))
    K3  = 3.701e5
    ZWD = 1e-6 * (Rd / g_m) * (K3 / Tm) * (e0 / 3.7)

    T_troposphere = (ZHD + ZWD) / c  # секунды
    return T_troposphere

def Ionosphere_Delay(func):  # декоратор: расчет ионосферной задержки
    def wrapper(satellites, status, t, NAP):
        for sat in satellites:
            sat["T_Ionosphere"] = ionosphere_delay(sat, status, t, NAP)
        return func(satellites, status, t, NAP)
    return wrapper


def Troposphere_Delay(func):  # декоратор: расчет тропосферной задержки
    def wrapper(satellites, status, t, NAP):
        for sat in satellites:
            sat["T_Troposphere"] = troposphere_delay(NAP)
        return func(satellites, status, t, NAP)
    return wrapper


def Ionosphere_Delay_Clear(func):
    def wrapper(satellites, status, t, NAP):
        for sat in satellites:
            sat["T_Ionosphere"] = 0.0
        return func(satellites, status, t, NAP)
    return wrapper


def Troposphere_Delay_Clear(func):
    def wrapper(satellites, status, t, NAP):
        for sat in satellites:
            sat["T_Troposphere"] = 0.0
        return func(satellites, status, t, NAP)
    return wrapper
        
def with_ionosphere(status, t):
    """Декоратор-фабрика: добавляет ионосферную задержку"""
    def decorator(func):
        def wrapper(NAP, satellites, iono_delays=None, tropo_delay=0.0):
            # Рассчитываем ионосферную задержку для каждого спутника
            iono_list = []
            for i in range(len(satellites)):
                sat = {"x": [satellites[i, 0]], "y": [satellites[i, 1]], "z": [satellites[i, 2]]}
                iono_list.append(ionosphere_delay(sat, status, t, NAP))
            return func(NAP, satellites, iono_delays=iono_list, tropo_delay=tropo_delay)
        return wrapper
    return decorator


def with_troposphere(func):
    """Декоратор: добавляет тропосферную задержку"""
    def wrapper(NAP, satellites, iono_delays=None, tropo_delay=0.0):
        tropo = troposphere_delay(NAP)
        return func(NAP, satellites, iono_delays=iono_delays, tropo_delay=tropo)
    return wrapper


def clear_ionosphere(func):
    """Декоратор: обнуляет ионосферную задержку"""
    def wrapper(NAP, satellites, iono_delays=None, tropo_delay=0.0):
        iono_delays = [0.0] * len(satellites)
        return func(NAP, satellites, iono_delays=iono_delays, tropo_delay=tropo_delay)
    return wrapper


def clear_troposphere(func):
    """Декоратор: обнуляет тропосферную задержку"""
    def wrapper(NAP, satellites, iono_delays=None, tropo_delay=0.0):
        return func(NAP, satellites, iono_delays=iono_delays, tropo_delay=0.0)
    return wrapper


if __name__ == "__main__":
    # Построение траекторий
    ax = init_plot()
    draw_satellite_trajectory(ax, satellite1, "red")
    draw_satellite_trajectory(ax, satellite2, "blue")
    draw_satellite_trajectory(ax, satellite3, "green")
    plt.show()

    # Печать рассчитанных координат
    print(satellite_position(satellite2))
    print(satellite_position(satellite1))

    # Тропосферная задержка для NAP
    print(f"Тропосферная задержка: {troposphere_delay(NAP) * c:.4f} м")

    # Проверка тропосферной и ионосферной задержки (Москва)
    NAP_test = np.array(BLH_to_ECEF(156, 55.75, 37.62))
    T_tropo = troposphere_delay(NAP_test)
    T_iono = ionosphere_delay(satellite1, "norm", T_system, NAP_test)
    print(f"Тропосфера : {T_tropo * c:.3f} м")   # ожидаем -2.3–2.5 м
    print(f"Ионосфера  : {T_iono  * c:.3f} м")   # ожидаем -3–15 м


