import numpy as np
import math
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  
import matplotlib.image as mpimg

#глобальные переменные
a = 6378137.0 # большая полуось
b = 6356752.314 # малая полуось
alpha = 1/298.3
PI = math.pi
e = math.sqrt((a**2 - b**2) / a**2)#эксцентрисетет
c = 299792458 #скорость света в вакууме
W3 = 7.292115e-5 # угловая скорость вращения Земли в радианах в секунду
mu = 3.986004418e14 # гравитационный параметр Земли в м^3/с^2
c20 = -1082.63e-6 # коэффициент сферической гармоники 20-го порядка
R3 = 6378137.0 # средний радиус Земли в метрах


# S0 для 5 марта 2026 (рассчитано выше)
S0 = 3.49835  # рад


NAP = np.array([1000,1000,1000])#известные координаты приемника
dT = 0.0001 #неточность часов приемника

"""задаем параметры спутников """

satellite1 = {                    
    "x": [2.5372872558593750*10**7],  # координаты
    "y": [-8.776201171875*10**7],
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

"""системное время на момент измерения"""
T_system = satellite1["tb"][0] 


satellites=  np.array([
    [satellite1["x"][0], satellite1["y"][0] , satellite1["z"][0]],
    [23958496, -619541, 8734393],
    [25372873 , -877620 , 2476775 ],
    [10134325, 3990531, 23044091 ],
    [-3960939,18279999, 17395938 ]
])


#перевод геодезических координат в геоцентрические
def BLH_to_ECEF(h,B,L):# B и L в градусах, h в метрах

    global a, b, e
    B = math.radians(B)
    L = math.radians(L)
    N = a * (1 - e ** 2 * math.sin(B)**2) ** -0.5
    x = (N+h   ) * math.cos(B) * math.cos(L)
    y = (N+h   ) * math.cos(B) * math.sin(L)
    z = (N*(1-e**2)+h) * math.sin(B)

    return x,y,z



def ECEF_to_BLH(x,y,z):
    global a, b, e
    D  =math.sqrt(x**2+y**2)

    if D == 0:
        B =PI/2*z/abs(z)
        L =0
        h = z*math.sin(B)-a*math.sqrt(1-e**2*math.sin(B)**2)
    else:
        La = abs(math.asin(y/D))
        if y<0 and x>0 : 
            L = 2*PI - La 
        if y<0 and x<0 :    
            L = La + PI
        if y>0 and x<0 :    
            L = PI - La
        if y>0 and x>0 :    
            L = La
        if y == 0 and x>0:
            L = 0
        if y == 0 and x<0:
            L = PI
        # B = math.asin(z/h)

    if z == 0:
        B =0
        h = D - a

    r = math.sqrt(x**2+y**2+z**2)
    c = math.asin(z/r)
    p = e**2 *a/(2*r)

    d= 1
    s1=0
    while d > 1e-10: 
    
        s2 = math.asin((p * math.sin(2 * (c + s1))) / math.sqrt(1 - e**2 * math.sin(c + s1)**2))
        d = abs(s2 - s1)
        s1 = s2
        B = c + s1
    
    h = D * math.cos(B) + z * math.sin(B) - a * math.sqrt(1 - e**2 * math.sin(B)**2)    

    return math.degrees(B), math.degrees(L), h

def location(NAP, satellites):
    global dT, c , W3
    
    # Рассчет "истинных" (наблюдаемых) псевдодальностей
    D_obs = np.zeros(len(satellites))
    for i in range(len(satellites)):
        D_obs[i] = math.sqrt((NAP[0]-satellites[i,0])**2 + (NAP[1]-satellites[i,1])**2 + (NAP[2]-satellites[i,2])**2)
    D_obs = D_obs + c * dT

    # Начальное приближение координат приемника (x, y, z, c*dt)
    NAP_guess = np.array([0.0, 0.0, 0.0, 0.0]) 

    H = np.empty((5, 4)) # матрица Якоби

    R = np.eye(5) # матрица шумов наблюдений
    
    D_calc = np.zeros(len(satellites)) # Расчетные дальности от текущего NAP_guess
    
    count = 0
    delta = np.ones(4) # Вектор поправки (для входа в цикл)
    
    while np.linalg.norm(delta) > 1e-4 and count < 100:
        count += 1
        

        for i in range(len(satellites)):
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
    
    
    NAP_guess[3]=NAP_guess[3] /c

    #учет вращения Земли
    t = np.mean( D_obs)/c
    A = W3 * t
    NAP_guess[0] = NAP_guess[0]* math.cos(A) + NAP_guess[1] * math.sin(A) # координата X
    NAP_guess[0] = NAP_guess[1]* math.cos(A) - NAP_guess[0] * math.sin(A) # координата Y
    # координата Z не изменяется


    return NAP_guess

print(location(NAP, satellites))




def satellite_position(satellite):
    global T_system, mu, R3, c20, h
    
    # время спутника на момент предшествия

    # t_pr = (T_system +T_system * 10**-4)-70*10**-3 #показания часов спутникового приемника на момент измерения - псевдозадержка // 70*10**-3 средняя задержка сигнала

    t_pr = T_system + 6*60 

    # МДВ на момент предшествия
    t_MDV =  t_pr + satellite["tc"][0] - satellite["Gn"][0] *(t_pr - satellite["tb"][0]) + satellite["tc"][0]

    # Находим интервал интегрирования dt = t_target - t_epoch
    t_target = t_pr # В реальности здесь должен быть расчет момента излучения
    t_target = T_system + 12 * 60 *60 # для теста - 12 часов после измерения 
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

    # массив хранящий траектории
    global trajectory
    trajectory=  {                    
    "x": [],  # координаты
    "y": [],
    "z": [],    
}



    while current_t < total_dt:
        # Если остаток меньше шага h, берем остаток
        current_h = min(h_step, total_dt - current_t)
        if dt < 0: current_h = -abs(current_h)
        
        s = RungeKutta(s, current_h)
        current_t += abs(current_h)
    

        trajectory["x"].append(s[0])
        trajectory["y"].append(s[1])
        trajectory["z"].append(s[2])

    return s[0:3] # Возвращаем только координаты [x, y, z] и траекторию

print(satellite_position(satellite1))



# 3D-график
fig = plt.figure(figsize=(10, 8))
ax = fig.add_subplot(111, projection='3d')

# Рисуем Землю
u, v = np.mgrid[0:2*np.pi:30j, 0:np.pi:15j]
x_sphere = R3 * np.cos(u) * np.sin(v)
y_sphere = R3 * np.sin(u) * np.sin(v)
z_sphere = R3 * np.cos(v)
ax.plot_surface(x_sphere, y_sphere, z_sphere, color='blue', alpha=0.2, edgecolor='k', linewidth=0.1)

# Рисуем траекторию
ax.plot(trajectory["x"], trajectory["y"], trajectory["z"], color='red', label="Траектория спутника", linewidth=2)

# Отмечаем начало и конец
ax.scatter(trajectory["x"][0], trajectory["y"][0], trajectory["z"][0], color='black', s=100, label="Старт")
ax.scatter(trajectory["x"][-1], trajectory["y"][-1], trajectory["z"][-1], color='green', s=100, label="Финиш")

# Настройка видимости
all_x = list(trajectory["x"]) + [0]
all_y = list(trajectory["y"]) + [0]
all_z = list(trajectory["z"]) + [0]

max_val = max(max(all_x), max(all_y), max(all_z))
min_val = min(min(all_x), min(all_y), min(all_z))

limit = max(abs(max_val), abs(min_val))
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
plt.show()




def ephemeries_to_coords(i ,delta_T,w,T_w,t_lambda, ti, L, tc): #  delta_T  - поправка к среднему значению драконического периода обращения
    global W3                                # w - аргумент перигея
                                            #T_w время прохождения восходящего узла
                                            # t_lambda - московское декретное время на момент прохождения восходящего узла
    """L -  географическая долгота восходящего узла"""
# ti - момент на который считаются координаты
# поправка к бортовой шкале времени 
    i = math.radians(i)      # наклонение в радианы
    w = math.radians(w)      # аргумент перигея в радианы
    L = math.radians(L)      # долгота в радианы

    S0 = 4.15505 #  звездное время в 00 часов 00 минут по Гринвичу на дату  
    Tsr= 40544
    T_dr = Tsr + delta_T                                      
    a0 = ( (T_dr/(2*PI) )**2*mu)**(1/3)
    a_new = 1

    while abs(a_new - a0) > 10**-3:
        if a_new != 0:
            a0 = a_new  
            
        p = a0 * (1 - e**2)

        
        
        v1 = 1.5 * c20 * (R3 / p)**2
        v2 = 2 - 2.5 * math.sin(i)**2
        
        v3 = (1 - e**2)**1.5 / (1 + e * math.cos(w))**2

        T_osk = T_dr / (1 + v1 * (v2 * v3 + (1 + e * math.cos(w))**3 / (1 - e**2)))

        a_new = ( (T_osk * math.sqrt(mu)) / (2 * math.pi) )**(2/3)

    # Результат итераций
    a = abs(a_new)   
    
    # момент прохождения восходящего узла орбиты
    t = T_w % 86400
    
    n = 2* PI / T_dr
    omega_dot = 1.5 * c20 * n * (R3/a)**2 * math.cos(i) * (1 - e**2)**-2
    t_ = ti - t_lambda #разница между опорным и текущим моментом времени 
    W  = int(t_ / T_dr) # количество полных витков (упростил задачу приняв  за 0)
    S =  calculate_sidereal_time(t_lambda)# звездное время
    lambda_k = L + (omega_dot - W3) * (T_dr * W + delta_T * W**2)
    omega = lambda_k + S  # абсолютная долгота в радианах

    M = n * (ti - t_lambda) # средняя аномалия

    E  = M
    E1 = 1
    while abs(E -E1 ) > 10**-8:

        E1 = E
        E = M + e * math.sin(E)
    V4 = math.sqrt(   (1+e) /(1-e)    )* math.tan(E/2)
    V = 2 * math.atan(V4 )

    U = V + w
    r = a * (1 - e * math.cos(E))

    Vr = math.sqrt(mu/a) * (    (e * math.sin(V) ) /(1 - e**2)    )
    Vu = math.sqrt(mu/a) * (    (1+e * math.cos(V) ) /(1 - e**2)    )

    X = r * ( math.cos(U) * math.cos(omega) - math.sin(U) * math.sin(omega) * math.cos(i))
    Y = r * ( math.cos(U) * math.sin(omega) - math.sin(U) * math.cos(omega) * math.cos(i))
    Z = r * math.sin(U) * math.sin(i)

    r_mag = math.sqrt(X**2 + Y**2 + Z**2) # модуль радиус-вектора спутника

    Vx = Vr * (math.cos(U) * math.cos(omega) - math.sin(U) * math.sin(omega) * math.cos(i)) - Vu * (math.sin(U) * math.cos(omega) - math.sin(U) * math.sin(omega) * math.cos(i))
    Vy = Vr * (math.cos(U) * math.sin(omega) - math.sin(U) * math.cos(omega) * math.cos(i)) - Vu * (math.sin(U) * math.sin(omega) - math.sin(U) * math.cos(omega) * math.cos(i))
    Vz = Vr * math.sin(U) * math.sin(i) - Vu * math.cos(U) * math.sin(i)

    
    factor = 1.5 * c20 * mu * (R3**2) / (r_mag**5) # Формула для ускорения от c20
    
    ax_j2 = factor * (X * (5 * (Z**2) / (r_mag**2) - 1))
    ay_j2 = factor * (Y * (5 * (Z**2) / (r_mag**2) - 1))
    az_j2 = factor * (Z * (5 * (Z**2) / (r_mag**2) - 3))
    
    ax_central = -mu * X / r_mag**3 # # Ускорение от центральной силы (основной член)
    ay_central = -mu * Y / r_mag**3
    az_central = -mu * Z / r_mag**3
    


    # Суммарные ускорения
    ax = ax_central + ax_j2
    ay = ay_central + ay_j2
    az = az_central + az_j2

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


# ephemeries_to_coords(i ,delta_T,w,T_w,t_lambda, ti, L, tc)


satellite2 = ephemeries_to_coords(64.92621, -3.6621094*10**-4, -30.964966, 23522.375, 23522.375, 18000, -141.39987, -1.6021729*10**-4)
satellite22 = ephemeries_to_coords(65.33717, -3.6621094*10**-4, -125.46387, 28408.625, 28408.625, 18000, -159.24048, -1.1444092*10**-5)
satellite3 = ephemeries_to_coords(65.1868, -3.0517578*10**-4, -120.43762, 33822.906, 33822.906, 18000, 177.42319, -1.373291*10**-4)
satellite4 = ephemeries_to_coords(65.48343, -3.0517578*10**-4, -99.84375, 38668.094, 38668.094, 18000, 157.9973, -1.373291*10**-4)
satellite5 = ephemeries_to_coords(65.49544, 0.0, -119.73999, 2907.2812, 2907.2812, 18000, -52.40221, -3.3950806*10**-4)






img = mpimg.imread('MAI.png')  
# Показываем изображение
plt.imshow(img)
plt.axis('off')  
plt.show()

def ephemeries_to_coords_TEST(satellite): # функция для проверки корректности расчета координат спутников
    
    R = math.sqrt( (1.0*satellite["x"][0] )**2 + (1.0*satellite["y"][0] )**2 + (1.0*satellite["z"][0] )**2 )

    V = math.sqrt(satellite["Vx"][0]**2 + satellite["Vy"][0]**2 + satellite["Vz"][0]**2 )
    return R, V


# Спутник 01
satellite1 = ephemeries_to_coords(64.92621, -3.6621094e-4, -30.964966, 23522.375, 23522.375, 18000, -141.39987, -1.6021729e-4)

# Спутник 02
satellite2 = ephemeries_to_coords(65.33717, -3.6621094e-4, -125.46387, 28408.625, 28408.625, 18000, -159.24048, -1.1444092e-5)

# Спутник 03
satellite3 = ephemeries_to_coords(65.1868, -3.0517578e-4, -120.43762, 33822.906, 33822.906, 18000, 177.42319, -1.373291e-4)

# Спутник 04
satellite4 = ephemeries_to_coords(65.48343, -3.0517578e-4, -99.84375, 38668.094, 38668.094, 18000, 157.9973, -3.3950806e-4)

# Спутник 05
satellite5 = ephemeries_to_coords(65.49544, 0.0, -119.73999, 2907.2812, 2907.2812, 18000, -52.40221, -1.6403198e-4)

# Спутник 06
satellite6 = ephemeries_to_coords(65.000885, -4.8828125e-4, -134.71436, 7791.75, 7791.75, 18000, -73.85095, -2.2888184e-5)

# Спутник 07
satellite7 = ephemeries_to_coords(65.19298, -3.0517578e-4, -119.382935, 13480.0625, 13480.0625, 18000, -97.49611, -1.18255615e-4)

# Спутник 08
satellite8 = ephemeries_to_coords(65.20001, -3.6621094e-4, -106.12244, 18475.0, 18475.0, 18000, -118.34662, 0.0)

# Спутник 09
satellite9 = ephemeries_to_coords(63.635834, 0.0, -159.97742, 21605.188, 21605.188, 18000, -13.933754, -3.0899048e-4)

# Спутник 10
satellite10 = ephemeries_to_coords(64.34445, 6.1035156e-5, 14.194336, 26318.844, 26318.844, 18000, -32.10703, 4.5776367e-4)

# Спутник 11
satellite11 = ephemeries_to_coords(64.61688, 0.0, -144.33838, 31309.719, 31309.719, 18000, -52.50967, -2.2888184e-5)

# Спутник 12
satellite12 = ephemeries_to_coords(64.385994, 0.0, -72.284546, 36680.125, 36680.125, 18000, -74.77792, -6.484985e-5)

# Спутник 13
satellite13 = ephemeries_to_coords(64.335526, -1.8310547e-4, 73.55896, 725.53125, 725.53125, 18000, 74.76265, 6.484985e-5)

# Спутник 14
satellite14 = ephemeries_to_coords(64.09657, -2.4414062e-4, -146.651, 6252.7188, 6252.7188, 18000, 51.667843, -3.0517578e-5)

# Спутник 15
satellite15 = ephemeries_to_coords(64.31218, -6.1035156e-5, -109.346924, 11283.156, 11283.156, 18000, 31.329918, -5.722046e-5)




# print(f"результат проверки спутника 1 R = {ephemeries_to_coords_TEST(satellite2)[0]} V = {ephemeries_to_coords_TEST(satellite2)[1]}")
# print(f"результат проверки спутника 2 R = {ephemeries_to_coords_TEST(satellite22)[0]} V = {ephemeries_to_coords_TEST(satellite22)[1]}")
# print(f"результат проверки спутника 3 R = {ephemeries_to_coords_TEST(satellite3)[0]} V = {ephemeries_to_coords_TEST(satellite3)[1]}")
# print(f"результат проверки спутника 4 R = {ephemeries_to_coords_TEST(satellite4)[0]} V = {ephemeries_to_coords_TEST(satellite4)[1]}")
# print(f"результат проверки спутника 5 R = {ephemeries_to_coords_TEST(satellite5)[0]} V = {ephemeries_to_coords_TEST(satellite5)[1]}")

# Создаем список всех спутников
satellites = [
    satellite1, satellite2, satellite3, satellite4, satellite5,
    satellite6, satellite7, satellite8, satellite9, satellite10,
    satellite11, satellite12, satellite13, satellite14, satellite15
]

# Выводим результаты для каждого спутника
for i, sat in enumerate(satellites, 1):
    result = ephemeries_to_coords_TEST(sat)
    print(f"результат проверки спутника {i:2d} R = {result[0]:.2f} км V = {result[1]:.2f} км/с")

