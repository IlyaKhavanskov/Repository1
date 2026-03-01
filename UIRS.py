import numpy as np
import math
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # нужен для 3D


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



NAP = np.array([1000,1000,1000])#известные координаты приемника
dT = 0.0001 #неточность часов приемника

"""задаем параметры спутников """

satellite1 = {                    
    "x": [2.5372872558593750*10**4],  # координаты
    "y": [-8.776201171875*10**4],
    "z": [ 2.476775390625*10**3],
    "Vx": [ 0.3416566848754883],  # скорости
    "Vy": [-0.2145090103149414],
    "Vz": [-3.5758600234985350],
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

    t_pr = T_system + 60 * 6

    # МДВ на момент предшествия
    t_MDV =  t_pr + satellite["tc"][0] - satellite["Gn"][0] *(t_pr - satellite["tb"][0]) + satellite["tc"][0]

    # Находим интервал интегрирования dt = t_target - t_epoch
    t_target = t_pr # В реальности здесь должен быть расчет момента излучения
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
global trajectory

fig = plt.figure(figsize=(10, 8))
ax = fig.add_subplot(111, projection='3d')

# Рисуем траекторию
ax.plot(trajectory["x"], trajectory["y"], trajectory["z"], label="Траектория спутника", marker='o', markersize=2)

# Отметим начальную точку
ax.scatter(trajectory["x"][0], trajectory["y"][0], trajectory["z"][0], color='red', s=50, label="Начало")

# Оси
ax.set_xlabel("X (м)")
ax.set_ylabel("Y (м)")
ax.set_zlabel("Z (м)")
ax.set_title("3D-траектория спутника")
ax.legend()

# Показать график
plt.show()