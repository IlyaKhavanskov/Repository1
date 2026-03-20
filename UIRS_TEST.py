import numpy as np
import math
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  
import matplotlib.image as mpimg
import pandas as pd

"""включение остальных файлов проекта"""
# import UIRS_vizualization as viz
import UIRS_calculate_satellites_position as cl
import UIRS_functions as fun
"""                                  """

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


# NAP = np.array([1000,1000,1000])#известные координаты приемника
NAP = np.array([2845000, 2209000, 5249000])#известные координаты приемника 

dT = 0.0001 #неточность часов приемника

"""задаем параметры спутников """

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

"""системное время на момент измерения"""
T_system = satellite1["tb"][0] 


# satellites=  np.array([
#     [satellite1["x"][0], satellite1["y"][0] , satellite1["z"][0]],
#     [23958496, -619541, 8734393],
#     [25372873 , -877620 , 2476775 ],
#     [10134325, 3990531, 23044091 ],
#     [-3960939,18279999, 17395938 ]
# ])


satellites=  np.array([
    [cl.satellite22["x"][0], cl.satellite22["y"][0] , cl.satellite22["z"][0]],
    [cl.satellite12["x"][0], cl.satellite12["y"][0] , cl.satellite12["z"][0]],
    [cl.satellite16["x"][0], cl.satellite16["y"][0] , cl.satellite16["z"][0]],
    [cl.satellite17["x"][0], cl.satellite17["y"][0] , cl.satellite17["z"][0]],
    [cl.satellite9["x"][0], cl.satellite9["y"][0] , cl.satellite9["z"][0]]
])



print(fun.satellite_position(satellite1))


print(f"координата приемника: {fun.location(NAP, satellites)}")



img = mpimg.imread('MAI.png')  
# Показываем изображение
plt.imshow(img)
plt.axis('off')  
plt.show()

img = mpimg.imread('MAI_corrections.jpg')  
# Показываем изображение
plt.imshow(img)
plt.axis('off')  
plt.show()



# Без задержек
coords = fun.location(NAP, satellites)

# Только ионосфера
@fun.with_ionosphere(status='norm', t=T_system)
def location_iono(NAP, satellites, iono_delays=None, tropo_delay=0.0):
    return fun.location(NAP, satellites, iono_delays, tropo_delay)

result = location_iono(NAP, satellites)
print(f"с учетом ионосферной задержки: {abs(result-coords)} \n")

# Ионосфера + тропосфера
@fun.with_troposphere
@fun.with_ionosphere(status='norm', t=T_system)
def location_full(NAP, satellites, iono_delays=None, tropo_delay=0.0):
    return fun.location(NAP, satellites, iono_delays, tropo_delay)

result = location_full(NAP, satellites)
print(f"с учетом ионосферной и тропосферной задержки: {abs(result-coords)}\n")

# Только тропосфера
@fun.with_troposphere
def location_tropo(NAP, satellites, iono_delays=None, tropo_delay=0.0):
    return fun.location(NAP, satellites, iono_delays, tropo_delay)


result = location_tropo(NAP, satellites)
print(f"с учетом  тропосферной задержки {abs(result-coords)}\n")

df = pd.DataFrame(columns=['номер станции',  'поправка координаты'])
    
correction_x = 0
correction_y = 0
correction_z = 0


# def correction_of_error(correction_staion,df_coord ):

#     w_sum =0
#     R = np.array([])
#     w = np.array([])   #df_coord от базовых станций
#     correction_x = 0
#     correction_y = 0
#     correction_z = 0

#     for i, station in enumerate(correction_staion):
        
# # Получаем рассчитанные координаты для этой станции из DataFrame
#         res_x = df_coord['x'].iloc[i]
#         res_y = df_coord['y'].iloc[i]
#         res_z = df_coord['z'].iloc[i]
#         res = np.array([res_x, res_y, res_z])
        
#         station_pos = np.array(station)

#         # Вычисляем евклидово расстояние между истинной и рассчитанной позицией
#         R = np.linalg.norm(station_pos - res)  # = sqrt((x1-x2)**2 + ...)

#         # расчет весов
#         w[i]= 1/R[i]**2
#         w_sum += w[i]
#     for i, station in enumerate(correction_staion):

#         # парциальные коррекции
#         correction_x = w[i] *  df_coord['ошибка по x'].iloc[i]/w_sum
#         correction_y = w[i] *  df_coord['ошибка по y'].iloc[i]/w_sum
#         correction_z = w[i] *  df_coord['ошибка по z'].iloc[i]/w_sum
#         corr = [correction_x,correction_y,correction_z]
#     return corr

def correction_of_error(correction_staion,df_coord ):
    w_sum = 0
    R = np.zeros(len(correction_staion))   # ← было np.array([]) — пустой массив, индексировать нельзя
    w = np.zeros(len(correction_staion))   # ← было np.array([]) — то же самое
    correction_x = 0
    correction_y = 0
    correction_z = 0

    for i, station in enumerate(correction_staion):

        res_x = df_coord['x'].iloc[i]
        res_y = df_coord['y'].iloc[i]
        res_z = df_coord['z'].iloc[i]
        res = np.array([res_x, res_y, res_z])

        station_pos = np.array(station)

        R[i] = np.linalg.norm(station_pos - res)  # ← было R = ..., перезаписывало скаляр, R[i] падало

        w[i] = 1 / R[i]**2
        w_sum += w[i]

    for i, station in enumerate(correction_staion):

        correction_x += w[i] * df_coord['ошибка по x'].iloc[i] / w_sum  # ← было =, брало только последнюю итерацию
        correction_y += w[i] * df_coord['ошибка по y'].iloc[i] / w_sum  # ← то же
        correction_z += w[i] * df_coord['ошибка по z'].iloc[i] / w_sum  # ← то же

    corr = [correction_x, correction_y, correction_z]  # ← было внутри цикла, возвращало только последний шаг
    return corr





results = []
for i, station in enumerate(cl.correction_staion_MAI):
    # res = fun.location(station, satellites)

    res = location_tropo(station, satellites)

    results.append({
        'station': f'Станция {i+1}',
        'x': res[0],
        'y': res[1],
        'z': res[2],
        'ошибка по x': res[0]-station[0],
        'ошибка по y': res[1]-station[1],
        'ошибка по z': res[2]-station[2],
        'модуль ошибки измерения': math.sqrt(  (res[0]-station[0])**2 + (res[1]-station[1])**2 + (res[2]-station[2])**2     )
    })

    correction_x += res[0]-station[0]
    correction_y += res[1]-station[1]
    correction_z += res[2]-station[2]

correction_x = correction_x/len(cl.correction_staion_MAI)-1
correction_y = correction_y/len(cl.correction_staion_MAI)-1
correction_z = correction_z/len(cl.correction_staion_MAI)-1


df_correction_staion_MAI = pd.DataFrame(results)
print(df_correction_staion_MAI)

results = []

for i,coord in enumerate (cl.MAI_coord):
    res = fun.location(coord, satellites, iono_delays=None, tropo_delay=0.0)
    # print(f"результат рассчета положения: {res}")
    results.append({
        'потребитель': f'точка {i+1}',
        'x': res[0],
        'y': res[1],
        'z': res[2],
        'ошибка по x': res[0]-coord[0],
        'ошибка по y': res[1]-coord[1],
        'ошибка по z': res[2]-coord[2],
        'модуль ошибки измерения': math.sqrt(  (res[0]-coord[0])**2 + (res[1]-coord[1])**2 + (res[2]-coord[2])**2     )
    })
    



df_MAI_coord = pd.DataFrame(results)
print(df_MAI_coord)

corr = correction_of_error(cl.correction_staion_MAI,df_correction_staion_MAI )

print(f" количество  {len(cl.correction_staion_MAI)}")
print(f"по x  {correction_x} \n")
print(f"по y  {correction_y } \n")
print(f" по z  {correction_z} \n")

results_corrected = []
for i, coord in enumerate(cl.MAI_coord):
    # dx = df_MAI_coord['x'].iloc[i] -correction_x-coord[0]
    # dy = df_MAI_coord['y'].iloc[i] -correction_y-coord[1] //линейный учет ошибок работает плохо
    # dz = df_MAI_coord['z'].iloc[i] -correction_z-coord[2]

    dx = df_MAI_coord['x'].iloc[i] -corr[0]-coord[0]
    dy = df_MAI_coord['y'].iloc[i] -corr[1]-coord[1] 
    dz = df_MAI_coord['z'].iloc[i] -corr[2]-coord[2]


    results_corrected.append({
        'потребитель': f'точка {i+1}',
        'коррекция по x':correction_x,
        'коррекция по y': correction_y,
        'коррекция по z': correction_z,
        # 'ошибка по x': df_MAI_coord['x'].iloc[i] -correction_x-coord[0],
        # 'ошибка по y': df_MAI_coord['y'].iloc[i] -correction_y-coord[1],  //линейный учет ошибок работает плохо
        # 'ошибка по z': df_MAI_coord['z'].iloc[i] -correction_z-coord[2],
        # 'модуль ошибки измерения': math.sqrt(   
        #     (dx)**2 + (dy)**2 + (dz)**2
        'ошибка по x': df_MAI_coord['x'].iloc[i] -corr[0]-coord[0],
        'ошибка по y': df_MAI_coord['y'].iloc[i] -corr[1]-coord[1],
        'ошибка по z': df_MAI_coord['z'].iloc[i] -corr[2]-coord[2],
        'модуль ошибки измерения': math.sqrt(
            (dx)**2 + (dy)**2 + (dz)**2
        )
    })


df_MAI_corrected = pd.DataFrame(results_corrected)
print(f"\n \n{df_MAI_corrected}\n \n ")


# res = fun.location(cl.MAI_coord[0], satellites, iono_delays=None, tropo_delay=0.0)

