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


# res = fun.location(cl.MAI_coord[0], satellites, iono_delays=None, tropo_delay=0.0)


# расчет поправок для потребителя
result_correction = 0
for i, station in enumerate(cl.correction_staion_MAI):
    # res = fun.location(station, satellites)
    #расчет расстояния между приемником и корректирующей ствнцией
    R = math.sqrt((station[0]-cl.MAI_coord[0][0])**2 + (station[1]-cl.MAI_coord[0][1])**2 + (station[2]-cl.MAI_coord[0][2])**2)
    #расчет парциальной поправки от каждой из станций
    delta_correction = df_correction_staion_MAI.loc[i, 'модуль ошибки измерения']
    # результирующая поправка
    result_correction +=  delta_correction

result_correction =  result_correction / len(cl.correction_staion_MAI)

print(f"\n поправка к координате: {result_correction} \n \n")

print(f"ошибка без поправки: {df_MAI_coord.loc[0,'модуль ошибки измерения']} ошибка с поправкой:  {df_MAI_coord.loc[0,'модуль ошибки измерения']- result_correction}")
    
