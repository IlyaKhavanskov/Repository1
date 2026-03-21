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

def correction_of_error(consumer_coord, correction_staion, df_coord, power=2):
    """
    IDW-поправка для конкретного потребителя.

    consumer_coord    — (x,y,z) потребителя, для которого считаем поправку
    correction_staion — список истинных координат базовых станций
    df_coord          — DataFrame с ошибками станций (столбцы 'ошибка по x/y/z')
    power             — степень IDW (обычно 2)
    """
    n = len(correction_staion)
    w = np.zeros(n)
    consumer = np.array(consumer_coord)

    for i, station in enumerate(correction_staion):
        station_pos = np.array(station)


        R = np.linalg.norm(consumer - station_pos)

        if R < 1.0:          # потребитель совпадает со станцией — берём напрямую
            return [
                df_coord['ошибка по x'].iloc[i],
                df_coord['ошибка по y'].iloc[i],
                df_coord['ошибка по z'].iloc[i],
            ]

        w[i] = 1.0 / R**power

    w_sum = w.sum()

    correction_x = (w * df_coord['ошибка по x'].values).sum() / w_sum
    correction_y = (w * df_coord['ошибка по y'].values).sum() / w_sum
    correction_z = (w * df_coord['ошибка по z'].values).sum() / w_sum

    return [correction_x, correction_y, correction_z]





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

for i, coord in enumerate(cl.MAI_coord):
    # Те же задержки, что и на станциях (location_tropo),
    # иначе поправка корректирует задержку, которой у потребителя нет.
    res = location_tropo(coord, satellites)
    results.append({
        'потребитель': f'точка {i+1}',
        'x': res[0],
        'y': res[1],
        'z': res[2],
        'ошибка по x': res[0]-coord[0],
        'ошибка по y': res[1]-coord[1],
        'ошибка по z': res[2]-coord[2],
        'модуль ошибки измерения': math.sqrt(
            (res[0]-coord[0])**2 + (res[1]-coord[1])**2 + (res[2]-coord[2])**2
        )
    })

df_MAI_coord = pd.DataFrame(results)
print(df_MAI_coord)

print(f"\nКоличество станций: {len(cl.correction_staion_MAI)}")

results_corrected = []
for i, coord in enumerate(cl.MAI_coord):
    # IDW-поправка считается отдельно для каждого потребителя —
    # у каждого своё расстояние до станций, значит свои веса.
    # В реальности истинные координаты потребителя неизвестны,
    # поэтому для весов берём рассчитанные (измеренные) координаты.
    consumer_est = df_MAI_coord[['x', 'y', 'z']].iloc[i].values
    corr = correction_of_error(consumer_est, cl.correction_staion_MAI, df_correction_staion_MAI)

    dx = consumer_est[0] - corr[0] - coord[0]
    dy = consumer_est[1] - corr[1] - coord[1]
    dz = consumer_est[2] - corr[2] - coord[2]

    results_corrected.append({
        'потребитель':             f'точка {i+1}',
        'поправка по x':           round(corr[0], 3),
        'поправка по y':           round(corr[1], 3),
        'поправка по z':           round(corr[2], 3),
        'ошибка по x':             dx,
        'ошибка по y':             dy,
        'ошибка по z':             dz,
        'модуль до коррекции':     df_MAI_coord['модуль ошибки измерения'].iloc[i],
        'модуль после коррекции':  math.sqrt(dx**2 + dy**2 + dz**2),
    })


df_MAI_corrected = pd.DataFrame(results_corrected)
print(f"\n{df_MAI_corrected}\n")

before = df_MAI_corrected['модуль до коррекции'].mean()
after  = df_MAI_corrected['модуль после коррекции'].mean()
print(f"Средняя погрешность ДО:    {before:.3f} м")
print(f"Средняя погрешность ПОСЛЕ: {after:.3f} м")
print(f"Улучшение: {(1 - after/before)*100:.1f}%")



""" ПОСТРОЕНИЕ ГРАФИКОВ"""
coords = np.zeros((3, 100))

for i in range(100):
    # t_i = (T_system + i * 10) % 86400
    # res = fun.location_full_time(cl.MAI_coord1, satellites, t_i, status="norm")
    res = location_tropo(cl.MAI_coord1, satellites)
    # coords[0, i] = res[0] -cl.MAI_coord1[0] # x координата
    # coords[1, i] = res[1] -cl.MAI_coord1[1] # y координата
    # coords[2, i] = res[2]  -cl.MAI_coord1[2]# z координата
    coords[0, i] = res[0] # x координата
    coords[1, i] = res[1]# y координата
    coords[2, i] = res[2]# z координата

mean_vec = coords.mean(axis=1)
print("Среднее смещение:", mean_vec)

coords_corr = coords - mean_vec[:, np.newaxis]
# Центр облака точек после коррекции (среднее должно быть ~0)
center_corr = coords_corr.mean(axis=1)

fig = plt.figure(figsize=(10, 7))
ax = fig.add_subplot(111, projection='3d')

# Строим линию
ax.scatter(coords_corr[0, :], coords_corr[1, :], coords_corr[2, :], 
        label='Точки положения потребителя в пространстве', 
        color='red', linewidth=2)
ax.scatter(center_corr[0], center_corr[1], center_corr[2], s=50, color='blue')
# limit = 0.1  #
# ax.set_xlim(-limit, limit)
# ax.set_ylim(-limit, limit)
# ax.set_zlim(-limit, limit)
# # Подписи осей
ax.set_xlabel('X')
ax.set_ylabel('Y')
ax.set_zlabel('Z')
ax.set_title('3D траектория потребителя')
ax.legend()

plt.show()
# """"""
# График гистограммы dX, dY, dZ (ошибки относительно истинной точки)
""" гистограмма X"""
plt.hist(
    coords_corr[0, :],
    bins=20,            # количество столбцов
    color="tab:blue",   # цвет
    edgecolor="white",  # граница столбцов
    alpha=0.85,         # прозрачность
)

plt.axvline(coords_corr[0, :].mean(), color="black", linestyle="--", label=f"Среднее: {coords_corr[0, :].mean():.1f}")

plt.xlabel("Значение")
plt.ylabel("Количество")
plt.title("Гистограмма определение координаты по x")
plt.legend()
plt.grid(alpha=0.4, axis="y")
plt.show()

print(f"\n \n \n ошибки относительно истинной точки по оси X ")
print(f"среднее - {np.mean(coords_corr[0, :])})")    # среднее
print(f"медиана - {np.median(coords_corr[0, :])}")  # медиана
print(f"СКО - {np.std(coords_corr[0, :])}")     # среднеквадратическое отклонение (СКО)
print(f"дисперсия -  {np.var(coords_corr[0, :])}")     # дисперсия
print(f"минимум - {np.min(coords_corr[0, :])}")     # минимум
print(f"максимум - {np.max(coords_corr[0, :])}")     # максимум
print(f"размах - {np.ptp(coords_corr[0, :])}")     # размах (max - min)


""" гистограмма Y"""
plt.hist(
    coords_corr[1, :],
    bins=20,            # количество столбцов
    color="tab:green",   # цвет
    edgecolor="white",  # граница столбцов
    alpha=0.85,         # прозрачность
)

plt.axvline(coords_corr[1, :].mean(), color="black", linestyle="--", label=f"Среднее: {coords_corr[1, :].mean():.1f}")

plt.xlabel("Значение")
plt.ylabel("Количество")
plt.title("Гистограмма определение координаты по x")
plt.legend()
plt.grid(alpha=0.4, axis="y")
plt.show()

# Основные характеристики
print(f"\n \n \n ошибки относительно истинной точки по оси Y ")
print(f"среднее - {np.mean(coords_corr[1, :])})")    # среднее
print(f"медиана - {np.median(coords_corr[1, :])}")  # медиана
print(f"СКО - {np.std(coords_corr[1, :])}")     # среднеквадратическое отклонение (СКО)
print(f"дисперсия -  {np.var(coords_corr[1, :])}")     # дисперсия
print(f"минимум - {np.min(coords_corr[1, :])}")     # минимум
print(f"максимум - {np.max(coords_corr[1, :])}")     # максимум
print(f"размах - {np.ptp(coords_corr[1, :])}")     # размах (max - min)

""" гистограмма Z"""
plt.hist(
    coords_corr[2, :],
    bins=20,            # количество столбцов
    color="tab:red",   # цвет
    edgecolor="white",  # граница столбцов
    alpha=0.85,         # прозрачность
)

plt.axvline(coords_corr[2, :].mean(), color="black", linestyle="--", label=f"Среднее: {coords_corr[2, :].mean():.1f}")

plt.xlabel("Значение")
plt.ylabel("Количество")
plt.title("Гистограмма определение координаты по x")
plt.legend()
plt.grid(alpha=0.4, axis="y")
plt.show()

print(f"\n \n \n ошибки относительно истинной точки по оси Z ")
print(f"среднее - {np.mean(coords_corr[2, :])})")    # среднее
print(f"медиана - {np.median(coords_corr[2, :])}")  # медиана
print(f"СКО - {np.std(coords_corr[2, :])}")     # среднеквадратическое отклонение (СКО)
print(f"дисперсия -  {np.var(coords_corr[2, :])}")     # дисперсия
print(f"минимум - {np.min(coords_corr[2, :])}")     # минимум
print(f"максимум - {np.max(coords_corr[2, :])}")     # максимум
print(f"размах - {np.ptp(coords_corr[2, :])}")     # размах (max - min)
