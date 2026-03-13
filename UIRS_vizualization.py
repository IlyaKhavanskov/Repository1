import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import matplotlib.image as mpimg
import math


import UIRS_functions as fun
import UIRS_calculate_satellites_position as cl


# === Константы ===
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

NAP = np.array([2845000, 2209000, 5249000])  # известные координаты приемника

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

# # _trajectory = fun.satellite_position(satellite1)
# fun.satellite_position(satellite1)


# # 3D-график
# fig = plt.figure(figsize=(10, 8))
# ax = fig.add_subplot(111, projection='3d')

# # Рисуем Землю
# u, v = np.mgrid[0:2*np.pi:30j, 0:np.pi:15j]
# x_sphere = R3 * np.cos(u) * np.sin(v)
# y_sphere = R3 * np.sin(u) * np.sin(v)
# z_sphere = R3 * np.cos(v)
# ax.plot_surface(x_sphere, y_sphere, z_sphere, color='blue', alpha=0.2, edgecolor='k', linewidth=0.1)

# # Рисуем траекторию
# ax.plot(trajectory["x"], trajectory["y"], trajectory["z"], color='red', label="Траектория спутника", linewidth=2)

# # Отмечаем начало и конец
# ax.scatter(trajectory["x"][0], trajectory["y"][0], trajectory["z"][0], color='black', s=100, label="Старт")
# ax.scatter(trajectory["x"][-1], trajectory["y"][-1], trajectory["z"][-1], color='green', s=100, label="Финиш")

# # Настройка видимости
# all_x = list(trajectory["x"]) + [0]
# all_y = list(trajectory["y"]) + [0]
# all_z = list(trajectory["z"]) + [0]

# max_val = max(max(all_x), max(all_y), max(all_z))
# min_val = min(min(all_x), min(all_y), min(all_z))

# limit = max(abs(max_val), abs(min_val))
# ax.set_xlim(-limit, limit)
# ax.set_ylim(-limit, limit)
# ax.set_zlim(-limit, limit)

# # Подписи
# ax.set_xlabel("X (метры)", labelpad=15)
# ax.set_ylabel("Y (метры)", labelpad=15)
# ax.set_zlabel("Z (метры)", labelpad=15)
# ax.set_title("Орбита спутника ГЛОНАСС")
# ax.legend()
# ax.set_box_aspect([1,1,1])  # это ключевая строка!
# plt.show()




def Plot_of_all_satellites(NAP, plot_NAP=True, show=True):
    # Рисуем Землю и все спутники
    
    ax = cl.plot_satellites(cl.satellites, show=False)

    if plot_NAP:
        # Приемник
        ax.scatter(NAP[0], NAP[1], NAP[2], color="green", s=100, label="Приемник")
        x_line = [0,NAP[0]]
        y_line = [0,NAP[1]]
        z_line = [0,NAP[2]]
        ax.plot(x_line, y_line, z_line,color="green", linewidth=3)
        # Линии визирования от приемника к каждому спутнику
        first = True
        for sat in cl.satellites:
            x_line = [NAP[0], sat["x"][0]]
            y_line = [NAP[1], sat["y"][0]]
            z_line = [NAP[2], sat["z"][0]]
            ax.plot(x_line, y_line, z_line,color="red", linewidth=1, alpha=0.5,label="Линии визирования" if first else None)
            first = False

    ax.legend()
    if show:
        plt.show()

    return ax


if __name__ == "__main__": # зищита от запуска при импортировании файла
    Plot_of_all_satellites( cl.correction_staion_MAI1, True)
