import numpy as np
import math
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  
import matplotlib.image as mpimg

"""включение остальных файлов проекта"""
import UIRS_functions as fun
"""                                  """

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

"""координаты базовых станций рядом с МАИ"""
correction_staion_MAI1 = fun.BLH_to_ECEF(168.1146784,55.8109871,37.4983245)
correction_staion_MAI2 = fun.BLH_to_ECEF(164.3647376,55.8149602,37.4874535)
correction_staion_MAI3 = fun.BLH_to_ECEF(163.6978779, 55.8096598, 37.4902226)
correction_staion_MAI4 = fun.BLH_to_ECEF(161.6259346, 55.8077650, 37.5059282)
correction_staion_MAI5 = fun.BLH_to_ECEF(168.0948280, 55.8115029, 37.5033698)
correction_staion_MAI6 = fun.BLH_to_ECEF(162.8920102, 55.8150344, 37.4947476)

correction_staion_MAI = [ 
                        correction_staion_MAI1,correction_staion_MAI2,
                        correction_staion_MAI3, correction_staion_MAI4,
                        correction_staion_MAI5, correction_staion_MAI6
]
""""""
"""координаты потребителей внутри МАИ"""
MAI_coord1 = fun.BLH_to_ECEF(167.1658750, 55.875016, 37.4964704)
MAI_coord2 = fun.BLH_to_ECEF(168.3637313, 55.8115918, 37.4950367)
MAI_coord3 = fun.BLH_to_ECEF(168.1141034, 55.8116189, 37.4933519)
MAI_coord4 = fun.BLH_to_ECEF(166.5565232, 55.8116717, 37.4907835)
MAI_coord5 = fun.BLH_to_ECEF(165.3446805, 55.8118219, 37.4886982)

MAI_coord = [
                MAI_coord1,
                MAI_coord2,
                MAI_coord3,
                MAI_coord4,
                MAI_coord5
]
"""_____________________________________________________________________"""

""" координаты базовых станций в пределах некоторого района рядом с МАИ   """
MAI_District_coord1 = fun.BLH_to_ECEF(178.5571966,55.8521744,37.4382311)
MAI_District_coord2 = fun.BLH_to_ECEF(128.8858649,55.8087689,37.4465806)
MAI_District_coord3 = fun.BLH_to_ECEF(132.2814903,55.8078924,37.4222274)
MAI_District_coord4 = fun.BLH_to_ECEF(165.3821860,55.8041646,37.3948605)
MAI_District_coord5 = fun.BLH_to_ECEF(132.4475220,55.8104153,37.3677425)

MAI_District_coord = [
                MAI_District_coord1,
                MAI_District_coord2,
                MAI_District_coord3,
                MAI_District_coord4,
                MAI_District_coord5
]
"""________________________________________________________________________"""

"""координаты базовых станций в пределах Москвы"""
Moscow_base_coord1 = fun.BLH_to_ECEF(183.9992429,55.9040666  ,37.5796117)
Moscow_base_coord2 = fun.BLH_to_ECEF(148.0445185,55.8140100  ,37.3426782)
Moscow_base_coord3 = fun.BLH_to_ECEF(184.0638424,55.6747302 ,37.3522750 )
Moscow_base_coord4 = fun.BLH_to_ECEF(198.5819987, 55.5899076 ,37.6046290)
Moscow_base_coord5 = fun.BLH_to_ECEF(139.0155196,55.6592322,37.9050823)
Moscow_base_coord6 = fun.BLH_to_ECEF(207.3593894,55.8305995,37.8408215)

Moscow_base_coord = [
                Moscow_base_coord1,
                Moscow_base_coord2,
                Moscow_base_coord3,
                Moscow_base_coord4,
                Moscow_base_coord5,
                Moscow_base_coord6
]
"""__________________________________________________________________________"""

"""координаты потребитедей в пределах Москвы"""
Moscow_coord1 = fun.BLH_to_ECEF(162.8040612,55.7554961,37.6237332)
Moscow_coord2 = fun.BLH_to_ECEF(139.5955339,55.7541099 ,37.5757552)
Moscow_coord3 = fun.BLH_to_ECEF(141.5456701,55.7512731,37.5258568)
Moscow_coord4 = fun.BLH_to_ECEF(171.3686294,55.7471521,37.4763593)
Moscow_coord5 = fun.BLH_to_ECEF(184.9762457,55.7408005,37.4085590)

Moscow_coord = [
                Moscow_coord1,
                Moscow_coord2,
                Moscow_coord3,
                Moscow_coord4,
                Moscow_coord5,
]

"""__________________________________________________________________________"""

"""Координаты ,базовых станций в ределах нескольких городов"""
between_towns_coords1 = fun.BLH_to_ECEF(269.433954,56.4008002,38.2307796)
between_towns_coords2 = fun.BLH_to_ECEF(121.9795256,56.3513146,37.5214629)
between_towns_coords3 = fun.BLH_to_ECEF(216.1422696,55.7882579,36.8286433)
between_towns_coords4 = fun.BLH_to_ECEF(257.0691348,55.3861062,37.4408187)
between_towns_coords5 = fun.BLH_to_ECEF(99.6747485,55.2804272,38.4972596)
between_towns_coords6 = fun.BLH_to_ECEF(170.9252420,55.8975154,38.8039811)

between_towns_coords = [
                between_towns_coords1,
                between_towns_coords2,
                between_towns_coords3,
                between_towns_coords4,
                between_towns_coords5,
                between_towns_coords6
]
"""координаты потребителей в ределах нескольких городов"""
towns_coords1 = fun.BLH_to_ECEF(220.9353038,55.9078361,37.9750984)
towns_coords2 = fun.BLH_to_ECEF(167.1286565,55.9805027,37.8039298)
towns_coords3 = fun.BLH_to_ECEF(217.6958656,56.0323773,37.6438188)
towns_coords4 = fun.BLH_to_ECEF(266.7484170,56.0899105,37.5363100)
towns_coords5 = fun.BLH_to_ECEF(314.9882517,56.1431697,37.3560496)

towns_coords = [
                towns_coords1,
                towns_coords2,
                towns_coords3,
                towns_coords4,
                towns_coords5,
                
]

"""__________________________________________________________________________"""
# Спутник 01
satellite1 = fun.ephemeries_to_coords(64.92621, -3.6621094e-4, -30.964966, 23522.375, 23522.375, 18000, -141.39987, -1.6021729e-4)
# Спутник 02
satellite2 = fun.ephemeries_to_coords(65.33717, -3.6621094e-4, -125.46387, 28408.625, 28408.625, 18000, -159.24048, -1.1444092e-5)
# Спутник 03
satellite3 = fun.ephemeries_to_coords(65.1868, -3.0517578e-4, -120.43762, 33822.906, 33822.906, 18000, 177.42319, -1.373291e-4)
# Спутник 04
satellite4 = fun.ephemeries_to_coords(65.48343, -3.0517578e-4, -99.84375, 38668.094, 38668.094, 18000, 157.9973, -3.3950806e-4)
# Спутник 05
satellite5 = fun.ephemeries_to_coords(65.49544, 0.0, -119.73999, 2907.2812, 2907.2812, 18000, -52.40221, -1.6403198e-4)
# Спутник 06
satellite6 = fun.ephemeries_to_coords(65.000885, -4.8828125e-4, -134.71436, 7791.75, 7791.75, 18000, -73.85095, -2.2888184e-5)
# Спутник 07
satellite7 = fun.ephemeries_to_coords(65.19298, -3.0517578e-4, -119.382935, 13480.0625, 13480.0625, 18000, -97.49611, -1.18255615e-4)
# Спутник 08
satellite8 = fun.ephemeries_to_coords(65.20001, -3.6621094e-4, -106.12244, 18475.0, 18475.0, 18000, -118.34662, 0.0)
# Спутник 09
satellite9 = fun.ephemeries_to_coords(63.635834, 0.0, -159.97742, 21605.188, 21605.188, 18000, -13.933754, -3.0899048e-4)
# Спутник 10
satellite10 = fun.ephemeries_to_coords(64.34445, 6.1035156e-5, 14.194336, 26318.844, 26318.844, 18000, -32.10703, 4.5776367e-4)
# Спутник 11
satellite11 = fun.ephemeries_to_coords(64.61688, 0.0, -144.33838, 31309.719, 31309.719, 18000, -52.50967, -2.2888184e-5)
# Спутник 12
satellite12 = fun.ephemeries_to_coords(64.385994, 0.0, -72.284546, 36680.125, 36680.125, 18000, -74.77792, -6.484985e-5)
# Спутник 13
satellite13 = fun.ephemeries_to_coords(64.335526, -1.8310547e-4, 73.55896, 725.53125, 725.53125, 18000, 74.76265, 6.484985e-5)
# Спутник 14
satellite14 = fun.ephemeries_to_coords(64.09657, -2.4414062e-4, -146.651, 6252.7188, 6252.7188, 18000, 51.667843, -3.0517578e-5)
# Спутник 15
satellite15 = fun.ephemeries_to_coords(64.31218, -6.1035156e-5, -109.346924, 11283.156, 11283.156, 18000, 31.329918, -5.722046e-5)
# Спутник 16
satellite16 = fun.ephemeries_to_coords(64.45234, -2.1362305e-4, -85.23456, 4215.75, 4215.75, 18000, -92.45678, -1.8310547e-4)
# Спутник 17
satellite17 = fun.ephemeries_to_coords(64.87654, -3.6621094e-4, -62.12345, 9102.5, 9102.5, 18000, -113.23456, -2.746582e-4)
# Спутник 18
satellite18 = fun.ephemeries_to_coords(64.12345, 0.0, -95.56789, 14089.25, 14089.25, 18000, -134.01234, -1.5258789e-4)
# Спутник 19
satellite19 = fun.ephemeries_to_coords(64.56789, -1.2207031e-4, -48.34567, 19076.0, 19076.0, 18000, -154.78901, -2.4414062e-4)
# Спутник 20
satellite20 = fun.ephemeries_to_coords(64.23456, -4.272461e-4, -138.45678, 24062.75, 24062.75, 18000, -175.56789, -1.8310547e-4)
# Спутник 21
satellite21 = fun.ephemeries_to_coords(64.67890, -2.4414062e-4, -22.23456, 29049.5, 29049.5, 18000, 165.34567, -3.0517578e-4)
# Спутник 22
satellite22 = fun.ephemeries_to_coords(64.34567, -3.0517578e-4, -155.67890, 34036.25, 34036.25, 18000, 144.12345, -2.1362305e-4)
# Спутник 23
satellite23 = fun.ephemeries_to_coords(64.01234, -1.8310547e-4, -68.90123, 39023.0, 39023.0, 18000, 123.90123, -1.5258789e-4)
# Спутник 24
satellite24 = fun.ephemeries_to_coords(64.90123, 0.0, -112.34567, 4409.75, 4409.75, 18000, 102.67890, -2.746582e-4)

# Обновляем список всех спутников
satellites = [
    satellite1, satellite2, satellite3, satellite4, satellite5,
    satellite6, satellite7, satellite8, satellite9, satellite10,
    satellite11, satellite12, satellite13, satellite14, satellite15,
    satellite16, satellite17, satellite18, satellite19, satellite20,
    satellite21, satellite22, satellite23, satellite24
]



# проверка корректномти результатов для каждого спутника 
def check_satellites_orbits(satellites):
    for i, sat in enumerate(satellites, 1):
        result = fun.ephemeries_to_coords_TEST(sat)
        print(f"результат проверки спутника {i:2d} R = {result[0]:.2f} км V = {result[1]:.2f} км/с")


def plot_satellites(satellites, ax=None, show=True):
    # Создаем окно и 3D оси при необходимости
    created_fig = False
    if ax is None:
        fig = plt.figure(figsize=(10, 8))
        ax = fig.add_subplot(111, projection='3d')
        created_fig = True

    # Рисуем Землю (твой блок без изменений)
    u, v = np.mgrid[0:2*np.pi:30j, 0:np.pi:15j]
    x_sphere = R3 * np.cos(u) * np.sin(v)
    y_sphere = R3 * np.sin(u) * np.sin(v)
    z_sphere = R3 * np.cos(v)
    ax.plot_surface(x_sphere, y_sphere, z_sphere, color='blue', alpha=0.2, edgecolor='k', linewidth=0.1)

    # Базовые настройки осей
    limit = 33000000  # Примерный лимит для орбит ГЛОНАСС (~25.5к км)
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_zlim(-limit, limit)
    
    ax.set_xlabel("X (метры)")
    ax.set_ylabel("Y (метры)")
    ax.set_zlabel("Z (метры)")
    ax.set_box_aspect([1,1,1])
    

    for i, satellite in enumerate(satellites, 1):
        label = "Спутники" if i == 1 else None
        ax.scatter(satellite["x"][0], satellite["y"][0], satellite["z"][0], color='darkgray', s=100, label=label)
        # Подпись номера
        ax.text(satellite["x"][0], satellite["y"][0], satellite["z"][0], f"{i}", fontsize=10, color="black")
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_zlabel('Z')
    ax.set_title('3D график')
    ax.legend()
    ax.set_box_aspect([1, 1, 1])
    if show and created_fig:
        plt.show()

    return ax


# plot_satellites(satellites)
