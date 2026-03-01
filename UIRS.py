import numpy as np
import math

#глобальные переменные
a = 6378137.0 # большая полуось
b = 6356752.314 # малая полуось
alpha = 1/298.3
PI = math.pi
e = math.sqrt((a**2 - b**2) / a**2)#эксцентрисетет
c = 299792458 #скорость света в вакууме
W3 = 7.292115e-5 # угловая скорость вращения Земли в радианах в секунду

NAP = np.array([1000,1000,1000])#известные координаты приемника
dT = 0.0001 #неточность часов приемника

satellites=  np.array([
    [17244073, -9578713 , 16202983],
    [23958496, -619541, 8734393],
    [25372873 , -877620 , 2476775 ],
    [10134325, 3990531, 23044091 ],
    [-3960939,18279999, 17395938 ]
])

# arr2[0, 0] = 1
# arr2[0, 1] = 2
# arr2[0, 2] = 3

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