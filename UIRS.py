
import math

#глобальные переменные
a = 6378137.0 # большая полуось
b = 6356752.314 # малая полуось
alpha = 1/298.3
PI = math.pi
# e = (2 *alpha - a**2) ** 0.5
e = math.sqrt((a**2 - b**2) / a**2)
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

