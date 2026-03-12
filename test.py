import numpy as np
import matplotlib.pyplot as plt
import random


N = 5

x1 = np.random.random(N)
x2 = 3 + np.random.random(N)
C1 = np.array([x1,x2])
print(f"C1 = {C1}")

x1 = np.random.random(N)
x2 = 3 - np.random.random(N)
C2 = np.array([x1,x2])
print(f"C2 = {C2}")



for i in range(N):
    if C1[1][i] > 0.25 * C1[0][i] / 0.8 + 2.75 :
        print('C1 распознан правильно')
    else: print('C1 распознан неправильно')
    if C2[1][i] > 0.25 * C2[0][i] / 0.8 + 2.75 :
        print('C2 распознан неправильно')
    else: print('C2 распознан правильно')


plt.scatter(C1[0],C1[1] , color='red', s=100 )

plt.scatter(C2[0],C2[1] , color='blue', s=100 )

x1= np.array( [x for x in range(4)] )
x2 = 0.25 * x1 / 0.8 + 2.75
plt.plot(x1,x2, color='green', lw=2)

plt.xlabel("Индекс")
plt.ylabel("Значение")
plt.grid(True)
plt.show()