import matplotlib

# matplotlib.use('Qt5Agg')

import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator, LinearLocator, MultipleLocator
from matplotlib.gridspec  import GridSpec

import numpy as np
from matplotlib.ticker import MultipleLocator



# x = np.arange(0, 3, 0.5)
# y = x**2 

# x1 = [0, 1, 2, 3, 4]
# y1 = [i**2 for i in x1]


# x2 = [0, 1, 2, 3, 4]
# y2 = [i**3 for i in x1]

# plt.plot(x,y,'-.*', lw=2)

# plt.grid()
# plt.show()

# plt.plot(x, y)
# plt.title('График функции y = x²')
# plt.xlabel('x')
# plt.ylabel('y')
# plt.grid(True)
# plt.show()

# print(matplotlib.get_backend())

# x = np.arange(-2*np.pi, 0.1)
# y = np.cos(x)
# plt.plot(x, y)
# plt.fill_between(x, y, alpha = 0.3)

# plt.grid()
# plt.show()

# plt.subplot(2, 3, 1)
# plt.plot(np.random.random(10))

# plt.subplot(2, 3, 2)
# plt.plot(np.random.random(10))

# plt.subplot(2, 3, 3)
# plt.plot(np.random.random(10))


# plt.subplot(2, 1, 2)
# plt.plot(np.random.random(10))

# plt.grid()
# # plt.show()

# plt.figure(figsize=(15, 6))

# plt.plot(np.random.random(10))
# plt.grid()
# plt.show()


# fig = plt.figure(figsize=(15, 6))

# f , ax = plt.subplots(2,2)
# f.set_size_inches(15, 6)
# f.set_facecolor('#aaa')
# # f.add_axes([0 , 0, ])

# ax[0 ,0].plot(np.random.random(10))

# ax[0 ,1].plot(np.arange(0 , 5 , 0.2))


# ax[1 ,0].plot(np.random.random(10))

# ax[1 ,1].plot(np.arange(0 , 5 , 0.2))


# ws = [1, 2, 5]
# hs = [1, 2]

# fig = plt.figure(figsize=(7, 4))
# gs = GridSpec(ncols=3, nrows=2, figure= fig , width_ratios = ws, height_ratios = hs)

# ax1 = plt.subplot(gs[0, 0])
# ax1.plot(np.arange(0, 5 ,0.2))

# ax2 = plt.subplot(gs[1, 0:2])
# ax2.plot(np.random.random(10))

# ax3 = plt.subplot(gs[:, 2])
# ax3.plot(np.random.random(10))


# fig =  plt.figure(figsize=(15, 6))
# ax = fig.add_subplot()
# ax.plot(np.arange(1, 5, 0.25) )
# ax.set(xlim=(-5, 30),ylim=(-1,6))


# ax.grid()
# ax.minorticks_on()
# ax.grid(which='major',lw=2)
# ax.grid(which='minor')   
        
# ax.xaxis.set_major_locator(MultipleLocator(base=5))


# plt.figure(figsize=(15, 6))
# plt.plot(np.arange(1, 5, 0.25))
# plt.xlim(-5, 30)
# plt.ylim(-1, 6)
# plt.minorticks_on()
# plt.grid(which='major', lw=2)
# plt.grid(which='minor')
# plt.gca().xaxis.set_major_locator(MultipleLocator(base=5))
# plt.show()



plt.figure(figsize=(15, 6))
plt.plot(np.arange(1, 5, 0.25))
plt.xlim(-5, 30)
plt.ylim(-1, 6)
plt.minorticks_on()
plt.grid(which='major', lw=2)
plt.grid(which='minor')
plt.gca().xaxis.set_major_locator(MultipleLocator(base=5))
plt.show()