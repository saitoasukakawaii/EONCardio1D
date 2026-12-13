import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from matplotlib.animation import FuncAnimation
import numpy as np
import matplotlib as mpl
from yaml import load, dump
try:
	from yaml import CLoader as Loader, CDumper as Dumper
except ImportError:
	from yaml import Loader, Dumper

mpl.rcParams['font.family'] = 'Arial'
# mpl.rcParams['lines.linewidth'] = 2
# mpl.rcParams['lines.linestyle'] = '--'




def gnuplot(A: np.array):
	"""

	@rtype: object
	"""
	[height, width] = np.shape(A)
	if width != 3:
		raise "Input matrix must have three columns\n"

	# three data refer to time, x-coordinate and result respectively.
	x = A[:,0]
	y = A[:,1]
	z = A[:,2]

	# Determine length of y-axis
	xx = x[0]
	ylength: int = 2
	while xx == x[ylength-1]:
		ylength += 1
	ylength -= 1

	xlength: int = int(height/ylength);

	X = np.zeros((xlength, ylength))
	Y = np.zeros((xlength, ylength))
	Z = np.zeros((xlength, ylength))

	for i in range(xlength):
		a = i*ylength
		b = (i+1)*ylength
		X[i, :] = x[a:b]
		Y[i, :] = y[a:b]
		Z[i, :] = z[a:b]
	return [X, Y, Z]

def getSingleWave(fileName, position):
	A = np.loadtxt(fileName)
	[X, Y, Z] = gnuplot(A)
	[M, N] = np.shape(X)
	Position = int(position*N)
	time = X[:,0]

	Data = Z[:,Position]
	tmp = np.zeros((2,M))
	tmp[0,:] = time-time[0]
	tmp[1,:] = Data
	return tmp

def getOpenBFWave(fileName, period, index):
	All = np.loadtxt(fileName)
	[M, N] = np.shape(All)
	# 0: time 1: 0% 2: 25% 3: 50% 4: 75% 5: 100%

	indexTime = All[:,0]>period
	time = All[indexTime,0]
	tmp = np.zeros((2,len(time)))
	tmp[0,:] = time-time[0]
	tmp[1,:] = All[indexTime,index]
	return tmp


def computeThickness(R0i):
	ah = 0.2802
	bh = -5.053e2
	ch = 0.1324
	dh = -0.1114e2
	return R0i*(ah*np.exp(bh*R0i) + ch*np.exp(dh*R0i))



if __name__ == "__main__":
	


	my_data = "./results/"
	with open("adan56.yaml", 'r') as stream:
		config = load(stream, Loader=Loader)

	network = config["network"]
	write_results = config["write_results"]
	numVessels = len(config["network"])
	network[0]['label']
	for i in range(len(network)):
		if(network[i]['label']=='thoracic_aorta_III'):
			ThoAortaIII = i
		if(network[i]['label']=='femoral_R_II'):
			femoral_R_II = i
		if(network[i]['label']=='common_iliac_R'):
			common_iliac_R = i
	# aortic_arch_I_Psi.dat brachiocephalic_trunk_Psi.dat
	# A = np.loadtxt(my_data+"/aortic_arch_I_Psi.dat")
	A = np.loadtxt(my_data+"/brachiocephalic_trunk_Psi.dat")
	[X, Y, Z] = gnuplot(A)
	# Create the figure and 3D axes
	fig = plt.figure()
	ax = fig.add_subplot(111, projection='3d')

	# Plot the surface
	surf = ax.plot_surface(X,Y,Z, cmap='viridis')

	# Add color bar
	fig.colorbar(surf)

	# Set labels
	ax.set_xlabel('time [s]')
	ax.set_ylabel('X Axis')
	ax.set_zlabel('Psi')

	# Show the plot
	plt.show()



	fig = plt.figure()
	time = X[:,0]
	[M, N] = np.shape(X)
	# Position = int(position*N)
	# N = 0, 1, 2, 3, 4
	Data = Z[:,N-1]
	ax = fig.add_subplot()

	# Plot the surface
	ax.plot(time, Data)
	f = lambda t: (0.45 * t + 0.01) * 0.5 * (1 + np.sign(0.2 - t)) + 0.1 * 0.5 * (1 - np.sign(0.2 - t))
	timeExact = np.linspace(0,4,10000)
	DataExec = f(timeExact)
	ax.plot(timeExact, DataExec)
	# Set labels
	ax.set_xlabel('time [s]')
	ax.set_ylabel('Psi')

	# Show the plot
	plt.show()

	# [M, N] = np.shape(X) # M time, N x axis
	# fig, ax = plt.subplots()
	# line, = ax.plot([], [], lw=2)
	# time_text = ax.text(0.02, 0.95, '', transform=ax.transAxes)
	# ax.set_ylim(np.min(Z), np.max(Z))
	# ax.set_xlim(np.min(Y[0,:]), np.max(Y[0,:]))

	# def init():
	# 	line.set_data([], [])
	# 	time_text.set_text('')
	# 	return line, time_text
	# def update(frame):
	# 	t = X[frame,0]
	# 	line.set_data(Y[0,:], Z[frame,:])
	# 	time_text.set_text(f'Time = {t:.2f} s')
	# 	return line, time_text
	# ani = FuncAnimation(fig, update, frames=M, init_func=init, blit=True, interval=0.1)
	# plt.show()
	
