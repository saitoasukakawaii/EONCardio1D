import numpy as np
from math import pi as M_PI
from math import sin
import matplotlib.pyplot as plt

# SuppMaterial_1DBenchmark_Boileau_etal 2015
def BoileauBifFlowRate(t, Period):
	time = t % Period
	inflow=(7.9853e-06+2.6617e-05*sin(2*M_PI*time/Period+0.29498)+2.3616e-05*sin(4*M_PI*time/Period-1.1403)-1.9016e-05*sin(6*M_PI*time/Period+0.40435)-8.5899e-06*sin(8*M_PI*time/Period-1.1892)-2.436e-06*sin(10*M_PI*time/Period-1.4918)+1.4905e-06*sin(12*M_PI*time/Period+1.0536)+1.3581e-06*sin(14*M_PI*time/Period-0.47666)-6.3031e-07*sin(16*M_PI*time/Period+0.93768)-4.5335e-07*sin(18*M_PI*time/Period-0.79472)-4.5184e-07*sin(20*M_PI*time/Period-1.4095)-5.6583e-07*sin(22*M_PI*time/Period-1.3629)+4.9522e-07*sin(24*M_PI*time/Period+0.52495)+1.3049e-07*sin(26*M_PI*time/Period-0.97261)-4.1072e-08*sin(28*M_PI*time/Period-0.15685)-2.4182e-07*sin(30*M_PI*time/Period-1.4052)-6.6217e-08*sin(32*M_PI*time/Period-1.3785)-1.5511e-07*sin(34*M_PI*time/Period-1.2927)+2.2149e-07*sin(36*M_PI*time/Period+0.68178)+6.7621e-08*sin(38*M_PI*time/Period-0.98825)+1.0973e-07*sin(40*M_PI*time/Period+1.4327)-2.5559e-08*sin(42*M_PI*time/Period-1.2372)-3.5079e-08*sin(44*M_PI*time/Period+0.2328));
	return inflow
	
	
if __name__ == "__main__":
	Period = 1.1
	time = np.linspace(0, Period, 10000)
	Q = np.zeros(len(time))
	for i in range(len(time)):
		Q[i] = BoileauBifFlowRate(time[i], Period)
		
	plt.plot(time, Q)
	plt.show()
	A = np.zeros((len(time),2))
	A[:,0] = time
	A[:,1] = Q
	np.savetxt("ibif_inlet.dat", A, fmt='%.12f', delimiter=' ')

