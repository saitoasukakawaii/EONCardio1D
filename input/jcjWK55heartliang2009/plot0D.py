import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import pandas as pd
mpl.rcParams["font.family"] = "Arial"
mpl.rcParams["font.size"] = 12


if __name__ == "__main__":
	A=np.loadtxt("./results/heart0D.dat")

	time = A[:,0]
	# index1 = time >= 8
	# index2 = time <= 9
	# timeIndex = index1 & index2
	timeIndex = time >=9
	fig, axs = plt.subplots(2, 3)  #

	axs[0,0].plot(A[timeIndex,0], A[timeIndex,1])
	axs[0,0].set_xlabel("Time [s]")
	axs[0,0].set_ylabel(r"$eta_{la-lv}$")
    	
	axs[0,1].plot(A[timeIndex,0], A[timeIndex,2])
	axs[0,1].set_xlabel("Time [s]")
	axs[0,1].set_ylabel(r"$Q_{la-lv}$ [mL/s]")
    	
	axs[0,2].plot(A[timeIndex,0], A[timeIndex,3])
	axs[0,2].set_xlabel("Time [s]")
	axs[0,2].set_ylabel("Volume of LV [mL]")
    	
	axs[1,0].plot(A[timeIndex,0], A[timeIndex,4])
	axs[1,0].set_xlabel("Time [s]")
	axs[1,0].set_ylabel(r"$eta_{lv-aorta}$")
    	
	axs[1,1].plot(A[timeIndex,0], A[timeIndex,5])	
	axs[1,1].set_xlabel("Time [s]")
	axs[1,1].set_ylabel(r"$Q_{lv-aorta}$ [mL/s]")
    	
	axs[1,2].plot(A[timeIndex,0], A[timeIndex,6]/1333.22)
	axs[1,2].set_xlabel("Time [s]")
	axs[1,2].set_ylabel("Pressure of LV [mmHg]")
	plt.tight_layout()


	fig.savefig("0DAll.svg")
