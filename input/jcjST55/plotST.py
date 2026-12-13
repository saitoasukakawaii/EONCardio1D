import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import math 

mpl.rcParams['font.family'] = 'Arial'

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
    

if __name__ == "__main__":
	A = np.loadtxt("results/RightRenal_pL.dat")
	B = np.loadtxt("results/RightRenal_A.dat")
	A0 = 0.0027500000000000003*0.0027500000000000003*math.pi
	
	[X,Y,Z] = gnuplot(B)
	plt.figure()
	plt.subplot(211)
	plt.plot(A[:,0],A[:,1]*1.055*981*1/1333.22)
	plt.subplot(212)
	plt.plot(X[:,0],Z[:,-1])
	plt.plot([X[0,0],X[-1,0]],[A0,A0])
	plt.show()
