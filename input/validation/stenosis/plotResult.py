import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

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

if __name__ == "__main__":
    P1 = np.loadtxt("results/common_carotid_artery1_P.dat");
    P2 = np.loadtxt("results/common_carotid_artery2_P.dat");
    
    [X1,Y1,Z1] = gnuplot(P1)
    [X2,Y2,Z2] = gnuplot(P2)
    print(np.shape(X1))
    plt.plot(X1[:,0],Z1[:,4])
    plt.plot(X2[:,0],Z2[:,0],"")
    plt.show()    