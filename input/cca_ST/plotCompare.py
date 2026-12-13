import matplotlib.pyplot as plt
import numpy as np
import matplotlib as mpl
from yaml import load, dump
try:
    from yaml import CLoader as Loader, CDumper as Dumper
except ImportError:
    from yaml import Loader, Dumper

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

def getSingleWave(fileName, position):
    A = np.loadtxt(fileName)
    [X, Y, Z] = gnuplot(A)
    [M, N] = np.shape(X)
    Position = int(position*N)
    if Position == N:
        Position = Position-1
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



    boileau2015DataDir = "/home/tfblab633/Documents/SuppMaterial_1DBenchmark_Boileau_etal/Benchmark2_CommonCarotidArtery/NumData/"
    openbfDataDir = "/home/tfblab633/openBF/models/boileau2015/cca/cca_results/"
    my_data = "/home/tfblab633/Artery_1D_FVM/Artery1DEuler/input/cca_ST/results/"
    my_data1 = "/home/tfblab633/Artery_1D_FVM/Artery1DEulerCopy/input/cca_ST/results/"
    with open("/home/tfblab633/Artery_1D_FVM/Artery1DEuler/input/cca_ST/cca.yaml", 'r') as stream:
        config = load(stream, Loader=Loader)
    network = config["network"]
    write_results = config["write_results"]
    numVessels = len(config["network"])
    network[0]['label']

    Pboileau_FVM = getOpenBFWave(boileau2015DataDir+'FVM.txt',8.8, 1)
    Pboileau_DCG = getOpenBFWave(boileau2015DataDir+'DCG.txt',8.8, 1)
    Pfftw = getSingleWave(my_data+network[0]['label']+'_P.dat', 0.5)
    P = getSingleWave(my_data1+network[0]['label']+'_P.dat', 0.5)
    Popenbf = getOpenBFWave(openbfDataDir+network[0]['label']+'_P.last',0, 3)
    plt.plot(P[0,:],P[1,:],label='my')
    plt.plot(Pboileau_FVM[0,:],Pboileau_FVM[1,:]*1e3,label='boileau2015-FVM')
    plt.plot(Pboileau_DCG[0,:],Pboileau_DCG[1,:]*1e3,label='boileau2015-DCG')
    plt.plot(Popenbf[0,:],Popenbf[1,:],label='openBF')
    plt.legend()
    plt.show()


    Qfftw = getSingleWave(my_data+network[0]['label']+'_Q.dat', 1.)
    Q = getSingleWave(my_data1+network[0]['label']+'_Q.dat', 1.)
    Qopenbf = getOpenBFWave(openbfDataDir+network[0]['label']+'_Q.last',0, 5)
    plt.plot(Q[0,:],Q[1,:],label='my')
    plt.plot(Qopenbf[0,:],Qopenbf[1,:],label='openBF')
    plt.legend()
    plt.show()