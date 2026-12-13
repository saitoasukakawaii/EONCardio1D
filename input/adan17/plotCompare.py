import matplotlib.pyplot as plt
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


if __name__ == "__main__":
    my_data1 = "/home/tfblab633/Artery_1D_FVM/Artery1DEuler/input/adan56/results/"
    my_data2 = "/home/tfblab633/Artery_1D_FVM/Artery1DEuler/input/adan17/results/"
    with open("/home/tfblab633/Artery_1D_FVM/Artery1DEuler/input/adan56/adan56.yaml", 'r') as stream:
        config1 = load(stream, Loader=Loader)

    network1 = config1["network"]
    with open("/home/tfblab633/Artery_1D_FVM/Artery1DEuler/input/adan17/adan17.yaml", 'r') as stream:
        config2 = load(stream, Loader=Loader)
    network2 = config2["network"]


    arteryName = ['brachiocephalic_trunk', 'common_carotid_L', 'subclavian_L_I', 'thoracic_aorta_VI']
    arteryIndex1 = []
    arteryIndex2 = []
    for arteryname in arteryName:
        for i in range(len(network1)):
            if(network1[i]['label']==arteryname):
                arteryIndex1.append(i)
        for i in range(len(network2)):
            if(network2[i]['label']==arteryname):
                arteryIndex2.append(i)            
    print(arteryIndex1)
    print(arteryIndex2)
    P56 = getSingleWave(my_data1+network1[0]['label']+'_P.dat', 0.0)
    P17 = getSingleWave(my_data2+network2[0]['label']+'_P.dat', 0.0)
    plt.figure()
    plt.plot(P56[0,:],P56[1,:]/133.322,label="56")
    plt.plot(P17[0,:],P17[1,:]/133.322,label="17")
    plt.xlabel("Time [s]")
    plt.ylabel("Pressure [mmHg]")
    plt.title("aortic_arch_I")
    plt.legend()
    plt.show()
    for ii,jj,name in zip(arteryIndex1, arteryIndex2, arteryName):
        P56 = getSingleWave(my_data1+network1[ii]['label']+'_P.dat', 1)
        P17 = getSingleWave(my_data2+network2[jj]['label']+'_P.dat', 1)
        plt.figure()
        plt.plot(P56[0,:],P56[1,:]/133.322,label="56")
        plt.plot(P17[0,:],P17[1,:]/133.322,label="17")
        plt.xlabel("Time [s]")
        plt.ylabel("Pressure [mmHg]")
        plt.title(name)
        plt.legend()
        plt.show()

