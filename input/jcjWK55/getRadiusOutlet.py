import matplotlib.pyplot as plt
import numpy as np
import matplotlib as mpl
from yaml import load, dump
try:
    from yaml import CLoader as Loader, CDumper as Dumper
except ImportError:
    from yaml import Loader, Dumper
import pandas as pd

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
    if(Position==N):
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

    # 准备数据（字典格式）
    data = {
    }
    No_list = []
    arteryName_list = []
    Rd_list = []
    meanP_list = []
    maxP_list = []
    minP_list = []
    meanWSS_list = []
    maxWSS_list = []
    minWSS_list = []
    meanQ_list = []
    maxQ_list = []
    minQ_list = []
    
    my_data = "./adan56_inlet/"
    # my_data = "./adan56_inlet_hypertension/"
    with open("./jcjWK55.yaml", 'r') as stream:
        config = load(stream, Loader=Loader)
    network = config["network"]
    print(len(network))
    Area = getSingleWave(my_data+'RightVertebral_A.dat', 1)
    plt.plot(Area[0,:],np.sqrt(Area[1,:]/np.pi)/0.002-1)
    plt.show()
            
