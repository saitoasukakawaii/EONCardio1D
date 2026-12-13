import matplotlib.pyplot as plt
import numpy as np
from numpy import genfromtxt
import matplotlib as mpl
from yaml import load, dump
try:
    from yaml import CLoader as Loader, CDumper as Dumper
except ImportError:
    from yaml import Loader, Dumper

mpl.rcParams['font.family'] = 'Arial'
# mpl.rcParams['lines.linewidth'] = 2
# mpl.rcParams['lines.linestyle'] = '--'

def getMyWave(fileName, position):
    A = genfromtxt(fileName, delimiter=',', skip_header=1)
    [M, N] = np.shape(A)
    print(M,N)
    tmp = np.zeros((2,M))
    tmp[0,:] = A[:,0]
    tmp[1,:] = A[:,position]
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
    # plot ibif
    boileau2015DataDir = "/home/tfblab633/Documents/SuppMaterial_1DBenchmark_Boileau_etal/Benchmark4_AorticBifurcation/NumData/"
    openbfDataDir = "/home/tfblab633/openBF/models/boileau2015/ibif/ibif_results/"
    my_data = "/home/tfblab633/Artery_1D_FVM/Artery1DEuler/input/ibif/results/"
    with open("/home/tfblab633/Artery_1D_FVM/Artery1DEuler/input/ibif/ibif.yaml", 'r') as stream:
        config = load(stream, Loader=Loader)
    network = config["network"]
    write_results = config["write_results"]
    numVessels = len(config["network"])
    network[0]['label']

    Pboileau_FVM = getOpenBFWave(boileau2015DataDir+"FVM_AortaMid.txt",26*1.1, 1)
    P1boileau_FVM = getOpenBFWave(boileau2015DataDir+"FVM_Junction.txt",26*1.1, 1)
    P2boileau_FVM = getOpenBFWave(boileau2015DataDir+"FVM_IliacMid.txt",26*1.1, 1)
    Pboileau_FEM = getOpenBFWave(boileau2015DataDir+"FEM_AortaMid.txt",26*1.1, 1)
    P1boileau_FEM = getOpenBFWave(boileau2015DataDir+"FEM_Junction.txt",26*1.1, 1)
    P2boileau_FEM = getOpenBFWave(boileau2015DataDir+"FEM_IliacMid.txt",26*1.1, 1)

    P = getMyWave(my_data+network[0]['label']+'_P.csv', 3)
    Popenbf = getOpenBFWave(openbfDataDir+network[0]['label']+'_P.last',0, 3)
    P1 = getMyWave(my_data+network[0]['label']+'_P.csv', 5)
    P1openbf = getOpenBFWave(openbfDataDir+network[0]['label']+'_P.last',0, 5)
    P2 = getMyWave(my_data+network[2]['label']+'_P.csv', 3)
    P2openbf = getOpenBFWave(openbfDataDir+network[2]['label']+'_P.last',0, 3)

    plt.figure()
    plt.subplot(311)
    plt.plot(P[0,:],P[1,:]/133.322,label="my")
    plt.plot(Popenbf[0,:],Popenbf[1,:]/133.322,label="openbf")
    plt.plot(Pboileau_FVM[0,:],Pboileau_FVM[1,:]*1000/133.322,label="boileau2015-FVM")
    plt.plot(Pboileau_FVM[0,:],Pboileau_FEM[1,:]*1000/133.322,label="boileau2015-FEM")
    # plt.plot(Pboileau_DCG[0,:],Pboileau_DCG[1,:]*1000/133.322,label="boileau2015-DCG")
    plt.legend()
    plt.subplot(312)
    plt.plot(P1[0,:],P1[1,:]/133.322,label="my")
    plt.plot(P1openbf[0,:],P1openbf[1,:]/133.322,label="openbf")
    plt.plot(P1boileau_FVM[0,:],P1boileau_FVM[1,:]*1000/133.322,label="boileau2015-FVM")
    plt.plot(P1boileau_FEM[0,:],P1boileau_FEM[1,:]*1000/133.322,label="boileau2015-FEM")
    plt.legend()

    plt.subplot(313)
    plt.plot(P2[0,:],P2[1,:]/133.322,label="my")
    plt.plot(P2openbf[0,:],P2openbf[1,:]/133.322,label="openbf")
    plt.plot(P2boileau_FVM[0,:],P2boileau_FVM[1,:]*1000/133.322,label="boileau2015-FVM")
    plt.plot(P2boileau_FEM[0,:],P2boileau_FEM[1,:]*1000/133.322,label="boileau2015-FEM")
    plt.legend()

    plt.show()
