import matplotlib.pyplot as plt
import numpy as np
import matplotlib as mpl
from yaml import load, dump
from scipy.integrate import simpson
try:
    from yaml import CLoader as Loader, CDumper as Dumper
except ImportError:
    from yaml import Loader, Dumper
import pandas as pd

mpl.rcParams['font.family'] = 'Arial'
# mpl.rcParams['lines.linewidth'] = 2
# mpl.rcParams['lines.linestyle'] = '--'

if __name__ == "__main__":

    with open("./jcjWK55.yaml", 'r') as stream:
        config = load(stream, Loader=Loader)
    network = config["network"]

    for i in range(len(network)):
        if(network[i].get("outletType")):
            arteryName = network[i]["label"]
            E1 = np.loadtxt("For_TuneNO/"+arteryName+"_E.dat")
            plt.plot(E1[:,0],E1[:,1],label="Normal")
            E2 = np.loadtxt("For_TuneNO_hypertension/"+arteryName+"_E.dat")
            plt.plot(E2[:,0],E2[:,1],label="Hypertension")
            plt.legend()
            plt.savefig("powerPlot/"+arteryName+"Power.svg")
            plt.close()