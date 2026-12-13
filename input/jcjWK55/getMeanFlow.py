import matplotlib.pyplot as plt
import numpy as np
import matplotlib as mpl
from yaml import load, dump
try:
    from yaml import CLoader as Loader, CDumper as Dumper
except ImportError:
    from yaml import Loader, Dumper
from scipy.integrate import simpson
from copy import deepcopy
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


def numericalIntegration(time, data):
    sum = 0
    for i in range(len(time)-1):
        dt = time[i+1]-time[i]
        sum = sum+0.5*dt*(data[i]+data[i+1])
    # print(time[-1]-time[0])
    # sum = sum / (time[-1]-time[0])
    return sum


if __name__ == "__main__":
    Period = 1
    inletFlow = np.loadtxt("jcjWK_inlet.dat")
    # QinletMean = np.abs(numericalIntegration(inletFlow[:,0], inletFlow[:,1]))/Period
    QinletMean = np.abs(simpson(inletFlow[:,1], inletFlow[:,0]))/Period

    my_data = "/home/tfblab633/Artery_1D_FVM/Artery1DEuler/input/jcjWK55/results/"
    with open("/home/tfblab633/Artery_1D_FVM/Artery1DEuler/input/jcjWK55/jcjWK55.yaml", 'r') as stream:
        config = load(stream, Loader=Loader)

    network = config["network"]
    write_results = config["write_results"]
    numVessels = len(config["network"])

    network[0]['label']
    Pall = getSingleWave(my_data+network[0]['label']+'_P.dat', 0)
    P0_s = np.max(Pall[1,:])
    P0_d = np.min(Pall[1,:])
    P0_m = simpson(Pall[1,:], Pall[0,:])/Period
    P0_m2 = P0_d+(P0_s-P0_d)/3
    print("systole pressure: ", P0_s)
    print("diastole pressure: ", P0_d)
    print("mean pressure by Integration: ", P0_m)
    print("mean pressure by equation: ", P0_m2)

    dealArteryList = ['Brachiocephalic','LeftSubclavian','LeftCommonCarotid','ThoracicAortaB','Intercostals']
    arteryIndex = []

    
    for ii in range(len(network)):
        if(network[ii]['label'] in dealArteryList):
            arteryIndex.append(ii)
    if(len(arteryIndex) != len(dealArteryList)):
        print("some arteries are ommited, error!!!")
    flowPercent = np.zeros((len(arteryIndex),1))
    MeanFlow = np.zeros((len(arteryIndex),1))
    Qall = getSingleWave(my_data+network[0]['label']+'_Q.dat', 0)
    print()
    # QallMean = np.abs(numericalIntegration(Qall[0,:], Qall[1,:]))/Period
    QallMean = np.abs(simpson(Qall[1,:], Qall[0,:]))/Period
    print("AAo flow rate: ", QallMean)
    for i in range(len(arteryIndex)):
        Q = getSingleWave(my_data+network[arteryIndex[i]]['label']+'_Q.dat', 1)
        # QMean = np.abs(numericalIntegration(Q[0,:], Q[1,:]))/Period
        QMean = np.abs(simpson(Q[1,:], Q[0,:]))/Period
        print(network[arteryIndex[i]]['label']+" flow rate: ", QMean)
        # flowPercent[i] = QMean/QinletMean
        flowPercent[i] = QMean/QallMean
    flowPercentNew = deepcopy(flowPercent)
    flowPercentNew[2] = 1-(np.sum(flowPercent)-flowPercent[2])
    # print(QinletMean)
    # print(QallMean)
    print(np.sum(flowPercent))
    print(flowPercent)
    print(flowPercentNew)
    print(arteryIndex)
    print()
    for ii in arteryIndex:
        print(network[ii]['label'])
    
    # brachiocephalic_trunk
    # radial_R posterior_interosseous_R ulnar_R_II vertebral_R external_carotid_R internal_carotid_R
    dealArteryList = ['RightRadial', 'RightInterosseus', 'RightUlnerB', 'RightVertebral', 'RightExternalCarotid', 'RightInternalCarotid']
    arteryIndex = []

    
    for ii in range(len(network)):
        if(network[ii]['label'] in dealArteryList):
            arteryIndex.append(ii)
    print(arteryIndex)
    if(len(arteryIndex) != len(dealArteryList)):
        print("some arteries are ommited, error!!!")

    Call = 0.0
    tmpRT = 0.0
    for ii in arteryIndex:
        # R1 = network[ii]['R1']
        # R2 = network[ii]['R2']
        R_TOT = network[ii]['R_TOT']
        Cc = network[ii]['Cc']
        Call = Call+Cc
        tmpRT = tmpRT+1/(R_TOT)
    RT = 1/tmpRT
    print(RT, Cc)

    # common_carotid_L
    # LeftExternalCarotid LeftInternalCarotid
    dealArteryList = ['LeftExternalCarotid', 'LeftInternalCarotid']
    arteryIndex = []

    
    for ii in range(len(network)):
        if(network[ii]['label'] in dealArteryList):
            arteryIndex.append(ii)
    print(arteryIndex)
    if(len(arteryIndex) != len(dealArteryList)):
        print("some arteries are ommited, error!!!")

    Call = 0.0
    tmpRT = 0.0
    for ii in arteryIndex:
        # R1 = network[ii]['R1']
        # R2 = network[ii]['R2']
        R_TOT = network[ii]['R_TOT']
        Cc = network[ii]['Cc']
        Call = Call+Cc
        tmpRT = tmpRT+1/(R_TOT)
    RT = 1/tmpRT
    print(RT, Cc)

    # subclavian_L_I
    # vertebral_L radial_L posterior_interosseous_L ulnar_L_II
    dealArteryList = ['LeftVertebral', 'LeftRadial', 'LeftInterosseus', 'LeftUlnerB']
    arteryIndex = []

    
    for ii in range(len(network)):
        if(network[ii]['label'] in dealArteryList):
            arteryIndex.append(ii)
    print(arteryIndex)
    if(len(arteryIndex) != len(dealArteryList)):
        print("some arteries are ommited, error!!!")

    Call = 0.0
    tmpRT = 0.0
    for ii in arteryIndex:
        # R1 = network[ii]['R1']
        # R2 = network[ii]['R2']
        R_TOT = network[ii]['R_TOT']
        Cc = network[ii]['Cc']
        Call = Call+Cc
        tmpRT = tmpRT+1/(R_TOT)
    RT = 1/tmpRT
    print(RT, Cc)

    # thoracic_aorta_VI 
    # common_hepatic left_gastric splenic_II superior_mesenteric inferior_mesenteric renal_L renal_R internal_iliac_R profunda_femoris_R anterior_tibial_R posterior_tibial_R internal_iliac_L profunda_femoris_L anterior_tibial_L posterior_tibial_L
    dealArteryList = ['HepaticB', 'Gastric', 'Splenic', 'SuperiorMesenteric', 'InferiorMesenteric', 'LeftRenal', 'RightRenal', 'RightInternalIliac', 'RightDeepFemoral', 'RightAnteriorTibal', 'RightPosteriorTibal', 'LeftInternalIliac', 'LeftDeepFemoral', 'LeftAnteriorTibal', 'LeftPosteriorTibal']
    arteryIndex = []

    
    for ii in range(len(network)):
        if(network[ii]['label'] in dealArteryList):
            arteryIndex.append(ii)
    print(arteryIndex)
    if(len(arteryIndex) != len(dealArteryList)):
        print("some arteries are ommited, error!!!")

    Call = 0.0
    tmpRT = 0.0
    for ii in arteryIndex:
        # R1 = network[ii]['R1']
        # R2 = network[ii]['R2']
        R_TOT = network[ii]['R_TOT']
        Cc = network[ii]['Cc']
        Call = Call+Cc
        tmpRT = tmpRT+1/(R_TOT)
    RT = 1/tmpRT
    print(RT, Cc)