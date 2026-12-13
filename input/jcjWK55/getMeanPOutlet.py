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
    aveE_list = []
    outputData = "_hypertension"
    # outputData = ""
    my_data = "./adan56_inlet"+outputData+"/"
    # my_data = "./adan56_inlet/"
    # my_data = "./adan56_inlet_hypertension/"
    with open("./jcjWK55.yaml", 'r') as stream:
        config = load(stream, Loader=Loader)
    network = config["network"]
    print(len(network))
    for i in range(len(network)):
        if(network[i].get("outletType")):
            arteryName = network[i]["label"]
            Rd = network[i]["Rd"]
            P = getSingleWave(my_data+network[i]["label"]+'_P.dat', 1)
            meanP = P[1,:].mean()/133.322
            maxP = P[1,:].max()/133.322
            minP = P[1,:].min()/133.322
            WSS = getSingleWave(my_data+network[i]["label"]+'_WSS.dat', 1)
            meanWSS = WSS[1,:].mean()
            maxWSS = WSS[1,:].max()
            minWSS = WSS[1,:].min()
            No_list.append(i+1)
            arteryName_list.append(arteryName)
            Rd_list.append(Rd)
            meanP_list.append(meanP)
            maxP_list.append(maxP)
            minP_list.append(minP)
            meanWSS_list.append(meanWSS)
            maxWSS_list.append(maxWSS)
            minWSS_list.append(minWSS)
            flow = getSingleWave(my_data+network[i]["label"]+'_Q.dat', 1)
            meanQ = flow[1,:].mean()
            maxQ = flow[1,:].max()
            minQ = flow[1,:].min()
            meanQ_list.append(meanQ)
            maxQ_list.append(maxQ)
            minQ_list.append(minQ)
            # print(np.shape(flow))
            E = np.zeros(np.shape(flow))
            E[0,:] = flow[0,:]
            E[1,:] = flow[1,:]*P[1,:]
            aveE_list.append(simpson(E[1,:], x=E[0,:]))
            np.savetxt("For_TuneNO"+outputData+"/"+network[i]["label"]+'_P.dat', P.transpose(), fmt='%.18e', delimiter=' ')
            np.savetxt("For_TuneNO"+outputData+"/"+network[i]["label"]+'_WSS.dat', WSS.transpose(), fmt='%.18e', delimiter=' ')
            np.savetxt("For_TuneNO"+outputData+"/"+network[i]["label"]+'_Q.dat', flow.transpose(), fmt='%.18e', delimiter=' ')
            np.savetxt("For_TuneNO"+outputData+"/"+network[i]["label"]+'_E.dat', flow.transpose(), fmt='%.18e', delimiter=' ')
            # np.savetxt("For_TuneNO/"+network[i]["label"]+'_P.dat', P.transpose(), fmt='%.18e', delimiter=' ')
            # np.savetxt("For_TuneNO/"+network[i]["label"]+'_WSS.dat', WSS.transpose(), fmt='%.18e', delimiter=' ')
            # np.savetxt("For_TuneNO/"+network[i]["label"]+'_Q.dat', flow.transpose(), fmt='%.18e', delimiter=' ')
    data["No."] = No_list
    data["arteryName"] = arteryName_list
    data["Rd"] = Rd_list
    data["meanP"] = meanP_list
    data["maxP"] = maxP_list
    data["minP"] = minP_list
    data["meanWSS"] = meanWSS_list
    data["maxWSS"] = maxWSS_list
    data["minWSS"] = minWSS_list
    data["meanQ"] = meanQ_list
    data["maxQ"]  = maxQ_list
    data["minQ"]  = minQ_list
    data["aveE"]  = aveE_list
    # 创建 DataFrame
    df = pd.DataFrame(data)

    # 输出为 CSV
    # index=False 表示不保存行索引，encoding='utf_8_sig' 确保中文在 Excel 中不乱码
    df.to_csv('output'+outputData+'.csv', index=False, encoding='utf_8_sig')
            
