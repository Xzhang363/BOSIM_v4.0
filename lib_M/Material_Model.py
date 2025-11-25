#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        Material_Model.py 
#*                   
#* File Developer:   Xuanqi Chen (HKUST) 
#*                   
#* Software:         BOSIM Basic Optical Switch Integration Model 
#* Software Version: 4.0 
#* Author:           Xuanqi Chen (HKUST),  Jiang Xu (HKUST(GZ)) 
#*                   
#* Past Members:     Xianqing Zhang (HKUST(GZ)), Yuxiang Fu (HKUST), Yi-Shing Chang (Intel), Jun Feng (HKUST), Jiaxu Zhang (HKUST), Shixi Chen (HKUST)
#*                   
#* Website:          https://personal.hkust-gz.edu.cn/jiangxu/BOSIM.html
#*                   
#* The copyright information of this software can be found in the file COPYRIGHT. 
#*
#**************************************************************************************************/
# encoding: utf-8

# encoding: utf-8

# encoding: utf-8

import numpy as np
from Global_Var import *

# from scipy.interpolate import splev,splrep
from scipy.interpolate import UnivariateSpline
from scipy.optimize import curve_fit

labelftsize=24
tickftsize=22

k = 8.671e-5    #unit: ev/K
T = 300         #unit: K
q = 1           #unit: e

mu_n = 1450     # 300K
mu_p = 500      # 300K, Drift Mobility

tau_p=10        #ns
tau_n=4         #ns


# def func(x, a, b, c):
    # return a * np.exp(-b * x) + c

def func(x, a0,a1,a2,a3,a4,a5,a6,a7,a8,a9,a10):
    alist=[a0,a1,a2,a3,a4,a5,a6,a7,a8,a9,a10]
    y=0
    for ii in range(0,len(alist)):
        y=y+alist[ii]* x**ii
    return y
    # return a10*x**10 +a9*x**9 +a8*x**8 +a7*x**7 +a6*x**6 +a5*x**5 +a4*x**4 + a3*x**3+ a2 * x**2+ a1*x+a0

# def func(x, a, b, c ,a1,a2,a3):
    # return a * np.exp(-b * x) + c+a1*x+a2*x**2+a3*x**3


class MaterialClass:
    def __init__(self):
        self.CalDpDn()
        self.CalLpLn()
        self.Calni()
        self.PlotMob()
        pass

    def CalDpDn(self):
        self.Dp=k*T / q * mu_p
        self.Dn=k*T / q * mu_n
        print(self.Dp)
        print(self.Dn)
        pass

    def CalLpLn(self):
        self.Lp=np.sqrt(self.Dp * tau_p)
        self.Ln=np.sqrt(self.Dn * tau_n)
        print(self.Lp)
        print(self.Ln)
        pass

    def Calni(self):
        self.ni=5.29e19 * ((T/300.0) ** 2.54) * np.exp(-6726.0/T)
        print(self.ni)
        pass

    def Mobility(self):
        pass

    def PlotMob(self):
        # con_dop=[1.E14,1.E15,1.E16,1.E17,1.E18,1.E19]
        # mu_e=[1450,1400,1200,700,280,110]
        # mu_h=[500,470,450,300,150,80]

        con_dop_e=[101167892794590, 201847120316238, 305507206393896, 406747347425821, 505391790434953, 603629657229342, 706932924630072, 787990130924742, 887051910751028, 998567192007384, 1972996902255476, 2986621926691790, 3937459923178885, 4990310931370534, 5960828434257102, 6980651338526124, 8015191361307090, 8847231809945330, 9959877087103182, 13660007680190694, 16316610991189134, 19880027534833120, 23981794970131308, 29511482432167144, 39685780771959896, 50305983986493104, 63139387482006480, 76928521636791088, 89212899192738592, 108705446681551920, 128604013472208784, 161432206628767456, 200650458305703200, 239703357262518848, 295036013515384128, 396935917396260800, 503286182542742784, 607280870280959744, 785369263661180160, 893208156760117760, 1177972350754211328, 1421558168249601024, 1648908194149378304, 1989792087709409792, 2330711929002603008, 2676690281597775872, 3104773787738287616, 3974998786269988864, 5088921160563041280, 6079385501192013824, 7263237977930834944, 9026242292033972224, 9963237848052361216]
        mu_e=[1470, 1469, 1456, 1453, 1443, 1442, 1416, 1416, 1415, 1415, 1390, 1350, 1324, 1286, 1261, 1249, 1237, 1213, 1202, 1167, 1145, 1101, 1080, 1018, 979, 914, 862, 829, 805, 759, 702, 643, 588, 560, 503, 434, 382, 353, 308, 290, 256, 229, 212, 192, 181, 171, 158, 145, 134, 127, 119, 113, 111]

        con_dop_h= [2790807487917677056, 1994160339991233792, 1383353602912547328, 1102086949041821824, 895508865458392320, 795368473499459328, 706396502995814784, 591309123453067264, 499838468828191808, 418403893022489280, 304915128957840192, 240543847927189504, 201345523482485824, 142481915496376864, 112402255442937648, 95968952878325984, 80333519722319280, 60926461185202976, 49516684552785800, 39068054397548904, 29925054142948384, 22923701028690448, 18630750096736552, 14993059244013722, 11714661368892102, 9427748112030580, 7439004576996033, 5265978866406275, 3994491759297822, 3152136490744651, 2275930478049051, 1676110550972055, 1403272320467691, 1198314870950208, 882425373256475, 703245821719526, 528251233583392, 404660031318810, 313085114416338, 259557955922842, 202802744239935, 147881379292017, 100648726846787]
        mu_h= [100, 115, 132, 143, 155, 161, 169, 177, 190, 200, 231, 248, 263, 290, 310, 322, 339, 356, 366, 381, 396, 404, 416, 428, 432, 440, 449, 458, 462, 462, 466, 466, 470, 471, 474, 479, 480, 483, 483, 484, 484, 488, 493]

        # spl=splrep(con_dop_e,mu_e)
        # con_dop_e_2=np.linspace(1E14,1E19,1E3)
        # mu_e_2=splev(con_dop_e_2,spl)

        # spl=UnivariateSpline(con_dop_e,mu_e)
        # con_dop_e_2=np.linspace(1E14,1E19,1E5)
        # spl.set_smoothing_factor(0.5)
        # mu_e_2=spl(con_dop_e_2)

        # popt, pcov = curve_fit(func, np.asarray(con_dop_e), np.asarray(mu_e))

        # con_dop_e=np.asarray(con_dop_e)
        # popt, pcov = curve_fit(func, con_dop_e, np.asarray(mu_e))
        # mu_e_2 = func(np.asarray(con_dop_e), *popt)

        # con_2=sorted(con_dop_h)[::-1]
        # mu_2=sorted(mu_h_new)

        # print(con_2)
        # print(mu_2)

        ## init =======================
        import matplotlib.pyplot as plt

        # fig, (ax1, ax2) = plt.subplots(2,1,sharex=True)
        # fig = plt.figure(figsize=(8, 3), dpi=80)
        # fig = plt.figure(figsize=(8, 4))
        fig, ax = plt.subplots(figsize=(8, 4))

        fig.text(0.03, 0.5, 'Mobility ($cm^2/V \cdot s$)', ha='center', va='center', rotation='vertical',fontsize=labelftsize, fontweight='bold')
        ax.set_xlabel("Impurity concentration($cm^{-3}$)",fontsize=labelftsize,fontweight='bold')

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        ax.tick_params(labeltop='off',labelsize=tickftsize)  # don't put tick labels at the top
        # ax.tick_params(labelbottom='off',labelsize=tickftsize)  # don't put tick labels at the top

        # kwargs={'color':"C9",'linewidth':8.0}
        kwargs={'color':"C9",'linewidth':8.0}
        ax.loglog(con_dop_e,mu_e,label="$\mu_e$",**kwargs)
        # ax.loglog(con_dop_e,mu_e,label="$\mu_e$",linestyle="None",marker=".",markersize=18)

        kwargs.update(color="C8")  # switch to the bottom axes
        ax.loglog(con_dop_h,mu_h,label="$\mu_h$",**kwargs)

        ax.legend(ncol=1, fontsize=labelftsize-4, loc="upper right") #mode="expand"

        # ax.set_yticks([-1E-17,-0.5E-17,0,0.5E-17,1E-17])
        # ax2.set_yticks([1.43,1.45])
        ax.set_ylim(1E2,1E4)
        ax.set_xlim(1E14,1E19)

        plt.show()
        pass

if __name__ == '__main__':
    Mat=MaterialClass()

# def CalLp():
#     pass
