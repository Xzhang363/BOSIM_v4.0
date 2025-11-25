#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        Coupler_Model.py 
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
import matplotlib.pyplot as plt
from measure import  plotshow

# import Data_Model as DModel
# from Global_Var import *
import Global_Var as g

class CouplerClass:
    def __init__(self):
        # beta_cp = 2*np.pi*nref_cp/lam0
        beta_cp = 2*np.pi*g.nref_cp/g.lam

        k_cp = 1j*np.sin(g.kab_cp*g.len_cp) * np.exp(1j*g.len_cp*beta_cp)
        t_cp = np.cos(g.kab_cp*g.len_cp) * np.exp(1j*g.len_cp*beta_cp)

        self.CouplerMatrix=[np.matrix([[t_cpii,k_cpii],[k_cpii,t_cpii]])  \
                        for k_cpii, t_cpii in zip(k_cp,t_cp) ]
        self.CouplerMatrix=np.asarray(self.CouplerMatrix)

        self.k_cp = k_cp
        self.t_cp = t_cp

        if g.middlefigflag=="yes":
            fig = plt.figure()
            ax = fig.add_subplot(111)
            ax.xaxis.set_tick_params(labelsize=12)
            ax.yaxis.set_tick_params(labelsize=12)

            ax.plot(g.lam,20*np.log10(abs(k_cp)),label="Port 1")     # absoutput not power
            ax.plot(g.lam,20*np.log10(abs(t_cp)),label="Port 2")
            ax.set_xlabel('Wavelength (um)', fontsize=12, fontweight='bold')
            ax.set_ylabel('Normalized Transmission (dB)', fontsize=12, fontweight='bold')
            plotshow(title="Coupler",fig=fig)


    # def __init__(self):
        # beta_cp = 2*np.pi*nref_cp/lam0

        # self.k_cp = 1j*np.sin(kab_cp*len_cp) * np.exp(1j*len_cp*beta_cp)
        # self.t_cp = np.cos(kab_cp*len_cp) * np.exp(1j*len_cp*beta_cp)

        # self.CouplerMatrix=np.matrix([[self.t_cp,self.k_cp],[self.k_cp,self.t_cp]])


    def widtheff_func(self):
        return


    def kab_func(self):
        # k1_cp^2
        # k2_cp=
        # gamma=k1**2
        # eta=
        # kab_cp = 2./(self.beta_cp*self.weff_wg)*(eta**2 * gamma)/(gamma**2 + eta **2)*np.exp(-gamma*d)
        return
    pass

if __name__=="__main__":
    Coupler=CouplerClass()
    # print(Coupler.CouplerMatrix)

