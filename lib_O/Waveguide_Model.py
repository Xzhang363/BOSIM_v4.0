#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        Waveguide_Model.py 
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
import Global_Var as g
## g.init()

from lib_O.plot3Do import *

from subprocess import call
from bisect import bisect
from measure import mshow, find_nearest
import os

class WaveguideClass():
    def __init__(self):
        self.EIMdata_exec()
        self.EIMdata_load()
        eimlam=np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)
        beta_wg = np.multiply(2.0*np.pi,self.neff/eimlam) # wavenumber, alpha, attenuation/absourption coefficient
        self.k_wg=np.subtract(1.0j*beta_wg,g.alpha_ps0)
        return

    def EIMdata_exec(self):        # Effective Index method
        namestr="output-wg"+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        if os.path.isfile("./data/temp/EIM/"+namestr):
            return

        f_psprofile=open("EIM/wgprofile_temp.txt",'w')

        f_psprofile.write("ns\t"+str(g.n_sub)+"\n")
        f_psprofile.write("nf\t"+str(g.n_ps)+"\n")
        f_psprofile.write("nc\t"+str(g.n_clad)+"\n")
        f_psprofile.write("na\t"+str(g.n_ps)+" // min wavelength\n")
        f_psprofile.write("nab\t"+str(g.n_ps)+" // min wavelength\n")

        f_psprofile.write("w\t"+str(g.rib_width_ps)+"\n")
        f_psprofile.write("h\t"+str(g.h_film_ps)+"\n")
        f_psprofile.write("d\t"+str(g.d_etch_ps)+"\n")
        f_psprofile.write("hc\t"+str(g.h_clad_ps)+"\n")

        f_psprofile.write("lambda_min\t"+str(g.lam_min)+" // min wavelength\n")
        f_psprofile.write("lambda_max\t"+str(g.lam_max)+" // max wavelength\n")
        f_psprofile.write("lambda_SweepNum\t"+str(g.lam_num)+" // number\n")
        f_psprofile.close()

        call(["./EIM/wgeim.exe",'-i','./EIM/wgprofile_temp.txt'])
        call(["mv",'output.txt','./data/temp/EIM/'+namestr])

    def EIMdata_load(self):        # Effective Index method
        namestr="output-wg"+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        eimfile=open("./data/temp/EIM/"+namestr,"r")
        lines=eimfile.readlines()

        self.neff=[]

        readdata=lines[0][:-1].split(" ")
        self.eimlam_min=float(readdata[0])
        self.eimlam_max=float(readdata[1])
        self.eimlam_num=int(readdata[2])
        eimlam=np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)

        readdata=lines[1][:-1].split(" ")
        self.neff=[float(x) for x in readdata]

if __name__=="__main__":
    WG=WaveguideClass()
