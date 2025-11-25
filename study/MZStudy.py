#!/usr/bin/env python
# encoding: utf-8

import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1 import host_subplot
# import mpl_toolkits.axisartist as AA

from study.plot3D import *
from study.utils import *

import numpy as np

import os
from subprocess import call
from measure import find_nearest,plotshow

# from Global_Var import *
import Global_Var as g
g.init()

from lib_O.MZI_Model import MZIClass

from random import random
import h5py

kwds_loss={"labely1":"Crosstalk Coefficient (dB)","labely2":r"Passing Loss (dB)","axislog":"no","sci":"yes"}
kwds_latency={"labely":"Time (ps)",'label1':"rise time",'label2':"fall time","axislog":"no","sci":"yes"}
kwds_s={"labely1":"Crosstalk Coefficient (dB)","labely2":"Passing Loss (dB)","axislog":"no","sci":"yes"}

class MZI_Study:
    def __init__(self):
        # time.sleep(30)
        # ========= steady state =================
        # self.s_doping()
        # self.s_pslen()
        # self.s_volt()          # volt and pslen 2D
        # self.s_armdiff()

        # self.s_cpkab()
        # self.s_cplen()       # very radicus
        # self.s_Rs()

        # self.s_pslen_volt()
        # ========= Transient State =================
        # self.t_doping()
        # self.t_Rs()
        # self.t_pslen()

        self.t_armdiff()
        # self.t_cpkab()

    def t_doping(self):
        filename="t_doping_MZ"
        h5data={"N_A":[],"PLmin":[],"PLmax":[],"rstime":[],"fltime":[]}
        kwds_loss['labelx']="Doping Concentration ($cm^{-3}$)"
        kwds_loss['axislog']="logx"
        kwds_loss["title"]=filename+"_loss"
        kwds_latency['labelx']="Doping Concentration ($cm^{-3}$)"
        kwds_latency['axislog']="logx"
        kwds_latency["title"]=filename+"_latency"
        if h5read(h5data,filename):
            fig_2axes(h5data["N_A"],[h5data["PLmax"],h5data["PLmin"]],kwds_loss)
            fig_draw(h5data["N_A"],[h5data["rstime"],h5data["fltime"]],kwds_latency)
            return

        # N_A_list=np.linspace(1E17,1E19,20)
        # N_A_list=b_linspace([[1E17,1E18,40]])
        N_A_list=b_linspace([[1E17,2E17,10],[2E17,4E17,30],[4E17,1E18,10]])

        # N_A_list=[5E17]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        rstime=[]
        fltime=[]
        PLmin=[]        # @ specific wavelength
        PLmax=[]
        for N_A_temp in N_A_list:
            g.N_A=N_A_temp
            g.N_D=N_A_temp
            try:
                call(["rm","./data/temp/EIM/"+namestr])
                MZI=MZIClass()
                # MZI.switch()
                MZI.modulator()
                rstime.append( MZI.rstime )
                fltime.append( MZI.fltime )
                PLmin.append( MZI.PLmin_t )
                PLmax.append( MZI.PLmax_t )
            except:
                rstime.append( 0 )
                fltime.append( 0 )
                PLmin.append( 0 )
                PLmax.append( 0 )

        h5data={"N_A":N_A_list,"PLmin":PLmin,"PLmax":PLmax,"rstime":rstime,"fltime":fltime}
        h5save(h5data,filename)
        fig_2axes(N_A_list,[PLmax,PLmin],kwds_loss)
        fig_draw(N_A_list,[rstime,fltime],kwds_latency)
        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]

    def t_armdiff(self):
        filename="t_armdiff_MZ"
        h5data={"psdiff":[],"PLmin":[],"PLmax":[],"rstime":[],"fltime":[]}
        kwds_loss['labelx']="Arm Difference Length ($\mu m$)"
        kwds_loss["title"]=filename+"_loss"
        kwds_loss["sci"]="no"
        kwds_latency['labelx']="Arm Difference Length ($\mu m$)"
        kwds_latency["title"]=filename+"_latency"
        if h5read(h5data,filename):
            fig_2axes(h5data["psdiff"],[h5data["PLmax"],h5data["PLmin"]],kwds_loss)
            fig_draw(h5data["psdiff"],[h5data["rstime"],h5data["fltime"]],kwds_latency)
            return

        psdiff_list = b_linspace([[-80,-10,10], [-10,10,20], [10,80,10]])
        # N_A_list=[1E18]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        rstime=[]
        fltime=[]
        PLmin=[]        # @ specific wavelength
        PLmax=[]
        err=[]
        for psdiff_temp in psdiff_list:
            g.len_arm_diff=psdiff_temp
            try:
                call(["rm","./data/temp/EIM/"+namestr])
                MZI=MZIClass()
                # MZI.switch()
                MZI.modulator()
                rstime.append( MZI.rstime )
                fltime.append( MZI.fltime )
                PLmin.append( MZI.PLmin_t )
                PLmax.append( MZI.PLmax_t )
            except:
                rstime.append( 0 )
                fltime.append( 0 )
                PLmin.append( 0 )
                PLmax.append( 0 )
                err.append(g.len_arm_diff)

        h5data={"psdiff":psdiff_list,"PLmin":PLmin,"PLmax":PLmax,"rstime":rstime,"fltime":fltime,"err":err}
        h5save(h5data,filename)

        fig_2axes(psdiff_list,[PLmax,PLmin],kwds_loss)
        fig_draw(psdiff_list,[rstime,fltime],kwds_latency)

        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]


    def t_Rs(self):
        filename="t_Rs_MZ"
        h5data={"Rs":[],"PLmin":[],"PLmax":[],"rstime":[],"fltime":[]}
        kwds_loss['labelx']="Series Resistance ($\Omega$)"
        kwds_loss["title"]=filename+"_loss"
        kwds_latency['labelx']="Series Resistance ($\Omega$)"
        kwds_latency["title"]=filename+"_latency"
        if h5read(h5data,filename):
            fig_2axes(h5data["Rs"],[h5data["PLmax"],h5data["PLmin"]],kwds_loss)
            fig_draw(h5data["Rs"],[h5data["rstime"],h5data["fltime"]],kwds_latency)
            return

        # Rs_list=np.linspace(30,80,40)        # 50
        Rs_list=np.linspace(30,50,5)        # 50
        # Rs_list=b_linspace([[30,40,20], [40,60,30], [60,80,10]])

        # N_A_list=[1E18]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        rstime=[]
        fltime=[]
        PLmin=[]        # @ specific wavelength
        PLmax=[]
        for Rs_temp in Rs_list:
            g.Rs=Rs_temp
            try:
                call(["rm","./data/temp/EIM/"+namestr])
                MZI=MZIClass()
                # MZI.switch()
                MZI.modulator()
                rstime.append( MZI.rstime )
                fltime.append( MZI.fltime )
                PLmin.append( MZI.PLmin_t )
                PLmax.append( MZI.PLmax_t )
            except:
                rstime.append( 0 )
                fltime.append( 0 )
                PLmin.append( 0 )
                PLmax.append( 0 )

        h5data={"Rs":Rs_list,"PLmin":PLmin,"PLmax":PLmax,"rstime":rstime,"fltime":fltime}
        h5save(h5data,"t_Rs")

        fig_2axes(Rs_list,[PLmax,PLmin],kwds_loss)
        fig_draw(Rs_list,[rstime,fltime],kwds_latency)
        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]

    def t_pslen(self):
        filename="t_pslen_MZ"
        h5data={"pslen":[],"PLmin":[],"PLmax":[],"rstime":[],"fltime":[]}
        kwds_loss['labelx']="Phase Shifter Length ($mm$)"
        kwds_loss["title"]=filename+"_loss"
        kwds_latency['labelx']="Phase Shifter Length ($mm$)"
        kwds_latency["title"]=filename+"_latency"
        if h5read(h5data,filename):
            fig_2axes(h5data["pslen"]/1000,[h5data["PLmax"],h5data["PLmin"]],kwds_loss)
            fig_draw(h5data["pslen"]/1000,[h5data["rstime"],h5data["fltime"]],kwds_latency)
            return

        # pslen_list=np.linspace(1000,3000,40)
        pslen_list=b_linspace([[1000,1500,10],[1500,2000,40],[2000,3000,20]])
        # N_A_list=[1E18]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        rstime=[]
        fltime=[]
        PLmin=[]        # @ specific wavelength
        PLmax=[]
        err=[]
        for pslen_temp in pslen_list:
            g.len_ps=pslen_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MZI=MZIClass()
            # MZI.switch()
            MZI.modulator()
            try:
                rstime.append( MZI.rstime )
                fltime.append( MZI.fltime )
                PLmin.append( MZI.PLmin_t )
                PLmax.append( MZI.PLmax_t )
            except:
                rstime.append( 0 )
                fltime.append( 0 )
                PLmin.append( 0 )
                PLmax.append( 0 )
                err.append(g.len_ps)

        h5data={"pslen":pslen_list,"PLmin":PLmin,"PLmax":PLmax,"rstime":rstime,"fltime":fltime,"err":err}
        h5save(h5data,filename)

        fig_2axes(pslen_list,[PLmax,PLmin],kwds_loss)
        fig_draw(pslen_list,[rstime,fltime],kwds_latency)
        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]

    def t_cpkab(self):
        filename="t_kab_MZ"
        h5data={"cpkab":[],"PLmin":[],"PLmax":[],"rstime":[],"fltime":[]}
        kwds_loss['labelx']="coupling coeffient($\mu m^{-1}$)"
        kwds_loss["title"]=filename+"_loss"
        kwds_latency['labelx']="coupling coeffient($\mu m^{-1}$)"
        kwds_latency["title"]=filename+"_latency"
        if h5read(h5data,filename):
            fig_2axes(h5data["cpkab"],[h5data["PLmax"],h5data["PLmin"]],kwds_loss)
            fig_draw(h5data["cpkab"],[h5data["rstime"],h5data["fltime"]],kwds_latency)
            return

        kab_list=np.linspace(1,6,20)
        # N_A_list=[1E18]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        rstime=[]
        fltime=[]
        PLmin=[]        # @ specific wavelength
        PLmax=[]
        for kab_temp in kab_list:
            g.kab_cp=kab_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MZI=MZIClass()
            # MZI.switch()
            MZI.modulator()
            rstime.append( MZI.rstime )
            fltime.append( MZI.fltime )
            PLmin.append( MZI.PLmin_t )
            PLmax.append( MZI.PLmax_t )

        h5data={"cpkab":kab_list,"PLmin":PLmin,"PLmax":PLmax,"rstime":rstime,"fltime":fltime}
        h5save(h5data,filename)
        fig_2axes(kab_list,[PLmax,PLmin],kwds_loss)
        fig_draw(kab_list,[rstime,fltime],kwds_latency)
        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]

    # def doping_speed(self):
    def s_Rs(self):
        Rs_list=np.linspace(10,50,20)
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for Rs_temp in Rs_list:
            g.Rs=Rs_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MZI=MZIClass()
            # MZI.switch()
            MZI.modulator()
            PLmin.append(MZI.PLmin[0])
            PLmax.append(MZI.PLmax[0])

        h5data={"Rs":Rs_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_Rs")

        kwds={'labelx':"Series Resistance ($\Omega$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
        fig_draw(Rs_list,[PLmax,PLmin],kwds)
        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]

    def s_cplen(self):
        cplen_list=np.linspace(0.05,2,20)
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for kab_temp in cplen_list:
            g.kab_cp=kab_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MZI=MZIClass()
            # MZI.switch()
            MZI.modulator()
            PLmin.append(MZI.PLmin[0])
            PLmax.append(MZI.PLmax[0])

        h5data={"cplen":cplen_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_cplen")

        kwds={'labelx':"coupler lenghth ($\mu m$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
        fig_draw(cplen_list,[PLmax,PLmin],kwds)
        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]

    def s_volt(self):
        filename="s_vmm"
        h5data={"volt":[],"PLmin":[],"PLmax":[]}
        kwds_s['labelx']="Voltage ($V$)"
        kwds_s["title"]=filename
        # kwds_s['sci']="no"
        if h5read(h5data,filename):
            fig_2axes(h5data["volt"],[h5data["PLmax"],h5data["PLmin"]],kwds_s)
            return

        # vmm_list=np.linspace(0,-12,20)
        # vmm_list=np.linspace(0,-12,40)
        vmm_list=b_linspace([[0,-4,10],[-4,-7,10],[-7,-10,30]])
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for vmm_temp in vmm_list:
            g.vmm=[vmm_temp]
            try:
                call(["rm","./data/temp/EIM/"+namestr])
                MZI=MZIClass()
                # MZI.switch()
                MZI.modulator()
                PLmin.append(MZI.PLmin[0])
                PLmax.append(MZI.PLmax[0])
            except:
                PLmin.append(0)
                PLmax.append(0)

        h5data={"volt":vmm_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,filename)

        # kwds={'labelx':"Voltage ($V$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min","title":"s_volt_loss"}
        # fig_draw(vmm_list,PLmax,PLmin,kwds)
        # kwds={'labelx':"Voltage ($V$)","labely1":"Crosstalk Coefficient(dB)","labely2":"Passing Loss(dB)","axislog":"no","title":"s_volt_loss"}
        fig_2axes(vmm_list,[PLmax,PLmin],kwds_s)
        # kwds={'labelx':"Voltage ($V$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min","title":"s_volt_loss"}
        # fig_draw(vmm_list,PLmax,PLmin,kwds)
        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]

    def s_pslen_volt(self):
        pslen_list=np.linspace(2000,8000,50)
        volt_list=np.linspace(-1,-12,50)
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for r_temp in pslen_list:
            g.Rmr=r_temp
            PLmin_temp=[]
            PLmax_temp=[]
            for kab_temp in volt_list:
                g.kab_cp=kab_temp
                call(["rm","./data/temp/EIM/"+namestr])
                MZI=MZIClass()
                MZI.modulator()
                PLmin_temp.append(MZI.PLmin[0])
                PLmax_temp.append(MZI.PLmax[0])
                # PLmin_temp.append(random())
                # PLmax_temp.append(random())

            PLmin.append(PLmin_temp)
            PLmax.append(PLmax_temp)

        # kwds={'labelx':"coupling coeffient($\mu m^{-1}$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
        # fig_draw(kab_list,PLmax,PLmin,kwds)
        label=['pslen ($\mu m$)','voltage($\mu m^{-1}$)','Crosstalk Coefficient(dB)']
        plot3d_xyz(pslen_list,volt_list,PLmax,label,title='Crosstalk_Coefficient')   # z=column: len(x), row: len(y)
        # kwds={'labelx':"coupling coeffient($\mu m^{-1}$)","labely1":"Crosstalk Coefficient(dB)","labely2":"Passing Loss(dB)"}
        # fig_2axes(kab_list,PLmax,PLmin,kwds)
        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]

    def s_cpkab(self):
        kab_list=np.linspace(1,6,100)
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for kab_temp in kab_list:
            g.kab_cp=kab_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MZI=MZIClass()
            # MZI.switch()
            MZI.modulator()
            PLmin.append(MZI.PLmin[0])
            PLmax.append(MZI.PLmax[0])

        h5data={"cpkab":kab_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_cpkab")

        # kwds={'labelx':"coupling coeffient($\mu m^{-1}$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
        # fig_draw(kab_list,PLmax,PLmin,kwds)
        kwds={'labelx':"coupling coeffient($\mu m^{-1}$)","labely1":"Crosstalk Coefficient(dB)","labely2":"Passing Loss(dB)","axislog":"no","title":"s_cpkab_loss"}
        fig_2axes(kab_list,[PLmax,PLmin],kwds)
        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]

    def s_armdiff(self):
        filename="s_armdiff"
        h5data={"psdiff":[],"PLmin":[],"PLmax":[]}
        kwds_s['labelx']="Arm Difference Length ($\mu m$)"
        kwds_s["title"]=filename
        kwds_s['sci']="no"
        if h5read(h5data,filename):
            # fig_2axes(h5data["pslen"]/1E3,[h5data["PLmax"],h5data["PLmin"]],kwds_s)
            fig_2axes(h5data['psdiff'],[h5data['PLmax'],h5data['PLmin']],kwds_s)
            return

        psdiff_list = b_linspace([[-80,-10,10], [-10,10,20], [10,80,10]])

        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for psdiff_temp in psdiff_list:
            g.len_arm_diff=psdiff_temp
            call(["rm","./data/temp/EIM/"+namestr])
            try:
                MZI=MZIClass()
                # MZI.switch()
                MZI.modulator()
                PLmin.append(MZI.PLmin[0])
                PLmax.append(MZI.PLmax[0])
            except:
                PLmin.append(0)
                PLmax.append(0)

        h5data={"psdiff":psdiff_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,filename)

        fig_2axes(psdiff_list,[PLmax,PLmin],kwds_s)

        # kwds={'labelx':"pslen ($\mu m$)",'':"","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
        # fig_draw(pslen_list,PLmax,PLmin,kwds)
        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]

    def s_pslen(self):
        filename="s_pslen"
        h5data={"pslen":[],"PLmin":[],"PLmax":[]}
        kwds_s['labelx']="Phase Shifter Length ($mm$)"
        kwds_s["title"]=filename
        kwds_s['sci']="no"
        if h5read(h5data,filename):
            fig_2axes(h5data["pslen"]/1E3,[h5data["PLmax"],h5data["PLmin"]],kwds_s)
            return

        # pslen_list=np.linspace(1,20,20)
        # pslen_list=np.linspace(2000,8000,20)            # 6000, 20
        pslen_list=np.linspace(2000,10000,20)            # 6000, 20
        # pslen_list=[2000]            # 6000, 20
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for pslen_temp in pslen_list:
            g.len_ps=pslen_temp
            try:
                call(["rm","./data/temp/EIM/"+namestr])
                MZI=MZIClass()
                # MZI.switch()
                MZI.modulator()
                PLmin.append(MZI.PLmin[0])
                PLmax.append(MZI.PLmax[0])
            except:
                PLmin.append(0)
                PLmax.append(0)

        h5data={"pslen":pslen_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_pslen")
        fig_2axes(pslen_list/1E3,[PLmax,PLmin],kwds_s)
        print(h5data["PLmin"])
        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]


    def s_doping(self):
        filename="s_doping"
        h5data={"N_A":[],"PLmin":[],"PLmax":[]}
        kwds_s['labelx']="Doping Concentration ($cm^{-3}$)"
        kwds_s["title"]=filename
        kwds_s["axislog"]="logx"
        kwds_s['sci']="no"
        if h5read(h5data,filename):
            fig_2axes(h5data["N_A"],[h5data["PLmax"],h5data["PLmin"]],kwds_s)
            return

        # N_A_list=np.linspace(1E16,1E19,20)
        N_A_list=b_linspace( [[1E16,1E17,10], [1E17,1E18,10], [1E18,1E19,20]])

        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for N_A_temp in N_A_list:
            g.N_A=N_A_temp
            g.N_D=N_A_temp
            try:
                call(["rm","./data/temp/EIM/"+namestr])
                MZI=MZIClass()
                # MZI.switch()
                MZI.modulator()
                PLmin.append(MZI.PLmin[0])
                PLmax.append(MZI.PLmax[0])
            except:
                PLmin.append(0)
                PLmax.append(0)
            # PLmin.append(random())
            # PLmax.append(random())

        h5data={"N_A":N_A_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_doping")
        # kwds={'labelx':"\nDoping Concentration ($cm^{-3}$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
        # fig_draw(N_A_list,PLmax,PLmin,kwds)
        # fig_2axes(N_A_list,PLmax,PLmin,kwds)
        fig_2axes(N_A_list,[PLmax,PLmin],kwds)
        fig2tar(inspect.currentframe().f_code.co_name+"MZ") # inspect.stack()[0][3]


if __name__=="__main__":
    MZI=MZI_Study()
