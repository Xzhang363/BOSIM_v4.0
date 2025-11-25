#!/usr/bin/env python
# encoding: utf-8


from study.plot3D import *
from study.utils import *

import inspect
from subprocess import call
import Global_Var as g
if __name__=="__main__" or __name__=="study.MRStudy":
    g.init()

from lib_O.MR_Model import MRClass

import matplotlib as mpl

if "xuanqi-seaborn" in mpl.style.available:
    mpl.style.use('xuanqi-seaborn')
else:
    print("matplotlib: use default style")

# https://stackoverflow.com/questions/43938425/matplotlib-change-colormap-tab20-to-have-three-colors
# cmap=  plt.cm.Vega20c( (4./3*np.arange(20*3/4)).astype(int) )
cmap1 = plt.cm.get_cmap('Vega20').colors
cmap2 = plt.cm.get_cmap('Vega20b').colors
cmap = cmap1+cmap2

class MR_Study:
    def __init__(self):
        # time.sleep(30)
        # ========= steady state =================
        g.analysisstate="steady"
        # self.s_doping()
        # self.s_radius()
        # self.s_cpkab()
        # self.s_cplen()       # very radicus
        # self.s_volt()
        # self.s_Rs()
        # self.s_radius_cpkab()
        # self.s_doping_volt()
        # self.s_tempr()
        # # # # self.s_tempr_rmr()       # WDM
        # self.s_mrcluster()
        # self.s_mrcluster_temp()
        # self.s_temprincur()


        # ========= Transient State =================
        # g.analysisstate=="transient"
        # self.t_doping()
        # self.t_Rs()
        # self.t_radius()
        # self.t_cpkab()

    def t_doping(self):
        h5data={"N_A":[],"PLmin":[],"PLmax":[],"rstime":[],"fltime":[]}
        if h5read(h5data,"t_doping"):
            kwds={'labelx':"Doping Concentration ($cm^{-3}$)","labely1":"Crosstalk Coefficient (dB)","labely2":r"Passing Loss (dB)","axislog":"logx","title":"t_doping_loss_MR","sci":"no"}
            fig_2axes(h5data["N_A"],[h5data["PLmax"],h5data["PLmin"]],kwds)
            kwds={'labelx':"Doping Concentration ($cm^{-3}$)","labely":"Time (ps)",'label1':"rise time",'label2':"fall time","axislog":"logx","title":"t_doping_latency_MR","sci":"no"}
            fig_draw(h5data["N_A"],[h5data["rstime"],h5data["fltime"]],kwds)
            return
        N_A_list=np.linspace(1E17,1E18,200)
        # N_A_list=[1E18]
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
                MR=MRClass()
                # MR.switch()
                MR.modulator()
                rstime.append( MR.rstime )
                fltime.append( MR.fltime )
                PLmin.append( MR.PLmin_t )
                PLmax.append( MR.PLmax_t )

                # rstime.append( random())
                # fltime.append( random())
                # PLmin.append( random() )
                # PLmax.append( random() )
            except:
                rstime.append( 0  )
                fltime.append( 0  )
                PLmin.append(  0 )
                PLmax.append(  0 )

        h5data={"N_A":N_A_list,"PLmin":PLmin,"PLmax":PLmax,"rstime":rstime,"fltime":fltime}
        h5save(h5data,"t_doping")

        kwds={'labelx':"Doping concentration ($cm^{-3}$)","labely1":"Crosstalk Coefficient (dB)","labely2":"Passing Loss (dB)","axislog":"logx","title":"t_doping_loss_MR"}
        fig_2axes(N_A_list,[PLmax,PLmin],kwds)
        # kwds={'labelx':"\nDoping concentration ($cm^{-3}$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
        # fig_draw(N_A_list,PLmax,PLmin,kwds)

        kwds={'labelx':"Doping concentration ($cm^{-3}$)","labely":"Time (ps)",'label1':"rise time",'label2':"fall time","axislog":"logx","title":"t_doping_latency_MR"}
        fig_draw(N_A_list,[rstime,fltime],kwds)
        fig2tar(inspect.currentframe().f_code.co_name) # inspect.stack()[0][3]

    def t_Rs(self):
        h5data={"Rs":[],"PLmin":[],"PLmax":[],"rstime":[],"fltime":[]}
        if h5read(h5data,"t_Rs"):
            kwds={'labelx':"Series Resistance ($\Omega$)","labely1":"Crosstalk Coefficient(dB )","labely2":"Passing Loss (dB)","axislog":"no","title":"t_Rs_loss_MR","sci":"no"}
            fig_2axes(h5data["Rs"],[h5data["PLmax"],h5data["PLmin"]],kwds)
            kwds={'labelx':"\nSeries Resistance ($\Omega$)","labely":"Time (ps)",'label1':"rise time",'label2':"fall time","axislog":"no","title":"t_Rs_latency_MR","sci":"no"}
            fig_draw(h5data["Rs"],[h5data["rstime"],h5data["fltime"]],kwds)
            return

        # Rs_list=np.linspace(10,50,100)
        Rs_list=np.linspace(30,50,50)
        # Rs_list=np.linspace(10,20,10)
        # N_A_list=[1E18]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        rstime=[]
        fltime=[]
        PLmin=[]        # @ specific wavelength
        PLmax=[]
        for Rs_temp in Rs_list:
            g.Rs=Rs_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MR=MRClass()
            # MR.switch()
            MR.modulator()
            rstime.append( MR.rstime )
            fltime.append( MR.fltime )
            PLmin.append( MR.PLmin_t )
            PLmax.append( MR.PLmax_t )

        h5data={"Rs":Rs_list,"PLmin":PLmin,"PLmax":PLmax,"rstime":rstime,"fltime":fltime}
        h5save(h5data,"t_Rs")

        kwds={'labelx':"Series Resistance ($\Omega$)","labely1":"Crosstalk Coefficient(dB )","labely2":"Passing Loss (dB)","axislog":"no","title":"t_Rs_loss_MR"}
        fig_2axes(Rs_list,[PLmax,PLmin],kwds)
        # kwds={'labelx':"\nSeries Resistance ($\Omega$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
        # fig_draw(Rs_list,PLmax,PLmin,kwds)

        kwds={'labelx':"\nSeries Resistance ($\Omega$)","labely":"Time (ps)",'label1':"rise time",'label2':"fall time","axislog":"no","title":"t_Rs_latency_MR"}
        fig_draw(Rs_list,[rstime,fltime],kwds)
        fig2tar(inspect.currentframe().f_code.co_name) # inspect.stack()[0][3]

    def t_radius(self):
        h5data={"radius":[],"PLmin":[],"PLmax":[],"rstime":[],"fltime":[]}
        kwds_loss={'labelx':"Radius ($\mu m$)","labely1":"Crosstalk Coefficient (dB)","labely2":"Passing Loss (dB)","axislog":"no","title":"t_radius_loss_MR","sci":"no"}
        kwds_latency={'labelx':"Radius ($\mu m$)","labely":"Time (ps)",'label1':"rise time",'label2':"fall time","axislog":"no","title":"t_radius_latency_MR","sci":"no"}

        if h5read(h5data,"t_radius"):
            fig_2axes(h5data["radius"],[h5data["PLmax"],h5data["PLmin"]],kwds_loss)
            fig_draw(h5data["radius"],[h5data["rstime"],h5data["fltime"]],kwds_latency)
            return

        radius_list=np.linspace(30,50,200)
        # radius_list=np.linspace(10,50,100)
        # N_A_list=[1E18]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        rstime=[]
        fltime=[]
        PLmin=[]        # @ specific wavelength
        PLmax=[]
        for r_temp in radius_list:
            g.Rmr=r_temp
            call(["rm","./data/temp/EIM/"+namestr])
            try:
                MR=MRClass()
                # MR.switch()
                MR.modulator()
                rstime.append( MR.rstime )
                fltime.append( MR.fltime )
                PLmin.append( MR.PLmin_t )
                PLmax.append( MR.PLmax_t )
            except:
                rstime.append( 0 )
                fltime.append( 0 )
                PLmin.append( 0 )
                PLmax.append( 0 )
                strerror=str(g.Rmr)

        # kwds={'labelx':"radius ($\mu m$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
        # fig_draw(radius_list,PLmax,PLmin,kwds)

        h5data={"radius":radius_list,"PLmin":PLmin,"PLmax":PLmax,"rstime":rstime,"fltime":fltime}
        h5save(h5data,"t_radius")
        fig_2axes(radius_list,[PLmax,PLmin],kwds_loss)
        fig_draw(radius_list,[rstime,fltime],kwds_latency)
        print("all error radius:", strerror)
        fig2tar(inspect.currentframe().f_code.co_name) # inspect.stack()[0][3]

    def t_cpkab(self):
        h5data={"kab":[],"PLmin":[],"PLmax":[],"rstime":[],"fltime":[]}
        kwds_loss={'labelx':"Coupling Coeffient ($\mu m^{-1}$)","labely1":"Crosstalk Coefficient (dB)","labely2":"Passing Loss (dB)","axislog":"no","title":"t_cpkab_loss_MR","sci":"no"}
        kwds_latency={'labelx':"Coupling Coeffient ($\mu m^{-1}$)","labely":"Time (ps)",'label1':"rise time",'label2':"fall time","axislog":"no","title":"t_cpkab_latency_MR","sci":"no"}
        if h5read(h5data,"t_kab"):
            fig_2axes(h5data["kab"],[h5data["PLmax"],h5data["PLmin"]],kwds_loss)
            fig_draw(h5data["kab"],[h5data["rstime"],h5data["fltime"]],kwds_latency)
            return

        kab_list=np.linspace(1,6,50)
        # kab_list = [3.04081632653]      #error

        # N_A_list=[1E18]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        rstime=[]
        fltime=[]
        PLmin=[]        # @ specific wavelength
        PLmax=[]
        for kab_temp in kab_list:
            g.kab_cp=kab_temp
            call(["rm","./data/temp/EIM/"+namestr])
            try:
                MR=MRClass()
                # MR.switch()
                MR.modulator()
                rstime.append( MR.rstime )
                fltime.append( MR.fltime )
                PLmin.append( MR.PLmin_t )
                PLmax.append( MR.PLmax_t )
            except:
                rstime.append( 0 )
                fltime.append( 0 )
                PLmin.append( 0 )
                PLmax.append( 0 )
                strerror=str(g.kab_cp)

        h5data={"kab":kab_list,"PLmin":PLmin,"PLmax":PLmax,"rstime":rstime,"fltime":fltime}
        h5save(h5data,"t_kab")

        fig_2axes(kab_list,[PLmax,PLmin],kwds_loss)
        fig_draw(kab_list,[rstime,fltime],kwds_latency)
        print("all error radius:", strerror)
        fig2tar(inspect.currentframe().f_code.co_name) # inspect.stack()[0][3]

    # def doping_speed(self):
    def s_Rs(self):
        Rs_list=np.linspace(10,50,20)
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for Rs_temp in Rs_list:
            g.Rs=Rs_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MR=MRClass()
            # MR.switch()
            MR.modulator()
            PLmin.append(MR.PLmin[0])
            PLmax.append(MR.PLmax[0])

        kwds={'labelx':"Series Resistance ($\Omega$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min","sci":"no"}
        fig_draw(Rs_list,PLmax,PLmin,kwds)

        h5data={"Rs":Rs_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_Rs")
        fig2tar(inspect.currentframe().f_code.co_name) # inspect.stack()[0][3]

    def s_cplen(self):
        cplen_list=np.linspace(0.05,2,20)
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for kab_temp in cplen_list:
            g.kab_cp=kab_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MR=MRClass()
            # MR.switch()
            MR.modulator()
            PLmin.append(MR.PLmin[0])
            PLmax.append(MR.PLmax[0])

        kwds={'labelx':"coupler lenghth ($\mu m$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
        fig_draw(cplen_list,PLmax,PLmin,kwds)
        h5data={"cplen":cplen_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_cp")

    def s_volt(self):
        h5data={"vmm":[],"PLmin":[],"PLmax":[]}
        kwds={'labelx':"Voltage ($V$)","labely1":"Crosstalk Coefficient (dB)","labely2":r"Passing Loss ($10^{-3}$ dB)","axislog":"no","title":"s_volt_loss_MR"}
        if h5read(h5data,"s_vmm"):
            fig_2axes(h5data['vmm'],[h5data['PLmax'],1.0E3*h5data['PLmin']],kwds)
            return
        vmm_list=np.linspace(-1,-10,500)
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for vmm_temp in vmm_list:
            g.vmm=[vmm_temp]
            call(["rm","./data/temp/EIM/"+namestr])
            MR=MRClass()
            # MR.switch()
            MR.modulator()
            PLmin.append(MR.PLmin[0])
            PLmax.append(MR.PLmax[0])

        h5data={"vmm":vmm_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_vmm")

        # kwds={'labelx':"Voltage ($V$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min","title":"s_volt_loss_MR"}
        # fig_draw(vmm_list,PLmax,PLmin,kwds)
        fig_2axes(vmm_list,[PLmax,PLmin],kwds)
        # kwds={'labelx':"Voltage ($V$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min","title":"s_volt_loss_MR"}
        # fig_draw(vmm_list,PLmax,PLmin,kwds)
        fig2tar(inspect.currentframe().f_code.co_name) # inspect.stack()[0][3]

    def s_temprincur(self):
        h5data={"tempr":[],"PLmin":[],"PLmax":[]}
        # kwds={'labelx':"Voltage ($V$)","labely1":"Crosstalk Coefficient (dB)","labely2":r"Passing Loss ($10^{-3}$ dB)","axislog":"no","title":"s_volt_loss_MR"}

        # if h5read(h5data,"s_tempr"):
            # fig_2axes(h5data['tempr'],[h5data['PLmax'],1.0E3*h5data['PLmin']],kwds)
            # return
        tempr_list=np.linspace(300,320,10)
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"

        fig = plt.figure()
        ax = fig.add_subplot(111)

        cur=[]
        delta_lam=[]
        for tempr_temp in tempr_list:
            g.tempr=tempr_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MR=MRClass()
            MR.switch()
            cur.append(MR.cur[-1])
            # MR.modulator()

        h5data={"tempr":tempr_list,"PLmin":cur}
        h5save(h5data,"s_tempr_cur")

        ax.plot(tempr_list,cur)
        # ax.plot(tempr_list,MR.I_drop_dB,label=str(tempr_temp)+"K",linewidth=3)

        ax.set_xlabel(r'Temperature ($^\circ C$)')
        ax.set_ylabel('Current (uA)')

        plt.legend(loc="lower left")
        plt.show()

    def s_tempr_rmr(self):      # WDM TODO
        tempr_list = np.linspace(273,393,int(5E1))
        radius_list=np.linspace(30,32,5)

        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"

        Pdrop=np.empty([0,g.lam_num,len(g.vmm)+1])       # tempr X wavelength_resolution X voltage_resolution
        Pthru=np.empty([0,g.lam_num,len(g.vmm)+1])       # tempr X wavelength_resolution X voltage_resolution
        n_ps=[]
        alpha_T_Si=[]

        fig = plt.figure(num=None, figsize=(14, 3), dpi=80, facecolor='w', edgecolor='k')
        ax = fig.add_subplot(111)

        for r_temp in radius_list:
            g.Rmr=r_temp
            for ii,tempr_temp in enumerate(tempr_list):
                g.tempr=tempr_temp
                call(["rm","./data/temp/EIM/"+namestr])
                MR=MRClass()
                MR.switch()
                # MR.modulator()

                eimlam=np.linspace(MR.eimlam_min,MR.eimlam_max,MR.eimlam_num)+g.lam_shift * 1.E-3
                if len(tempr_list) < 10:
                    ax.plot(1E3*eimlam,MR.I_drop[0],label="%d K, %d V"%(tempr_temp,g.vmm[0]),linewidth=3,color=cmap[2*ii])
                    ax.plot(1E3*eimlam,MR.I_drop[1],label="%d K, %d V"%(tempr_temp,g.vmm[1]),linewidth=3,color=cmap[2*ii+1])

                Pdrop=np.concatenate((Pdrop,np.asarray([MR.I_drop.T])),axis=0)      # temp X wavelength_resolution X voltage_resolution
                Pthru=np.concatenate((Pthru,np.asarray([MR.I_pass.T])),axis=0)      # temp X wavelength_resolution X voltage_resolution
                n_ps.append(g.n_ps)
                alpha_T_Si.append(MR.alpha_T_Si)

        h5data={"tempr":tempr_list,"voltage":g.vmm, "Pdrop":Pdrop,"Pthru":Pthru}
        h5save(h5data,"s_tempr")

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.set_xlabel('Wavelength (nm)')
        ax.set_ylabel('Normalized Transmission (dB)')

        plt.legend(loc="lower left")

        fig = plt.figure()
        ax = fig.add_subplot(111)

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        eimlam=np.linspace(MR.eimlam_min,MR.eimlam_max,MR.eimlam_num)+g.lam_shift * 1.E-3
        for ii in range(0,len(Pdrop[0,:,0])):
            try:
                ax.plot(tempr_list,Pdrop[:,ii,0],label="%d nm - %d V"%(1E3*eimlam[ii], g.vmm[0]),linewidth=3, color=cmap[2*ii])
                ax.plot(tempr_list,Pdrop[:,ii,1],label="%d nm- %d V"%(1E3*eimlam[ii], g.vmm[1]), linewidth=3, color=cmap[2*ii+1])
                ax.plot(tempr_list,Pdrop[:,ii,2],label="%d nm- %d V"%(1E3*eimlam[ii], g.vmm[2]), linewidth=3, color=cmap[2*ii+1])
                ax.plot(tempr_list,Pdrop[:,ii,3],label="%d nm- %d V"%(1E3*eimlam[ii], g.vmm[3]), linewidth=3, color=cmap[2*ii+1])
            except:
                print("limit the wavelength")
                import sys; sys.exit()

        plt.legend(loc="lower left")
        ax.set_xlabel('Temperature (K)')
        ax.set_ylabel(r'$P_{drop}$ / $P_{in}$')
        ax.set_xlim([tempr_list[0],tempr_list[-1]])
        plt.legend(loc="upper left",frameon=False)

        # plt.show()
        plt.savefig("s_tempr_2.pdf")
        # fig_2axes(tempr_list,[PLmax,PLmin],kwds)
        # fig2tar(inspect.currentframe().f_code.co_name) # inspect.stack()[0][3]

    def s_tempr(self):
        # dong_thermally_2010
        tempr_list=np.linspace(283,353,int(1E3))     # 0-70Celsius, 283-353K
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"

        Pdrop=np.empty([0,g.lam_num,len(g.vmm)+1])       # tempr X wavelength_resolution X voltage_resolution
        Pthru=np.empty([0,g.lam_num,len(g.vmm)+1])       # tempr X wavelength_resolution X voltage_resolution
        n_ps=[]
        alpha_T_Si=[]

        for ii,tempr_temp in enumerate(tempr_list):
            g.tempr=tempr_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MR=MRClass()
            MR.switch()
            # MR.modulator()

            eimlam=np.linspace(MR.eimlam_min,MR.eimlam_max,MR.eimlam_num)+g.lam_shift * 1.E-3
            if len(tempr_list) < 10:
                ax.plot(1E3*eimlam,MR.I_drop[0],label="%d K, %d V"%(tempr_temp,g.vmm[0]),linewidth=3,color=cmap[2*ii])
                ax.plot(1E3*eimlam,MR.I_drop[1],label="%d K, %d V"%(tempr_temp,g.vmm[1]),linewidth=3,color=cmap[2*ii+1])

            Pdrop=np.concatenate((Pdrop, np.asarray([MR.I_drop.T])),axis=0)      # temp X wavelength_resolution X voltage_resolution
            Pthru=np.concatenate((Pthru,np.asarray([MR.I_pass.T])),axis=0)      # temp X wavelength_resolution X voltage_resolution
            n_ps.append(g.n_ps)
            alpha_T_Si.append(MR.alpha_T_Si)

        h5data={"tempr":tempr_list,"voltage":g.vmm, "Pdrop":Pdrop,"Pthru":Pthru}
        h5save(h5data,"s_tempr")

        fig = plt.figure(num=None, figsize=(14, 3), dpi=80, facecolor='w', edgecolor='k')
        ax = fig.add_subplot(111)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.set_xlabel('Wavelength (nm)')
        ax.set_ylabel('Normalized Transmission (dB)')

        plt.legend(loc="lower left")

        plt.clf()
        fig = plt.figure()
        ax = fig.add_subplot(111)

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        eimlam=np.linspace(MR.eimlam_min,MR.eimlam_max,MR.eimlam_num)+g.lam_shift * 1.E-3
        for ii in range(0,len(Pdrop[0,:,0])):
            try:
                ax.plot(tempr_list - 273,Pdrop[:,ii,0],label="%d nm - %d V"%(1E3*eimlam[ii], g.vmm[0]),linewidth=3, color=cmap[2*ii])
                ax.plot(tempr_list - 273,Pdrop[:,ii,1],label="%d nm- %d V"%(1E3*eimlam[ii], g.vmm[1]), linewidth=3, color=cmap[2*ii+1])

                # ax.plot(tempr_list,Pthru[:,ii,0],label="%d nm - %d V"%(1E3*eimlam[ii], g.vmm[0]),linewidth=3, color="k")
                # ax.plot(tempr_list,Pthru[:,ii,1],label="%d nm- %d V"%(1E3*eimlam[ii], g.vmm[1]), linewidth=3, color="g")

                # ax.plot(tempr_list,Pdrop[:,ii,2],label="%d nm- %d V"%(1E3*eimlam[ii], g.vmm[2]), linewidth=3, color=cmap[2*ii+1])
                # ax.plot(tempr_list,Pdrop[:,ii,3],label="%d nm- %d V"%(1E3*eimlam[ii], g.vmm[3]), linewidth=3, color=cmap[2*ii+1])
            except:
                print("limit the wavelength")
                __import__('pdb').set_trace()
                # import sys; sys.exit()

        plt.legend(loc="lower left")
        ax.set_xlabel('Temperature (K)')
        ax.set_ylabel(r'$P_{drop}$ / $P_{in}$')
        # ax.set_xlim([tempr_list[0],tempr_list[-1]])
        plt.legend(loc="upper left",frameon=False)

        # plt.show()
        plt.savefig("s_tempr.pdf")
        # fig_2axes(tempr_list,[PLmax,PLmin],kwds)
        # fig2tar(inspect.currentframe().f_code.co_name) # inspect.stack()[0][3]

    def s_doping_volt(self):
        h5data={"N_A":[],"vmm":[],"PLmin":[],"PLmax":[]}
        # kwds={'labelx':"Voltage ($V$)","labely1":"Crosstalk Coefficient (dB)","labely2":r"Passing Loss ($\times 10^{-3}$ dB)","axislog":"no","title":"s_volt_loss_MR"}
        if h5read(h5data,"s_doping_vmm"):
            label=['Doping\nConcentration ($cm^{-3}$)','Voltage ($V$)','Crosstalk Coefficient (dB)']
            x,y,z=fig_interp2D(h5data["vmm"],h5data["N_A"],h5data["PLmax"])
            # x,y,z=(h5data["vmm"],h5data["N_A"],h5data["PLmax"])
            plot3d_xyz(x,y,z,label,title='Crosstalk_Coefficient')   # z=column: len(x), row: len(y)
            # plot3d_xyz(h5data["vmm"],h5data["N_A"],h5data["PLmax"],label,title='Crosstalk_Coefficient')   # z=column: len(x), row: len(y)
            # gnuplotsave(x,y,z)
            label=['Doping\nConcentration ($cm^{-3}$)','Voltage ($V$)','Passing Loss (dB)']
            x,y,z=(h5data["vmm"],h5data["N_A"],h5data["PLmin"])
            plot3d_xyz(x,y,z,label,title='Passing_Loss')   # z=column: len(x), row: len(y)
            gnuplotsave(x,y,z)
            return

        N_A_list_0=np.linspace(1E17,4E17,10)
        N_A_list_1=np.linspace(4.1E17,1E18,20)
        N_A_list_2=np.linspace(2E18,1E19,10)
        N_A_list=np.append(N_A_list_0,N_A_list_1)
        N_A_list=np.append(N_A_list ,N_A_list_2)
        # N_A_list=np.linspace(1E17,1E18,50)
        # vmm_list=np.linspace(-1,-10,50)
        vmm_list=np.linspace(-1,-10,80)
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for N_A_temp in N_A_list:
            g.N_A=N_A_temp
            g.N_D=N_A_temp
            PLmin_temp=[]
            PLmax_temp=[]
            # for kab_temp in kab_list:
            for vmm_temp in vmm_list:
                g.vmm=[vmm_temp]
                call(["rm","./data/temp/EIM/"+namestr])
                MR=MRClass()
                # MR.switch()
                MR.modulator()
                PLmin_temp.append(MR.PLmin[0])
                PLmax_temp.append(MR.PLmax[0])
            PLmin.append(PLmin_temp)
            PLmax.append(PLmax_temp)

        h5data={"N_A":N_A_list,"vmm":vmm_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_doping_vmm")

        label=['Doping concentration($cm^{-3}$)','Voltage ($V$)','Crosstalk coefficient(dB)']
        plot3d_xyz(vmm_list,N_A_list,PLmax,label,title='Crosstalk_Coefficient')   # z=column: len(x), row: len(y)

        label=['Doping concentration($cm^{-3}$)','Voltage ($V$)','Passing loss(dB)']
        plot3d_xyz(vmm_list,N_A_list,PLmin,label,title='Passing_Loss')   # z=column: len(x), row: len(y)
        fig2tar(inspect.currentframe().f_code.co_name) # inspect.stack()[0][3]


    def s_radius_cpkab(self):
        h5data={"radius":[],"kab":[],"PLmin":[],"PLmax":[]}
        # kwds={'labelx':"Voltage ($V$)","labely1":"Crosstalk Coefficient (dB)","labely2":r"Passing Loss ($\times 10^{-3}$ dB)","axislog":"no","title":"s_volt_loss_MR"}
        if h5read(h5data,"s_radius_kab"):
            label=['Coupling Coeffient ($\mu m^{-1}$)','Radius ($\mu m$)','Crosstalk Coefficient (dB)']
            # x,y,z= fig_interp2D(h5data["radius"],h5data["kab"],h5data['PLmax'])
            x,y,z= fig_interp2D(h5data["kab"],h5data["radius"],h5data['PLmax'])
            gnuplotsave(x,y,z)
            plot3d_xyz(x,y,z,label,title='Crosstalk_Coefficient')   # z=column: len(x), row: len(y)
            label=['Coupling Coeffient ($\mu m^{-1}$)','Radius ($\mu m$)','Passing Loss (dB)']
            x,y,z=(h5data["kab"],h5data["radius"],h5data["PLmin"])
            plot3d_xyz(x,y,z,label,title='Passing_Loss')   # z=column: len(x), row: len(y)
            gnuplotsave(x,y,z)
            return

        # radius_list=np.linspace(5,30,50)
        radius_list=np.linspace(5, 30, 100)
        kab_list=np.linspace(2, 5, 80)
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for r_temp in radius_list:
            g.Rmr=r_temp
            PLmin_temp=[]
            PLmax_temp=[]
            for kab_temp in kab_list:
                g.kab_cp=kab_temp
                try:
                    call(["rm","./data/temp/EIM/"+namestr])
                    MR=MRClass()
                    MR.modulator()
                    PLmin_temp.append(MR.PLmin[0])
                    PLmax_temp.append(MR.PLmax[0])
                except:
                    PLmin_temp.append( 0 )
                    PLmax_temp.append( 0 )


            PLmin.append(PLmin_temp)
            PLmax.append(PLmax_temp)

        h5data={"radius":radius_list,"kab":kab_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_radius_kab")

        x,y,z= fig_interp2D(radius_list,kab_list,PLmax )

        label=['Radius ($\mu m$)','Coupling Coeffient ($\mu m^{-1}$)','Crosstalk Coefficient (dB)']
        # plot3d_xyz(radius_list,kab_list,PLmax,label,title='Crosstalk_Coefficient')   # z=column: len(x), row: len(y)
        plot3d_xyz(x,y,z,title='Crosstalk_Coefficient')   # z=column: len(x), row: len(y)

        label=['Radius ($\mu m$)','Coupling Coeffient ($\mu m^{-1}$)','Passing Loss (dB)']
        plot3d_xyz(radius_list,kab_list,PLmin,label,title='Passing_Loss')   # z=column: len(x), row: len(y)

    def s_cpkab(self):
        kwds={'labelx':"Coupling Coeffient ($\mu m^{-1}$)","labely1":"Crosstalk Coefficient (dB)","labely2":r"Passing Loss ($10^{-3}$ dB)","axislog":"no","title":"s_cpkab_loss_MR"}
        h5data={"kab":[],"PLmin":[],"PLmax":[]}
        if h5read(h5data,"s_kab"):
            fig_2axes(h5data['kab'],[h5data['PLmax'],1.0E3*h5data['PLmin']],kwds)
            return

        kab_list_0=np.linspace(1,3,20)
        kab_list_1=np.linspace(3.01,3.5,70)
        kab_list_2=np.linspace(3.6,6,20)
        kab_list=np.append(kab_list_0,kab_list_1)
        kab_list=np.append(kab_list ,kab_list_2)
        # kab_list=np.linspace(1,6,100)

        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for kab_temp in kab_list:
            g.kab_cp=kab_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MR=MRClass()
            # MR.switch()
            MR.modulator()
            PLmin.append(MR.PLmin[0])
            PLmax.append(MR.PLmax[0])

        h5data={"kab":kab_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_kab")
        # kwds={'labelx':"coupling coeffient($\mu m^{-1}$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
        # fig_draw(kab_list,PLmax,PLmin,kwds)
        fig_2axes(kab_list,[PLmax,1.0E3*np.asarray(PLmin)],kwds)
        fig2tar(inspect.currentframe().f_code.co_name) # inspect.stack()[0][3]

    def s_radius(self):
        h5data={"radius":[],"PLmin":[],"PLmax":[]}
        if h5read(h5data,"s_radius"):
            kwds={'labelx':"Radius ($\mu m$)","labely1":"Crosstalk Coefficient (dB)","labely2":r'Passing Loss ($10^{-3}$ dB)',"axislog":"no","title":"s_radius_loss_MR"}
            fig_2axes(h5data['radius'],[h5data['PLmax'],1.0E3*h5data['PLmin']],kwds)
            return

        # radius_list=np.linspace(5,20,10)
        radius_list=np.linspace(5,20,100)
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for r_temp in radius_list:
            g.Rmr=r_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MR=MRClass()
            # MR.switch()
            MR.modulator()
            PLmin.append(MR.PLmin[0])
            PLmax.append(MR.PLmax[0])

        # kwds={'labelx':"radius ($\mu m$)","labely1":"Crosstalk Coefficient(dB)","labely2":"Passing Loss(dB)","axislog":"no","title":"s_radius_loss_MR"}
        h5data={"radius":radius_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_radius")

        kwds={'labelx':"Radius ($\mu m$)","labely1":"Crosstalk Coefficient(dB)","labely2":r'Passing Loss($\times 10^{-3}$ dB)',"axislog":"no","title":"s_radius_loss_MR"}
        fig_2axes(radius_list,[PLmax,PLmin],kwds)
        # kwds={'labelx':"radius ($\mu m$)",'':"","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
        # fig_draw(radius_list,PLmax,PLmin,kwds)
        fig2tar(inspect.currentframe().f_code.co_name) # inspect.stack()[0][3]

    def s_doping(self):
        h5data={"N_A":[],"PLmin":[],"PLmax":[]}
        kwds={'labelx':"Doping Concentration ($cm^{-3}$)","labely1":"Crosstalk Coefficient (dB)","labely2":r'Passing Loss ($10^{-3}$ dB)',"axislog":"logx","title":"s_doping_loss_MR"}
        if h5read(h5data,"s_doping"):
            fig_2axes(h5data['N_A'],[h5data['PLmax'],1.0E3*h5data['PLmin']],kwds)
            return
        # N_A_list=np.linspace(1E16,1E19,50)
        N_A_list_0=np.linspace(1E17,4E17,20)
        N_A_list_1=np.linspace(4.1E17,1E18,70)
        N_A_list_2=np.linspace(2E18,1E19,20)
        N_A_list=np.append(N_A_list_0,N_A_list_1)
        N_A_list=np.append(N_A_list ,N_A_list_2)
        # N_A_list=np.linspace(1E17,1E19,50)
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        PLmin=[]
        PLmax=[]
        for N_A_temp in N_A_list:
            g.N_A=N_A_temp
            g.N_D=N_A_temp
            call(["rm","./data/temp/EIM/"+namestr])
            MR=MRClass()
            # MR.switch()
            MR.modulator()
            PLmin.append(MR.PLmin[0])
            PLmax.append(MR.PLmax[0])

        # kwds={'labelx':"\nDoping concentration ($cm^{-3}$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}

        # fig_draw(N_A_list,PLmax,PLmin,kwds)
        # fig_2axes(N_A_list,PLmax,PLmin,kwds)
        fig_2axes(N_A_list,[PLmax,PLmin],kwds)

        h5data={"N_A":N_A_list,"PLmin":PLmin,"PLmax":PLmax}
        h5save(h5data,"s_doping")
        fig2tar(inspect.currentframe().f_code.co_name) # inspect.stack()[0][3]

    def drop_get_channel(self, Pdrop, eimlam):
        channel=[]
        for rr in range(0, Pdrop.shape[0]):
            for ii in range(1, Pdrop.shape[1]-1):
                if (Pdrop[rr, ii-1, -2] <= Pdrop[rr, ii, -2]) and \
                   (Pdrop[rr, ii+1, -2] <= Pdrop[rr, ii, -2]):
                    channel.append( eimlam[ii] )
        channel = np.sort ( channel )
        cnt = 0
        for ii, channlel_ii in enumerate(channel):
            if (channlel_ii > 1.3070) and (channlel_ii < 1.3135):
                print(cnt, ":", channlel_ii)
                cnt = cnt+1

    def s_mrcluster(self):
        # radius_list=np.linspace(9.935,10,10) # coupler_coefficient 2.32
        # radius_list=np.linspace(9.9325, 10, 14)         # Paper Data Fig4(d), IFT
        # radius_list=np.linspace(34.943, 35, 5)
        radius_list=np.linspace(25, 25.058, 5)

        # namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        # call(["rm","./data/temp/EIM/"+namestr])           # only change radius

        Pdrop=np.empty([0,g.lam_num,len(g.vmm)+1])       # tempr X wavelength_resolution X voltage_resolution

        fig = plt.figure(num=None, figsize=(10, 3), dpi=80, facecolor='w', edgecolor='k')
        plt.subplots_adjust(left=0.12, bottom=0.25, right=1.0, top=0.9, wspace=None, hspace=None)
        ax = fig.add_subplot(111)
        # ax.set_xlim([1304.9, 1314.2])
        # ax.set_xlim([1302, 1318])
        ax.set_xlim([1309, 1318])

        zoom_bnd0 = 0
        zoom_bnd1 = 5000
        for ii,r_temp in enumerate(radius_list):
            g.Rmr=r_temp
            # call(["rm","./data/temp/EIM/"+namestr])           # only change radius
            MR=MRClass()
            MR.switch()
            # MR.modulator()
            eimlam=np.linspace(MR.eimlam_min,MR.eimlam_max,MR.eimlam_num)+g.lam_shift * 1.E-3
            # ax.plot(1E3*eimlam[0:500],MR.I_drop[0][0:500],label="%d um, %d V"%(g.Rmr,g.vmm[0]),linewidth=1,alpha=0.7, color=cmap[2*ii])
            # ax.plot(1E3*eimlam,MR.I_drop[1],label="%d um, %d V"%(g.Rmr,g.vmm[1]),linewidth=3,color=cmap[2*ii+1])

            if ii == 0:     # add label
                ax.plot(1E3*eimlam[zoom_bnd0:zoom_bnd1], MR.I_drop[-2][zoom_bnd0:zoom_bnd1],linewidth=3, alpha=0.8, color=cmap[2*ii], label=r"$V_{min}$") # , label="{}".format(ii)
                ax.plot(1E3*eimlam[zoom_bnd0:zoom_bnd1], MR.I_drop[0][zoom_bnd0:zoom_bnd1],linewidth=3, alpha=0.8, color=cmap[2*ii+1], label=r"$V_{max}$")
            else:
                ax.plot(1E3*eimlam[zoom_bnd0:zoom_bnd1], MR.I_drop[0][zoom_bnd0:zoom_bnd1],linewidth=1, alpha=0.7, color=cmap[2*ii+1])
                ax.plot(1E3*eimlam[zoom_bnd0:zoom_bnd1], MR.I_drop[-2][zoom_bnd0:zoom_bnd1],linewidth=1, alpha=0.7, color=cmap[2*ii]) # , label="{}".format(ii)

            # I_drop_max = [max(l1, l2) for l1, l2 in zip(MR.I_drop[0][:zoom_bnd], MR.I_drop[1][:zoom_bnd])]
            # I_drop_max = np.asarray(I_drop_max)
            # print("max:{}\nmin:{}".format(I_drop_max.max(), I_drop_max.min()))
            # ax.plot(1E3*eimlam[:zoom_bnd],I_drop_max,linewidth=1, color=cmap[2*ii+1])
            Pdrop=np.concatenate((Pdrop,np.asarray([MR.I_drop.T])),axis=0)      # temp X wavelength_resolution X voltage_resolution
            # n_ps.append(g.n_ps)
            # alpha_T_Si.append(MR.alpha_T_Si)

        self.drop_get_channel(Pdrop, eimlam)

        h5data={"voltage":g.vmm,"radius":radius_list,"Pdrop":Pdrop}
        h5save(h5data,"s_mrcluster")

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        ax.set_xlabel('Wavelength (nm)')
        ax.set_ylabel(r'$P_{drop}/P_{in}$')

        # plt.legend(loc="upper right",frameon=False)
        plt.legend(bbox_to_anchor=(0.9, 1.15), loc=0, ncol=3, mode="expand", borderaxespad=0., fontsize=18, frameon=False)
        plt.savefig("MR_WDM.pdf")

    def s_mrcluster_temp(self):
        # tempr_list=np.linspace(273,393,1E3)
        # radius_list=np.linspace(9.9325, 10, 14)
        tempr_list=np.linspace(273,393,5E2)
        # # tempr_list=np.linspace(253,330,1E2)
        # radius_list=np.linspace(34.945, 35, 4)
        # radius_list=np.linspace(34.945, 35.00, 5)
        # radius_list=np.linspace(35, 35.055, 5)
        # radius_list=np.linspace(25, 25.055, 5)
        radius_list=np.linspace(25, 25.058, 5)

        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"

        Pdrop=np.empty([0,len(radius_list),g.lam_num,len(g.vmm)+1])       # tempr X wavelength_resolution X voltage_resolution
        Pthru=np.empty([0,len(radius_list),g.lam_num,len(g.vmm)+1])       # tempr X wavelength_resolution X voltage_resolution
        fig = plt.figure(num=None, figsize=(10, 3), dpi=80, facecolor='w', edgecolor='k')
        ax = fig.add_subplot(111)

        for jj, tempr_temp in enumerate(tempr_list):
            g.tempr=tempr_temp
            call(["rm","./data/temp/EIM/"+namestr])
            Pdrop_temp=np.empty([0,g.lam_num,len(g.vmm)+1])       # tempr X wavelength_resolution X voltage_resolution ===> attention: g.vmm: the last one is bias!
            Pthru_temp=np.empty([0,g.lam_num,len(g.vmm)+1])       # tempr X wavelength_resolution X voltage_resolution ===> attention: g.vmm: the last one is bias!
            for ii,r_temp in enumerate(radius_list):
                g.Rmr=r_temp
                MR=MRClass()
                MR.switch()
                # MR.modulator()
                Pdrop_temp=np.concatenate((Pdrop_temp,np.asarray([MR.I_drop.T])),axis=0)      # radius X wavelength X voltage_resolution      @ specific
                Pthru_temp=np.concatenate((Pthru_temp,np.asarray([MR.I_drop.T])),axis=0)      # radius X wavelength X voltage_resolution      @ specific

                # eimlam=np.linspace(MR.eimlam_min,MR.eimlam_max,MR.eimlam_num)+g.lam_shift * 1.E-3
                # ax.plot(1E3*eimlam,MR.I_drop[0],label="%d um, %d V"%(g.Rmr,g.vmm[0]),linewidth=3,color=cmap[2*ii])
                # ax.plot(1E3*eimlam,MR.I_drop[1],label="%d um, %d V"%(g.Rmr,g.vmm[1]),linewidth=3,color=cmap[2*ii+1])

            Pdrop=np.concatenate((Pdrop,np.asarray([Pdrop_temp])),axis=0)      # tempr X radius X wavelength X voltage_resolution      @ specific
            Pthru=np.concatenate((Pthru,np.asarray([Pthru_temp])),axis=0)      # tempr X radius X wavelength X voltage_resolution      @ specific

        g.vmm.append(g.vinit)
        eimlam=np.linspace(MR.eimlam_min,MR.eimlam_max,MR.eimlam_num)+g.lam_shift * 1.E-3
        h5data={"tempr":tempr_list,"radius":radius_list,"voltage":g.vmm, "lambda":eimlam, "Pdrop":Pdrop, "Pthru":Pthru}
        h5save(h5data,"s_mrcluster_temp")

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        eimlam=np.linspace(MR.eimlam_min,MR.eimlam_max,MR.eimlam_num)+g.lam_shift * 1.E-3
        for ii,r_temp in enumerate(radius_list):                 # PL[radius, tempr, wavelength, voltage]
            for jj,lam_temp in enumerate(eimlam):
                # ax.plot(tempr_list,Pdrop[:,ii,jj,0],label="%d um, %d V @ %d nm"%(radius_list[ii],g.vmm[0], 1E3*eimlam[jj]),linewidth=3 ,color=cmap[ii*2*len(eimlam)+2*jj])
                # ax.plot(tempr_list,Pdrop[:,ii,jj,-2],label="%d um, %d V @ %d nm"%(radius_list[ii],g.vmm[-1], 1E3*eimlam[jj]),linewidth=3 ,color=cmap[ii*2*len(eimlam)+2*jj+1])
                ax.plot(tempr_list,Pdrop[:,ii,jj,0],linewidth=3 ,color=cmap[ii*2*len(eimlam)+2*jj])
                ax.plot(tempr_list,Pdrop[:,ii,jj,-2],linewidth=3 ,color=cmap[ii*2*len(eimlam)+2*jj+1])

        ax.set_xlabel('Temperature (K)')
        ax.set_ylabel(r'$P_{drop}$ / $P_{in}$')
        plt.legend(loc="upper right",frameon=False)
        # plt.show()
        plt.savefig("s_tempr_WDM.pdf")

if __name__=="__main__":
    DSE=MR_Study()
