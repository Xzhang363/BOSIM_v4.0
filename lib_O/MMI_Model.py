#/***************************************************************************************************
#* File Name:        MMI_Model.py 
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

import numpy as np
from numpy import pi
from functools import partial
import scipy.optimize as opt            # get zero-root of a function in a given range
import scipy.integrate as si            # calculate integrate of a function
import scipy
import os
from subprocess import call

import h5py

import Global_Var as g
from measure import plot_Intersection, plotshow, find_nearest

import matplotlib.pyplot as plt

namestr="MMI_"+str(g.lam_min)+"_"+str(g.lam_max)+"_"+str(g.lam_num)+".h5"

class MMIClass():
    def __init__(self):
        # if os.path.isfile("./data/temp/MMI/MMI-test.h5"):
        if os.path.isfile("./data/temp/MMI/"+namestr):
            h5f=h5py.File('./data/temp/MMI/'+namestr,'r')            # h5py
            self.length=h5f['MMIlength'][0]
            self.MMIOutput1=h5f['MMIOutput1'][:]
            self.MMIOutput2=h5f['MMIOutput2'][:]
            h5f.close()
            if len(g.lam) != len(self.MMIOutput1):
                MMICalFlag=True
            MMICalFlag=False
        else:
            MMICalFlag=True

        if MMICalFlag:
            self.lam0 = g.lam0
            self.alpha0 = g.alpha_wg0 # alpha0
            self.n1 = g.n_ps       # 3.47638
            self.nc = g.n_sub      # 1.444
            self.width_in, self.offset, self.width_MMI, self.thickness = g.width_MMI_wg, g.offset_MMI, g.width_MMI_cp, g.thickness_MMI

            self.k1 = 2 * pi * self.n1 / g.lam0
            self.kc = 2 * pi * self.nc / g.lam0

            neff_MMI, beta_MMI, beta_x_MMI = \
                FuncEIM_rect(self.lam0, self.width_MMI, self.thickness, self.n1, self.nc)

            self.length = self.FuncMMILen(beta_MMI)

            neff_wg, self.MMIOutput1, self.MMIOutput2 = self.TransmissionSpectrum()

            h5f=h5py.File('./data/temp/MMI/'+namestr,'w')
            h5f.create_dataset('MMIlength',data=[self.length])
            h5f.create_dataset('MMIOutput1',data=self.MMIOutput1)
            h5f.create_dataset('MMIOutput2',data=self.MMIOutput2)
            h5f.close()

        absOutput1=np.asarray([np.absolute(ii) for ii in self.MMIOutput1])
        absOutput2=np.asarray([np.absolute(ii) for ii in self.MMIOutput2])

        angOutput1=np.asarray([np.angle(ii,deg=True) for ii in self.MMIOutput1])
        angOutput2=np.asarray([np.angle(ii,deg=True) for ii in self.MMIOutput2])

        print("MMI Length:"+str(self.length) +" um")
        kwargs=[{'color':"C0",'label':"Port 1"},{'color':"C1",'label':"Port 2"},{'title':"MMI"}]

        # plot_Intersection(lam,absOutput1,absOutput2,*kwargs)
        if getattr(g, 'middlefigflag', 'no')=="yes":
            fig = plt.figure()
            ax = fig.add_subplot(111)
            ax.xaxis.set_tick_params(labelsize=12)
            ax.yaxis.set_tick_params(labelsize=12)

            ax.plot(g.lam,20*np.log10(absOutput1),label="Port 1")     # absoutput not power
            ax.plot(g.lam,20*np.log10(absOutput2),label="Port 2")
            ax.set_xlabel('Wavelength (um)', fontsize=12, fontweight='bold')
            ax.set_ylabel('Normalized Transmission (dB)', fontsize=12, fontweight='bold')
            plotshow(fig=fig,title="MMI-output")

            fig,ax=plt.subplots(1)
            ax.plot(g.lam,angOutput1,label="Port 1")
            ax.plot(g.lam,angOutput2,label="Port 2")
            plotshow(title="MMI-Angle",fig=fig)

#     def Estimate_Lpi(self):
        # neff_x_MMI = self.lam0 * self.beta_x_MMI / (2 * pi)
        # We = self.width_MMI + self.lam0 / pi / np.sqrt(neff_x_MMI ** 2 - self.nc ** 2)
        # L_pi_est = 2 * self.beta_x_MMI * We ** 2 / 3 / pi
        # return L_pi_est

    def FuncMMILen(self, beta_MMI):                 # Equ.(6) - Optical MMI based on self-imaging
        L_pi = pi / (beta_MMI[0] - beta_MMI[1])
        p = 1  # p can only be taken as odd!!!
        if g.type1_MMI=="2x2":
            L = 1.5 * p * L_pi
        elif g.type1_MMI=="2x1" or g.type1_MMI=="1x2":
            L=p*0.75*L_pi/2.              # center input, L=p/N*L_pi, N=2, 2 folded
        return L

    def CalMMIOut(self,lam,index):
        # EIM
        # print ("neff_in begin")
        # print ("widthin=",self.width_in)
        self.neff_in, self.beta_in, self.beta_x_in = \
            FuncEIM_rect(lam, self.width_in, self.thickness, self.n1, self.nc)
        try:
            self.neff_in= self.neff_in[0]       # xuanqi-test
        except:
            import pdb
            pdb.set_trace()

        self.neff_MMI, self.beta_MMI, self.beta_x_MMI = \
            FuncEIM_rect(lam, self.width_MMI, self.thickness, self.n1, self.nc)
        # print(self.neff_MMI, self.beta_MMI, self.beta_x_MMI )

        # self.beta_x_MMI = beta_x(lam, self.width_MMI, self.thickness, self.n1, self.nc)

        # self.neff_MMI=np.asarray(self.neff_MMI_a[index])
        # self.beta_MMI=2.*np.pi*self.neff_MMI/lam  # [2.*np.pi*x/lam for x in self.neff_MMI]
        # # self.beta_x_MMI=2.*np.pi*self.n1/lam
        # print(self.neff_MMI, self.beta_MMI, self.beta_x_MMI )

        self.ModeNum = len(self.neff_MMI)
        self.ky_in = np.sqrt(self.beta_x_in ** 2 - self.beta_in[0] ** 2)
        self.gamma_in = np.sqrt(self.beta_in[0] ** 2 - self.kc ** 2)

        self.ky_MMI = np.sqrt(self.beta_x_MMI ** 2 - self.beta_MMI ** 2)
        self.gamma_MMI = np.sqrt(self.beta_MMI ** 2 - self.kc ** 2)

        self.gamma_MMI = np.nan_to_num(self.gamma_MMI)          # TODO check later

        self.GetFieldDistribution()             # out: MMIFeild_base, base-feild
        self.FuncMMIOutCoefficient()            # out: OutWaveCoefficients

        self.MMIInField = partial(FuncSumField, self.InWaveCoefficients, self.MMIField_base)

        self.MMIOutField = partial(FuncSumField, self.OutWaveCoefficients, self.MMIField_base)
        self.MMIOutField.__doc__ = 'The field of MMI @ output'

        self.OutCoefficients1 = FuncModeCoefficientComplex(self.MMIOutField, self.OutField1)\
                                *np.exp(-self.alpha0*self.length)
        self.OutCoefficients2 = FuncModeCoefficientComplex(self.MMIOutField, self.OutField2)\
                                *np.exp(-self.alpha0*self.length)

        return self.neff_in, self.OutCoefficients1, self.OutCoefficients2

    def GetFieldDistribution(self):
        c0 = NomarlizePower(lambda y: abs(FieldFunc(y, self.width_in, self.offset, self.ky_in, self.gamma_in)) ** 2)
        self.c0 = c0
        if g.type1_MMI=="2x2":
            self.InField = partial(FieldFunc, width=self.width_in, offset=self.offset, ky=self.ky_in,
                                   gamma=self.gamma_in, m=0, c0=c0)
        elif g.type1_MMI=="2x1" or g.type1_MMI=="1x2" :
            self.InField = partial(FieldFunc, width=self.width_in, offset=0, ky=self.ky_in,
                                   gamma=self.gamma_in, m=0, c0=c0)
        else:
            print("Error:MMI Type is not correct")
            exit(-1)

        self.InField.__doc__ = 'Field in Input waveguide'

        self.OutField1 = partial(FieldFunc, width=self.width_in, offset=self.offset,
                                 ky=self.ky_in, gamma=self.gamma_in, m=0, c0=c0)
        self.OutField1.__doc__ = 'Field in Output waveguide 1 (+y)'
        self.OutField2 = partial(FieldFunc, width=self.width_in, offset=-self.offset,
                                 ky=self.ky_in, gamma=self.gamma_in, m=0, c0=c0)
        self.OutField2.__doc__ = 'Field in Output waveguide 2 (-y)'
        self.MMIField_base = []
        self.InWaveCoefficients = []
        for m in range(self.ModeNum):
            c0 = NomarlizePower(
                lambda y: abs(FieldFunc(y, self.width_MMI, 0, self.ky_MMI[m], self.gamma_MMI[m], m)) ** 2)
            temp = partial(FieldFunc, width=self.width_MMI, offset=0, ky=self.ky_MMI[m],
                           gamma=self.gamma_MMI[m], m=m, c0=c0)
            temp.__doc__ = str(m) + '-th mode in MMI'
            in_wave_coefficient = FuncModeCoefficient(self.InField, temp)
            self.MMIField_base.append(temp)
            self.InWaveCoefficients.append(in_wave_coefficient)

        # print the sum of all mode
        sumr=0
        for m in range(self.ModeNum):
            sumr+=si.quad(lambda y : self.InWaveCoefficients[m]*self.MMIField_base[m](y),-np.inf,np.inf)[0]
        # print("sum:",sumr)

    def FuncMMIOutCoefficient(self):
        delta_beta = self.beta_MMI[0] - self.beta_MMI[1]
        for i in range(2, len(self.beta_MMI)):
            self.beta_MMI[i] = self.beta_MMI[0] - i * (i + 2) * delta_beta / 3
        self.OutWaveCoefficients = self.InWaveCoefficients * np.exp(-1j * self.beta_MMI * self.length)

    def TransmissionSpectrum(self):
        Output1, Output2 = np.zeros(g.lam_num, dtype=complex), np.zeros(g.lam_num, dtype=complex)           # Output1, Upper WG, Output2 Lower WG
        # MMI = MMIClass(width0, offset, width, thickness, lam0, alpha0)
        neff_wg = np.zeros(g.lam_num)
        # mydbt=dbt.DebugTime_Class()
        # EIM_MMI() # TODO Later
        # self.neff_MMI_a=EIMdata_load()      # TODO Later

        [lam0ii,lam0_app]=find_nearest(g.lam,g.lam0)

        for index, item in enumerate(g.lam):
            self.CalMMIOut(item,index)            # 1.53973, 1.5974, 1.5975

            if index==lam0ii:
                self.wave_fig(index)            # not run everytime

            #print(MMI.neff_in)
            neff_wg[index] = self.neff_in           # neff_in is correct
            Output1[index] = self.OutCoefficients1
            Output2[index] = self.OutCoefficients2

            # Output1[index] = MMI.OutField1
            # Output2[index] = MMI.OutField2
            # mydbt.record()
            # DTime.record()

        print("neff_MMI:",self.neff_MMI)
        print("output1:",abs(Output1))
        print("output2:",abs(Output2))
        return neff_wg, Output1, Output2

    def wave_fig(self,index):
        ll=np.linspace(-3,3,int(1e3))

        # inside MMI
        fig, ax = plt.subplots(nrows=int(np.ceil(self.ModeNum/3.)), ncols=3)
        fig.tight_layout() # Or equivalently,  "plt.tight_layout()"

        for kk in range(0,self.ModeNum):
            zz=[abs(self.MMIOutField.args[1][kk](ii) * self.MMIOutField.args[0][kk]) for ii in ll]
            ax[int(kk/3)][kk%3].plot(ll,zz)

            zz=[self.MMIField_base[kk](ii) for ii in ll]
            ax[int(kk/3)][kk%3].plot(ll,zz)
            ax[int(kk/3)][kk%3].set_title('$c_{%d}$-%.3f'%(kk,abs(self.OutWaveCoefficients[kk])))

        plotshow(title="inside-%d"%index,fig=fig)

        # MMI - Input
        figw, axw = plt.subplots(nrows=2, ncols=2)
        figw.tight_layout() # Or equivalently,  "plt.tight_layout()"

        zz0=[self.InField(ii) for ii in ll]
        axw[0][0].plot(ll,zz0,linewidth=2,label="Port 1")
        axw[0][0].set_ylim([-0.1,1.8])
        axw[0][0].legend()


        # axw[0][0].set_title("lam-%.3f"%lam[index])
        axw[0][0].set_title("input wave")

        zz=[self.MMIInField(ii) for ii in ll]
        axw[0][1].plot(ll,zz,"C3",linewidth=2, label="y=0")
        axw[0][1].set_ylim([-0.1,1.8])
        axw[0][1].legend()


        i_in=complex_quad(lambda y: self.MMIInField(y)**2,-np.inf, +np.inf)
        # i_in=si.quad(lambda y: self.MMIInField(y),-np.inf, +np.inf)[0]

        insum=0
        for m in range(0,self.ModeNum):
            insum= insum+ self.InWaveCoefficients[m]**2
        # axw[0][1].set_title("input wave-%f-%f"%(np.sqrt(i_in),np.sqrt(insum)))
        # axw[0][1].set_title("input wave-%f"%(np.sqrt(i_in)))
        axw[0][1].set_title("MMI start wave")
        axw[0][1].set_ylim([-0.1,1.8])

        # MMI - Output
        zz=[abs(self.MMIOutField(ii)) for ii in ll]
        axw[1][0].plot(ll,zz,"C3",linewidth=2, label="y=$L_{MMI}$")
        # i_out=si.quad(lambda y: self.MMIOutField(y),-np.inf, +np.inf)[0]
        i_out=complex_quad(lambda y: abs(self.MMIOutField(y))**2,-np.inf, +np.inf)
        # axw[1][0].set_title("output wave-%f"%(np.sqrt(i_out)))
        axw[1][0].set_title("MMI end wave")
        axw[1][0].set_ylim([-0.1,1.8])
        axw[1][0].legend()
        # plt.show()

        zz1=[abs(self.OutCoefficients1)*self.OutField1(ii) for ii in ll]
        zz2=[abs(self.OutCoefficients2)*self.OutField2(ii) for ii in ll]
        axw[1][1].plot(ll,zz1,"C1",linewidth=2,label="Port 2")
        axw[1][1].plot(ll,zz2,"C0",linewidth=2,label="Port 3")
        axw[1][1].set_ylim([-0.1,1.8])

        # axw[1][1].set_title("inout%f-%f"%(np.sqrt(abs(self.OutCoefficients1**2)),np.sqrt(abs(self.OutCoefficients2**2))))
        axw[1][1].set_title("output wave")
        axw[1][1].legend()
        # figw.show()
        plotshow(title="MMI-inout%d"%index,fig=figw)

        plt.close('all')

def NomarlizePower(field_power_func, min=-np.inf, max=np.inf):
    c_inv, _ = np.sqrt(si.quad(field_power_func, min, max))
    return 1 / c_inv

def FieldFunc(y, width=0, offset=0, ky=0, gamma=0, m=0, c0=1):
    fai = m * pi / 2
    if y - offset <= width / 2 and -width / 2 <= y - offset:
        return c0 * np.cos(ky * (y - offset) - fai)
    elif y - offset > width / 2:
        return c0 * np.cos(ky * width / 2 - fai) * np.exp(-gamma * ((y - offset) - width / 2))
    else:
        return c0 * np.cos(ky * width / 2 + fai) * np.exp(gamma * ((y - offset) + width / 2))

def FuncSumField(coefficients, base_field, y):
    result = 0
    for item1, item2 in zip(coefficients, base_field):
        result = result + item1 * item2(y)      #item1=coefficents, item2=base_field
    return result

def complex_quad(func, x, y, **kwargs):
    def real_func(x):
        # scipy.real was removed; use numpy for forward compatibility
        return np.real(func(x))

    def imag_func(x):
        # scipy.imag was removed; use numpy for forward compatibility
        return np.imag(func(x))

    real_integral = si.quad(real_func, x, y, **kwargs)
    imag_integral = si.quad(imag_func, x, y, **kwargs)
    # print(real_integral[0],imag_integral[0],abs(real_integral[0] + 1j * imag_integral[0]))
    return real_integral[0] + 1j * imag_integral[0]

def FuncModeCoefficient(func1, func2, min=-np.inf, max=np.inf):
    # result, error = si.quad(lambda y: func1(y) * func2(y), min, max)/ np.sqrt(si.quad(lambda y: func2(y)**2, min, max))        # Error is at E-8 degree
    result, error = si.quad(lambda y: func1(y) * func2(y), min, max)      # Error is at E-8 degree, field mode intensity is 1, so no need to divide
    # print(error)
    return result

def FuncModeCoefficientComplex(func1, func2, min=-np.inf, max=np.inf):
    result = complex_quad(lambda y: func1(y).conj() * func2(y), min, max)
    return result

# 3D physical multimode waveguide : EIM; SIM(Spectral Index Method)
# neff_xy, beta_xy, beta_x

def beta_x(lam, width, thickness, n1, nc):            # EIM: Effective Index Method, BPM: Beam Propagation Method
    k1 = 2 * np.pi * n1 / lam
    Vx = 2 * np.pi / lam * thickness * np.sqrt((n1 ** 2 - nc ** 2))
    yx = opt.brentq(lambda hdx: np.tan(hdx / 2) - np.sqrt(Vx ** 2 - hdx ** 2) / hdx, 1e-6, min(np.pi, Vx))
    hx = yx / thickness
    beta_x = np.sqrt(k1 ** 2 - hx ** 2)
    return beta_x           # n1, x

def FuncEIM_rect(lam, width, thickness, n1, nc):            # EIM: Effective Index Method, BPM: Beam Propagation Method
    k1 = 2 * np.pi * n1 / lam
    Vx = 2 * np.pi / lam * thickness * np.sqrt((n1 ** 2 - nc ** 2))
    yx = opt.brentq(lambda hdx: np.tan(hdx / 2) - np.sqrt(Vx ** 2 - hdx ** 2) / hdx, 1e-6, min(np.pi, Vx))
    hx = yx / thickness
    beta_x = np.sqrt(k1 ** 2 - hx ** 2)

    neff_x = lam * beta_x / (2 * np.pi)
    Vy = 2 * np.pi / lam * width * np.sqrt((neff_x ** 2 - nc ** 2))
    beta_xy = np.array([])
    neff_xy = np.array([])

    m = 0
    # for m in range(0,int(Vy/np.pi)):
    while True:
        yy = opt.brentq(
            lambda hdy: np.tan(hdy / 2 - m * np.pi / 2) - np.sqrt((Vy ** 2 - hdy ** 2)) / hdy,
            m * np.pi + 1e-6, min((m + 1) * np.pi-1e-6, Vy), maxiter=100)

        m = m + 1
        if m * np.pi >= Vy: break
        hxy = yy / width
        beta_xy_i = np.sqrt(beta_x ** 2 - hxy ** 2)
        beta_xy = np.append(beta_xy, beta_xy_i)
        neff_xy = np.append(neff_xy, lam * beta_xy_i / (2 * np.pi))

    if m==1:        #m=0, actually, no transmission mode
        hxy = yy / width
        beta_xy_i = np.sqrt(beta_x ** 2 - hxy ** 2)
        beta_xy = np.append(beta_xy, beta_xy_i)
        neff_xy = np.append(neff_xy, lam * beta_xy_i / (2 * np.pi))
    # return np.array([ neff_xy[0]]), beta_xy, beta_x
    # return neff_xy[0:1], beta_xy, beta_x
    return neff_xy, beta_xy, beta_x             # beta_x => n1, beta_xy => neff_xy

def EIM_MMI():            # EIM: Effective Index Method, BPM: Beam Propagation Method
    if os.path.isfile("./data/temp/EIM/"+namestr):
        return
    f_psprofile=open("EIM/psprofile_temp.txt",'w')

    f_psprofile.write("ns\t"+str(g.n_sub)+"\n")
    f_psprofile.write("nf\t"+str(g.n_ps)+"\n")
    f_psprofile.write("nc\t"+str(g.n_clad)+"\n")
    f_psprofile.write("na\t"+str(g.n_ps)+" // min wavelength\n")
    f_psprofile.write("nab\t"+str(g.n_ps)+" // min wavelength\n")
    f_psprofile.write("nair\t"+str(1.0)+" // min wavelength\n")

    f_psprofile.write("w\t"+str(g.width_MMI_cp)+"\n")
    f_psprofile.write("h\t"+str(g.thickness_MMI)+"\n")
    f_psprofile.write("d\t"+str(g.thickness_MMI)+"\n")
    f_psprofile.write("hc\t"+str(g.h_clad_ps)+"\n")

    f_psprofile.write("lambda_min\t"+str(g.lam_min)+" // min wavelength\n")
    f_psprofile.write("lambda_max\t"+str(g.lam_max)+" // max wavelength\n")
    f_psprofile.write("lambda_SweepNum\t"+str(g.lam_num)+" // number\n")

    f_psprofile.close()

    call(["./EIM/mmieim.exe",'-i','./EIM/psprofile_temp.txt'])
    call(["mv",'output.txt','./data/temp/EIM/'+namestr])

def EIMdata_load():        # Effective Index method
    eimfile=open("./data/temp/EIM/"+namestr,"r")
    lines=eimfile.readlines()

    neff=[]
    readdata=lines[0][:-1].split(" ")
    # eimlam_min=float(readdata[0])
    # eimlam_max=float(readdata[1])
    eimlam_num=int(readdata[2])
    # eimlam=np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)
    for ii in range(1,1+eimlam_num):
        readdata=lines[ii][:-2].split(" ")
        neff.append([float(x) for x in readdata])
    return neff

#     lam             # lam_range at certain 'num' number
#     lam0 = 1.55     # Design central wavelength
#     width0 = 0.45   # input/output waveguide width
#     width = 3       # MMI coupler width
#     thickness = 0.22    # input/output waveguide thickness
#     offset = width / 4  # the distance between the center of MMI and the center of input/output waveguide
if __name__=="__main__":
    ''' Obtain MMI spectral '''
    MMI = MMIClass()
