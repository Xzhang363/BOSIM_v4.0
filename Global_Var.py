#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        Global_Var.py 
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
import os
from Global_dict import dict

import re

def isnotebook():
    try:
        shell = get_ipython().__class__.__name__
        if shell == 'ZMQInteractiveShell':
            return True   # Jupyter notebook or qtconsole
        elif shell == 'TerminalInteractiveShell':
            return False  # Terminal running IPython
        else:
            return False  # Other type (?)
    except NameError:
        return False      # Probably standard Python interpreter

def Terminal_Print(*args):
    if len(args) == 4 :
            print('{:30} {:10} {:10}'.format(args[0],args[1],args[2]))
    else:
        if args[-1] == "in":
            if isinstance(args[2],list):
                print('{:30} {:10} '.format(args[0],args[1])+str(args[2])+' {:10}'.format(args[3]))
            else:
                print('{:30} {:10} {:10} {:10}'.format(args[0],args[1],args[2],args[3]))
            # {:10} {:10}
        else:       #out
            print('{:30} {:10} {:8.3e}   {:10}'.format(args[0],args[1],args[2],args[3]))

def FileShowArgs(inputlines):
    print('{:30} {:10} {:10} {:10}'.format("CONFIGURATION NAME","CODE NAME","VALUE","UNIT"))
    print('{:30} {:10} {:10} {:10}'.format("------------------","---------","-----","----"))
    for ii in range(1,len(inputlines)):
        try:
            if inputlines[ii][:2] == "//" :
                continue
            readdata=inputlines[ii].split(":")
            if re.search(r'\[.+\]',readdata[1]):     # array
                rdataarr_s=re.search(r'\[.+\]',readdata[1]).group(0)
                rdataarr_s=re.sub(r' |\[|\]','',rdataarr_s)
                rdata=[]
                for dd in re.split(',',rdataarr_s):
                    try:
                        rdata.append(float(dd))
                    except:
                        rdata.append(dd)
                runit=""
            elif re.search(r'\{.+\}',readdata[1]):     # array
                rdataarr_s=re.search(r'\{.+\}',readdata[1]).group(0)
                rdataarr_s=re.sub(r' |\{|\}','',rdataarr_s)
                dd_ls=re.split(',',rdataarr_s)
                rdata=np.linspace(float(dd_ls[0]),float(dd_ls[1]),int(dd_ls[2])).tolist()
                runit=""
            else:
                rdata_s=readdata[1].split()     # value unit or just value
                if len(rdata_s) == 1:
                    rdata=rdata_s[0]
                    runit=""
                else:
                    rdata=rdata_s[0]
                    runit=rdata_s[1]

            try:
                Terminal_Print(readdata[0],dict[readdata[0]],rdata,runit,"in")
            except:
                Terminal_Print(readdata[0],dict[readdata[0]],rdata,"in");
        except:
            continue

def FileInput(inputlines):
    for ii in range(1,len(inputlines)):
        try:
            if inputlines[ii][:2] == "//" :
                continue
            readdata=inputlines[ii].split(":")
            if re.search(r'\[.+\]',readdata[1]):     # array
                rdataarr_s=re.search(r'\[.+\]',readdata[1]).group(0)
                rdataarr_s=re.sub(r' |\[|\]','',rdataarr_s)
                rdata=[]
                for dd in re.split(',',rdataarr_s):
                    try:
                        rdata.append(float(dd))
                    except:
                        rdata.append(dd)
                runit=""
            elif re.search(r'\{.+\}',readdata[1]):     # array
                rdataarr_s=re.search(r'\{.+\}',readdata[1]).group(0)
                rdataarr_s=re.sub(r' |\{|\}','',rdataarr_s)
                dd_ls=re.split(',',rdataarr_s)
                rdata=np.linspace(float(dd_ls[0]),float(dd_ls[1]),int(dd_ls[2])).tolist()
                runit=""
            else:
                rdata_s=readdata[1].split()     # value unit or just value
                if len(rdata_s) == 1:
                    rdata=rdata_s[0]
                    runit=""
                else:
                    rdata=rdata_s[0]
                    runit=rdata_s[1]
            try:
                globals()[dict[readdata[0]]]=float(rdata)
            except:
                globals()[dict[readdata[0]]]=rdata      # string or array
        except:
            continue

def printprofile():
    # ==============Electiral Part ==============
    print('\n********************** Electrical Device **********************\n')
    electrical_device_file=open("data/temp/"+efile,"r")
    lines=electrical_device_file.readlines()
    FileShowArgs(lines)
    electrical_device_file.close()

    # ==============Optical Part ==============
    print('\n************************ Optical Device ***********************\n')
    # optical_device_file=open("data/o-device-MR.config","r")
    optical_device_file=open("data/temp/"+ofile,"r")
    lines=optical_device_file.readlines()
    FileShowArgs(lines)
    optical_device_file.close()


def init():
    bosimfile=open("data/temp/BOSIM.config","r")
    lines=bosimfile.readlines()
    for ii in range(0,len(lines)):
        try:
            readdata=lines[ii].split(":")
            rdata=readdata[1].split()     # value unit or just value

            if readdata[0] == "Optical":
                globals()['ofile']=rdata[0]
            elif readdata[0] == "Electrical":
                globals()['efile']=rdata[0]
            elif readdata[0] == "EIM_regenerate":
                rdata=readdata[1].split()     # value unit or just value
                if rdata[0]=="yes":
                    flag_eim=True
                else:
                    flag_eim=False
            elif readdata[0] == "Analysis State":
                globals()['analysisstate']=rdata[0]
            elif readdata[0] == "Middle Fig":
                globals()['middlefigflag']=rdata[0]
        except:
            continue            # empty

    # ==============Electiral Part ==============
    electrical_device_file=open("data/temp/"+efile,"r")
    lines=electrical_device_file.readlines()
    FileInput(lines)
    electrical_device_file.close()

    # ==============Optical Part ==============
    optical_device_file=open("data/temp/"+ofile,"r")
    lines=optical_device_file.readlines()
    FileInput(lines)
    optical_device_file.close()

    # ==============Path Detector==============
    simpath="./data/temp/"
    if not os.path.isdir(simpath+"output"):
        os.makedirs(simpath+"output")

    if not os.path.isdir(simpath+"EIM"):
        os.makedirs(simpath+"EIM")

    if couplertype=="MMI" and not os.path.isdir(simpath+"MMI"):
        os.makedirs(simpath+"MMI")

    global lam_num
    lam_num=int(np.round(lam_num))
    global lam_range
    lam_range=[lam_min,lam_max]
    global lam
    lam = np.linspace(lam_min, lam_max, lam_num)
    global tsweepnum
    tsweepnum=int(np.round(tsweepnum))

    if 'alpha_absorp' not in globals():
        global alpha_absorp
        alpha_absorp=1

    if 'alpha_wd' not in globals():
        global alpha_wd
        alpha_wd=1

    if 'lam_shift' not in globals():
        global lam_shift
        lam_shift=0

    if 'n_ps' in globals():
        global n_ps0
        n_ps0=n_ps

    if 'n_sub' in globals():
        global n_sub0
        n_sub0=n_sub

    if 'n_clad' in globals():
        global n_clad0
        n_clad0=n_clad

    if 'notebook' not in globals():
        global isjupyter
        isjupyter=isnotebook()

    global Vt
    Vt=k_sem*tempr/q_elec       # kT/q

    # =====================
    # Eyediagram defaults
    # =====================
    if 'eyeperiodnum' not in globals():
        global eyeperiodnum
        eyeperiodnum = 3
    if 'eyepointloc' not in globals():
        global eyepointloc
        eyepointloc = 0.35
    if 'eyecolor' not in globals():
        global eyecolor
        eyecolor = 'C2'
    if 'eyescale' not in globals():
        global eyescale
        eyescale = 20
    if 'eyeyaxisprofile' not in globals():
        global eyeyaxisprofile
        eyeyaxisprofile = [-0.2, 1.0, 8.0]

if __name__=="__main__":
    init()
