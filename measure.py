#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        measure.py 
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

import matplotlib.pyplot as plt

import inspect
import re
import numpy as np

import os
import os.path
import socket
import shutil
# import os.rename
import tarfile

import glob
import Global_Var as g

# ======================
# MarkerType
# ======================
# Maker_Discrete=','    # pixel
Marker_Discrete='.'     # point
Marker_KeyPoint1='ro'   # point
Marker_KeyPoint2='yo'   # point
Marker_Continue='-'     # point

# ======================
# Test
# ======================
def pointfind(y,yval):
    index=[]

    if y[0]==yval:
        yflag=0
        index.append(0)
    elif y[0]>yval:
        yflag=1
    else:
        yflag=-1

    for ii in range(1,len(y)):
        if y[ii] == yval:
            yflag=0
            index.append(ii)
        elif y[ii] > yval:
            if yflag==-1:
                if y[ii]-yval>yval-y[ii-1]:
                    index.append(ii-1)
                else:
                    index.append(ii)
            yflag=1
        else:   # y[ii] < yval
            if yflag==1:
                if yval-y[ii]>y[ii-1]-yval:
                    index.append(ii-1)
                else:
                    index.append(ii)
            yflag=-1
    return index

def thresholdpoint(y,ymin,ymax):    # 0.1, 0.9 as risetime and fall time
    yth_low=0.1*(ymax-ymin)+ymin
    yth_high=ymax-0.1*(ymax-ymin)
    low_ii=pointfind(y,yth_low)
    high_ii=pointfind(y,yth_high)
    return low_ii,high_ii

def mshow(x,viewlen):      # viewlen list: dimension ; 0 center, 1 left, 2 right
    if viewlen[1]==0:
        if viewlen[2]==0:
            cent=int(len(x[:])/2)
            return x[cent-viewlen[0]:cent+viewlen[0]]
        elif viewlen[2]==1:
            return x[:viewlen[0]]
        elif viewlen[2]==2:
            return x[-viewlen[0]:]
    elif viewlen[1]==1:
        if viewlen[2]==0:
            cent=int(len(x[0])/2)
            return x[:,cent-viewlen[0]:cent+viewlen[0]]
        elif viewlen[2]==1:
            return x[:,:viewlen[0]]
        elif viewlen[2]==2:
            return x[:,-viewlen[0]:]
    elif viewlen[1]==2:
        if viewlen[2]==0:
            cent=int(len(x[0,0])/2)
            return x[:,:,cent-viewlen[0]:cent+viewlen[0]]
        elif viewlen[2]==1:
            return x[:,:,:viewlen[0]]
        elif viewlen[2]==2:
            return x[:,:,-viewlen[0]:]
    return

def average(y):    # 0.1, 0.9 as risetime and fall time
    return 1.*sum(y)/len(y)

def risefalltime(low_ii,high_ii):    # 0.1, 0.9 as risetime and fall time
    lowtuple=list(zip(low_ii,[-1]*len(low_ii)))
    hightuple=list(zip(high_ii,[1]*len(high_ii)))

    iituple=sorted(lowtuple+hightuple)

    # print(iituple)
    a,b=zip(*iituple)

    triseindex=[]
    tfallindex=[]
    for ii in range(0,len(b)-1):
        if b[ii]==-1:
            if b[ii+1]==1:
                triseindex.append([a[ii],a[ii+1]])
        else:
            if b[ii+1]==-1:
                tfallindex.append([a[ii],a[ii+1]])
    return triseindex, tfallindex


def plot_eyediagram_std(y,**kwargs):          # standard eye diagram
    from eyediagram.eyediagram.mpl import eyediagram
    from colormap.colors import Colormap
    T_num=int(g.tsweepnum)
    samples_per_symbol = int(T_num*g.eyeperiodnum)          # *g.t_cycle/(10*g.eyescale))
    cmap = Colormap().cmap_linear('#F56627', 'yellow','#FFF339')        # orange, yellow
    
    # 减少噪声水平，避免眼图空白问题
    noise_level = 0.03  # 原来是0.03，现在减少到0.001
    noise = noise_level * np.random.randn(len(y))
    
    # 创建紧凑的图形，完全控制布局
    plt.figure(figsize=(8, 2))  # 进一步减少高度到2英寸
    
    # print(len(y), samples_per_symbol, int(g.eyepointloc*samples_per_symbol))
    ax=eyediagram(y + noise, samples_per_symbol, offset=int(g.eyepointloc*samples_per_symbol), cmap=cmap)
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    ax.set_ylim(g.eyeyaxisprofile[0], g.eyeyaxisprofile[1])

    # xscale=(10*g.eyescale)/(g.eyeperiodnum*g.t_cycle)
    # xtick_arr=np.linspace(0,2*xscale,11)
    xtick_arr=np.linspace(0, 2, 11)
    ax.xaxis.set_ticks(xtick_arr)

    ax.yaxis.set_ticks(np.linspace(g.eyeyaxisprofile[0],g.eyeyaxisprofile[1],int(g.eyeyaxisprofile[2])))

    ax.axhline(y=-0.15, xmin=0.81, xmax=0.89,linewidth=6, color='#1f77b4')
    # ax.text(1.58*xscale,-0.27,"%d ps"%(g.eyescale),fontsize=15)
    # ax.text(1.58,-0.27,"%d ps"%(g.eyescale),fontsize=15)
    ax.text(1.58,-0.23,"%d ps"%(g.eyescale),fontsize=15)
    
    # ax.set_aspect('equal')
    ax.set_aspect('auto')
    
    # 极致紧凑布局 - 几乎没有边距
    plt.subplots_adjust(left=0.02, right=0.99, top=0.99, bottom=0.02)
    
    kwargs['title']="eyediagram"
    plotshow(**kwargs)


def plot_eyediagram(x,y,**kwargs):
    fig, ax= plt.subplots(1,figsize=(10,7))
    # kwds={"linetype":"-", "color":"C2"}
    # linewidth 2
    pointloc=int(g.tsweepnum*g.eyepointloc)
    T_num=int(g.tsweepnum)
    periodnum=int(g.eyeperiodnum)
    ax.set_ylim(g.eyeyaxisprofile[0],g.eyeyaxisprofile[1])

    # ax.set_xlim(-0.2,1.0)
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    for ii in range(1,int(g.num_cycle)-periodnum-1):        # the first period doesn't record
        # ax.plot(x[0:int(g.tsweepnum)*2],y[ii*int(g.tsweepnum)*2:(ii+1)*int(g.tsweepnum)*2],'.')
        ax.plot(x[T_num+pointloc: (periodnum+1)*T_num+pointloc],y[ii*T_num+pointloc:(ii+periodnum)*T_num+pointloc],g.eyecolor,marker=".",markersize=8)

    xtick_arr=np.arange(x[T_num+pointloc],x[T_num*(periodnum+1)+pointloc],g.eyescale)

    ax.xaxis.set_ticks(xtick_arr)
    ax.yaxis.set_ticks(np.linspace(g.eyeyaxisprofile[0],g.eyeyaxisprofile[1],int(g.eyeyaxisprofile[2])))
    ax.set_xlim(x[T_num+pointloc],x[T_num*(periodnum+1)+pointloc])

    # ax.grid(color='#c7c7c7', linestyle='-', linewidth=1)
    ax.grid(color='#7f7f7f', linestyle='-', linewidth=1)
    # ax.axhspan(0.25, 0.75, facecolor='0.5', alpha=0.5)
    # ax.axhline(y=0.5, xmin=xtick_arr[-3], xmax=xtick_arr[-2],linewidth=8, color='#1f77b4')

    ax.axhline(y=-0.07, xmin=1-2/len(xtick_arr), xmax=1-1/len(xtick_arr),linewidth=6, color='#1f77b4')
    ax.text(xtick_arr[-2],-0.15,"%d ps"%(g.eyescale),fontsize=25)

    # ax.text(0.88,0.05,"20 ps", \
           # verticalalignment='bottom', horizontalalignment='left', \
           # transform=ax.transAxes, fontsize=15)

    kwargs['fig']=fig
    plotshow(**kwargs)


def plot_risefall(x,y,ymin,ymax,**kwargs):
    # Sanitize inputs: flatten to 1D arrays to satisfy matplotlib
    x = np.asarray(x)
    y = np.asarray(y)
    if x.ndim > 1:
        x = x.reshape(-1)
    if y.ndim > 1:
        y = y.reshape(-1)
    if "fig" not in kwargs:
        fig, ax = plt.subplots(1,1, figsize=(24, 2))
        kwargs['fig']=fig
    else:
        fig = kwargs['fig']
        ax = plt.gca()

    [ylowii,yhighii]=thresholdpoint(y,ymin,ymax)
    xrs_ii,xf_ii=risefalltime(ylowii,yhighii)     # low, high
    
    # Check if we have valid rise/fall times
    if len(xrs_ii) == 0 or len(xf_ii) == 0:
        # Insufficient threshold crossings - just plot the waveform
        ax.plot(x,y,'-', label=f"Waveform (no edges: {len(xrs_ii)} rise, {len(xf_ii)} fall)")
        xrs = 0.0
        xf = 0.0
        print(f"Warning: Cannot detect rise/fall edges. Found {len(xrs_ii)} rise and {len(xf_ii)} fall edges.")
    else:
        xrs=x[xrs_ii[0][1]]-x[xrs_ii[0][0]]
        xf=x[xf_ii[0][1]]-x[xf_ii[0][0]]

        ax.plot(x,y,'-')
        # ax.text(x[xrs_ii],y[xrs_ii],Marker_KeyPoint1,label="$BW_1$ "+str("%.2f"%xrs)+"")
        # ax.text(x[xrs_ii],y[xrs_ii],Marker_KeyPoint1,label="$BW$ "+str("%.2f"%xrs)+"")

        if len(xrs_ii) == 1 and len(xf_ii) == 1:
            x_high=abs(x[xrs_ii[0][1]]-x[xf_ii[0][0]])
            x_low=abs(x[xrs_ii[0][0]]-x[xf_ii[0][1]])

            bw_text="$\Delta$high "+str("%.2f"%x_high) + " $\Delta$low "+str("%.2f"%x_low)
            ax.plot(x[xrs_ii],y[xrs_ii],Marker_KeyPoint1,label="$t_{rs}$ "+str("%.2f"%xrs)+" ps")
            ax.plot(x[xf_ii],y[xf_ii],Marker_KeyPoint2,label="$t_f$ "+str("%.2f"%xf)+" ps\n"+bw_text)
        # else:
            # print("cannot find two threshold")

    plotshow(**kwargs)
    return xrs, xf


def plot_ER(x,y,**kwargs):          # dB
    y_db=np.asarray([20*np.log10(yyy) for yyy in y])

    plt.plot(x,y_db,Marker_Discrete)

    ER_x=np.linspace(min(x),max(x),500)
    ER_y=(max(y_db)-3.0)*np.ones(500)
    plt.plot(ER_x,ER_y,Marker_Continue)

    # minimal point
    yii=pointfind(y_db,min(y_db))
    plt.plot(x[yii],y_db[yii],Marker_KeyPoint1,label="ER="+str("%.2f"%(max(y_db)-min(y_db))+"dB"))

    # baudrate point
    bdpoint=pointfind(y_db,max(y_db)-3.0)

    ii=0
    while y[bdpoint[ii]+1] < y[bdpoint[ii]-1]:          # bandwidth between _| and |_
        ii=ii+1

    try:
        bdwidth=1000.*(x[bdpoint[ii+1]]-x[bdpoint[ii]])     # may not have
        plt.plot(x[bdpoint],y_db[bdpoint],Marker_KeyPoint2,label="$BW_{3dB_p}$="+str("%.2f"%(bdwidth))+"nm")
    except:
        bdwidth=1000.*(x[bdpoint[0]]-x[bdpoint[1]])     # may not have
        plt.plot(x[bdpoint],y_db[bdpoint],Marker_KeyPoint2,label="$BW_{3dB_b}$="+str("%.2f"%(bdwidth))+"nm")
        # bdwidth=np.NaN

    # plt.plot(x[xf_ii],y[xf_ii],'yo',label="$t_f$ "+str("%.2f"%xf)+" ps")
    plotshow(**kwargs)

def plot_Intersection(x,y1,y2,*kwargs):         # x, y1, y2 must be numpy
    try:
        plt.plot(x,y1,Marker_Discrete,**kwargs[0])
        plt.plot(x,y2,Marker_Discrete,**kwargs[1])
    except:
        plt.plot(x,y1,Marker_Discrete)
        plt.plot(x,y2,Marker_Discrete)

    idx = np.argwhere(np.diff(np.sign(y2 - y1)) != 0).reshape(-1) + 0
    plt.plot(x[idx], y1[idx], Marker_KeyPoint1,label="("+str("%.2f"%x[idx])+","+str("%.2f"%y1[idx])+")")

    # plt.legend()
    # plt.savefig("MMI.jpg")
    plotshow(**kwargs[2])


def plotshow(**kwargs):
    if g.isjupyter:
        plt.show()
        return
    # Only show legend if there are labeled artists
    ax = plt.gca()
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        plt.legend(loc="lower left")

    filetype=".pdf"
    # filetype=".png"     # jpg not supported
    ii=1
    while True:
        outerfunc=inspect.getouterframes( inspect.currentframe() )[ii]
        outfilename=re.sub("^[\S,\s]+/|.py","",outerfunc.filename)

        if outfilename[0:6]=="plot3D":
            ii=ii + 1
        else:
            break

    if 'title' in kwargs:
        name=kwargs['title']
    else:
        name=outfilename + "_" +outerfunc.function

    # while os.path.isfile("data/temp/output/"+name):
        # name=re.sub(filetype,"-1"+filetype,name)
    filenum=len(glob.glob("data/temp/output/" + name + "*" + filetype))
    plt.savefig('data/temp/output/' + name + "_%04d" % filenum + filetype, bbox_inches='tight')      # 启用tight边距设置
    if 'fig' in kwargs:
        plt.close(kwargs['fig'])
    return
    # plt.clf()
    # plt.cla()
    # plt.close(fig)

def find_nearest(array,value):      # array should be numpy array, not list
    idx = (np.abs(array-value)).argmin()
    return idx,array[idx]

def fig2tar(name):     # compress result image
    hostname=socket.gethostname()
    tarname=hostname+"-"+name
    outputpath = r'./data/temp/output/'

    tarname=checkname(tarname,"",outputpath,1)
    os.makedirs(outputpath+tarname) # folder name

    for file in glob.glob(outputpath+'*.png') or glob.glob(outputpath+'*.jpg') or glob.glob(outputpath+'*.pdf'):
        shutil.move(file,outputpath+tarname+"/")
    if os.listdir(outputpath+tarname+"/")==[]:      # check folder empty
        shutil.rmtree(outputpath+tarname)
    else:
        tar = tarfile.open(outputpath+tarname+".tar.gz", "w:gz")
        tar.add(outputpath+tarname,arcname=os.path.basename(outputpath+tarname))
        tar.close()
        shutil.rmtree(outputpath+tarname)
    return

def checkname(name,filetype,path,redundancy=3):     # check name, last is number
    filenum=len(glob.glob(path+name+"*"+filetype))
    format="%0"+"%d"%redundancy+"d"
    newname=name+"_"+format%filenum
    return newname

# https://en.wikipedia.org/wiki/Pseudorandom_binary_sequence
def prbs7(num):     # pseudorandom binary sequence
    a = 0b1011001        # init seed, shift register number, left one output, right one input
    i=0
    prbs7_arr=[]
    while True:
        newbit = (((a >> 6) ^ (a >> 5)) & 1)
        a = ((a << 1) | newbit) & 0x7f
        # print("{0:b}".format(newbit),end='')
        prbs7_arr.append(newbit)
        i=i+1
        if i>=num:
            break
    return prbs7_arr

def prbs23(num):     # pseudorandom binary sequence
    a= 0x3a6935
    i=0
    prbs7_arr=[]
    while True:
        newbit = (((a >> 22) ^ (a >> 17)) & 1)
        a = ((a << 1) | newbit) & 0x7fffff
        # print("{0:b}".format(newbit),end='')
        prbs7_arr.append(newbit)
        i=i+1
        if i>=num:
            break
    return prbs7_arr

if __name__ == '__main__':
    # prbs7(30)
    arr=prbs23(100)
    plot_eyediagram_std(arr)
