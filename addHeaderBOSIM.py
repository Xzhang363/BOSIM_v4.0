#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        addHeaderBOSIM.py 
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

import os
import glob
import headerutils as hd

bosim='./'

authors=[
    'Xuanqi Chen (HKUST),',
    'Jiang Xu (HKUST)']

pastmembers=[]

def dump(files, header, run=False):
    if run == False:
        print(header)
        for l in files:
            print(l)
    else:
        hd.addReplaceHeader(
            files,
            header,
            'headerutils.py'
        )

#============================================================

header = hd.createSoftwareHeader(
    'headerutils.py',
    [
        'Xuanqi Chen (HKUST)',
    ],
    'BOSIM Basic Optical Switch Integration Model',
    '3.0',
    [
        'Xuanqi Chen (HKUST), ',
        'Jiang Xu (HKUST)',
    ],
    pastmembers,
)

files  = glob.glob(bosim+'/*.py')
files  += glob.glob(bosim+'/lib_*/*.py')
files  += glob.glob(bosim+'/data/MR/*/*.config')
files  += glob.glob(bosim+'/data/MZ/*/*.config')
dump(files, header, True)

exit()
