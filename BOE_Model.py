#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        BOE_Model.py 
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
import time
import Global_Var as g

from lib_O.MR_Model import MRClass
from lib_O.MZI_Model import MZIClass
#TODO: 1.Bending Loss;

#BOE: Basic Optical Element
class _BOEClassMR(MRClass):
    def __init__(self):
        self.MR=MRClass()

class _BOEClassMZI(MZIClass):
    def __init__(self):
        self.MZI=MZIClass()

BOEClass = _BOEClassMR if g.odevtype == "MR" else _BOEClassMZI

# class BOEClass(MRClass,MZIClass):
#     def __init__(self):
#         # start_time=time.time()
#         if odevtype == "MR":
#             # CouplerClass()
#             self.MR=MRClass()
#             self.MR.switch()
#         elif odevtype == "MZI":
#             self.MZ=MZIClass()
#             self.MZ.switch()

# test-bench
if __name__ == '__main__':
    print('\n********************* Optical Middle Result *******************\n')
    BOE=BOEClass()
    print('\n************************ Simulation End ***********************\n')
