#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        BEE_Model.py 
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
from schematic import BOSIM_schematic
import Global_Var as g
from lib_E.PN_Model import PNClass
from lib_E.PIN_Model import PINClass
from lib_E.MOS_Model import MOSClass
# g.init()

#BEE: Basic Electrical Element
class _BEEClassPN(PNClass):
    def __init__(self):
        self.PN = PNClass.__init__(self)

class _BEEClassPIN(PINClass):
    def __init__(self):
        self.PIN = PINClass.__init__(self)

class _BEEClassMOS(MOSClass):
    def __init__(self):
        self.MOS = MOSClass.__init__(self)

if g.edevtype == "PN":
    BEEClass = _BEEClassPN
elif g.edevtype == "PIN":
    BEEClass = _BEEClassPIN
elif g.edevtype == "MOS":
    BEEClass = _BEEClassMOS

# test-bench
if __name__ == '__main__':
    print('\n******************* Electrical Middle Result ******************\n')
    # # PN=PNClass()
    # # PN.CalVoltJunction()
    # # PN.Delay()
    # # PN.Power()
    # # m,n=PN.TransferIndex()

    # BEE.Delay()
    # BEE.Power()
    # BEE.TransferIndex()
    BEE=BEEClass()

    print('\n************************ Simulation End ***********************\n')
