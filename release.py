#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        release.py 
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
import zipfile

# avoidls=["version", "test", "bck"]
pubfile=["py", "config", "cpp", "c", "h", "ipynb"]

def zip(src, dst):
    zf = zipfile.ZipFile("%s.zip" % (dst), "w", zipfile.ZIP_DEFLATED)
    abs_src = os.path.abspath(src)

    zf.write("COPYRIGHT", "COPYRIGHT")
    zf.write("../manual/BOSIMManual.pdf", "BOSIMManual_v3.pdf")
    for dirname, subdirs, files in os.walk(src):
        for filename in files:
            absname = os.path.abspath(os.path.join(dirname, filename))
            arcname = absname[len(abs_src) + 1:]
            typename = filename.split(".")[-1]

            if arcname.find("version") != -1 or \
                arcname.find("test") != -1:
                continue
            if arcname.find("Eigen") != -1 or filename == "wpneim-p.exe":
                print('zipping %s as %s' % (os.path.join(dirname, filename), arcname))
                zf.write(absname, arcname)
                continue
            if typename in pubfile or filename == "Makefile":
                if typename == "config":
                    if arcname.find("Intel-2018/") == -1:
                        continue
                elif typename == "Makefile":
                    if arcname.find("data/") != -1:
                        continue
                print('zipping %s as %s' % (os.path.join(dirname, filename), arcname))
                zf.write(absname, arcname)

    zf.close()
    return zf

if __name__ == '__main__':
    zip(".", "BOSIM_v3.0")
