import os
import datetime
import numpy as np
import re
import sys

year = sys.argv[1]
mon  = sys.argv[2]
day  = sys.argv[3]
dir0 = sys.argv[4]

# Change working directory
os.chdir(dir0)

print("pwd:", os.getcwd())

# Add current working directory to Python module search path
sys.path.insert(0, os.getcwd())

# Import params.py after changing directory
import params as pm

# import params as pm

def data_assim(yyyy,mm,dd): # new data assimilation function (2020/05/18)
    #print '%02d'%(nxt_day.day)
    parallels="%d"%(pm.para_nums()*pm.cpu_nums())
    os.environ['OMP_NUM_THREADS']="1" #parallels
    #os.system("export $OMP_NUM_THREADS=%d"%(pm.para_nums()*pm.cpu_nums()))
    exp_dir="./" #pm.DA_dir()+"/out/"+pm.experiment()
    print (pm.ens_mem(pm.mode()))
    thisday=datetime.date(int(yyyy),int(mm),int(dd))
    nxt_day=thisday+datetime.timedelta(days=1)
    nyear=nxt_day.year
    nmon=nxt_day.month
    nday=nxt_day.day
    nxtyyyymmdd="%04d%02d%02d"%(nyear,nmon,nday)
    print (pm.DA_dir()+"/src/data_assim "+yyyy+mm+dd+" "+pm.mapname()+" "\
    +str(pm.patch_size())+" "+str(pm.ens_mem(pm.mode()))+" "+nxtyyyymmdd+" "+pm.CaMa_dir()\
    +" "+str(pm.thersold())+" "+exp_dir+" "+pm.DA_dir()+" "+pm.patch_dir()+" "\
    +str(pm.patch_name())+" "+pm.HydroWeb_dir()+" "+str(pm.rho())+" "+str(pm.sigma_b())\
    +" "+str(pm.conflag())+" "+(pm.calibrate()))
    #--------
    os.system(pm.DA_dir()+"/src/data_assim "+yyyy+mm+dd+" "+pm.mapname()+" "\
    +str(pm.patch_size())+" "+str(pm.ens_mem(pm.mode()))+" "+nxtyyyymmdd+" "+pm.CaMa_dir()\
    +" "+str(pm.thersold())+" "+exp_dir+" "+pm.DA_dir()+" "+pm.patch_dir()+" "\
    +str(pm.patch_name())+" "+pm.HydroWeb_dir()+" "+str(pm.rho())+" "+str(pm.sigma_b())\
    +" "+str(pm.conflag())+" "+(pm.calibrate()))
    return 0

data_assim(year, mon, day)