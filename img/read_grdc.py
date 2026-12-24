# usr/lib/python 

import numpy as np
import re
import shutil
import os
import datetime
import sys
#--
#os.system("ln -sf ../params.py params.py")
#shutil.copy("../gosh/params.py","params.py")
sys.path.append("../gosh")
import params_real as pm
#--
def get_grdc_loc(name,info = "a"):
  #--ask the river name and a or b
  # a - most downsream loc
  # b - all locations  
  grdc = pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"
  #grdc = "../data/grdc_loc.txt"
  f = open(grdc,"r")
  lines = f.readlines()
  f.close()
  
  station_loc = []
  x_list      = []
  y_list      = [] 
  #---
  for line in lines:
    line    = filter(None, re.split(" ",line))
    grdc_id = line[0]
    river   = line[1]
    station = line[2]
    d_info  = line[3]
    #--
    lon     = float(line[4])
    lat     = float(line[5])
    #--
    ix      = int(line[6])-1
    iy      = int(line[7])-1
    if name == river:
        if info == "a":
            if d_info=="a":
                station_loc.append(station)
                x_list.append(ix)
                y_list.append(iy)
        else:
            station_loc.append(station)
            x_list.append(ix)
            y_list.append(iy)
  
  return station_loc,x_list,y_list
#------------
def get_grdc_loc_dic(name,info = "a"):
  #--aske the river name and a or b
  # a - most downsream loc
  # b - all locations  
  grdc = pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"
  #grdc = pm.CaMa_dir() + "/map/glb_15min/grdc_loc.txt"
  #grdc = "../data/grdc_loc.txt"
  f = open(grdc,"r")
  lines = f.readlines()
  f.close()
  
  station_loc = {}
#  print station_loc 
  for line in lines:
    line    = filter(None, re.split(" ",line))
    grdc_id = line[0]
    river   = line[1]
    station = line[2]
    d_info  = line[3]
    station_loc[station] = ()
    #--
    lon     = float(line[4])
    lat     = float(line[5])
    #--
    ix      = int(line[6])-1
    iy      = int(line[7])-1
    if info == d_info and info == "a":
      station_loc[station] = (ix,iy)
    else:
      station_loc[station] = (ix,iy)
  
#  print station_loc   
  return station_loc   

#----
def grdc_river_name(fname=pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"):
    # get river names
    # grdc = pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"
    #grdc = pm.CaMa_dir() + "/map/glb_15min/grdc_loc.txt"
    #grdc = "../data/grdc_loc.txt"
    f = open(fname,"r")
    lines = f.readlines()
    f.close()

    rivername =  []

    for line in lines:
      line    = filter(None, re.split(" ",line))
      grdc_id = line[0]
      river   = line[1]
      d_info  = line[3]
      if d_info == "a":
        rivername.append(river)

    return rivername
#--
def get_grdc_loc_latlon(name,info = "a"):
  #--aske the river name and a or b
  # a - most downsream loc
  # b - all locations  
  #grdc = pm.CaMa_dir() + "/map/glb_15min/grdc_loc.txt"
  #grdc = "../data/grdc_loc.txt"
  grdc = pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"
  f = open(grdc,"r")
  lines = f.readlines()
  f.close()
  
  station_loc = []
  x_list      = []
  y_list      = [] 
  #---
  for line in lines:
    line    = filter(None, re.split(" ",line))
    grdc_id = line[0]
    river   = line[1]
    station = line[2]
    d_info  = line[3]
    #--
    lon     = float(line[4])
    lat     = float(line[5])
    #--
    ix      = int(line[6])-1
    iy      = int(line[7])-1
    if info == d_info and info == "a":
      station_loc.append(station)
      x_list.append(lon)
      y_list.append(lat)
    else:
      station_loc.append(station)
      x_list.append(lon)
      y_list.append(lat)
  
  return station_loc,x_list,y_list
#---
def get_id(name):
  #--get GRDC id
  #grdc = pm.CaMa_dir() + "/map/glb_15min/grdc_loc.txt"
  #grdc = "../data/grdc_loc.txt"
  grdc = pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"
  
  f = open(grdc,"r")
  lines = f.readlines()
  f.close()
  
  gid=-9999
  #---
  for line in lines:
    line    = filter(None, re.split(" ",line))
    grdc_id = int(line[0])
    river   = line[1]
    station = line[2]
    d_info  = line[3]
    #--
    
    if name == station:
      gid=grdc_id
    
  return gid
#--
def get_loc_v394(gid):
  #--ask the river name and a or b
  # a - most downsream loc
  # b - all locations  
  #grdc = pm.CaMa_dir() + "/map/glb_15min/grdc_loc.txt"
  #grdc = "../data/GRDC_alloc.txt"
  grdc = pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"
  #----
  f = open(grdc,"r")
  lines = f.readlines()
  f.close()
  ix=0
  iy=0
  gid=int(gid)
  #---
  for line in lines[1::]:
    line    = filter(None, re.split(" ",line))
    grdc_id = int(line[0])
    u_info  = line[7]
    
    #--
    if gid==grdc_id:
      #print "get_loc_v394", grdc_id 
      ix      = int(line[8])-1
      iy      = int(line[9])-1
  
  return ix,iy
#--
def get_grdc_loc_v396(name,fname="/storage/revelnil/CaMa-Flood_v4/map/glb_15min/GRDC_alloc.txt"):
  #--ask the river name and a or b
  #  all locations
  #grdc = pm.CaMa_dir() + "/map/glb_15min/grdc_loc.txt"
  # grdc = pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"
  f = open(fname,"r")
  lines = f.readlines()
  f.close()
  #--
  id_list     = []
  station_loc = []
  x_list      = []
  y_list      = []
  #---
  for line in lines[1::]:
    #print line
    line    = list(filter(None, re.split(" ", line)))
    #print line
    grdc_id = line[0]
    river   = line[1].strip()
    station = grdc_id #line[2].strip()
    ix      = int(line[8])-1
    iy      = int(line[9])-1
    area    = float(line[5])
    ix2     = int(line[10])
    #print river
    # if ix2 != -9999:
    #     continue
    # if river == name:
    if area > 2000000.0:
        id_list.append(grdc_id)
        station_loc.append(station)
        x_list.append(ix)
        y_list.append(iy)

  return id_list,station_loc,x_list,y_list
#------------
#--
def get_grdc_latlon_v396(name):
  #--ask the river name and a or b
  #  all locations
  #grdc = pm.CaMa_dir() + "/map/glb_15min/grdc_loc.txt"
  grdc = pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"
  f = open(grdc,"r")
  lines = f.readlines()
  f.close()
  #--
  id_list     = []
  station_loc = []
  x_list      = []
  y_list      = []
  lons        = []
  lats        = []
  #---
  for line in lines[1::]:
    #print line
    line    = list(filter(None, re.split(";", line)))
    #print line
    grdc_id = line[0]
    river   = line[1].strip()
    station = line[2].strip()
    ix      = int(line[3])-1
    iy      = int(line[4])-1
    ix2     = int(line[5])
    #print river
    if ix2 != -9999:
        continue
    if river == name:
        id_list.append(grdc_id)
        station_loc.append(station)
        x_list.append(ix)
        y_list.append(iy)
        lons.append()

  return id_list,station_loc,x_list,y_list
#------------
def grdc_river_name_v396(fname=pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"):
  #grdc = pm.CaMa_dir() + "/map/glb_15min/grdc_loc.txt"
  # grdc = pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"
  f = open(fname,"r")
  lines = f.readlines()
  f.close()
  
  rivername =  []
  
  for line in lines[1::]:
    line    = filter(None, re.split(";",line))
    grdc_id = line[0]
    river   = line[1].strip()
    #d_info  = line[3]
    #if d_info == "a":
    if river not in rivername:
        rivername.append(river)

  return rivername
#--
def get_grdc_station_v396(name,fname="/cluster/data6/menaka/CaMa-Flood_v4/map/glb_15min/grdc_loc.txt"):
  #--ask the river name and a or b
  #  all locations
  #grdc = pm.CaMa_dir() + "/map/glb_15min/grdc_loc.txt"
  # grdc = pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"
  f = open(fname,"r")
  lines = f.readlines()
  f.close()

  station_loc = []
  x_list      = []
  y_list      = []
  #---
  for line in lines[1::]:
    #print line
    line    = filter(None, re.split(";",line))
    #print line
    grdc_id = line[0]
    river   = line[1].strip()
    station = line[2].strip()
    ix1     = int(line[9])-1
    iy1     = int(line[10])-1
    ix2     = int(line[11])
    #print river
    if ix2 != -9999:
        ix2 = ix2-1
    iy2     = int(line[12])
    if iy2 != -9999:
        iy2 = iy2-1
    if station == name:
        return ix1,iy1,ix2,iy2
#--
def get_grdc_id_v396(id,fname="/cluster/data6/menaka/CaMa-Flood_v4/map/glb_15min/grdc_loc.txt"):
  #--ask the river name and a or b
  #  all locations
  #grdc = pm.CaMa_dir() + "/map/glb_15min/grdc_loc.txt"
  # grdc = pm.CaMa_dir() + "/map/"+pm.mapname()+"/grdc_loc.txt"
  f = open(fname,"r")
  lines = f.readlines()
  f.close()

  station_loc = []
  x_list      = []
  y_list      = []
  #---
  for line in lines[1::]:
    #print line
    line    = list(filter(None, re.split(" ", line)))
    #print line
    grdc_id = line[0]
    river   = line[1].strip()
    station = line[2].strip()
    ix1     = int(line[8])-1
    iy1     = int(line[9])-1
    ix2     = int(line[10])
    #print river
    if ix2 != -9999:
        ix2 = ix2-1
    iy2     = int(line[11])
    if iy2 != -9999:
        iy2 = iy2-1
    if int(grdc_id) == int(id):
        return ix1,iy1,ix2,iy2
#------------
def grdc_dis(grdc_id,syear,eyear,smon=1,emon=12,sday=1,eday=31):
  start_dt=datetime.date(syear,smon,sday)
  last_dt=datetime.date(eyear,emon,eday)
  #--
  start=0
  last=(last_dt-start_dt).days + 1
  #iid=grdc_id()[name]
  #iid="%d"%(grdc_id)
  iid=grdc_id
  # read grdc q
  # grdc ="/cluster/data6/menaka/GRDC_2019/"+iid+"_Q_Day.Cmd.txt"
  # grdc ="/cluster/data7/menaka/GRDC_2021/"+iid+"_Q_Day.Cmd.txt" # updated GRDC 2021
  grdc ="/storage/tiwaria6/Data/Discharge_GRDC/RAW/All/"+iid+"_Q_Day.Cmd.txt" # mizu @ MSU
  if not os.path.exists(grdc):
      return np.ones([last],np.float32)*-9999.0
  else:
      with open(grdc,"r",encoding='utf-8', errors='replace') as f:
          lines = f.readlines()
      dis = {}
      for line in lines[37::]:
        line     = list(filter(None, re.split(";",line)))
        yyyymmdd = list(filter(None, re.split("-",line[0])))
        yyyy     = int(yyyymmdd[0])
        mm       = int(yyyymmdd[1])
        dd       = int(yyyymmdd[2])
        #---
        if start_dt <= datetime.date(yyyy,mm,dd) and last_dt  >= datetime.date(yyyy,mm,dd):
          # if float(line[2].strip()) == -999.0:
          if float(line[2])<=0.0: # updated
            dis[yyyy,mm,dd]=-9999.0
          else:
            dis[yyyy,mm,dd]=float(line[2].strip())
        elif last_dt  < datetime.date(yyyy,mm,dd):
          break
      #---
      start=0
      last=(last_dt-start_dt).days + 1
      Q=[]
      for day in np.arange(start,last):
        target_dt=start_dt+datetime.timedelta(days=int(day))
        if (target_dt.year,target_dt.month,target_dt.day) in dis.keys():
          Q.append(dis[target_dt.year,target_dt.month,target_dt.day])
        else:
          Q.append(-9999.0)
      return np.array(Q)
#--
