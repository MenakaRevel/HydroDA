#!/bin/sh
#==========================================================
# CaMa-Flood sample go script (1) global 15min simulation
# -- Multi 1-year simulations (2000 spinup -> 2000 -> 2001)
# -- Daily runoff forcing (plain binary) at 1deg resolution
#
# (C) D.Yamazaki & E. Dutra  (U-Tokyo/FCUL)  Aug 2019
#
# Licensed under the Apache License, Version 2.0 (the "License");
#   You may not use this file except in compliance with the License.
#   You may obtain a copy of the License at: http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software distributed under the License is 
#  distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. 
# See the License for the specific language governing permissions and limitations under the License.
#==========================================================

#*** PBS setting when needed
#PBS -q E20
#PBS -l select=1:ncpus=20:mem=10gb
#PBS -j oe
#PBS -m ea
#PBS -V
#========
#edited by Menaka@IIS for SWOTDA 2019/11/05
#================================================
# input settings
yyyy=$1 # spinup year

acttype=$2 # open or true

ens_num=$3

CAMADIR=$4

cpunums=$5

runname=$6

EXP_DIR=$7

mapname=$8

cal=$9

opt=${10}
#================================================
orgDIR=`pwd`
# years,months,dates in arranged digit
ar_year=$yyyy
ar_month=12
ar_date=31
if [ "$acttype" = "true" ]; then
	ar_ens="T"$ens_num
elif [ "$acttype" = "open" ]; then
	ar_ens="C"$ens_num
else
	ar_ens="A"$ens_num
fi
#================================================
# (0) Basic Setting (for workstation)

#*** 0a. Set CaMa-Flood base directory
BASE=$CAMADIR                           #   CaMa-Flood directory
PWDD=${BASE}/etc/reservoir_operation

OUTBASE="${EXP_DIR}CaMa_out"            #   base for output => CaMa_out
INBASE="../../CaMa_in"                  #   base for input => CaMa_in

#*** 0b. Set dynamic library if needed
export IFORTLIB="/opt/intel/lib:/opt/intel/mkl/lib"
export HDF5LIB="/opt/local/hdf5/lib"
export DYLD_LIBRARY_PATH="${HDF5LIB}:${IFORTLIB}:${DYLD_LIBRARY_PATH}"

#*** 0c. OpenMP thread number
# cpunums=6
# echo "OMP_NUM_THREADS: $cpunums"
export OMP_NUM_THREADS=$cpunums         # OpenMP cpu num

#================================================
# (1) Experiment setting
# -- some non-default options can be modified in NAMELIST section 

#============================
#*** 1a. Experiment directory setting
EXP=$ar_year$ar_month$ar_date$ar_ens        # experiment name (output directory name)
RDIR=${OUTBASE}/${EXP}                      # directory to run CaMa-Flood
EXE="MAIN_cmf"                              # Execute file name
PROG=${BASE}/src/${EXE}                     # location of Fortran main program
NMLIST="./input_cmf.nam"                    # standard namelist
LOGOUT="./log_CaMa.txt"                     # standard log output


#============================
#*** 1b. Model physics option
DT=86400                                    # base DT (modified in physics loop by LADPSTP)
LADPSTP=".TRUE."                            # .TRUE. for adaptive time step
LPTHOUT=".FALSE."                           # .TRUE. to activate bifurcation flow, mainly for delta simulation
LDAMOUT=".FALSE."                           # .TRUE. to activate reservoir operation (under development)
LDAMYBY=".FALSE."                           # .TRUE. to use Year-By-Year dam activation scheme
LiVnorm=".FALSE."                           # .TRUE. to use Normal Volume as initial reservoir storage

if [ "$opt" = "bif" ] || [ "$opt" = "all" ]; then
     LPTHOUT=".TRUE."
fi
if [ "$opt" = "dam" ] || [ "$opt" = "all" ]; then
     LDAMOUT=".TRUE."
fi

#============================
#*** 1c. simulation time
YSTA=$yyyy                                  # start year ( from YSTA / Jan  1st _ 00:00)
YEND=$yyyy                                  # end   year (until YEND / Dec 31st _ 24:00)
SPINUP=0                                    # [0]: zero-storage start, [1]: from restart file
NSP=1                                       # spinup repeat time


#============================
#*** 1d. spinup setting

#* input restart file
LRESTART="" # see (3) set each year         # .TRUE. to use restart initial condition
CRESTSTO="" # see (3) set each year         # input restart file
LSTOONLY=".TRUE."                           # .TRUE. for storage only restart (for assimilation)

#* output restart file
CRESTDIR="./"                               # output restart file directory
CVNREST="restart"                           # output restart file prefix
LRESTCDF=".FALSE."                          # .TRUE. to use netCDF restart file
LRESTDBL=".FALSE."                          # .TRUE. for binary restart double precision, This is new !!
IFRQ_RST="0"                                # output restart frequency.
                                            # [0]: only at last time, [1,2,3,...,24] hourly restart, [30]: monthly restart
#============================
#*** 1e. river map & topography
FMAP="${BASE}/map/${mapname}"               # map directory

# Dam Parameter File
CDAMFILE="${FMAP}/dam_param.csv"            # dam parameter list

#----- for plain binary map input
#** basic topography
LMAPCDF=".FALSE."                           # .TRUE. for netCDF map
CNEXTXY="${FMAP}/nextxy.bin"                # downstream xy (river network map)
CGRAREA="${FMAP}/ctmare.bin"                # unit-catchment area   [m2]
CELEVTN="${FMAP}/elevtn.bin"                # channel top elevation [m]
CNXTDST="${FMAP}/nxtdst.bin"                # downstream distance   [m]
CRIVLEN="${FMAP}/rivlen.bin"                # channel length        [m]
CFLDHGT="${FMAP}/fldhgt.bin"                # floodplain elevation profile (height above 'elevtn') [m]

#** channel parameter
CRIVWTH="${FMAP}/rivwth_gwdlr.bin"          # channel width [m] (GWD-LR + filled with empirical)
CRIVHGT="${FMAP}/rivhgt.bin"                # channel depth [m] (empirical power-low)
if [ "$cal" = "yes" ]; then
  CRIVHGT="${FMAP}/rivhgt_Xudong.bin"       # channel depth [m] (Xudong et al., 2022)
elif [ "$cal" = "corrupt" ]; then
  CRIVHGT="${FMAP}/rivhgt_corrupt.bin"      # channel depth [m] (Corrupted rivhgt simple)
fi
CRIVMAN="${FMAP}/rivman.bin"                # manning coefficient river

#** bifurcation channel info
CPTHOUT="${FMAP}/bifprm.txt"                # bifurcation channel list


#============================
#*** 1f. forcing setting
CDIMINFO="${FMAP}/diminfo_test-1deg.txt"    # dimension information file
CINPMAT="${FMAP}/inpmat_test-1deg.bin"      # runoff input matrix for interpolation
IFRQ_INP="24"                               # input forcing frequency: [1,2,3,...,24] hour
DROFUNIT="86400000"        # [mm/day->m/s]  # runoff unit conversion

# runoff weight matrix depends on runoff data
if [ "$runname" = "E2O" ] ; then
     CDIMINFO="${FMAP}/diminfo-15min.txt"
     CINPMAT="${FMAP}/inpmat-15min.bin"
     DROFUNIT="86400000"    # [mm/day->m/s]
elif [ "$runname" = "ECMWF000" ]; then 
     CDIMINFO="${FMAP}/diminfo-15min.txt"
     CINPMAT="${FMAP}/inpmat-15min.bin"
     DROFUNIT="86400000"    # [mm/day->m/s]
elif [ "$runname" = "ECMWF050" ] ; then 
     CDIMINFO="${FMAP}/diminfo-15min.txt"
     CINPMAT="${FMAP}/inpmat-15min.bin"
     DROFUNIT="86400000"    # [mm/day->m/s]
elif [ "$runname" = "ERA20CM" ] ; then 
     CDIMINFO="${FMAP}/diminfo-1deg.txt"
     CINPMAT="${FMAP}/inpmat-1deg.bin"
     DROFUNIT="1000"        # [mm/day->m/s]
elif [ "$runname" = "ELSE_KIM2009" ] ; then 
     CDIMINFO="${FMAP}/diminfo-1deg.txt"
     CINPMAT="${FMAP}/inpmat-1deg.bin"
     DROFUNIT="86400000"    # [mm/day->m/s]
elif [ "$runname" = "VIC_BC_old" ] ; then 
     CDIMINFO="${FMAP}/diminfo-15min.txt"
     CINPMAT="${FMAP}/inpmat-15min.bin"
     DROFUNIT="86400000"    # [mm/day->m/s]
elif [ "$runname" = "VIC_BC" ] ; then 
     CDIMINFO="${FMAP}/diminfo-05min.txt"
     CINPMAT="${FMAP}/inpmat-05min.bin"
     DROFUNIT="86400000"    # [mm/day->m/s]
elif [ "$runname" = "isimip3a" ] ; then 
     CDIMINFO="${FMAP}/diminfo-30min.txt"
     CINPMAT="${FMAP}/inpmat-30min.bin"
     DROFUNIT="1000"        # [mm/day->m/s]
elif [ "${runname}" = "ERA5" ] ; then 
     CDIMINFO="${FMAP}/diminfo-06min.txt"
     CINPMAT="${FMAP}/inpmat-06min.bin"
     DROFUNIT="86400"       # [m/day->m/s]
fi 

#----- for plain binary runoff forcing
LINPCDF=".FALSE."                           # true for netCDF runoff
LINTERP=".TRUE."                            # .TRUE. to interpolate with input matrix
CROFPRE="Roff__"                            # runoff prefix
LINTERPCDF=".FALSE."                        # .TRUE. to use netCDF input matrix

if [ "$acttype" = "true" ]; then
	CROFDIR="${INBASE}/$runname/Roff_TRUE"    # runoff directory
	CROFSUF="T000.one" 
else
	CROFDIR="${INBASE}/$runname/Roff"                 # runoff directory
	CROFSUF="$ens_num.one" 
fi

###** sub-surface runoff scheme (not available with plain binary runoff)
LROSPLIT=".FALSE."                          # .TRUE. for sub-surface runoff

#============================
#*** 1h. Output Settings 
LOUTPUT=".TRUE."                            # .TRUE. to use CaMa-Flood standard output
IFRQ_OUT=24                                 # output frequency: [1,2,3,...,24] hour

LOUTCDF=".FALSE."                           # .TRUE. netCDF output, .FALSE. plain binary output
COUTDIR="./"                                # output directory 
CVARSOUT="sfcelv,outflw,flddph"                    # list output variable (comma separated)
COUTTAG=""  # see (3) set each year         # output tag $(COUTDIR)/$(VARNAME)$(OUTTAG).bin

##### Model Parameters ################
PMANRIV="0.03D0"                            # manning coefficient river
PMANFLD="0.10D0"                            # manning coefficient floodplain
PCADP="0.7"                                 # safety coefficient for CFL condition
PDSTMTH="10000.D0"                          # downstream distance at river mouth [m]


#================================================
# (2) Initial setting

#*** 2a. create running dir 
mkdir -p ${RDIR}
cd ${RDIR}

#*** 2b. for new simulation, remove old files in running directory
if [ ${SPINUP} -eq 0 ]; then
  rm -rf ${RDIR}/????-sp*
  rm -rf ${RDIR}/*.bin
  rm -rf ${RDIR}/*.pth
  rm -rf ${RDIR}/*.vec
  rm -rf ${RDIR}/*.nc
  rm -rf ${RDIR}/*.log
  rm -rf ${RDIR}/*.txt
  rm -rf ${RDIR}/restart*
else
  NSP=0  # restart, no spinup
fi


#================================================
# (3) For each simulation year, modify setting
#--  loop 1-year simulation from $YSTART to $YEND

ISP=1           ## spinup count
IYR=${YSTA}     ## current year
CYR=`printf %04d ${IYR}`
while [ ${IYR} -le ${YEND} ];
do
    CYR=`printf %04d ${IYR}`   ## update file name, bugfix in v3.96a

    #*** 3a. modify restart setting
    if [ ${SPINUP} -eq 0 ]; then
      LRESTART=".FALSE."                  ## from zero storage
      CRESTSTO=""
    else
      LRESTART=".TRUE."
      CRESTSTO="${CVNREST}${CYR}010100.bin"    ## from restart file
      if [ "${LRESTCDF}" = ".TRUE." ]; then
        CRESTSTO="${CVNREST}${CYR}010100.nc"   ## from restart file
      fi
    fi

    echo "LRESTART: ${LRESTART}"  >> log.txt

    #*** 3b. update start-end year
    SYEAR=$IYR
    SMON=1
    SDAY=1
    SHOUR=0

    EYEAR=`expr $SYEAR + 1`
    EMON=1
    EDAY=1
    EHOUR=0

    ln -sf $PROG $EXE

    #*** 3c. update input / output file data
    CSYEAR=`printf %04d ${SYEAR}`
    COUTTAG=${CSYEAR}                  # output file tag

#================================================
# (4) Create NAMELIST for simulation year
# it is OK to remove optional variables (set to default in CaMa-Flood)

rm -f ${NMLIST}

#*** 0. config
cat >> ${NMLIST} << EOF
&NRUNVER
LADPSTP  = ${LADPSTP}                  ! true: use adaptive time step
LPTHOUT  = ${LPTHOUT}                  ! true: activate bifurcation scheme
LDAMOUT  = ${LDAMOUT}                  ! true: activate dam operation (under development)
LRESTART = ${LRESTART}                 ! true: initial condition from restart file
LSTOONLY = ${LSTOONLY}                 ! true: storage only restart (mainly for data assimilation)
/
&NDIMTIME
CDIMINFO = "${CDIMINFO}"               ! text file for dimension information
DT       = ${DT}                       ! time step length (sec)
IFRQ_INP = ${IFRQ_INP}                 ! input forcing update frequency (hour)
/
&NPARAM
PMANRIV  = ${PMANRIV}                  ! manning coefficient river
PMANFLD  = ${PMANFLD}                  ! manning coefficient floodplain
PDSTMTH  = ${PDSTMTH}                  ! downstream distance at river mouth [m]
PCADP    = ${PCADP}                    ! CFL coefficient
/
EOF

#*** 1. time
cat >> ${NMLIST} << EOF
&NSIMTIME
SYEAR   = ${SYEAR}                     ! start year
SMON    = ${SMON}                      !  month
SDAY    = ${SDAY}                      !  day
SHOUR   = ${SHOUR}                     !  hour
EYEAR   = ${EYEAR}                     ! end year
EMON    = ${EMON}                      !  month
EDAY    = ${EDAY}                      !  day
EHOUR   = ${EHOUR}                     !  hour
/
EOF

#*** 2. map
cat >> ${NMLIST} << EOF
&NMAP
LMAPCDF    = ${LMAPCDF}                ! * true for netCDF map input
CNEXTXY    = "${CNEXTXY}"              ! river network nextxy
CGRAREA    = "${CGRAREA}"              ! catchment area
CELEVTN    = "${CELEVTN}"              ! bank top elevation
CNXTDST    = "${CNXTDST}"              ! distance to next outlet
CRIVLEN    = "${CRIVLEN}"              ! river channel length
CFLDHGT    = "${CFLDHGT}"              ! floodplain elevation profile
CRIVWTH    = "${CRIVWTH}"              ! channel width
CRIVHGT    = "${CRIVHGT}"              ! channel depth
CRIVMAN    = "${CRIVMAN}"              ! river manning coefficient
CPTHOUT    = "${CPTHOUT}"              ! bifurcation channel table
/
EOF

#*** 3. restart
cat >> ${NMLIST} << EOF
&NRESTART
CRESTSTO = "${CRESTSTO}"               ! restart file
CRESTDIR = "${CRESTDIR}"               ! restart directory
CVNREST  = "${CVNREST}"                ! restart variable name
LRESTCDF = ${LRESTCDF}                 ! * true for netCDF restart file (double precision)
LRESTDBL = ${LRESTDBL}
IFRQ_RST = ${IFRQ_RST}                 ! restart write frequency (1-24: hour, 0:end of run)
/
EOF

#*** 4. forcing
cat >> ${NMLIST} << EOF
&NFORCE
LINPCDF  = ${LINPCDF}                  ! true for netCDF runoff
LINTERP  = ${LINTERP}                  ! true for runoff interpolation using input matrix
CINPMAT  = "${CINPMAT}"                ! input matrix file name
DROFUNIT = ${DROFUNIT}                 ! runoff unit conversion
CROFDIR  = "${CROFDIR}"                ! runoff             input directory
CROFPRE  = "${CROFPRE}"                ! runoff             input prefix
CROFSUF  = "${CROFSUF}"                ! runoff             input suffix
/
EOF

#*** 5. outputs
cat >> ${NMLIST} << EOF
&NOUTPUT
COUTDIR  = "${COUTDIR}"                ! OUTPUT DIRECTORY
CVARSOUT = "${CVARSOUT}"               ! Comma-separated list of output variables to save
COUTTAG  = "${COUTTAG}"                ! Output Tag Name for each experiment
LOUTVEC  = .FALSE.                     ! TRUE FOR VECTORIAL OUTPUT, FALSE FOR NX,NY OUTPUT
LOUTCDF  = ${LOUTCDF}                  ! * true for netcdf output false for binary
NDLEVEL  = 0                           ! * NETCDF DEFLATION LEVEL
IFRQ_OUT = ${IFRQ_OUT}                 ! output data write frequency (hour)
/
EOF

#*** Opt. Reservoir Operation (only written when LDAMOUT is active)
if [ "${LDAMOUT}" = ".TRUE." ]; then
cat >> ${NMLIST} << EOF
&NDAMOUT
CDAMFILE = "${CDAMFILE}"               ! Reservoir Parameter File
LDAMTXT  = .TRUE.                      ! True for text-based reservoir data output
LDAMH22  = .FALSE.                     ! True to use Hanazaki 2022 dam scheme. (False for Yamazaki&Funato scheme)
LDAMYBY  = ${LDAMYBY}                  ! .TRUE. to use Year-By-Year dam activation scheme
LiVnorm  = ${LiVnorm}                  ! .TRUE. to use Normal Volume as initial reservoir storage
/
EOF
fi

#================================================
# (5) Execute main program

echo "start: ${SYEAR}" `date`  >> log.txt
time ./${EXE}                  >> log.txt 
echo "end:   ${SYEAR}" `date`  >> log.txt

mv ${LOGOUT} log_CaMa-${CYR}.txt
#================================================
# (6) manage spin up

# if current spinup time $ISP <= required spinup time $NSP
#   copy the restart file restart$(IYR+1) to restart${IYR}
#   copy the outputs to directory "${IYR}-sp1"

SPINUP=1
if [ ${IYR} -eq ${YSTA} ];
then
  if [ ${ISP} -le ${NSP} ];
    then
    IYR1=`expr ${IYR} + 1`
    CYR1=`printf %04d ${IYR1}`
    cp -f ${CVNREST}${CYR1}010100.bin ${CVNREST}${CYR}010100.bin-sp${ISP}         2> /dev/null
    mv -f ${CVNREST}${CYR1}010100.bin ${CVNREST}${CYR}010100.bin                  2> /dev/null

    cp -f ${CVNREST}${CYR1}010100.bin.pth ${CVNREST}${CYR}010100.bin.pth-sp${ISP} 2> /dev/null
    mv -f ${CVNREST}${CYR1}010100.bin.pth ${CVNREST}${CYR}010100.bin.pth          2> /dev/null

    cp -f ${CVNREST}${CYR1}010100.nc ${CVNREST}${CYR}010100.nc-sp${ISP}           2> /dev/null
    mv -f ${CVNREST}${CYR1}010100.nc ${CVNREST}${CYR}010100.nc                    2> /dev/null

    mkdir -p ${CYR}-sp${ISP}
    mv -f ./${CVNREST}${CYR}010100.bin-sp${ISP}      ${CYR}-sp${ISP}  2> /dev/null
    mv -f ./${CVNREST}${CYR}010100.bin.pth-sp${ISP}  ${CYR}-sp${ISP}  2> /dev/null
    mv -f ./${CVNREST}${CYR}010100.nc-sp${ISP}       ${CYR}-sp${ISP}  2> /dev/null
    mv -f ./*${CYR}.bin                              ${CYR}-sp${ISP}  2> /dev/null
    mv -f ./*${CYR}.pth                              ${CYR}-sp${ISP}  2> /dev/null
    mv -f ./o_*${CYR}.nc                             ${CYR}-sp${ISP}  2> /dev/null
    mv -f ./*${CYR}.log                              ${CYR}-sp${ISP}  2> /dev/null
    mv -f ./log_CaMa-${CYR}.txt                      ${CYR}-sp${ISP}  2> /dev/null

    ISP=`expr ${ISP} + 1`
  else
    ISP=0
    IYR=`expr ${IYR} + 1`
  fi
else
  IYR=`expr ${IYR} + 1`
fi

#================================================
# (7) End of each year loop. Back to (3)

done # loop to next year simulation

# move restart file
RYR=`printf %04d ${EYEAR}`
RMO=`printf %02d ${EMON}`
RDA=`printf %02d ${EDAY}`
cp restart${RYR}${RMO}${RDA}00.bin restart${RYR}${RMO}${RDA}.bin
cp restart${RYR}${RMO}${RDA}00.bin.pth restart${RYR}${RMO}${RDA}.bin.pth # for CaMa-Flood v4.2

# going back to original directory
cd $orgDIR

exit 0