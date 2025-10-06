#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
from math import log10,exp,log,sin,asin,sqrt
from scipy.stats import chi2

GError=0.001
FemQ_threshold = 0.06

chrom = sys.argv[1]

out1= open(chrom+".pMale_pSire.txt","w")

info ={}
in1  =open(chrom+".MF3.txt", "r") # 
for line_idx, line in enumerate(in1):
    cols = line.replace('\n', '').split('\t')
# chrX    10001074    715    0    0.885848478249    -0.07388677966414248    0.883183536125    0.888482801807    -0.049853828219816154    0.048065902888652645    0.8264635858566147    0.884368092904    -157.87197558739118    0.883183536748    0.885207925888    -157.86793064487458    0.008089885033200517    0.9283318842040134
    q1 = float(cols[7])
    q2 = float(cols[14])
    qbar = (q1+q2)/2.0
    dq = (q1-q2)/sqrt( qbar*(1-qbar) )
    if abs(dq)<=FemQ_threshold:
        stx=cols[0]+'\t'+cols[1]+'\t'+cols[11]+'\t'+cols[12]+'\t'+cols[13]+'\t'+cols[14]+'\t'+cols[15]+'\t'+cols[16]+'\t'+cols[17]
        info[cols[1]] =[float(cols[13]),float(cols[14]), stx ] # qmale, qfemale
in1.close()


malepools={}
matfams={}
in1 =open("Sample.key.txt","r")
for line_idx, line in enumerate(in1):
    cols = line.replace('\n', '').split('\t') 
# vcf_j    sample    FamNo    type
# 530    6_c_S111    6    c
# 531    6_m_S305    6    m
    if line_idx>0:
        if int(cols[2])==0:
            malepools[int(cols[0])]=1
        else:
            try:
                uk=matfams[int(cols[2])]
            except KeyError:
                matfams[int(cols[2])]=[-9,-9]
            if cols[3]=="m":
                matfams[int(cols[2])][0]=int(cols[0])
            else:
                matfams[int(cols[2])][1]=int(cols[0])
in1.close()


vcflines={}
Mdata={}
in1  =open("male.pools.txt", "r") # 
for line_idx, line in enumerate(in1):
    cols = line.replace('\n', '').split('\t') 
# 694    maleA1_S656    A
    try:
        vcflines[cols[2]].append(int(cols[0]))
        Mdata[cols[2]]=[] # m,z
    except KeyError:
        vcflines[cols[2]]=[int(cols[0])]

in1.close()
nv={}
in1  =open(chrom+".nullvar.txt", "r") # 
# in1  =open("nv.txt", "r")
for line_idx, line in enumerate(in1):
    cols = line.replace('\n', '').split('\t') 
# AB    0.00527167213058
# CD    0.00342998086376
    nv[cols[0]]=float(cols[1])
in1.close()


in1  =open("BCF."+chrom+".vcf", "r") # 
for line_idx, line in enumerate(in1):
    cols = line.replace('\n', '').split('\t') 
# chr2L    10000016    .    C    A    999    .    DP=12589;VDB=0.714727;SGB=1128.3;RPB=0.879548;MQB=0.998021;MQSB=0.98709;BQB=0.514285;MQ0F=0.00111208;ICB=2.28618e-08;HOB=0.116428;AC=775;AN=1296;DP4=2249,421,4055,647;MQ=59    GT:PL:AD    1/1:255,51,0:0,17    1/1:235,18,0:0,6    1/1:255,21,0:0,7    1/1:235,18,0:0,6    0/1:161,0,114:3,5    1/1:60,3,0:0,1    0/1:254,0,255:11,10    0/1:0,3,37:1,0    0/1:255,0,54:2,17    1/1:90,6,0:0,2    0/1:73,0,141:4,2
    try:
        qvals=info[cols[1]]

        for letter in vcflines:
            Mdata[letter]=[0,0,0,0]
            for j in vcflines[letter]:
                vv=cols[j].split(":") # 0/0:0,15,151:5,0
                if len(vv) == 3 and vv[0] != './.':
                    Mdata[letter][0]+=int(vv[2].split(",")[0])
                    Mdata[letter][1]+=int(vv[2].split(",")[1])
            m = Mdata[letter][0]+Mdata[letter][1]
            px = float(Mdata[letter][0])/float(m)                  
            z = 2.0*asin(sqrt(px))
            Mdata[letter][2]=m
            Mdata[letter][3]=z

        m1=Mdata["A"][2]
        m2=Mdata["B"][2]
        z1=Mdata["A"][3]
        z2=Mdata["B"][3]
        zbar1=(z1+z2)/2.0
        var1= ( nv["AB"] + 1.0/float(m1) + 1.0/float(m2) )/4.0

        m1=Mdata["C"][2]
        m2=Mdata["D"][2]
        z1=Mdata["C"][3]
        z2=Mdata["D"][3]
        zbar2=(z1+z2)/2.0
        var2= ( nv["CD"] + 1.0/float(m1) + 1.0/float(m2) )/4.0 

        zmaleraw = (zbar1+zbar2)/2.0
        varzmale = (var1+var2)/4.0

        qmale=qvals[0]
        zmaleMLE = 2.0*asin(sqrt(qmale))
        beta = sin(zmaleMLE)/2.0
        varqmale = beta*beta*varzmale
        # print qmale,sqrt(varqmale),zmaleMLE,sqrt(varzmale)

        qf = qvals[1]
        psire_list=[]
        for famno in matfams:
            if famno==0:
                pass
            else:

                if matfams[famno][0]==-9:
                    p00=qf*qf
                    p01=2*qf*(1-qf)
                else:
                    j=matfams[famno][0] # mom


                    GT=cols[ j ].split(":")[0] # 1/1:101,14,0:1,12 but also really weird shit:: 1/1:0,9,0:26,25    0/0:0,5,5:3,1
                    pl1=cols[ j ].split(":")[1]
                    ad1=cols[ j ].split(":")[2]
                    Rcc=int((cols[ j ].split(":")[2]).split(",")[0])
                    Acc=int((cols[ j ].split(":")[2]).split(",")[1])

                    if GT != "./." and len(pl1.split(","))==3 and (Rcc+Acc)>0:
                        if Rcc>0 and Acc==0:
                            mprobs=[ 1.0,0.5**float(Rcc),GError ]
                        elif Acc>0 and Rcc==0:
                            mprobs=[ GError,0.5**float(Acc),1.0 ]
                        else:
                            mprobs=[ GError,1.0,GError ]
                        pdata = qf*qf*mprobs[0] + 2*qf*(1-qf)*mprobs[1] + (1-qf)*(1-qf)*mprobs[2]
                        p00=qf*qf*mprobs[0]/pdata
                        p01=2*qf*(1-qf)*mprobs[1]/pdata

                    else:
                        p00=qf*qf
                        p01=2*qf*(1-qf)

                p_off = -99
                if matfams[famno][1]>=0:
                    j=matfams[famno][1] # clutch
                    GT=cols[ j ].split(":")[0] # 
                    pl1=cols[ j ].split(":")[1]
                    ad1=cols[ j ].split(":")[2]
                    Rcc=int((cols[ j ].split(":")[2]).split(",")[0])
                    Acc=int((cols[ j ].split(":")[2]).split(",")[1])

                    if GT != "./." and len(pl1.split(","))==3 and (Rcc+Acc)>0:
                        p_off = float(Rcc)/float(Rcc+Acc)    

                if p_off != -99:
                    p_sire=2*p_off-p00-0.5*p01
                    psire_list.append(p_sire)

        nx = len(psire_list)
        ps=sum(psire_list)/float(nx)
        varps = sum((vx - ps) ** 2 for vx in psire_list) / float(nx*(nx-1))
        tstat = (ps-qmale)/sqrt(varqmale+varps)
        pvalue = 1.0-chi2.cdf(tstat**2.0, 1)
        out1.write(qvals[2]+'\t'+str(nx)+'\t'+str(qmale)+'\t'+str(varqmale)+'\t'+str(ps)+'\t'+str(varps)+'\t'+str(tstat)+'\t'+str(pvalue)+'\n')

    except KeyError:
        pass

in1.close()
