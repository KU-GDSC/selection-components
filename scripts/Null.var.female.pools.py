#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Oct  2 13:38:21 2025

@author: jkk
"""

import sys
from math import sqrt,asin,sin

chrom = sys.argv[1]
infile = "BCF."+chrom+".vcf"
out2=open(chrom+".nullfem.txt","w")
out1=open(chrom+".pairdzfem.byfreq.txt","w")

if chrom == "chrX":
        MPoolDepth = [430,882]
else:
         MPoolDepth = [865,1698]

min2 = 100 # lowest count to include a sample in null variance estimation
minMAF = 0.05
zlow = 2.0*asin(sqrt(minMAF))
zhigh= 2.0*asin(sqrt(1.0-minMAF))

vcflines={}
data={}
in1  =open("male.pools.txt", "r") # 
for line_idx, line in enumerate(in1):
    cols = line.replace('\n', '').split('\t') 
# 694    maleA1_S656    A
    try:
        vcflines[cols[2]].append(int(cols[0]))
        data[cols[2]]=[] # r,a,m,z
    except KeyError:
        vcflines[cols[2]]=[int(cols[0])]
in1.close()

femlines={}
in1  =open("Female.bulks.txt", "r") # 
for line_idx, line in enumerate(in1):
    cols = line.replace('\n', '').split('\t') 
# sample    bulk    vcf_pos
# 100_m_S346.bam    1    10
    if line_idx>0:
        try:
            femlines[cols[1]].append(int(cols[2]))
            data[cols[1]]=[] # "1"
        except KeyError:
            femlines[cols[1]]=[int(cols[2])]

in1.close()

stats={"12":[0,0,0]}

changedist=[[0,0] for j in range(51)]
ctx=[0,0]
src  =open(infile, "r") # 
for line_idx, line in enumerate(src):
    cols = line.replace('\n', '').split('\t') 
    if cols[0]=="#CHROM":
        pass
    elif cols[0]==chrom:

# chr2L    10000016    .    C    A    999    .    DP=12589;VDB=0.714727;SGB=1128.3;RPB=0.879548;MQB=0.998021;MQSB=0.98709;BQB=0.514285;MQ0F=0.00111208;ICB=2.28618e-08;HOB=0.116428;AC=775;AN=1296;DP4=2249,421,4055,647;MQ=59    GT:PL:AD    1/1:255,51,0:0,17    1/1:235,18,0:0,6
        total_male_depth=0    
        for letter in vcflines:
            data[letter]=[0,0,0,0]
            for j in vcflines[letter]:
                vv=cols[j].split(":") # 0/0:0,15,151:5,0
                if len(vv) == 3 and vv[0] != './.':
                    data[letter][0]+=int(vv[2].split(",")[0])
                    data[letter][1]+=int(vv[2].split(",")[1])
            m = data[letter][0]+data[letter][1]
            total_male_depth+=m
            px = float(data[letter][0])/float(m)
            z = 2.0*asin(sqrt(px))
            data[letter][2]=m
            data[letter][3]=z

        if total_male_depth>=MPoolDepth[0] and total_male_depth<=MPoolDepth[1]: # just for snp inclusion

            for letter in femlines: # here letter = "1" or "2"
                data[letter]=[0,0,0,0]
                for j in femlines[letter]:
                    vv=cols[j].split(":") # 0/0:0,15,151:5,0
                    if len(vv) == 3 and vv[0] != './.':
                        data[letter][0]+=int(vv[2].split(",")[0])
                        data[letter][1]+=int(vv[2].split(",")[1])
                m = data[letter][0]+data[letter][1]
                px = float(data[letter][0])/float(m)                  
                z = 2.0*asin(sqrt(px))
                data[letter][2]=m
                data[letter][3]=z

            z="12"
            m1=data["1"][2]
            m2=data["2"][2]
            if m1>=min2 and m2>=min2:
                z1=data["1"][3]
                z2=data["2"][3]
                zbar=(z1+z2)/2.0
                if zbar>zlow and zbar<zhigh:
                    stats[z][0]+=1
                    stats[z][1]+= (z1-z2)**2.0
                    stats[z][2]+= 1.0/float(m1)+1.0/float(m2)

                    p = sin(zbar/2.0)**2.0
                    pcat = min( int(p*100),int((1-p)*100) )
                    changedist[pcat][0]+=1
                    changedist[pcat][1]+=abs(z1-z2)

for z in stats:
    x1=stats[z][1]/float(stats[z][0])
    x2=stats[z][2]/float(stats[z][0])
    print (z,stats[z][0],"mean dz2",x1,"readdepth_var",x2,"rdprop",x2/x1)
    nv_init = x1-x2
    out2.write(z+'\t'+str(nv_init)+'\n')

for pcat in range(51):
    if changedist[pcat][0]>0:
        changedist[pcat][1]=changedist[pcat][1]/float(changedist[pcat][0])
        out1.write(str(pcat)+'\t'+str(changedist[pcat][0])+'\t'+str(changedist[pcat][1])+'\n')
