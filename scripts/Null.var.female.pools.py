#!/usr/bin/env python3
# -*- coding: utf-8 -*-


"""
This program calculates allele frequency divergence between two "artificial" female pools -- random sorting of individual females into pools (sum read counts across samples). It produces outputs comparable to  Null.var.male.pools.py

Created on Thu Oct  2 13:38:21 2025

@author: jkk
"""


import sys
from math import sqrt,asin,sin
import argparse


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    requiredNamed = parser.add_argument_group("required named arguments")
    requiredNamed.add_argument("-i", "--in_vcf", dest="in_vcf", metavar="input.vcf",
                               help="path to the the input VCF file", required=True)
    requiredNamed.add_argument("-c", "--chrom", dest="chrom", metavar="CHROM",
                               help="chromosome for calculations", required=True)
    requiredNamed.add_argument("-m", "--males_key", dest="males_key", metavar="male.pools.txt",
                               help="path to the male pools metadata file", required=True)
    requiredNamed.add_argument("-f", "--female_bulks", dest="female_bulks", metavar="Female.bulks.txt",
                               help="path to the female bulks metadata file", required=True)
    optionalNamed = parser.add_argument_group("optional named arguments")
    optionalNamed.add_argument("--min_depth", dest="min_depth", metavar="865",
                               help="minimum depth threshold, default: 865",
                               required=False, default=865)
    optionalNamed.add_argument("--max_depth", dest="max_depth", metavar="1698",
                               help="maximum depth threshold, default: 1698",
                               required=False, default=1698)
    optionalNamed.add_argument("--min_count", dest="min_count", metavar="100",
                               help="minimum count to include a sample in "
                               "null variance estimation, default: 100", 
                               required=False, default=100)
    optionalNamed.add_argument("--min_maf", dest="min_maf", metavar="0.05",
                               help="minimum minor allele frequency "
                               "threshold, default: 0.05", required=False,
                               default=0.05)
    optionalNamed.add_argument("-o", dest="out_prefix", metavar="chr2L",
                               help="prefix for the three output files, if "
                               "not provided this will be generated based "
                               "on the chromosome provided with -c",
                               required=False, default=None)
    args = parser.parse_args()

    if args.out_prefix is None:
        out_prefix = args.chrom
    else:
        out_prefix = args.out_prefix

    MPoolDepth = [int(args.min_depth),int(args.max_depth)]

    infile = args.in_vcf
    out2=open(out_prefix+".nullfem.txt","w")
    out1=open(out_prefix+".pairdzfem.byfreq.txt","w")

    min2 = int(args.min_count)
    minMAF = float(args.min_maf)
    zlow = 2.0*asin(sqrt(minMAF))
    zhigh= 2.0*asin(sqrt(1.0-minMAF))
    print("lowz,highz",zlow,zhigh)

    vcflines={}
    data={}
    in1  =open(args.males_key, "r") # 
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
    in1  =open(args.female_bulks, "r") # 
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
        elif cols[0]==args.chrom:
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
