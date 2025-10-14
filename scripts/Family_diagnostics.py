#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
This program analyzes all pairs of maternal genotype and offspring pools.
Across all families, it outputs the distribution of counts (number of reads called as Reference or Alternative) as a function of the total read depth of offspring pools (output file = [chromosome].RD.distributions.txt).

It also tests for "aberrant" SNPs and families.

In all cases where the maternal individual is strongly called as a homozygote, it tests for "impossible" clutch genotypes. In other words, if the mom is RR, we do expect that offspring with 20 reads that all carry the alternative allele.

At each SNP, we count the total number of calls where the maternal individual was strongly called as homozygote and the number of times the offspring pool was aberrant (output file = [chromosome].SNP.congruence.tests.txt). Across all SNPs, for each family, we count the total number of calls where the maternal individual was strongly called as homozygote and the number of times the offspring pool was aberrant (output file = [chromosome].family.congruence.tests.txt).

The user should inspect these results to suppress misleading SNPs and/or families.

v2: Include maternal genotype in classification

@author: jkk
"""


import sys
import argparse
import numpy as np
from math import exp,log,sin,asin,sqrt
from scipy.stats import binom


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    requiredNamed = parser.add_argument_group("required named arguments")
    requiredNamed.add_argument("-i", "--in_vcf", dest="in_vcf", metavar="input.vcf",
                               help="path to the the input VCF", required=True)
    requiredNamed.add_argument("-s", "--sample_key", dest="sample_key", metavar="Sample.key.txt",
                               help="path to sample metadata file", required=True)
    optionalNamed = parser.add_argument_group("optional named arguments")
    optionalNamed.add_argument("-o", "--out_prefix", dest="out_prefix", metavar="chr2L",
                               help="prefix for the three output files, if "
                               "not provided this will be generated based on "
                               "the VCF file name",
                               required=False, default=None)
    optionalNamed.add_argument("--post_prob", dest="post_prob", metavar = "0.99",
                               help="threshold of posterior probability for likelihood "
                               "calculations, default: 0.99", default=0.99)
    optionalNamed.add_argument("--minor_thresh", dest="minor_thresh", metavar = "0.01",
                               help="offspring minor allele threshold, default: 0.01",
                               default=0.01)
    args = parser.parse_args()

    if args.out_prefix is None:
        out_prefix = args.in_vcf
    else:
        out_prefix = args.out_prefix

    PostProb_threshold = float(args.post_prob) # 0.99
    Offspring_minor_threshold = float(args.minor_thresh) # 0.01

    out1=open(out_prefix+".RD.distributions.txt","w")
    out2=open(out_prefix+".SNP.congruence.tests.txt","w")
    out3=open(out_prefix+".family.congruence.tests.txt","w")

    ################ MAIN
    dist={}
    for j in range(1,22):
        dist[j]={}
        for k in range(j+1):
            dist[j][k]={ "unclear":0,"RR":0,"RA":0,"AA":0  }

    matfams={}
    famstats={}
    in1 =open(args.sample_key,"r")
    for line_idx, line in enumerate(in1):
        cols = line.replace('\n', '').split('\t') 
    # vcf_j    sample    FamNo    type
    # 530    6_c_S111    6    c
    # 531    6_m_S305    6    m
        if line_idx>0:
            if int(cols[2])==0:
                pass
            else:
                try:
                    uk=matfams[int(cols[2])]
                except KeyError:
                    matfams[int(cols[2])]=[-9,-9]
                    famstats[int(cols[2])]=[0,0]
                if cols[3]=="m":
                    matfams[int(cols[2])][0]=int(cols[0])
                else:
                    matfams[int(cols[2])][1]=int(cols[0])
    in1.close()

    inx=open(args.in_vcf, "r") # 
    for line_idx, line in enumerate(inx):
    # chr2L    10000016    .    C    A    999    .    DP=12589;VDB=0.714727;SGB=1128.3;RPB=0.879548;MQB=0.998021;MQSB=0.98709;BQB=0.514285;MQ0F=0.00111208;ICB=2.28618e-08;HOB=0.116428;AC=775;AN=1296;DP4=2249,421,4055,647;MQ=59    GT:PL:AD    1/1:255,51,0:0,17    1/1:235,18,0:0,6
        cols = line.replace('\n', '').split('\t')
        
        matr=[] # obtain initial estimate of allele frequency across all maternal flies
        for famno in matfams:
            j=matfams[famno][0] # mom
            if j>=0:
                GT=cols[ j ].split(":")[0] 
                if GT=="0/0":
                    matr.append(1.0)
                elif GT=="0/1":
                    matr.append(0.5)
                elif GT=="1/1":
                    matr.append(0.0)
        pRmoms=np.average(matr)
        snpstats=[0,0]            
        for famno in matfams:
            j=matfams[famno][0] # mom
            MomG="unclear"
            if j>=0:
                GT=cols[ j ].split(":")[0] # 1/1:101,14,0:1,12 but also really weird shit:: 1/1:0,9,0:26,25    0/0:0,5,5:3,1
                pl1=cols[ j ].split(":")[1]
                ad1=cols[ j ].split(":")[2]
                
                if len(pl1.split(","))==3:
                    fred = [float(pl1.split(",")[0]),float(pl1.split(",")[1]),float(pl1.split(",")[2])]   
                    gl = [ 10.0**(-0.1*fred[0]),10.0**(-0.1*fred[1]),10.0**(-0.1*fred[2]) ]
                    rx = pRmoms*pRmoms*gl[0]+2*(1-pRmoms)*pRmoms*gl[1]+(1-pRmoms)*(1-pRmoms)*gl[2]
                    pp = [ pRmoms*pRmoms*gl[0]/rx, 2*(1-pRmoms)*pRmoms*gl[1]/rx, (1-pRmoms)*(1-pRmoms)*gl[2]/rx ]
                    
                    if   pp[0]>=PostProb_threshold:
                        MomG="RR"                    
                    elif pp[1]>=PostProb_threshold:
                        MomG="RA"   
                    elif pp[2]>=PostProb_threshold:
                        MomG="AA"  
                        
            j=matfams[famno][1] # offspring pool   
            if j>=0:                 
                vv=cols[j].split(":") # 0/0:0,15,151:5,0
                if len(vv) == 3 and vv[0] != './.':
                    R=int(vv[2].split(",")[0])
                    A=int(vv[2].split(",")[1])
                    dp = R+A
                    # print(dp,R)
                    if dp>0 and dp<21:
                        dist[dp][R][MomG]+=1
                    elif dp>20:
                        rc = int(20.0*float(R)/float(dp))
                        dist[21][rc][MomG]+=1
                    if MomG=="RR":
                        famstats[famno][0]+=1
                        snpstats[0]+=1
                        minor_allele_prob = binom.cdf(R,dp,0.5)
                        if minor_allele_prob<=Offspring_minor_threshold:
                            famstats[famno][1]+=1
                            snpstats[1]+=1
                    if MomG=="AA":
                        famstats[famno][0]+=1
                        snpstats[0]+=1
                        minor_allele_prob = binom.cdf(A,dp,0.5)
                        if minor_allele_prob<=Offspring_minor_threshold:
                            famstats[famno][1]+=1
                            snpstats[1]+=1
                        
        out2.write( cols[0]+'\t'+cols[1]+'\t'+str(snpstats[0])+'\t'+str(snpstats[1])+'\n' )
    inx.close()

                            
    out1.write('Depth\tRef\tUnclear_count\tMomRR_count\tMomRA_count\tMomAA_count\n')
    for dp in range(1,22):
        for k in range(0,min(dp+1,21)):
            out1.write(str(dp)+'\t'+str(k)+'\t'+str(dist[dp][k]["unclear"])+'\t'+str(dist[dp][k]["RR"])+'\t'+str(dist[dp][k]["RA"])+'\t'+str(dist[dp][k]["AA"])+'\n')

    for famno in matfams:
        out3.write( str(famno)+'\t'+str(famstats[famno][0])+'\t'+str(famstats[famno][1])+'\n'  )
        
    out1.close()
    out2.close()
    out3.close()
