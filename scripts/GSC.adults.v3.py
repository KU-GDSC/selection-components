#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
from scipy import optimize
from math import exp,log,sin,asin,sqrt
from scipy.stats import chi2

chrom = sys.argv[1] # chr2L
invcf="BCF."+chrom+".vcf"

MPoolDepth = [int(sys.argv[2]),int(sys.argv[3])]

# if chrom=="chrX":
#    MPoolDepth = [430,882] # for X chrom
# else:
#    MPoolDepth = [865,1698]

zy=0.00001 # edge for bounds
GError=0.001
lprob = exp(-50.0)
BIGBAD = -999999


out2=open(chrom+".MF3.txt","w")

def calc_v0p(e_rates): # parameters: 
    def scipy_ln_like0(x):
        return -LLp(x,0)

    bounds = [ (0.01,3.13) ]
    best, val, d = optimize.fmin_l_bfgs_b(scipy_ln_like0, e_rates, approx_grad=True, bounds=bounds)
    solution = list(best)
    solution.append(-val)
    return solution

def calc_v1p(e_rates): # parameters: 
    def scipy_ln_like0(x):
        return -LLp(x,1)

    bounds = [ (0.01,3.13),(0.01,3.13) ]
    best, val, d = optimize.fmin_l_bfgs_b(scipy_ln_like0, e_rates, approx_grad=True, bounds=bounds)
    solution = list(best)
    solution.append(-val)
    return solution

def LLp(x,model):

    if model==0:
        zx = x[0]
        zf = x[0]      # ref allele frequency female    
    elif model==1:
        zx = x[0]
        zf = x[1]

    # male pool
    llx= ( -0.5*(data["Male"][0][0]-zx)**2.0 ) / (data["Male"][0][1]**2.0)
    llx+=( -0.5*(data["Male"][1][0]-zx)**2.0 ) / (data["Male"][1][1]**2.0)
    llx+=( -0.5*(data["Female"][0]-zf)**2.0 ) / (data["Female"][1]**2.0)
    # print "heynowLL ",x, llx
    return llx

def calc_v0(e_rates): # parameters: 
    def scipy_ln_like0(x):
        return -LL(x,0)

    bounds = [ (0.01,3.13) ]
    best, val, d = optimize.fmin_l_bfgs_b(scipy_ln_like0, e_rates, approx_grad=True, bounds=bounds)
    solution = list(best)
    solution.append(-val)
    #zbob=ln_like0(parents,famStr,RRL,RAL,AAL,FLnum,1, list(best),matplant)
    return solution

def calc_v1(e_rates): # parameters: 
    def scipy_ln_like0(x):
        return -LL(x,1)

    bounds = [ (0.01,3.13),(0.01,3.13) ]
    best, val, d = optimize.fmin_l_bfgs_b(scipy_ln_like0, e_rates, approx_grad=True, bounds=bounds)
    solution = list(best)
    solution.append(-val)
    #zbob=ln_like0(parents,famStr,RRL,RAL,AAL,FLnum,1, list(best),matplant)
    return solution

def LL(x,model):

    if model==0:
        zx = x[0]
        qf = sin(x[0]/2.0)**2.0      # ref allele frequency female    
    elif model==1:
        zx = x[0]    # ref allele frequency male (transformed)
        qf = sin(x[1]/2.0)**2.0     # ref allele frequency female    

    # male pool
    llx= ( -0.5*(data["Male"][0][0]-zx)**2.0 ) / (data["Male"][0][1]**2.0)
    llx+=( -0.5*(data["Male"][1][0]-zx)**2.0 ) / (data["Male"][1][1]**2.0)
    # print llx
    for z in data["fams"]:
        if sum(data["fams"][z][0])==0:
            mprobs=[1.0,1.0,1.0]
        else:
            R= data["fams"][z][0][0]
            A= data["fams"][z][0][1]
            if R>0 and A==0:
                mprobs=[ 1.0,0.5**float(R),GError ]
            elif A>0 and R==0:
                mprobs=[ GError,0.5**float(A),1.0 ]
            else:
                mprobs=[ GError,1.0,GError ]

        prob= qf*qf*mprobs[0] + 2*qf*(1-qf)*mprobs[1] + (1-qf)*(1-qf)*mprobs[2] 

        if prob>lprob:
            llx+=log(prob)
        else:
            print ("fam zero prob ",data["fams"][z])
            return BIGBAD

    # print "heynowLL ",x, llx
    return llx


################ MAIN
nv={}
in1  =open(chrom+".nullvar.txt", "r") # 
for line_idx, line in enumerate(in1):
    cols = line.replace('\n', '').split('\t') 
# AB    0.00527167213058
# CD    0.00342998086376
    nv[cols[0]]=float(cols[1])
in1.close()

in1  =open(chrom+".nullfem.txt", "r") # 
for line_idx, line in enumerate(in1):
    cols = line.replace('\n', '').split('\t') 
# 12    0.00880359842805
    nv[cols[0]]=float(cols[1])
in1.close()


vcflines={}
Mdata={}
in1  =open("male.pools.txt", "r") # 
for line_idx, line in enumerate(in1):
    cols = line.replace('\n', '').split('\t') 
# 694    maleA1_S656    A
    try:
        vcflines[cols[2]].append(int(cols[0]))
        Mdata[cols[2]]=[] # r,a,m,z
    except KeyError:
        vcflines[cols[2]]=[int(cols[0])]
in1.close()


fembulk={}
in1  =open("Female.bulks.txt", "r") # 
for line_idx, line in enumerate(in1):
    cols = line.replace('\n', '').split('\t') 
# sample    bulk    vcf_pos
# 100_m_S346.bam    1    10
    if line_idx>0:
        fembulk[int(cols[2])]=cols[1] # "1"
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

for z in matfams:
    print (z,matfams[z])

data={}

inx=open(invcf, "r") # 
for line_idx, line in enumerate(inx):
# chr2L    10000016    .    C    A    999    .    DP=12589;VDB=0.714727;SGB=1128.3;RPB=0.879548;MQB=0.998021;MQSB=0.98709;BQB=0.514285;MQ0F=0.00111208;ICB=2.28618e-08;HOB=0.116428;AC=775;AN=1296;DP4=2249,421,4055,647;MQ=59    GT:PL:AD    1/1:255,51,0:0,17    1/1:235,18,0:0,6
    cols = line.replace('\n', '').split('\t')
    maledepth = 0
    listmpool=[]
    for letter in vcflines:
        Mdata[letter]=[0,0,0,0]
        for j in vcflines[letter]:
            vv=cols[j].split(":") # 0/0:0,15,151:5,0
            if len(vv) == 3 and vv[0] != './.':
                Mdata[letter][0]+=int(vv[2].split(",")[0])
                Mdata[letter][1]+=int(vv[2].split(",")[1])
        m = Mdata[letter][0]+Mdata[letter][1]
        maledepth+=m
        px = float(Mdata[letter][0])/float(m)    
        listmpool.append(px)              
        z = 2.0*asin(sqrt(px))
        Mdata[letter][2]=m
        Mdata[letter][3]=z

    if maledepth>=MPoolDepth[0] and maledepth<=MPoolDepth[1]:

        m1=Mdata["A"][2]
        m2=Mdata["B"][2]
        z1=Mdata["A"][3]
        z2=Mdata["B"][3]
        zbar=(z1+z2)/2.0
        SE = sqrt( (nv["AB"] + 1.0/float(m1) + 1.0/float(m2))/4.0 )

        data["Male"]=[[zbar,SE]]

        m1=Mdata["C"][2]
        m2=Mdata["D"][2]
        z1=Mdata["C"][3]
        z2=Mdata["D"][3]
        zbar=(z1+z2)/2.0
        SE = sqrt( (nv["CD"] + 1.0/float(m1) + 1.0/float(m2))/4.0 )

        data["Male"].append([zbar,SE])

        p_m_raw = sum(listmpool)/float(len(listmpool))


        data["FemBulk"]={"1":[0,0],"2":[0,0]}
        data["fams"]={}
        listoff=[]
        momdepth = 0
        for z in matfams:

            data["fams"][z]=[[0,0],-9]

            j=matfams[z][0] # mom
            if j>=0:
                GT=cols[ j ].split(":")[0] # 1/1:101,14,0:1,12 but also really weird shit:: 1/1:0,9,0:26,25    0/0:0,5,5:3,1
                pl1=cols[ j ].split(":")[1]
                ad1=cols[ j ].split(":")[2]
                Rcc=int((cols[ j ].split(":")[2]).split(",")[0])
                Acc=int((cols[ j ].split(":")[2]).split(",")[1])

                if GT != "./." and len(pl1.split(","))==3 and (Rcc+Acc)>0:
                    gl = [int(pl1.split(",")[0]),int(pl1.split(",")[1]),int(pl1.split(",")[2])]
                    if min(gl)==0:    
                        data["fams"][z][0]= [Rcc,Acc]
                        data["FemBulk"][ fembulk[j] ][0]+=Rcc
                        data["FemBulk"][ fembulk[j] ][1]+=Acc

        p_mat_raw = float(data["FemBulk"]["2"][0]+data["FemBulk"]["1"][0])/float(data["FemBulk"]["2"][0]+data["FemBulk"]["1"][0]+data["FemBulk"]["2"][1]+data["FemBulk"]["1"][1])

        m1 = data["FemBulk"]["2"][0]+data["FemBulk"]["2"][1]
        px = float(data["FemBulk"]["2"][0])/float(m1)    
        z1 = 2.0*asin(sqrt(px))
        m2 = data["FemBulk"]["1"][0]+data["FemBulk"]["1"][1]
        px = float(data["FemBulk"]["1"][0])/float(m2)    
        z2 = 2.0*asin(sqrt(px))
        zbar=(z1+z2)/2.0
        SE = sqrt( (nv["12"] + 1.0/float(m1) + 1.0/float(m2))/4.0 )
        data["Female"]=[zbar,SE]

        # male pools v female pool
        px=(p_m_raw+p_mat_raw)/2.0
        z1=2.0*asin(sqrt(px))
        null =calc_v0p( z1 )
        out2.write( cols[0]+'\t'+cols[1]+'\t'+str(maledepth)+'\t'+str(momdepth)+'\t'+str( sin(null[0]/2.0)**2.0 )+'\t'+str(null[1]) )
        alt =calc_v1p( [null[0],null[0]] )
        lrt1=2.0*(alt[2]-null[1])
        pvalue = 1.0-chi2.cdf(lrt1, 1)
        out2.write('\t'+str( sin(alt[0]/2.0)**2.0 )+'\t'+str( sin(alt[1]/2.0)**2.0 )+'\t'+str(alt[2])+'\t'+str(lrt1)+'\t'+str(pvalue) )

        # male pool v individual females
        px=(p_m_raw+p_mat_raw)/2.0
        z1=2.0*asin(sqrt(px))
        null =calc_v0( z1 )
        out2.write( '\t'+str( sin(null[0]/2.0)**2.0 )+'\t'+str(null[1]) )
        alt =calc_v1( [null[0],null[0]] )
        lrt1=2.0*(alt[2]-null[1])
        pvalue = 1.0-chi2.cdf(lrt1, 1)
        out2.write('\t'+str( sin(alt[0]/2.0)**2.0 )+'\t'+str( sin(alt[1]/2.0)**2.0 )+'\t'+str(alt[2])+'\t'+str(lrt1)+'\t'+str(pvalue)+'\n')
        if line_idx % 100 == 0:    
            print( cols[0]+'\t'+cols[1]+'\t'+str( sin(alt[0]/2.0)**2.0 )+'\t'+str( sin(alt[1]/2.0)**2.0 )+'\t'+str(alt[2])+'\t'+str(lrt1)+'\t'+str(pvalue) )


