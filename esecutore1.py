import numpy as np
import scipy
from geometria import geometry_sg as gms
import material_property 
from alfa1 import heat_condutivity as heat
import dimensionless_group as dg
from iapws import IAPWS97

R_1=((31.73e-3)-(2.11e-3))/2
R_2=((25.4e-3))/2
R_3=((25.4e-3)-(1.88e-3))/2
R_4=((19.05e-3))/2
Flowrate_LD=3248 #[Kg/s]
W_sg=37.5 #MW
Tin_Ld=480+273.15 #K
Tout_Ld=400+273.15#K
T_med_Pb = ((Tin_Ld-Tout_Ld)/2)+Tout_Ld
R_0=(31.73e-3)/2
L=4
v_pb=1.5
k_pb,rho_Pb,visc_Pb,Cp_Pb=material_property.materiali.piombo(T_Pb=Tin_Ld)


# 1) Creazione Oggetto
# NAMES = ['P_d', 'Rsg', 'Nt', 'R0']

##################ATTENZIONE NO CASO !!! (NOtE: P_d, Rsg	IGNOTE:R0, Nt)
geo = gms( R0=R_0,P_d=1.42 ,v_max=1.5,rho=rho_Pb,Flow_rate=Flowrate_LD)

# 2) Risoluzione Incognite
param_geometrici = geo.risolvi({'Rsg': 0.5,'Nt':510})

# 3) Leggo i param_geometrici
print(param_geometrici)   # dizionario con tutte e 4 le variabili

heat_analysis= heat(param_geometrici,Tin_Ld,Tout_Ld)





#Piombo
k_pb,rho_Pb,visc_Pb,Cp_Pb=material_property.materiali.piombo(T_Pb=T_med_Pb)

Deq_Pb=geo.D_caratt_pitch_triang()

Re_Pb=dg.Re(rho_Pb,v_pb,Deq_Pb,visc_Pb)
Pr_Pb=dg.Pr(visc_Pb,Cp_Pb,k_pb)
Prt=dg.Prt_Chen_Talk(Re_Pb,Pr_Pb)   


alfa_l=k_pb/(rho_Pb*Cp_Pb)

f=0.316*Re_Pb**-0.25#f blasius
u_tau=v_pb*np.sqrt((f)/8)
eddy_m=0.028*u_tau*Deq_Pb

Keff=heat.K_eff(rho_Pb,Cp_Pb,alfa_l,eddy_m,Prt)
#print("Keff=",Keff)
#TUBO/Conduzione
k_He=0.155*35
k_T91 = 29 #W/mK


RT91_01=heat.R_Conduzione_cilindrica(k_T91,R_0,R_1,L)
RHE_12=heat.R_Conduzione_cilindrica(k_He,R_1,R_2,L)
RT91_23=heat.R_Conduzione_cilindrica(k_T91,R_2,R_3,L)

#ACQUA
p_SG=18 #MPa
Flowrate_W=24 #Kg/s

liq = IAPWS97(P=p_SG, x=0.0)
vap = IAPWS97(P=p_SG, x=1.0)

viscosita_w = liq.mu
cal_specifio_w = liq.cp * 1000.0
k_w = liq.k
T_SG = liq.T  #K

rho_w = 1.0 / liq.v
rho_vap = 1.0 / vap.v

v_Water= lambda dens, Nt, R1, R2, Flowrate: Flowrate/(dens*Nt*np.pi*((R1**2)-(R2**2))) 
v_w=v_Water(rho_w,param_geometrici['Nt'],R_3,R_4,Flowrate_W)

Deq_w=gms.D_caratt_cilindro_anulare(R_3,R_4)

Re_W=dg.Re(rho_w,v_w,Deq_w,viscosita_w)
Pr_W=dg.Pr(viscosita_w,cal_specifio_w,k_w)

h_w=heat.h_Cv(dg.Nu_Dittus_Boelter(Re_W,Pr_W,rho_w,rho_vap),k_w,Deq_w)
RW=heat.R_Convezione(h_w,R_4,L)

U_int=U_global = 1.0 / (( RT91_01+RHE_12+RT91_23+RW)*(2*np.pi*R_0*L))

R_esagono=param_geometrici['P_d']*R_0
T = heat_analysis.parabolic_solve_fluid_cilindro('Pb',{'Esagono_Cilindro':[R_esagono,R_0]}
                                                 ,rho_Pb,Cp_Pb,Keff,v_pb,T_SG,Tin_Ld,L,0.01,1,U_int)


print("T_min sul bordo=",np.min(T[:,-1]))
