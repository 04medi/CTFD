import numpy as np
import scipy
from geometria import geometry_sg as gmt
import material_property 
from alfa2 import heat_condutivity as heat
import dimensionless_group as dg
from iapws import IAPWS97
import matplotlib.pyplot as plt
import skfem.visuals.matplotlib
import matplotlib.tri as mtri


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
dz=0.01

Nz=round(L/dz)
z=np.linspace(0,L,Nz+1)
v_pb=1
k_pb,rho_Pb,visc_Pb,Cp_Pb=material_property.materiali.piombo(T_Pb=Tin_Ld)
C=1
print("C=",C)
# 1) Creazione Oggetto
# NAMES = ['P_d', 'Rsg', 'Nt', 'R0']

##################ATTENZIONE NO CASO !!! (NOtE: P_d, Rsg	IGNOTE:R0, Nt)
geo = gmt( R0=R_0,P_d=1.42 ,v_max=v_pb,rho=rho_Pb,Flow_rate=Flowrate_LD)

# 2) Risoluzione Incognite
param_geometrici = geo.risolvi({'Rsg': 0.5,'Nt':510})

# 3) Leggo i param_geometrici
print(param_geometrici)   # dizionario con tutte e 4 le variabili

heat_analysis= heat(param_geometrici,Tin_Ld,Tout_Ld,C=C)

Deq_Pb=geo.D_caratt_pitch_triang()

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

Deq_w=gmt.D_caratt_cilindro_anulare(R_3,R_4)

Re_W=dg.Re(rho_w,v_w,Deq_w,viscosita_w)
Pr_W=dg.Pr(viscosita_w,cal_specifio_w,k_w)

h_w=heat.h_Cv(dg.Nu_Dittus_Boelter(Re_W,Pr_W,rho_w,rho_vap),k_w,Deq_w)
RW=heat.R_Convezione(h_w,R_4,L)

U_int=U_global = 1.0 / (( RT91_01+RHE_12+RT91_23+RW)*(2*np.pi*R_0*L))

R_esagono=param_geometrici['P_d']*R_0*2/np.sqrt(3)

Nt=param_geometrici['Nt']
Omega=param_geometrici['P_d']*R_0*2
A_cella = (np.sqrt(3)/2)*Omega**2 - np.pi*R_0**2
Flow_rate_cella=rho_Pb*v_pb*A_cella

T, mesh, dP, H_Pb_z, T_parete_arr, Tb_arr = heat_analysis.parabolic_solve_fluid_cilindro(
    'Pb',{'Esagono_Cilindro':[R_esagono,R_0]},Flow_rate_cella,T_SG,Tin_Ld,L,dz,1,U_int,Fattore=0.01)

print("T_min sul bordo=",np.min(T[:,-1]))
#Variazione 

#Valore Medio
T_med_Pb=np.mean(T)
posizioni_utili=np.where(H_Pb_z!=0)
h_pb_medio=np.mean(H_Pb_z[posizioni_utili])
print("H_Pb da CTFD medio= ",h_pb_medio)

#Ultimo Valore
h_pb_ultimo=H_Pb_z[-1]
print("H_Pb da CTFD medio= ",h_pb_ultimo)

#Correzzione Parametri Fisici alla T_Media dell piombo
k_pb,rho_Pb,visc_Pb,Cp_Pb=material_property.materiali.piombo(T_Pb=T_med_Pb)
v_pb=Flow_rate_cella/(rho_Pb*A_cella)

#NUMERI ADIMENSIONALI MEDI
Re_Pb=dg.Re(rho_Pb,v_pb,Deq_Pb,visc_Pb)
Pr_Pb=dg.Pr(visc_Pb,Cp_Pb,k_pb)
Pe=Re_Pb*Pr_Pb
Nu_Myuku=dg.Nu_Pb_Forz(Re_Pb,Pr_Pb,param_geometrici['P_d'])

h_pb_myuku=heat.h_Cv(Nu_Myuku,k_pb,Deq_Pb)

#PRINT H_pb
print("H_Pb da Nu_Myuku= ",h_pb_myuku)
print("DIFF h_PB medio =",np.abs(h_pb_medio-h_pb_myuku)*100/h_pb_myuku,"%")
print("DIFF h_PB ultimo =",np.abs(h_pb_ultimo-h_pb_myuku)*100/h_pb_myuku,"%")

#PLOT COEFF CONVETTIVI
fig, ax = plt.subplots()
ax.plot(z[1:], H_Pb_z[1:], label="h FEM")            # h_arr di lunghezza Nz+1 se h[0] è un segnaposto
ax.axhline(h_pb_myuku, ls="--", color="k", label="Mikityuk")
ax.set_xlabel("z [m]"); ax.set_ylabel("h [W/m²K]")
ax.legend(); ax.grid(); plt.show()

#PLOT sezione Radiale
#skfem.visuals.matplotlib.plot3_meshtri(mesh,T[:,0])
skfem.visuals.matplotlib.plot3_meshtri(mesh,T[:,-1])
skfem.visuals.matplotlib.plot_meshtri(mesh,T[:,-1])

#Plot sezione Assiale
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.plot(z, Tb_arr,    label="T bulk")
ax.plot(z, T_parete_arr,  label="T parete media (lato Pb)")
ax.plot(z, T.max(axis=0), "--", label="T max in sezione")
ax.plot(z, T.min(axis=0), "--", label="T min in sezione")
ax.set_xlabel("z [m]"); ax.set_ylabel("T [K]")
ax.legend(); ax.grid(); plt.show()


tri = mtri.Triangulation(mesh.p[0], mesh.p[1], mesh.t.T)
fig, ax = plt.subplots()
cf = ax.tricontourf(tri, T[:, Nz], levels=30)       # sezione di uscita
fig.colorbar(cf, label="T [K]")
ax.set_aspect("equal"); ax.set_title(f"z = {z[Nz]:.2f} m")
plt.show()


plt.legend()
plt.grid()
plt.show()

