import numpy as np


def Re(dens, v, Deq, viscostità_d):
        
        return dens*v*Deq/viscostità_d

def Pr(viscosità_d, Cp, k):

        return  viscosità_d*Cp/k

def Nu_Pb_Forz(Re,Pr,P_d):
    Pe=Re*Pr

    if(0.7<Pr<100 and Re>10000 and 1.1<=P_d<=1.5):

        Nu=0.023*((Re**(0.8))*Pr**0.3)*((1.13*P_d)-0.2609)  #Pitch triangolare, caso si raffreddamento

        return Nu
        
    elif(1.1<P_d<1.95 and 30<Pe<5000):
        #Formaula di Myuku  Vale in un tubo a q''=cost
        Nu=0.047*(1-np.exp(-3.8*(P_d-1)))*((Pe**0.77)+250)

        return Nu
    else:
        return ValueError

#Per Acqua satura
def Nu_Dittus_Boelter(Re,Pr,rho_w,rho_vap):  

    if(10000<Re<1000000 and 0.7< Pr<160):

        return (np.sqrt(1 + 0.5*((rho_w/rho_vap) - 1)))*0.023*(Re**0.8)*(Pr**0.33)
    else:
        ValueError
        
def Prt_Chen_Talk(Re,Pr):
    Pe=Re*Pr
    A=5.4-(9e-4) *Pe
    Prt = 0.01*Pe/(0.018*(Pe**0.8) -(7-A)**1.25)
    return Prt

def eddy_h_Kays(Pr,eddy_m,nu):

    Pet=Pr*eddy_m/nu
    f=0.7      #f=1.46 Da Taler #f=0.7 Claude???

    eddy_h=np.zeros(len(eddy_m))
    pos_non_0=np.where(eddy_m!=0)
    eddy_h[pos_non_0]=eddy_m[pos_non_0]*Pet[pos_non_0]/(0.85*Pet[pos_non_0]+f)

    return eddy_h


     
def f_petukhov(Re):
    return (0.790*np.log(Re) - 1.64)**-2     # Re scalare, 3e3 < Re < 5e6
def f_blasius(Re):
    return 0.316*Re**(-0.25)   #f di blasius
     